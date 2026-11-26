//! Martian stage STRUCTIFY_PER_SAMPLE_PROBE_FILES
//! Put the per-sample probe barcode matrices and per-probe metrics in a map keyed by sample.

use crate::SampleProbeFiles;
use crate::probe_barcode_matrix::ProbeCounts;
use anyhow::Result;
use cr_h5::CountMatrixFile;
use cr_types::{CrMultiGraph, SampleAssignment, SampleId};
use io::hard_link_file;
use itertools::Itertools;
use martian::MartianFileType;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeRead;
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use metric::TxHashMap;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// The Martian stage inputs.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct StructifyPerSampleProbeFilesStageInputs {
    sample_raw_probe_bc_matrices: Option<HashMap<SampleId, CountMatrixFile>>,
    samples_per_probe_metrics: Option<HashMap<SampleId, CsvFile<ProbeCounts>>>,
    multi_graph: Option<JsonFile<CrMultiGraph>>,
}

/// The Martian stage outputs.
#[derive(Serialize, Deserialize, MartianStruct)]
pub struct StructifyPerSampleProbeFilesStageOutputs {
    sample_probe_files: Option<TxHashMap<SampleId, SampleProbeFiles>>,
}

/// Martian stage STRUCTIFY_PER_SAMPLE_PROBE_FILES
pub struct StructifyPerSampleProbeFiles;

// The outputs are hard links that later stages read, so they are not volatile.
#[make_mro(volatile = false)]
impl MartianMain for StructifyPerSampleProbeFiles {
    type StageInputs = StructifyPerSampleProbeFilesStageInputs;
    type StageOutputs = StructifyPerSampleProbeFilesStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let Some(multi_graph) = args.multi_graph else {
            return Ok(StructifyPerSampleProbeFilesStageOutputs {
                sample_probe_files: None,
            });
        };
        let mut raw_probe_bc_matrices = args.sample_raw_probe_bc_matrices.unwrap_or_default();
        let mut per_probe_metrics = args.samples_per_probe_metrics.unwrap_or_default();
        // Every sample has an entry, whose files are null when the sample has none, so that a map
        // call over the samples has the same keys either way.
        let sample_probe_files: TxHashMap<_, _> = multi_graph
            .read()?
            .samples
            .into_iter()
            .map(|sample| -> Result<_> {
                let files = SampleProbeFiles {
                    sample: SampleAssignment::from(sample.sample_id.clone()),
                    raw_probe_bc_matrix: raw_probe_bc_matrices
                        .remove(&sample.sample_id)
                        .map(|file| {
                            hard_link_sample_file(
                                &file,
                                &sample.sample_id,
                                "raw_probe_bc_matrix",
                                &rover,
                            )
                        })
                        .transpose()?,
                    per_probe_metrics: per_probe_metrics
                        .remove(&sample.sample_id)
                        .map(|file| {
                            hard_link_sample_file(
                                &file,
                                &sample.sample_id,
                                "per_probe_metrics",
                                &rover,
                            )
                        })
                        .transpose()?,
                };
                Ok((sample.sample_id, files))
            })
            .try_collect()?;
        assert!(raw_probe_bc_matrices.is_empty() && per_probe_metrics.is_empty());
        Ok(StructifyPerSampleProbeFilesStageOutputs {
            sample_probe_files: Some(sample_probe_files),
        })
    }
}

/// Hard-link `source` into the stage directory as `{sample}_{suffix}`. The files of the samples
/// have the same name, so the destination is qualified by the sample.
fn hard_link_sample_file<S: MartianFileType, D: MartianFileType>(
    source: &S,
    sample: &str,
    suffix: &str,
    rover: &MartianRover,
) -> Result<D> {
    let linked: D = rover.make_path(format!("{sample}_{suffix}"));
    hard_link_file(source.as_ref(), linked.as_ref())?;
    Ok(linked)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MULTI_GRAPH: &str = r#"{
      "libraries": [
        {"physical_library_id": "GEX_LIB", "library_type": "Gene Expression"}
      ],
      "samples": [
        {"sample_id": "s1", "description": "", "fingerprints": ["Untagged"]},
        {"sample_id": "s2", "description": "", "fingerprints": ["Untagged"]}
      ]
    }"#;

    #[test]
    fn test_structify_per_sample_probe_files() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = |name: &str| dir.path().join(name);
        let multi_graph = path("multi_graph.json");
        std::fs::write(&multi_graph, MULTI_GRAPH)?;
        // The files of the samples have the same name, in different directories.
        let write_sample_files = |sample: &str| -> Result<_> {
            let dir = path(&format!("demux_{sample}"));
            std::fs::create_dir(&dir)?;
            let matrix = dir.join("sample_raw_probe_bc_matrix.h5");
            std::fs::write(&matrix, format!("probe matrix {sample}"))?;
            let metrics = dir.join("sample_per_probe_metrics.csv");
            std::fs::write(&metrics, format!("probe metrics {sample}"))?;
            Ok((matrix, metrics))
        };
        let (matrix_1, metrics_1) = write_sample_files("s1")?;
        let (matrix_2, metrics_2) = write_sample_files("s2")?;

        let run_dir = path("run");
        std::fs::create_dir(&run_dir)?;
        let outs = StructifyPerSampleProbeFiles.test_run(
            &run_dir,
            StructifyPerSampleProbeFilesStageInputs {
                sample_raw_probe_bc_matrices: Some(HashMap::from([
                    ("s1".to_string(), CountMatrixFile::from_path(&matrix_1)),
                    ("s2".to_string(), CountMatrixFile::from_path(&matrix_2)),
                ])),
                samples_per_probe_metrics: Some(HashMap::from([
                    ("s1".to_string(), CsvFile::from_path(&metrics_1)),
                    ("s2".to_string(), CsvFile::from_path(&metrics_2)),
                ])),
                multi_graph: Some(JsonFile::from_path(&multi_graph)),
            },
        )?;

        let files = outs.sample_probe_files.unwrap();
        assert_eq!(files.len(), 2);
        for sample in ["s1", "s2"] {
            let sample_files = &files[sample];
            assert_eq!(sample_files.sample.as_str(), sample);
            let linked = sample_files.raw_probe_bc_matrix.as_ref().unwrap();
            assert_eq!(
                std::fs::read_to_string(linked)?,
                format!("probe matrix {sample}")
            );
            assert_eq!(
                std::fs::read_to_string(sample_files.per_probe_metrics.as_ref().unwrap())?,
                format!("probe metrics {sample}")
            );
        }
        assert_ne!(
            files["s1"].raw_probe_bc_matrix,
            files["s2"].raw_probe_bc_matrix
        );
        Ok(())
    }

    #[test]
    fn test_structify_per_sample_probe_files_without_demux() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let multi_graph = dir.path().join("multi_graph.json");
        std::fs::write(&multi_graph, MULTI_GRAPH)?;
        let run_dir = dir.path().join("run");
        std::fs::create_dir(&run_dir)?;
        let outs = StructifyPerSampleProbeFiles.test_run(
            &run_dir,
            StructifyPerSampleProbeFilesStageInputs {
                sample_raw_probe_bc_matrices: None,
                samples_per_probe_metrics: None,
                multi_graph: Some(JsonFile::from_path(&multi_graph)),
            },
        )?;
        let files = outs.sample_probe_files.unwrap();
        assert_eq!(files.len(), 2);
        assert!(
            files
                .values()
                .all(|f| f.raw_probe_bc_matrix.is_none() && f.per_probe_metrics.is_none())
        );
        Ok(())
    }
}
