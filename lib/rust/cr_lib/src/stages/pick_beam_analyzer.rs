//! Martian stage PICK_BEAM_ANALYZER

use super::compute_antigen_vdj_metrics::AntigenVdjMetricsFormat;
use anyhow::{Context, Result};
use cr_types::SampleAssignment;
use cr_websummary::antigen::AntigenSpecificityRow;
use io::hard_link_martianfile_into_dir;
use martian::{MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

#[derive(Clone, Default, Serialize, Deserialize, MartianStruct)]
pub struct BeamAnalyzerOutputs {
    pub antigen_specificity_scores: Option<CsvFile<AntigenSpecificityRow>>,
    pub antigen_assignment: Option<CsvFile<()>>,
    pub clonotype_concordance: Option<CsvFile<()>>,
    pub exact_subclonotype_concordance: Option<CsvFile<()>>,
    pub specificity_summary: Option<JsonFile<()>>,
    pub antigen_vdj_metrics_json: Option<JsonFile<()>>,
    pub antigen_vdj_metrics_bin: Option<AntigenVdjMetricsFormat>,
    pub per_barcode: Option<CsvFile<()>>,
}

impl BeamAnalyzerOutputs {
    /// Hard-link the files into `dest_dir`, keeping their file names.
    fn hard_link(self, dest_dir: &Path) -> Result<Self> {
        let BeamAnalyzerOutputs {
            antigen_specificity_scores,
            antigen_assignment,
            clonotype_concordance,
            exact_subclonotype_concordance,
            specificity_summary,
            antigen_vdj_metrics_json,
            antigen_vdj_metrics_bin,
            per_barcode,
        } = self;
        Ok(BeamAnalyzerOutputs {
            antigen_specificity_scores: antigen_specificity_scores
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
            antigen_assignment: antigen_assignment
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
            clonotype_concordance: clonotype_concordance
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
            exact_subclonotype_concordance: exact_subclonotype_concordance
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
            specificity_summary: specificity_summary
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
            antigen_vdj_metrics_json: antigen_vdj_metrics_json
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
            antigen_vdj_metrics_bin: antigen_vdj_metrics_bin
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
            per_barcode: per_barcode
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
        })
    }

    fn is_empty(&self) -> bool {
        self.antigen_specificity_scores.is_none()
            && self.antigen_assignment.is_none()
            && self.clonotype_concordance.is_none()
            && self.exact_subclonotype_concordance.is_none()
            && self.specificity_summary.is_none()
            && self.antigen_vdj_metrics_json.is_none()
            && self.antigen_vdj_metrics_bin.is_none()
            && self.per_barcode.is_none()
    }
}

/// The Martian stage inputs.
#[derive(Clone, Deserialize, MartianStruct)]
pub struct PickBeamAnalyzerStageInputs {
    pub vdj_t: Option<HashMap<SampleAssignment, Option<BeamAnalyzerOutputs>>>,
    pub vdj_t_gd: Option<HashMap<SampleAssignment, Option<BeamAnalyzerOutputs>>>,
    pub vdj_b: Option<HashMap<SampleAssignment, Option<BeamAnalyzerOutputs>>>,
}

/// The Martian stage outputs.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct PickBeamAnalyzerStageOutputs {
    pub output: HashMap<SampleAssignment, Option<BeamAnalyzerOutputs>>,
}

/// Martian stage PICK_BEAM_ANALYZER
pub struct PickBeamAnalyzer;

#[make_mro(volatile = strict)]
impl MartianMain for PickBeamAnalyzer {
    type StageInputs = PickBeamAnalyzerStageInputs;
    type StageOutputs = PickBeamAnalyzerStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let mut output: HashMap<SampleAssignment, Option<BeamAnalyzerOutputs>> = HashMap::new();
        let inputs: Vec<HashMap<SampleAssignment, Option<BeamAnalyzerOutputs>>> =
            vec![args.vdj_t, args.vdj_t_gd, args.vdj_b]
                .into_iter()
                .flatten()
                .collect();
        for sample in inputs[0].keys() {
            let mut options: Vec<_> = inputs
                .iter()
                .filter_map(|inputs| inputs[sample].clone())
                .filter(|beam_analyzer| !beam_analyzer.is_empty())
                .collect();
            assert!(options.len() <= 1);
            output.insert(
                sample.clone(),
                options
                    .pop()
                    .map(|beam_analyzer| beam_analyzer.hard_link(&sample_dir(sample, &rover)?))
                    .transpose()?,
            );
        }
        Ok(Self::StageOutputs { output })
    }
}

/// Create the directory that holds the files of one sample.
/// The files of different samples may have the same names, so each sample has its own directory.
fn sample_dir(sample: &SampleAssignment, rover: &MartianRover) -> Result<PathBuf> {
    let dir: PathBuf = rover.make_path(sample.as_str());
    std::fs::create_dir(&dir).with_context(|| dir.display().to_string())?;
    Ok(dir)
}

#[cfg(test)]
mod tests {
    use super::*;
    use martian::{MartianFileType, MartianStage};
    use std::os::unix::fs::MetadataExt;

    /// Write the BEAM outputs of one sample into `dir`, using the same file names for every sample.
    fn write_sample_outputs(dir: &Path, contents: &str) -> Result<BeamAnalyzerOutputs> {
        std::fs::create_dir(dir)?;
        let antigen_vdj_metrics_json = JsonFile::new(dir, "metrics_json");
        std::fs::write(&antigen_vdj_metrics_json, contents)?;
        let per_barcode = CsvFile::new(dir, "per_barcode");
        std::fs::write(&per_barcode, contents)?;
        Ok(BeamAnalyzerOutputs {
            antigen_specificity_scores: None,
            antigen_assignment: None,
            clonotype_concordance: None,
            exact_subclonotype_concordance: None,
            specificity_summary: None,
            antigen_vdj_metrics_json: Some(antigen_vdj_metrics_json),
            antigen_vdj_metrics_bin: None,
            per_barcode: Some(per_barcode),
        })
    }

    #[test]
    fn test_samples_with_same_file_names() -> Result<()> {
        let tmp_dir = tempfile::tempdir()?;
        let samples = ["sample1", "sample2"];
        let mut vdj_t = HashMap::new();
        let mut sources = HashMap::new();
        for sample in samples {
            let outputs = write_sample_outputs(&tmp_dir.path().join(sample), sample)?;
            sources.insert(SampleAssignment::from(sample.to_string()), outputs.clone());
            vdj_t.insert(SampleAssignment::from(sample.to_string()), Some(outputs));
        }

        let run_dir = tmp_dir.path().join("run");
        std::fs::create_dir(&run_dir)?;
        let outs = PickBeamAnalyzer.test_run(
            &run_dir,
            PickBeamAnalyzerStageInputs {
                vdj_t: Some(vdj_t),
                vdj_t_gd: None,
                vdj_b: None,
            },
        )?;

        assert_eq!(outs.output.len(), samples.len());
        for (sample, source) in &sources {
            let output = outs.output[sample].as_ref().unwrap();
            for (source, output) in [
                (
                    source.antigen_vdj_metrics_json.as_ref().unwrap().as_ref(),
                    output.antigen_vdj_metrics_json.as_ref().unwrap().as_ref(),
                ),
                (
                    source.per_barcode.as_ref().unwrap().as_ref(),
                    output.per_barcode.as_ref().unwrap().as_ref(),
                ),
            ] {
                assert_ne!(source, output);
                assert_eq!(std::fs::read_to_string(output)?, sample.as_str());
                assert_eq!(
                    std::fs::metadata(source)?.ino(),
                    std::fs::metadata(output)?.ino()
                );
            }
        }
        Ok(())
    }
}
