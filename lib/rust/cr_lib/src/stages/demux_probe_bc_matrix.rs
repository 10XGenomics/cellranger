//! Martian stage DEMUX_PROBE_BC_MATRIX

use crate::probe_barcode_matrix::{
    DEMUX_BUFFER_ENTRIES, ProbeCounts, SampleProbeMatrix, probe_matrix_routing_bytes,
    write_sample_probe_matrices,
};
use anyhow::{Context, ensure};
use barcode::Barcode;
use cr_types::{
    CountShardFile, H5File, ProbeSetReference, ReferenceInfo, SampleAssignment, SampleBarcodes,
    SampleBarcodesFile, SampleId, TargetSetPath,
};
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::tabular_file::CsvFile;
use metric::TxHashMap;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct DemuxProbeBcMatrixStageInputs {
    pub probe_barcode_counts: Vec<CountShardFile>,
    pub reference_info: Option<ReferenceInfo>,
    pub probe_set: TargetSetPath,
    pub probe_set_name: String,
    pub sample_barcodes: SampleBarcodesFile,
    pub sample_cell_barcodes: SampleBarcodesFile,
}

#[derive(Debug, Default, Clone, Serialize, Deserialize, MartianStruct)]
pub struct DemuxProbeBcMatrixStageOutputs {
    pub sample_raw_probe_bc_matrices: HashMap<SampleId, H5File>,
    pub samples_per_probe_metrics: HashMap<SampleId, CsvFile<ProbeCounts>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct DemuxProbeBcMatrixChunkInputs {}

fn check_sample_keys<'a>(keys: impl Iterator<Item = &'a SampleAssignment>) -> Result<(), Error> {
    for key in keys {
        ensure!(
            matches!(key, SampleAssignment::Assigned(_)),
            "unexpected {key}"
        );
    }
    Ok(())
}

/// Martian stage DEMUX_PROBE_BC_MATRIX
pub struct DemuxProbeBcMatrix;

#[make_mro(volatile = strict)]
impl MartianStage for DemuxProbeBcMatrix {
    type StageInputs = DemuxProbeBcMatrixStageInputs;
    type StageOutputs = DemuxProbeBcMatrixStageOutputs;
    type ChunkInputs = DemuxProbeBcMatrixChunkInputs;
    type ChunkOutputs = DemuxProbeBcMatrixStageOutputs;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>, Error> {
        let cells = SampleBarcodes::read_counts(&args.sample_cell_barcodes)?;
        check_sample_keys(cells.keys())?;
        if cells.is_empty() {
            return Ok(StageDef::new());
        }
        let raw = SampleBarcodes::read_counts(&args.sample_barcodes)?;
        for sample in cells.keys() {
            ensure!(
                raw.contains_key(sample),
                "missing raw barcodes for {sample}"
            );
        }
        let samples = cells.len();
        let raw_memberships: usize = raw.values().sum();
        let matrix_memberships: usize = cells.keys().map(|sample| raw[sample]).sum();
        let cell_memberships: usize = cells.values().sum();
        let probes = args.probe_set.count_probes()?;
        let probe_set_bytes = ProbeSetReference::estimate_mem_bytes_for_probes(probes);
        let json_bytes = std::fs::metadata(&args.sample_barcodes)?.len() as usize
            + std::fs::metadata(&args.sample_cell_barcodes)?.len() as usize;
        let parsed_bytes = (raw_memberships + cell_memberships) * size_of::<Barcode>();
        let routing_bytes = probe_matrix_routing_bytes(matrix_memberships)
            + probe_matrix_routing_bytes(cell_memberships);
        // A temporary cell set is bounded by the total number of cell memberships.
        let cell_set_bytes = probe_matrix_routing_bytes(cell_memberships);
        let column_bytes = 9 * matrix_memberships + 8 * samples;
        let accumulator_bytes = 8 * (samples + 1) * probes;
        let buffer_bytes = samples * DEMUX_BUFFER_ENTRIES * 8;
        let cache_bytes = samples * cr_h5::COLUMN_CHUNK_SZ * 12;
        // Reference, one sample's metrics/annotations, and one barcode's shard records.
        let probe_bytes = 2 * probe_set_bytes + probes * size_of::<cr_types::ProbeBarcodeCount>();
        // The JSON text is released once parsed, and each sample's parsed barcodes are released
        // once routed, so the peak is the larger of the parse and routing phases.
        let parse_phase_bytes = json_bytes + parsed_bytes;
        let route_phase_bytes = parsed_bytes + routing_bytes + cell_set_bytes + column_bytes;
        let estimated_bytes = parse_phase_bytes.max(route_phase_bytes)
            + accumulator_bytes
            + buffer_bytes
            + cache_bytes
            + probe_bytes;
        let mem_gib = 1 + (estimated_bytes + estimated_bytes.div_ceil(4)).div_ceil(1 << 30);
        println!(
            "samples={samples}, raw_memberships={raw_memberships}, \
             matrix_memberships={matrix_memberships}, cell_memberships={cell_memberships}, \
             probes={probes}, json_bytes={json_bytes}, parsed_bytes={parsed_bytes}, \
             routing_bytes={routing_bytes}, cell_set_bytes={cell_set_bytes}, \
             column_bytes={column_bytes}, accumulator_bytes={accumulator_bytes}, \
             buffer_bytes={buffer_bytes}, cache_bytes={cache_bytes}, \
             probe_bytes={probe_bytes}, parse_phase_bytes={parse_phase_bytes}, \
             route_phase_bytes={route_phase_bytes}, headroom_percent=25, mem_gib={mem_gib}"
        );
        Ok(std::iter::once((
            DemuxProbeBcMatrixChunkInputs {},
            Resource::with_mem_gb(mem_gib as isize).threads(1),
        ))
        .collect())
    }

    fn main(
        &self,
        args: Self::StageInputs,
        _chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs, Error> {
        let cells = SampleBarcodes::read_from_json(Some(&args.sample_cell_barcodes))?;
        let cells: Vec<_> = cells.into_iter().sorted_by(|a, b| a.0.cmp(&b.0)).collect();
        check_sample_keys(cells.iter().map(|(sample, _)| sample))?;
        if cells.is_empty() {
            return Ok(Self::ChunkOutputs::default());
        }
        let mut raw: TxHashMap<_, _> = SampleBarcodes::read_from_json(Some(&args.sample_barcodes))?
            .into_iter()
            .collect();
        let mut outputs = Self::ChunkOutputs::default();
        let mut samples = Vec::with_capacity(cells.len());
        for (index, (sample, cell_barcodes)) in cells.into_iter().enumerate() {
            let barcodes = raw
                .remove(&sample)
                .with_context(|| format!("missing raw barcodes for {sample}"))?;
            let SampleAssignment::Assigned(sample) = sample else {
                unreachable!()
            };
            let matrix: H5File = rover.make_path(format!("sample_{index}_raw_probe_bc_matrix"));
            let metrics: CsvFile<ProbeCounts> =
                rover.make_path(format!("sample_{index}_per_probe_metrics"));
            outputs
                .sample_raw_probe_bc_matrices
                .insert(sample.clone(), matrix.clone());
            outputs
                .samples_per_probe_metrics
                .insert(sample, metrics.clone());
            samples.push(SampleProbeMatrix {
                barcodes,
                cell_barcodes,
                matrix,
                metrics,
            });
        }
        drop(raw);
        let reference_path = args
            .reference_info
            .as_ref()
            .and_then(ReferenceInfo::get_reference_path);

        let psr = ProbeSetReference::from_path(&args.probe_set, reference_path, 1)?;
        write_sample_probe_matrices(
            &psr,
            &args.probe_barcode_counts,
            samples,
            &args.probe_set_name,
            DEMUX_BUFFER_ENTRIES,
        )?;
        Ok(outputs)
    }

    fn join(
        &self,
        _args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        _rover: MartianRover,
    ) -> Result<Self::StageOutputs, Error> {
        ensure!(chunk_outs.len() <= 1, "expected at most one demux chunk");
        Ok(chunk_outs.into_iter().next().unwrap_or_default())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::probe_barcode_matrix::tests::demux_test_probe_set;
    use cr_types::ProbeBarcodeCount;
    use shardio::{Compressor, ShardWriter};

    fn inputs(
        dir: &std::path::Path,
        cells: serde_json::Value,
        raw: serde_json::Value,
    ) -> Result<DemuxProbeBcMatrixStageInputs, Error> {
        std::fs::create_dir(dir.join("run"))?;
        let sample_cell_barcodes: SampleBarcodesFile = dir.join("cells.json").into();
        let sample_barcodes: SampleBarcodesFile = dir.join("raw.json").into();
        std::fs::write(&sample_cell_barcodes, serde_json::to_vec(&cells)?)?;
        std::fs::write(&sample_barcodes, serde_json::to_vec(&raw)?)?;
        Ok(DemuxProbeBcMatrixStageInputs {
            probe_barcode_counts: vec![dir.join("missing.csf").into()],
            reference_info: None,
            probe_set: dir.join("missing.csv").into(),
            probe_set_name: "test".into(),
            sample_barcodes,
            sample_cell_barcodes,
        })
    }

    #[test]
    fn test_empty_sample_map_does_not_open_inputs() -> Result<(), Error> {
        let dir = tempfile::tempdir()?;
        let args = inputs(dir.path(), serde_json::json!({}), serde_json::json!({}))?;
        std::fs::remove_file(&args.sample_barcodes)?;
        let outs = DemuxProbeBcMatrix.test_run(dir.path().join("run"), args)?;
        assert!(outs.sample_raw_probe_bc_matrices.is_empty());
        assert!(outs.samples_per_probe_metrics.is_empty());
        Ok(())
    }

    #[test]
    fn test_demux_stage_sample_keys_and_paths() -> Result<(), Error> {
        let dir = tempfile::tempdir()?;
        let mut args = inputs(
            dir.path(),
            serde_json::json!({"s1": [], "s2": []}),
            serde_json::json!({"s1": ["AAAAAAAAAAAAAAAA-1"], "s2": [],
                        "unassigned": ["AAAAAAAAAAAAAAAC-1"],
                        "non_multiplexed": [], "raw_only": ["AAAAAAAAAAAAAAAG-1"]}),
        )?;
        args.probe_set = demux_test_probe_set(dir.path())?;
        let shard: CountShardFile = dir.path().join("empty.csf").into();
        let mut writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
            &shard,
            16,
            64,
            1024,
            Compressor::Lz4,
        )?;
        writer.finish()?;
        args.probe_barcode_counts = vec![shard];
        let outs = DemuxProbeBcMatrix.test_run(dir.path().join("run"), args)?;
        assert_eq!(
            outs.sample_raw_probe_bc_matrices
                .keys()
                .sorted()
                .collect::<Vec<_>>(),
            ["s1", "s2"]
        );
        assert_eq!(
            outs.samples_per_probe_metrics
                .keys()
                .sorted()
                .collect::<Vec<_>>(),
            ["s1", "s2"]
        );
        assert_ne!(
            outs.sample_raw_probe_bc_matrices["s1"],
            outs.sample_raw_probe_bc_matrices["s2"]
        );
        assert_ne!(
            outs.samples_per_probe_metrics["s1"].as_ref(),
            outs.samples_per_probe_metrics["s2"].as_ref()
        );
        for sample in ["s1", "s2"] {
            assert!(outs.sample_raw_probe_bc_matrices[sample].exists());
            assert!(outs.samples_per_probe_metrics[sample].exists());
        }
        Ok(())
    }

    #[test]
    fn test_reject_special_cell_keys_and_missing_raw_sample() -> Result<(), Error> {
        for key in ["unassigned", "non_multiplexed", "missing_raw"] {
            let dir = tempfile::tempdir()?;
            let args = inputs(
                dir.path(),
                serde_json::json!({key: []}),
                serde_json::json!({}),
            )?;
            let error = DemuxProbeBcMatrix
                .test_run(dir.path().join("run"), args)
                .unwrap_err();
            let expected = if key == "missing_raw" {
                "missing raw barcodes"
            } else {
                "unexpected"
            };
            assert!(format!("{error:#}").contains(expected), "{error:#}");
        }
        Ok(())
    }
}
