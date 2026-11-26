//! Martian stage COLLATE_PROBE_METRICS
//!
//! Computes the per-probe UMI counts and the gDNA probe filter from the probe barcode counts, the
//! filtered barcodes and the probe set (with its reference, if any). It does not read the barcode
//! index or the matrix, so molecule info writers can wait for it alone.

// Bring the procedural macros in scope:
// Other imports for stage
use crate::gdna_utils::{ProbeUmiSum, get_filtered_per_probe_metrics_from_sums, sum_probe_umis};
use crate::io::count_lines;
use crate::probe_barcode_matrix::ProbeCounts;
use crate::utils::barcode_mem_gib;
use anyhow::Result;
use cr_types::{
    CountShardFile, FilteredBarcodesCsv, ProbeSetReference, ReferenceInfo, TargetSetPath,
    read_filtered_barcodes_set,
};
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::bin_file::BincodeFile;
use martian_filetypes::tabular_file::CsvFile;
use martian_filetypes::{FileTypeRead, FileTypeWrite, LazyFileTypeIO, LazyWrite};
use serde::{Deserialize, Serialize};

#[derive(Deserialize, MartianStruct)]
pub struct CollateProbeMetricsStageInputs {
    pub probe_barcode_counts: Vec<CountShardFile>,
    pub reference_info: Option<ReferenceInfo>,
    pub probe_set: TargetSetPath,
    pub filtered_barcodes: FilteredBarcodesCsv,
}

#[derive(Serialize, Deserialize, MartianStruct)]
pub struct CollateProbeMetricsStageOutputs {
    pub per_probe_metrics: CsvFile<ProbeCounts>,
}

/// Memory of the join, which sums the chunk results and loads the probe set.
///
/// The join does not scale with the barcode count. It reserves the minimum that the barcode-scaled
/// reservation had before the matrix write moved to `WRITE_PROBE_BC_MATRIX`, because the probe set
/// that it loads can be large for a custom panel.
const JOIN_MEM_GIB: isize = 6;

/// Maximum number of chunks, each of which sums the UMIs of a group of count shards.
const MAX_CHUNKS: usize = 16;

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct CollateProbeMetricsChunkInputs {
    pub shards: Vec<CountShardFile>,
}

#[derive(Serialize, Deserialize, MartianStruct)]
pub struct CollateProbeMetricsChunkOutputs {
    pub probe_umi_sums: BincodeFile<Vec<ProbeUmiSum>>,
}

/// Martian stage COLLATE_PROBE_METRICS
pub struct CollateProbeMetrics;

#[make_mro(volatile = strict)]
impl MartianStage for CollateProbeMetrics {
    type StageInputs = CollateProbeMetricsStageInputs;
    type StageOutputs = CollateProbeMetricsStageOutputs;
    type ChunkInputs = CollateProbeMetricsChunkInputs;
    type ChunkOutputs = CollateProbeMetricsChunkOutputs;
    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        // Each chunk holds the set of filtered barcodes.
        let num_filtered_barcodes = count_lines(&args.filtered_barcodes)?;
        let chunk_mem_gib = barcode_mem_gib(num_filtered_barcodes, 99, 2);
        println!("num_filtered_barcodes={num_filtered_barcodes}");
        println!("chunk_mem_gib={chunk_mem_gib}");

        let shards_per_chunk = args.probe_barcode_counts.len().div_ceil(MAX_CHUNKS).max(1);
        let stage_def: StageDef<_> = args
            .probe_barcode_counts
            .chunks(shards_per_chunk)
            .map(|shards| {
                (
                    CollateProbeMetricsChunkInputs {
                        shards: shards.to_vec(),
                    },
                    Resource::with_mem_gb(chunk_mem_gib).threads(1),
                )
            })
            .collect();
        Ok(stage_def.join_resource(Resource::with_mem_gb(JOIN_MEM_GIB)))
    }

    fn main(
        &self,
        args: Self::StageInputs,
        chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        let filtered_barcodes = read_filtered_barcodes_set(&args.filtered_barcodes)?;
        let probe_umi_sums: BincodeFile<_> = rover.make_path("probe_umi_sums");
        probe_umi_sums.write(&sum_probe_umis(&chunk_args.shards, &filtered_barcodes)?)?;
        Ok(CollateProbeMetricsChunkOutputs { probe_umi_sums })
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        let reference_path = args
            .reference_info
            .as_ref()
            .and_then(|x| x.get_reference_path());
        let probe_umi_sums: Vec<ProbeUmiSum> = chunk_outs
            .iter()
            .map(|chunk_out| chunk_out.probe_umi_sums.read())
            .flatten_ok()
            .try_collect()?;
        // Decide if gDNA analysis should be run. If so run it and get if a probe is filtered. Everything
        // written out in the form of a vec<ProbeCounts>
        let psr: ProbeSetReference =
            ProbeSetReference::from_path(&args.probe_set, reference_path, 1)?;
        let filtered_per_probe_metrics: Vec<ProbeCounts> =
            get_filtered_per_probe_metrics_from_sums(&probe_umi_sums, &psr);

        // Write out per probe metrics
        let per_probe_metrics: CsvFile<_> = rover.make_path("filtered_probes");
        let mut filtered_probes_csv_writer = per_probe_metrics.lazy_writer()?;
        for row in &filtered_per_probe_metrics {
            filtered_probes_csv_writer.write_item(row)?;
        }

        Ok(Self::StageOutputs { per_probe_metrics })
    }
}
