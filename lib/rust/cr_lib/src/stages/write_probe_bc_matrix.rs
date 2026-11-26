//! Martian stage WRITE_PROBE_BC_MATRIX

use crate::gdna_utils::{GdnaCorrectedCounter, GdnaCorrectedMetrics};
use crate::probe_barcode_matrix::{ProbeCounts, with_barcode_counts, write_probe_bc_matrix};
use crate::utils::barcode_mem_gib;
use anyhow::Result;
use cr_h5::CountMatrixFile;
use cr_types::{
    BarcodeIndexFormat, CountShardFile, FilteredBarcodesCsv, H5File, ProbeSetReference,
    ReferenceInfo, TargetSetPath, read_filtered_barcodes_set,
};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use martian_filetypes::{FileTypeRead, FileTypeWrite};
use metric::TxHashSet;
use serde::{Deserialize, Serialize};

#[derive(Deserialize, MartianStruct)]
pub struct WriteProbeBcMatrixStageInputs {
    pub probe_barcode_counts: Vec<CountShardFile>,
    pub reference_info: Option<ReferenceInfo>,
    pub probe_set: TargetSetPath,
    pub filtered_barcodes: FilteredBarcodesCsv,
    pub probe_set_name: String,
    pub barcode_index_path: BarcodeIndexFormat,
    pub raw_feature_bc_matrix: CountMatrixFile,
    pub per_probe_metrics: CsvFile<ProbeCounts>,
}

#[derive(Serialize, Deserialize, MartianStruct)]
pub struct WriteProbeBcMatrixStageOutputs {
    pub raw_probe_bc_matrix: H5File,
    pub estimated_gdna_metrics: JsonFile<GdnaCorrectedMetrics>,
}

/// Martian stage WRITE_PROBE_BC_MATRIX
///
/// Write the raw probe barcode matrix, annotated with the probes that the gDNA filter excludes,
/// and the gDNA corrected metrics counted in the same pass.
pub struct WriteProbeBcMatrix;

#[make_mro(volatile = strict)]
impl MartianStage for WriteProbeBcMatrix {
    type StageInputs = WriteProbeBcMatrixStageInputs;
    type StageOutputs = WriteProbeBcMatrixStageOutputs;
    type ChunkInputs = MartianVoid;
    type ChunkOutputs = MartianVoid;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        let total_barcodes_detected = args.raw_feature_bc_matrix.load_dimensions()?.num_barcodes;
        // barcode_mem_gib params are empirically determined.
        let barcode_index_mem_gib = barcode_mem_gib(total_barcodes_detected, 99, 6);
        println!("total_barcodes_detected={total_barcodes_detected}");
        println!("barcode_index_mem_gib={barcode_index_mem_gib}");
        Ok(StageDef::with_join_resource(Resource::with_mem_gb(
            barcode_index_mem_gib,
        )))
    }

    fn main(
        &self,
        _args: Self::StageInputs,
        _chunk_args: Self::ChunkInputs,
        _rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        unreachable!()
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        _chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        // Construct a set of filtered barcode to check membership in
        let filtered_barcodes = read_filtered_barcodes_set(&args.filtered_barcodes)?;

        let reference_path = args
            .reference_info
            .as_ref()
            .and_then(|x| x.get_reference_path());
        let psr: ProbeSetReference =
            ProbeSetReference::from_path(&args.probe_set, reference_path, 1)?;
        let filtered_per_probe_metrics: Vec<ProbeCounts> = args.per_probe_metrics.read()?;

        // Get filtered probeset
        let filtered_probe_set: TxHashSet<_> = filtered_per_probe_metrics
            .iter()
            .filter(|x| x.pass_filter)
            .map(|x| x.probe_id.clone())
            .collect();

        // Read barcode index
        let barcode_index = args.barcode_index_path.read()?;

        // Write out raw-probe-filtered-barcode matrix. Filtered probes are annotated.
        // Count the gDNA corrected genes and UMIs while reading the shards for the matrix.
        let mut gdna_counter =
            GdnaCorrectedCounter::new(&filtered_per_probe_metrics, &filtered_barcodes);
        let raw_probe_bc_matrix: H5File = rover.make_path("raw_probe_bc_matrix");
        with_barcode_counts(&args.probe_barcode_counts, |barcode_counts| {
            write_probe_bc_matrix(
                &psr,
                &raw_probe_bc_matrix,
                &barcode_index,
                &filtered_probe_set,
                &barcode_index.into_indicator_vec(&filtered_barcodes),
                &args.probe_set_name,
                barcode_counts
                    .inspect(|(barcode, counts)| gdna_counter.add_barcode(barcode, counts)),
            )
        })?;

        // Write the gDNA corrected metrics out to JSON.
        let estimated_gdna_metrics: JsonFile<_> = rover.make_path("estimated_gdna_metrics");
        estimated_gdna_metrics.write(&gdna_counter.finish())?;

        Ok(Self::StageOutputs {
            raw_probe_bc_matrix,
            estimated_gdna_metrics,
        })
    }
}
