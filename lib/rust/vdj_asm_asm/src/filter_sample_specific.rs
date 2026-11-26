//! Martian stage FILTER_SAMPLE_SPECIFIC

use anyhow::Result;
use barcode::BarcodeId;
use cr_types::{ChemistryDef, FilteredBarcodesCsv};
use itertools::Itertools;
use martian::{MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::{LazyFileTypeIO, LazyWrite};
use metric::TxHashSet;
use serde::{Deserialize, Serialize};
use vdj_ann::ContigAnnotation;
use vdj_filter_barcodes::{VdjFilterLogFormat, extend_filter_log, sample_barcode_demux_filter};

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
#[expect(missing_docs)]
pub struct FilterSampleSpecificStageInputs {
    pub contig_annotations: JsonFile<Vec<ContigAnnotation>>,
    pub vdj_chemistry_def: ChemistryDef,
    pub sample_barcode_ids: Option<TxHashSet<String>>,
    pub filtered_barcodes: Option<FilteredBarcodesCsv>,
    pub is_antibody_only: Option<bool>,
    pub filter_diagnostics: VdjFilterLogFormat,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct FilterSampleSpecificStageOutputs {
    pub contig_annotations: JsonFile<Vec<ContigAnnotation>>,
    pub filter_diagnostics: VdjFilterLogFormat,
}

/// Return whether to populate `is_gex_cell` from the GEX filtered barcodes.
fn should_load_gex_cells(is_antibody_only: Option<bool>) -> bool {
    is_antibody_only == Some(false)
}

/// Martian stage FILTER_SAMPLE_SPECIFIC
pub struct FilterSampleSpecific;

#[make_mro(mem_gb = 2, volatile = strict)]
impl MartianMain for FilterSampleSpecific {
    type StageInputs = FilterSampleSpecificStageInputs;
    type StageOutputs = FilterSampleSpecificStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        // Set-up filter logging
        let filter_diagnostics_file: VdjFilterLogFormat = rover.make_path("filter_diagnostics");
        let mut filter_logger =
            extend_filter_log(args.filter_diagnostics, &filter_diagnostics_file);

        let demuxed_bcs = match (
            args.vdj_chemistry_def.sample_barcode(),
            args.sample_barcode_ids,
        ) {
            (None, _) => None,
            (Some(_), None) => unimplemented!("{:?}", args.vdj_chemistry_def),
            (Some(sample_barcode), Some(sample_barcode_ids)) => {
                let sample_barcode_ids = sample_barcode_ids
                    .into_iter()
                    .map(|x| BarcodeId::pack(&x))
                    .collect();
                let sample_barcode_range = args.vdj_chemistry_def.sample_barcode_range();
                let sample_barcode_seq_to_id = sample_barcode.build_seq_to_id_map()?;
                let demuxed_bcs: TxHashSet<String> = args
                    .contig_annotations
                    .lazy_reader()?
                    .map_ok(|ann| ann.barcode)
                    .process_results(|barcodes| {
                        sample_barcode_demux_filter(
                            barcodes,
                            &sample_barcode_ids,
                            &sample_barcode_range,
                            &sample_barcode_seq_to_id,
                            &mut filter_logger,
                        )
                        .collect()
                    })?;
                Some(demuxed_bcs)
            }
        };

        // Populate `is_gex_cell` whenever gene expression cell calls are available. Antibody-
        // only runs do not use the cell calls made in the count pipeline, so `is_gex_cell` is
        // left unset for them.
        let gex_cells: Option<TxHashSet<_>> = match (
            should_load_gex_cells(args.is_antibody_only),
            args.filtered_barcodes,
        ) {
            (true, Some(filtered_barcodes)) => Some(
                filtered_barcodes
                    .lazy_reader()?
                    .map_ok(|x| x.barcode.to_string())
                    .try_collect()?,
            ),
            _ => None,
        };

        let contig_annotations: JsonFile<Vec<ContigAnnotation>> =
            rover.make_path("contig_annotations");
        let mut writer = contig_annotations.lazy_writer()?;
        for ann in args.contig_annotations.lazy_reader()? {
            let ann: ContigAnnotation = ann?;
            writer.write_item(&ContigAnnotation {
                is_asm_cell: Some(
                    demuxed_bcs
                        .as_ref()
                        .map_or(ann.is_cell, |bcs| bcs.contains(&ann.barcode) && ann.is_cell),
                ),
                is_gex_cell: gex_cells.as_ref().map(|cells| cells.contains(&ann.barcode)),
                ..ann
            })?;
        }
        writer.finish()?;

        Ok(FilterSampleSpecificStageOutputs {
            contig_annotations,
            filter_diagnostics: filter_diagnostics_file,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::should_load_gex_cells;

    #[test]
    fn gex_cells_are_loaded_unless_antibody_only_or_unknown() {
        assert!(should_load_gex_cells(Some(false)));
        assert!(!should_load_gex_cells(Some(true)));
        assert!(!should_load_gex_cells(None));
    }
}
