//! Martian stage SUBSET_ASSEMBLY_OUTS

use crate::BarcodeDataBriefFile;
use crate::assembly::BarcodeDataFile;
use crate::assembly_types::UmiSummaryRow;
use anyhow::Result;
use barcode::BarcodeId;
use cr_lib::map_multiplexing_seq_to_id;
use cr_types::{BarcodeMultiplexingType, ChemistryDef};
use io::hard_link_martianfile;
use itertools::Itertools;
use martian::{MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::{Json, JsonFile, JsonFormat};
use martian_filetypes::tabular_file::TsvFile;
use martian_filetypes::{FileTypeRead, FileTypeWrite, LazyFileTypeIO, LazyWrite};
use metric::{Histogram, SimpleHistogram, TxHashSet};
use serde::{Deserialize, Serialize};
use vdj_ann::ContigAnnotation;

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
#[expect(missing_docs)]
pub struct SubsetAssemblyOutsStageInputs {
    pub per_sample: bool,
    pub multiplexing_method: Option<BarcodeMultiplexingType>,
    pub vdj_chemistry_def: ChemistryDef,
    pub sample_barcode_ids: Option<TxHashSet<String>>,
    pub contig_annotations: Option<JsonFile<Vec<ContigAnnotation>>>,
    pub merged_annotations: Option<JsonFile<Vec<ContigAnnotation>>>,
    pub total_read_pairs: i64,
    pub corrected_barcode_counts: JsonFile<SimpleHistogram<String>>,
    pub umi_summary: Option<TsvFile<UmiSummaryRow>>,
    pub barcode_brief: BarcodeDataBriefFile,
    pub barcode_full: BarcodeDataFile,
}

#[derive(Debug, Serialize, Deserialize, MartianStruct)]
pub struct SubsetAssemblyOutsStageOutputs {
    pub contig_annotations: JsonFile<Vec<ContigAnnotation>>,
    pub total_read_pairs: Option<i64>,
    pub corrected_barcode_counts: Option<JsonFile<SimpleHistogram<String>>>,
    pub umi_summary: Option<TsvFile<UmiSummaryRow>>,
    pub barcode_brief: BarcodeDataBriefFile,
    pub barcode_full: BarcodeDataFile,
}

/// Martian stage SUBSET_ASSEMBLY_OUTS
pub struct SubsetAssemblyOuts;

/// Return the barcodes of the specified sample barcode IDs.
fn get_valid_barcodes_read_level_multiplexing(
    vdj_chemistry_def: &ChemistryDef,
    sample_barcode_ids: &TxHashSet<BarcodeId>,
    contig_annotations: &JsonFile<Vec<ContigAnnotation>>,
) -> Result<TxHashSet<String>> {
    let sample_barcode_range = vdj_chemistry_def.sample_barcode_range();
    let sample_barcode_seq_to_id = vdj_chemistry_def
        .sample_barcode()
        .unwrap()
        .build_seq_to_id_map()?;

    contig_annotations
        .lazy_reader()?
        .map_ok(|x| x.barcode)
        .filter_ok(|barcode| {
            sample_barcode_ids.contains(&map_multiplexing_seq_to_id(
                barcode,
                &sample_barcode_seq_to_id,
                &sample_barcode_range,
            ))
        })
        .try_collect()
}

/// Return barcodes declared a cell by both the VDJ assembler and Gene Expression
fn get_valid_barcodes_cell_level_multiplexing(
    contig_annotations: &JsonFile<Vec<ContigAnnotation>>,
) -> Result<TxHashSet<String>> {
    contig_annotations
        .lazy_reader()?
        .filter_ok(|x| x.is_asm_cell.unwrap_or(false) && x.is_gex_cell.unwrap_or(false))
        .map_ok(|x| x.barcode)
        .try_collect()
}

#[make_mro(volatile = strict)]
impl MartianMain for SubsetAssemblyOuts {
    type StageInputs = SubsetAssemblyOutsStageInputs;
    type StageOutputs = SubsetAssemblyOutsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let annot = match (args.contig_annotations, args.merged_annotations) {
            (Some(annot), None) => annot,
            (None, Some(annot)) => annot,
            (None, None) => unreachable!(),
            (Some(_), Some(_)) => unreachable!(),
        };

        let (true, Some(multiplexing_method)) = (args.per_sample, args.multiplexing_method) else {
            return Ok(SubsetAssemblyOutsStageOutputs {
                contig_annotations: hard_link_martianfile(annot, &rover)?,
                total_read_pairs: Some(args.total_read_pairs),
                corrected_barcode_counts: Some(hard_link_martianfile(
                    args.corrected_barcode_counts,
                    &rover,
                )?),
                umi_summary: args
                    .umi_summary
                    .map(|f| hard_link_martianfile(f, &rover))
                    .transpose()?,
                barcode_brief: hard_link_martianfile(args.barcode_brief, &rover)?,
                barcode_full: hard_link_martianfile(args.barcode_full, &rover)?,
            });
        };

        let is_read_level_multiplexed = match multiplexing_method {
            BarcodeMultiplexingType::CellLevel(_) => false,
            BarcodeMultiplexingType::ReadLevel(_) => true,
        };

        let valid_bcs = match multiplexing_method {
            BarcodeMultiplexingType::ReadLevel(_) => {
                let sample_barcode_ids = args
                    .sample_barcode_ids
                    .unwrap()
                    .into_iter()
                    .map(|x| BarcodeId::pack(&x))
                    .collect();
                get_valid_barcodes_read_level_multiplexing(
                    &args.vdj_chemistry_def,
                    &sample_barcode_ids,
                    &annot,
                )?
            }
            BarcodeMultiplexingType::CellLevel(_) => {
                get_valid_barcodes_cell_level_multiplexing(&annot)?
            }
        };

        // subset contig annotaions
        let contig_ann_json_file: JsonFormat<Json, Vec<ContigAnnotation>> =
            rover.make_path("contig_annotations.json");
        let mut contig_writer = contig_ann_json_file.lazy_writer()?;
        let contig_reader = annot.lazy_reader()?;
        for ann in contig_reader {
            let ann: ContigAnnotation = ann?;
            if valid_bcs.contains(&ann.barcode) {
                contig_writer.write_item(&ann)?;
            }
        }
        contig_writer.finish()?;

        // subset barcode data brief
        let mut total_read_pairs: i64 = 0;
        let barcode_data_brief_file: BarcodeDataBriefFile = rover.make_path("barcode_data_brief");
        let mut barcode_data_brief_writer = barcode_data_brief_file.lazy_writer()?;
        for brief in args.barcode_brief.lazy_reader()? {
            let brief = brief?;
            if valid_bcs.contains(&brief.barcode) {
                total_read_pairs += brief.read_pairs as i64;
                barcode_data_brief_writer.write_item(&brief)?;
            }
        }
        barcode_data_brief_writer.finish()?;

        // subset barcode data sum
        let barcode_full_file: BarcodeDataFile = rover.make_path("barcode_data");
        let mut barcode_full_writer = barcode_full_file.lazy_writer()?;
        for bc_data in args.barcode_full.lazy_reader()? {
            let bc_data = bc_data?;
            if valid_bcs.contains(&bc_data.barcode) {
                barcode_full_writer.write_item(&bc_data)?;
            }
        }

        // subset corrected_barcode_counts
        let mut bc_counts_corrected = args.corrected_barcode_counts.read()?;
        bc_counts_corrected.retain(|k, _| valid_bcs.contains(k));
        let corrected_barcode_counts_file: JsonFile<_> =
            rover.make_path("corrected_barcode_counts");
        corrected_barcode_counts_file.write(&bc_counts_corrected)?;

        // subset umi_summary.tsv (only present for non-CS runs)
        let umi_summary_file: Option<TsvFile<UmiSummaryRow>> =
            if let Some(umi_summary) = args.umi_summary {
                let f: TsvFile<UmiSummaryRow> = rover.make_path("umi_summary");
                let mut umi_summary_writer = f.lazy_writer()?;
                for row in umi_summary.lazy_reader()? {
                    let row = row?;
                    if valid_bcs.contains(&row.barcode) {
                        umi_summary_writer.write_item(&row)?;
                    }
                }
                umi_summary_writer.finish()?;
                Some(f)
            } else {
                None
            };

        Ok(SubsetAssemblyOutsStageOutputs {
            contig_annotations: contig_ann_json_file,
            total_read_pairs: is_read_level_multiplexed.then_some(total_read_pairs),
            corrected_barcode_counts: is_read_level_multiplexed
                .then_some(corrected_barcode_counts_file),
            umi_summary: umi_summary_file,
            barcode_brief: barcode_data_brief_file,
            barcode_full: barcode_full_file,
        })
    }
}
