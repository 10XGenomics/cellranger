//! Martian stage MERGE_PER_SAMPLE_ANNOTATIONS

use anyhow::Result;
use barcode::BarcodeId;
use cr_lib::map_multiplexing_seq_to_id;
use cr_types::{BarcodeMultiplexingType, ChemistryDef};
use itertools::{Itertools, chain};
use martian::{MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::{FileTypeRead, FileTypeWrite, LazyFileTypeIO, LazyWrite};
use metric::{TxHashMap, TxHashSet, TxHasher};
use serde::{Deserialize, Serialize};
use vdj_ann::ContigAnnotation;

#[derive(Deserialize, MartianStruct)]
pub struct MergePerSampleAnnotationsStageInputs {
    pub per_sample_annotations: TxHashMap<String, JsonFile<Vec<ContigAnnotation>>>,
    pub asm_contig_annotations: JsonFile<Vec<ContigAnnotation>>,
    pub multiplexing_method: Option<BarcodeMultiplexingType>,
    pub gex_cells_per_tag: Option<JsonFile<TxHashMap<String, TxHashSet<String>>>>,
    pub vdj_chemistry_def: ChemistryDef,
}

#[derive(Serialize, Deserialize, MartianStruct)]
pub struct MergePerSampleAnnotationsStageOutputs {
    pub contig_annotations: JsonFile<Vec<ContigAnnotation>>,
    pub vdj_cells_per_tag_json: Option<JsonFile<TxHashMap<String, usize>>>,
}

/// Martian stage MERGE_PER_SAMPLE_ANNOTATIONS
pub struct MergePerSampleAnnotations;

fn get_vdj_cells_per_tag_cell_multiplexing(
    gex_cells_per_tag: JsonFile<TxHashMap<String, TxHashSet<String>>>,
    cell_bcs: &TxHashSet<String>,
) -> Result<TxHashMap<String, usize>> {
    Ok(gex_cells_per_tag
        .read()?
        .into_iter()
        .map(|(tag_id, gex_cells_set)| {
            (tag_id.clone(), gex_cells_set.intersection(cell_bcs).count())
        })
        .collect())
}

fn get_vdj_cells_per_tag_read_multiplexing(
    vdj_chemistry_def: ChemistryDef,
    cell_bcs: &TxHashSet<String>,
) -> Result<TxHashMap<String, usize>> {
    let sample_barcode_range = vdj_chemistry_def.sample_barcode_range();
    let sample_barcode_seq_to_id = vdj_chemistry_def
        .sample_barcode()
        .unwrap()
        .build_seq_to_id_map()?;

    // Handle sample barcode IDs with no barcodes.
    let cells_per_sample_barcode_id_zeros: TxHashMap<BarcodeId, usize> =
        sample_barcode_seq_to_id.values().map(|&x| (x, 0)).collect();

    let cells_per_sample_barcode_id_counts: TxHashMap<BarcodeId, usize> = cell_bcs
        .iter()
        .map(|barcode| {
            map_multiplexing_seq_to_id(barcode, &sample_barcode_seq_to_id, &sample_barcode_range)
        })
        .counts_with_hasher(TxHasher);

    Ok(chain(
        cells_per_sample_barcode_id_zeros,
        cells_per_sample_barcode_id_counts,
    )
    .map(|(id, count)| (id.to_string(), count))
    .collect())
}

#[make_mro(volatile = strict)]
impl MartianMain for MergePerSampleAnnotations {
    type StageInputs = MergePerSampleAnnotationsStageInputs;
    type StageOutputs = MergePerSampleAnnotationsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        // In case of CMO & HASHTAG multiplexing sample-level assignments can only be made for cell bcs
        let only_cell_bcs_in_samples = matches!(
            args.multiplexing_method,
            Some(BarcodeMultiplexingType::CellLevel(_))
        );

        let contig_annotations: JsonFile<Vec<ContigAnnotation>> =
            rover.make_path("contig_annotations");
        let mut ann_writer = contig_annotations.lazy_writer()?;
        let mut cell_bcs: TxHashSet<String> = TxHashSet::default();
        for (sample, annot) in args
            .per_sample_annotations
            .into_iter()
            .sorted_by(|(a, _), (b, _)| a.cmp(b))
        {
            let contig_reader = annot.lazy_reader()?;
            for ann in contig_reader {
                let mut ann: ContigAnnotation = ann?;
                ann.sample = Some(sample.clone());
                ann_writer.write_item(&ann)?;
                if ann.is_cell {
                    cell_bcs.insert(ann.barcode);
                }
            }
        }

        let vdj_cells_per_tag = if let Some(multiplexing_method) = args.multiplexing_method {
            Some(match multiplexing_method {
                BarcodeMultiplexingType::CellLevel(_) => get_vdj_cells_per_tag_cell_multiplexing(
                    args.gex_cells_per_tag.unwrap(),
                    &cell_bcs,
                )?,
                BarcodeMultiplexingType::ReadLevel(_) => {
                    get_vdj_cells_per_tag_read_multiplexing(args.vdj_chemistry_def, &cell_bcs)?
                }
            })
        } else {
            None
        };

        let vdj_cells_per_tag_json = if let Some(vdj_cells_per_tag) = vdj_cells_per_tag {
            Some(
                rover
                    .make_path::<JsonFile<TxHashMap<String, usize>>>("vdj_cells_per_tag")
                    .with_content(&vdj_cells_per_tag)?,
            )
        } else {
            None
        };

        // Add non-cell bcs
        if only_cell_bcs_in_samples {
            for ann in args.asm_contig_annotations.lazy_reader()? {
                let mut ann: ContigAnnotation = ann?;
                if !cell_bcs.contains(&ann.barcode) {
                    ann.sample = None;
                    ann_writer.write_item(&ann)?;
                }
            }
        }
        ann_writer.finish()?;

        Ok(MergePerSampleAnnotationsStageOutputs {
            contig_annotations,
            vdj_cells_per_tag_json,
        })
    }
}
