//! Martian stage HANDLE_NO_CLONOTYPING

use anyhow::Result;
use io::hard_link_file;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::{LazyFileTypeIO, LazyWrite};
use serde::{Deserialize, Serialize};
use vdj_ann::ContigAnnotation;

/// The source of contig annotations, which varies by pipeline and mode
#[derive(Debug, Clone, Deserialize, MartianStruct)]
pub struct ContigAnnotationSource {
    merged_liblevel: Option<JsonFile<Vec<ContigAnnotation>>>,
    post_cell_filtering: Option<JsonFile<Vec<ContigAnnotation>>>,
    post_clonotyping: Option<JsonFile<Vec<ContigAnnotation>>>,
}

impl ContigAnnotationSource {
    fn get_annotation(self, disable_clonotyping: bool) -> JsonFile<Vec<ContigAnnotation>> {
        match (
            self.merged_liblevel,
            self.post_cell_filtering,
            self.post_clonotyping,
            disable_clonotyping,
        ) {
            // Cellranger vdj OR Cellranger multi sample-level
            (None, Some(_), Some(annot), false) => annot,
            // Cellranger vdj denovo mode OR Cellranger multi sample-level with skip-clonotyping
            (None, Some(annot), None, true) => annot,
            // Cellranger multi library-level
            (Some(annot), None, None, true) => annot,
            (_, _, _, _) => unreachable!(
                "Incompatibe combination of contig annotations and disable_clonotyping boolean!"
            ),
        }
    }
}

#[derive(Debug, Clone, Deserialize, MartianStruct)]
pub struct HandleNoClonotypingStageInputs {
    contigs: ContigAnnotationSource,
    disable_clonotyping: bool,
    /// Restrict VDJ cell calls to Gene Expression cell calls when clonotyping is disabled.
    restrict_to_gex_cells: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct HandleNoClonotypingStageOutputs {
    final_contig_annotations: JsonFile<Vec<ContigAnnotation>>,
}

/// Return whether the contig is annotated as a cell, restricted to Gene Expression cells
/// when `restrict_to_gex_cells` is set. A contig without a Gene Expression cell call is
/// not restricted.
fn is_cell_after_restriction(ann: &ContigAnnotation, restrict_to_gex_cells: bool) -> bool {
    if restrict_to_gex_cells {
        ann.is_cell && ann.is_gex_cell.unwrap_or(true)
    } else {
        ann.is_cell
    }
}

/// Martian stage HANDLE_NO_CLONOTYPING
pub struct HandleNoClonotyping;

#[make_mro(stage_name = HANDLE_NO_CLONOTYPING, volatile = strict)]
impl MartianMain for HandleNoClonotyping {
    type StageInputs = HandleNoClonotypingStageInputs;
    type StageOutputs = HandleNoClonotypingStageOutputs;
    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let src = args.contigs.get_annotation(args.disable_clonotyping);

        let final_contig_annotations: JsonFile<Vec<ContigAnnotation>> =
            rover.make_path("final_contig_annotations");
        // Clonotyping applies the Gene Expression cell restriction itself.
        let restrict_to_gex_cells = args.disable_clonotyping && args.restrict_to_gex_cells;
        if restrict_to_gex_cells {
            let mut writer = final_contig_annotations.lazy_writer()?;
            for ann in src.lazy_reader()? {
                let ann: ContigAnnotation = ann?;
                writer.write_item(&ContigAnnotation {
                    is_cell: is_cell_after_restriction(&ann, restrict_to_gex_cells),
                    ..ann
                })?;
            }
            writer.finish()?;
        } else {
            hard_link_file(&src, &final_contig_annotations)?;
        }

        Ok(HandleNoClonotypingStageOutputs {
            final_contig_annotations,
        })
    }
}
