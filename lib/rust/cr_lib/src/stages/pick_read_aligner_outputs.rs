//! Martian stage PICK_READ_ALIGNER_OUTPUTS.

use crate::ReadAlignerOutputs;
use anyhow::{Result, bail};
use cr_types::PerLibrarySortedBarcodeCounts;
use io::hard_link_file;
use martian::{MartianFileType, MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use serde::{Deserialize, Serialize};
use tx_annotation::AnnotationFiles;

/// Inputs to PICK_READ_ALIGNER_OUTPUTS.
#[derive(Clone, Deserialize, MartianStruct)]
pub struct PickReadAlignerOutputsStageInputs {
    /// Outputs from the sort-first branch.
    pub sf_out: Option<ReadAlignerOutputs>,
    /// Outputs from the align-first branch.
    pub af_out: Option<ReadAlignerOutputs>,
}

/// Outputs from PICK_READ_ALIGNER_OUTPUTS.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct PickReadAlignerOutputsStageOutputs {
    /// The selected branch's outputs, hard-linked into this stage's directory.
    pub read_aligner_outputs: ReadAlignerOutputs,
}

/// Selects one read-aligner output bundle.
pub struct PickReadAlignerOutputs;

#[make_mro(volatile = strict)]
impl MartianMain for PickReadAlignerOutputs {
    type StageInputs = PickReadAlignerOutputsStageInputs;
    type StageOutputs = PickReadAlignerOutputsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let outputs = match (args.sf_out, args.af_out) {
            (Some(outputs), None) | (None, Some(outputs)) => outputs,
            (None, None) => bail!("PICK_READ_ALIGNER_OUTPUTS received no ingestion outputs"),
            (Some(_), Some(_)) => {
                bail!("PICK_READ_ALIGNER_OUTPUTS received both ingestion outputs")
            }
        };
        Ok(PickReadAlignerOutputsStageOutputs {
            read_aligner_outputs: outputs.hard_link(&rover)?,
        })
    }
}

impl ReadAlignerOutputs {
    fn hard_link(self, rover: &MartianRover) -> Result<Self> {
        Ok(Self {
            counts_bc_order: hard_link_vec(self.counts_bc_order, "counts_bc_order", rover)?,
            bc_umi_info: hard_link_vec(self.bc_umi_info, "bc_umi_info", rover)?,
            pos_sorted: hard_link_vec(self.pos_sorted, "pos_sorted", rover)?,
            alignments: hard_link_vec(self.alignments, "alignments", rover)?,
            bam_header: hard_link_option(self.bam_header, "bam_header", rover)?,
            barcode_summary: hard_link_option(self.barcode_summary, "barcode_summary", rover)?,
            annotation_files: hard_link_annotation_files(self.annotation_files, rover)?,
            per_barcode_metrics: hard_link_vec(
                self.per_barcode_metrics,
                "per_barcode_metrics",
                rover,
            )?,
            probe_barcode_counts: hard_link_option_vec(
                self.probe_barcode_counts,
                "probe_barcode_counts",
                rover,
            )?,
            no_tx_alignments: self.no_tx_alignments,
            per_read_gap_align: hard_link_vec(
                self.per_read_gap_align,
                "per_read_gap_align",
                rover,
            )?,
            feature_reference_binary: hard_link_one(
                self.feature_reference_binary,
                "feature_reference_binary",
                rover,
            )?,
            corrected_barcode_counts: hard_link_map(
                self.corrected_barcode_counts,
                rover,
                "corrected_barcode_counts",
            )?,
            make_shard_bc_counts: self
                .make_shard_bc_counts
                .map(|files| hard_link_map(files, rover, "make_shard_bc_counts"))
                .transpose()?,
            sequencing_metrics: hard_link_one(
                self.sequencing_metrics,
                "sequencing_metrics",
                rover,
            )?,
            read_subsample: hard_link_vec(self.read_subsample, "read_subsample", rover)?,
            summary: hard_link_one(self.summary, "summary", rover)?,
        })
    }
}

/// Hard-link `file` into the stage directory under a name derived solely from
/// `field`, so the destination name never depends on the incoming filename.
fn hard_link_one<T>(file: T, field: &str, rover: &MartianRover) -> Result<T>
where
    T: MartianFileType + AsRef<std::path::Path>,
{
    let dst: T = rover.make_path(field);
    hard_link_file(file.as_ref(), dst.as_ref())?;
    Ok(dst)
}

fn hard_link_option<T>(file: Option<T>, field: &str, rover: &MartianRover) -> Result<Option<T>>
where
    T: MartianFileType + AsRef<std::path::Path>,
{
    file.map(|file| hard_link_one(file, field, rover))
        .transpose()
}

/// Hard-link each element of `files` into the stage directory under a distinct
/// `{field}_{index}` name. Naming from the element index rather than the input
/// filename guarantees the array cannot collapse when the incoming files share
/// a basename.
fn hard_link_vec<T>(files: Vec<T>, field: &str, rover: &MartianRover) -> Result<Vec<T>>
where
    T: MartianFileType + AsRef<std::path::Path>,
{
    files
        .into_iter()
        .enumerate()
        .map(|(index, file)| -> Result<T> {
            let dst: T = rover.make_path(format!("{field}_{index}"));
            hard_link_file(file.as_ref(), dst.as_ref())?;
            Ok(dst)
        })
        .collect()
}

fn hard_link_option_vec<T>(
    files: Option<Vec<T>>,
    field: &str,
    rover: &MartianRover,
) -> Result<Option<Vec<T>>>
where
    T: MartianFileType + AsRef<std::path::Path>,
{
    files
        .map(|files| hard_link_vec(files, field, rover))
        .transpose()
}

fn hard_link_map(
    files: PerLibrarySortedBarcodeCounts,
    rover: &MartianRover,
    field: &str,
) -> Result<PerLibrarySortedBarcodeCounts> {
    PerLibrarySortedBarcodeCounts::merge(std::iter::once(files), |library_type| {
        rover.make_path(format!("{field}_{library_type}"))
    })
}

fn hard_link_annotation_files(
    annotation_files: Option<AnnotationFiles>,
    rover: &MartianRover,
) -> Result<Option<AnnotationFiles>> {
    annotation_files
        .map(|annotation_files| {
            Ok(AnnotationFiles {
                num_reads: annotation_files.num_reads,
                files: hard_link_vec(annotation_files.files, "annotation_files", rover)?,
            })
        })
        .transpose()
}
