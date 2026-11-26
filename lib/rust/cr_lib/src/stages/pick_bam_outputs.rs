//! Martian stage PICK_BAM_OUTPUTS.
//! Selects the BAM files from either `WRITE_POS_BAM` or `WRITE_UNSORTED_BAM`.

use super::write_pos_bam::SampleBamFile;
use anyhow::Result;
use itertools::Itertools;
use martian::{MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use serde::{Deserialize, Serialize};

/// Inputs to PICK_BAM_OUTPUTS.
#[derive(Clone, Deserialize, MartianStruct)]
pub struct PickBamOutputsStageInputs {
    /// Single-sample BAM from `WRITE_POS_BAM`.
    pub pos_sorted_bam: Option<SampleBamFile>,
    /// Per-sample BAMs from `WRITE_POS_BAM`.
    pub multi_pos_sorted_bam: Option<Vec<SampleBamFile>>,
    /// Per-sample BAMs from `WRITE_UNSORTED_BAM`.
    pub multi_unsorted_bam: Option<Vec<SampleBamFile>>,
}

/// Outputs from PICK_BAM_OUTPUTS.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct PickBamOutputsStageOutputs {
    /// The single-sample BAM.
    pub bam: Option<SampleBamFile>,
    /// The per-sample BAMs, from whichever writer ran.
    pub multi_bam: Option<Vec<SampleBamFile>>,
}

/// Martian stage PICK_BAM_OUTPUTS.
pub struct PickBamOutputs;

#[make_mro(volatile = strict)]
impl MartianMain for PickBamOutputs {
    type StageInputs = PickBamOutputsStageInputs;
    type StageOutputs = PickBamOutputsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let bam = args
            .pos_sorted_bam
            .map(|x| x.hard_link(&rover))
            .transpose()?;
        let multi_bam = args
            .multi_pos_sorted_bam
            .or(args.multi_unsorted_bam)
            .map(|bams| bams.into_iter().map(|x| x.hard_link(&rover)).try_collect())
            .transpose()?;
        Ok(PickBamOutputsStageOutputs { bam, multi_bam })
    }
}
