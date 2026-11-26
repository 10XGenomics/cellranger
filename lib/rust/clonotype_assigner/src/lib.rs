//! clonotype_assigner
#![deny(missing_docs)]
mod assigner;
mod fill_clonotype_info;
mod handle_no_clonotyping;
mod write_clonotype_outs;
mod write_concat_ref_outs;
mod write_consensus_bam;
mod write_consensus_txt;

pub use self::assigner::{Assigner, ClonotypeAssignerStageInputs};
pub use self::fill_clonotype_info::{FillClonotypeInfo, FillClonotypeInfoStageInputs};
pub use self::handle_no_clonotyping::HandleNoClonotyping;
pub use self::write_clonotype_outs::{
    ClonotypesCsvRow, WriteClonotypeOuts, WriteClonotypeOutsStageInputs,
};
pub use self::write_concat_ref_outs::{WriteConcatRefOuts, WriteConcatRefOutsStageInputs};
pub use self::write_consensus_bam::{WriteConsensusBam, WriteConsensusBamStageInputs};
pub use self::write_consensus_txt::{WriteConsensusTxt, WriteConsensusTxtStageInputs};
