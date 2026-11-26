//! Parallel processing
#![deny(missing_docs)]

mod drop_fold;
mod par_proc;

pub use self::drop_fold::{DropFoldShard, Merge};
pub use self::par_proc::{
    MAX_ITEMS_IN_MEM, Proc, group_by_processor, group_by_processor_in_memory,
};
