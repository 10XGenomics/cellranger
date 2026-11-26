//! BAM I/O and constants
#![deny(missing_docs)]

mod bam;
pub mod bam_tags;
mod constants;

pub use self::bam::{
    AuxExt, BamPosSort, BamPosSortKey, BamReaderExt, CrRecord, estimate_memory_for_range_gib,
    is_unmapped_to_any,
};
pub use self::constants::{
    ALN_BAM_BUFFER_SZ, ALN_BC_DISK_CHUNK_SZ, ALN_BC_GIB, ALN_BC_ITEM_BUFFER_SZ,
    ALN_BC_SEND_BUFFER_SZ,
};
