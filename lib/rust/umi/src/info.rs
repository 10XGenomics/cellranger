use crate::{Umi, UmiQual, UmiSeq};
use serde::{Deserialize, Serialize};

/// UMI sequence and quality
#[derive(Serialize, Deserialize)]
pub struct UmiInfo {
    /// UMI sequence
    pub seq: UmiSeq,

    /// UMI quality
    pub qual: UmiQual,

    /// UMI validity
    pub is_valid: bool,
}

impl UmiInfo {
    /// Create a `UmiInfo` from sequence and quality
    pub fn new(seq: UmiSeq, qual: UmiQual) -> UmiInfo {
        let is_valid = Umi::is_valid_seq(&seq);
        UmiInfo {
            seq,
            qual,
            is_valid,
        }
    }
}
