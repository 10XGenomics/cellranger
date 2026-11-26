//! slide_design::stubs

use anyhow::Result;
use martian::AsMartianPrimaryType;
use serde::{Deserialize, Serialize};
use std::path::Path;

#[derive(Debug, Serialize, Deserialize, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
/// Part of an oligo sequence for slide design.
pub enum OligoPart {
    /// Barcode 1.
    Bc1,
    /// Barcode 2.
    Bc2,
}

impl AsMartianPrimaryType for OligoPart {
    fn as_martian_primary_type() -> martian::MartianPrimaryType {
        martian::MartianPrimaryType::Str
    }
}

/// Load oligo sequences from a file.
pub fn load_oligos(_: &Path, _: OligoPart) -> Result<Vec<String>> {
    unimplemented!()
}

/// Return the spot pitch from a slide design file.
pub fn spot_pitch(_: &Path) -> Result<u32> {
    unimplemented!()
}

/// Validate a slide ID name.
pub fn validate_slide_id_name(_: &str) -> Result<String> {
    unimplemented!()
}
