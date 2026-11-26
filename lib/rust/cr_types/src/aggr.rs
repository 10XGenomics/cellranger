//! Types used in aggr pipelines

use martian_derive::MartianType;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// Sample definition for count aggregation
#[derive(Serialize, Deserialize, Clone, PartialOrd, PartialEq, Eq, Debug, MartianType)]
#[expect(missing_docs)]
pub struct CountAggrSampleDef {
    pub library_id: String,
    pub molecule_h5: PathBuf,
}

/// Library information for aggregation
#[derive(Serialize, Deserialize, Clone, PartialOrd, PartialEq, Debug, MartianType, Ord, Eq)]
#[expect(missing_docs)]
pub struct AggrLibraryInfo {
    pub aggr_id: String,
    pub batch_id: u16,
    pub batch_name: String,
    pub gem_group: u16,
    pub library_id: u16,
    pub library_type: Option<String>,
    pub old_gem_group: u16,
    pub old_library_index: u16,
    pub target_set_name: Option<String>,
}
