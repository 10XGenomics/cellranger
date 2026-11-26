//! Utilities for finding groups of FASTQ files on disk.

use serde::{Deserialize, Serialize};
use std::collections::HashSet;

pub mod bcl2fastq;
pub mod bcl_processor;
pub(crate) mod fastq_dir;
pub mod ont;
pub mod pacbio;
pub mod sbx;

#[cfg(test)]
pub(crate) mod test_util {
    use universal_io::UniversalPath;

    /// A `UniversalPath` naming `path` as a `file://` URL.
    ///
    /// `UniversalPath` classifies that as remote, so the directory scanning under
    /// test reaches it through `object_store` rather than `std::fs` — the same
    /// code path an `s3://` input takes, without needing a bucket.
    pub(crate) fn file_url(path: &str) -> UniversalPath {
        let absolute = std::fs::canonicalize(path).unwrap();
        format!("file://{}", absolute.display()).into()
    }

    /// The absolute path `file_url` produces a URL for, as a string, for
    /// building the expected FASTQ paths a remote scan should return.
    pub(crate) fn file_url_prefix(path: &str) -> String {
        format!("file://{}", std::fs::canonicalize(path).unwrap().display())
    }
}

/// This enum stores the lane information associated with a fastq file:
#[derive(Deserialize, Serialize, Clone, Copy, PartialEq, Eq, Debug, PartialOrd, Ord)]
pub enum LaneMode {
    /// The fastq file contains data from all lanes.
    /// Such files are usually generated using the `--no-lane-splitting` option of `bcl2fastq`.
    NoLaneSplitting,
    /// The fastq file contains data from a single lane.
    SingleLane(usize),
}

impl From<usize> for LaneMode {
    fn from(lane: usize) -> Self {
        LaneMode::SingleLane(lane)
    }
}

/// Specification of which lanes to consider when finding FASTQ files.
#[derive(Deserialize, Serialize, Clone, PartialEq, Eq, Debug)]
pub enum LaneSpec {
    /// Consider all the lanes.
    Any,
    /// Only consider the given set of lanes.
    Lanes(HashSet<usize>),
}

impl LaneSpec {
    fn contains(&self, lane_mode: LaneMode) -> bool {
        match self {
            LaneSpec::Any => true,
            LaneSpec::Lanes(lanes) => match lane_mode {
                LaneMode::NoLaneSplitting => panic!(
                    "Fastq files are generated without splitting by lane. You cannot restrict the \
                    selection of fastq files by specifying lanes of interest in such a case."
                ),
                LaneMode::SingleLane(lane) => lanes.contains(&lane),
            },
        }
    }
}
