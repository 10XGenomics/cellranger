//! Utilities for finding groups of FASTQ produced by the legacy `demux` pipeline from 10x Genomics.

use crate::filenames::{LaneMode, LaneSpec};
use crate::read_pair_iter::FastqSet;
use crate::sseq::SSeq;
use anyhow::Result;
use itertools::Itertools;
use regex::Regex;
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use universal_io::UniversalPath;

/// Different ways to specify the sample index for `BclProcessorFastqDef`.
#[derive(Deserialize, Serialize, Clone, PartialEq, Eq, Debug)]
pub enum SampleIndexSpec {
    /// Allow all the sample indices **including X** irrespective of the number of N's in the SI
    Any,
    /// Allow sample indices from the given list of sequences.
    Sequences {
        /// The list of allowed sequences.
        indices: HashSet<SSeq>,
        /// Maximum number of Ns allowed when matching.
        max_n: usize,
    },
}

/// SampleIndexSpec from a single sequence
impl From<&str> for SampleIndexSpec {
    fn from(index: &str) -> Self {
        SampleIndexSpec::Sequences {
            indices: [index]
                .iter()
                .map(|ind| SSeq::from_bytes(ind.as_bytes()))
                .collect(),
            max_n: 1,
        }
    }
}

impl SampleIndexSpec {
    /// Does the given index match with the `SampleIndexSpec`
    pub fn matches(&self, index: &str) -> bool {
        match *self {
            SampleIndexSpec::Any => true,
            SampleIndexSpec::Sequences { ref indices, max_n } => indices
                .iter()
                .any(|target| match_seqs_with_n(target.as_bytes(), index.as_bytes(), max_n)),
        }
    }
}

/// A selector for a set of FASTQs emitted by the `BCL_PROCESSOR`
/// demultiplexing pipeline used internally at 10x, and in the
/// (now deprecated) `demux` customer command. `find_fastqs` will
/// select the set of FASTQs in `fastq_path` with the matching
/// sample index and lane values.
pub fn find_fastqs(
    read_path: &UniversalPath,
    sample_index_spec: &SampleIndexSpec,
    lane_spec: &LaneSpec,
) -> Result<Vec<FastqSet>> {
    // get all the files in the directory
    let all_fastq_sets = find_flowcell_fastqs(read_path)?;
    let mut res = Vec::new();

    for (bcl_proc, fastqs) in all_fastq_sets {
        if sample_index_spec.matches(&bcl_proc.si) && lane_spec.contains(bcl_proc.lane_mode()) {
            res.push(fastqs);
        }
    }

    res.sort();
    Ok(res)
}

fn match_seqs_with_n(target: &[u8], observed: &[u8], ns_allowed: usize) -> bool {
    if target.len() != observed.len() {
        return false;
    }

    let mut num_ns = 0;

    for (&tgt, &obs) in target.iter().zip_eq(observed.iter()) {
        if obs == b'N' {
            num_ns += 1;
        } else if obs != tgt {
            return false;
        }
    }

    num_ns <= ns_allowed
}

/// A group of FASTQ files from the BCL processor.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct BclProcessorFileGroup {
    /// The sample index.
    pub si: String,
    /// The lane number.
    pub lane: usize,
    /// The chunk number.
    pub chunk: usize,
}

impl BclProcessorFileGroup {
    /// Get the lane mode for this file group.
    pub fn lane_mode(&self) -> LaneMode {
        LaneMode::SingleLane(self.lane)
    }
}

/// A single FASTQ file from the BCL processor.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct BclProcessorFile {
    /// The file group this file belongs to.
    pub group: BclProcessorFileGroup,
    /// The read type (R1, R2, I1, I2).
    pub read: String,
    /// The full path to the file.
    pub full_path: UniversalPath,
}

impl BclProcessorFile {
    /// Create a new `BclProcessorFile` from a full path to a FASTQ file.
    ///
    /// Returns `None` if the path is not a file or the filename does not
    /// match the expected pattern.
    fn new(full_path: &UniversalPath) -> Option<Self> {
        let regex = Regex::new(
            r"^read-([RI][A0-9])_si-([^_]+)_lane-([0-9]+)-chunk-([0-9]+)\.fastq(\.gz|\.lz4|\.zst)?$"
        ).unwrap();
        full_path.file_name().and_then(|filename| {
            regex
                .captures(filename.to_str().unwrap())
                .map(|caps| BclProcessorFile {
                    full_path: full_path.clone(),
                    read: caps[1].to_string(),
                    group: BclProcessorFileGroup {
                        si: caps[2].to_string(),
                        lane: caps[3].parse().unwrap(),
                        chunk: caps[4].parse().unwrap(),
                    },
                })
        })
    }
}

pub(crate) fn find_flowcell_fastqs(
    path: &UniversalPath,
) -> Result<Vec<(BclProcessorFileGroup, FastqSet)>> {
    let mut files = get_demux_files(path)?;
    files.sort();
    Ok(files
        .chunk_by(|x, y| x.group == y.group)
        .filter_map(|group_files| {
            group_files
                .iter()
                // ignore groups that don't have an RA file
                .find(|info| info.read == "RA")
                .map(|ra| {
                    let i1 = group_files.iter().find(|info| info.read == "I1");
                    let i2 = group_files.iter().find(|info| info.read == "I2");

                    let fastqs = FastqSet {
                        r1: ra.full_path.clone(),
                        r2: None,
                        i1: i1.map(|f| f.full_path.clone()),
                        i2: i2.map(|f| f.full_path.clone()),
                        r1_interleaved: true,
                    };
                    (group_files[0].group.clone(), fastqs)
                })
        })
        .collect())
}

fn get_demux_files(path: &UniversalPath) -> Result<Vec<BclProcessorFile>> {
    Ok(path
        .list_dir()?
        .filter_map(|child| BclProcessorFile::new(&child))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::filenames::test_util::{file_url, file_url_prefix};

    #[test]
    fn bcl_fn() {
        let f1 = "read-RA_si-TTAGCGAT_lane-002-chunk-001.fastq.gz";

        let bcl = BclProcessorFile::new(&UniversalPath::from(f1)).unwrap();

        let truth = BclProcessorFile {
            full_path: f1.into(),
            read: "RA".to_string(),
            group: BclProcessorFileGroup {
                si: "TTAGCGAT".to_string(),
                lane: 2,
                chunk: 1,
            },
        };

        assert_eq!(bcl, truth);
    }

    /// A remote path is parsed from the same trailing file name a local one is.
    #[test]
    fn bcl_fn_remote() {
        let path =
            UniversalPath::from("s3://bucket/run/read-RA_si-TTAGCGAT_lane-002-chunk-001.fastq.gz");
        assert!(path.is_remote());
        let bcl = BclProcessorFile::new(&path).unwrap();
        assert_eq!(bcl.read, "RA");
        assert_eq!(bcl.group.si, "TTAGCGAT");
        assert_eq!(bcl.group.lane, 2);
        assert_eq!(bcl.full_path, path);
    }

    #[test]
    fn load_dir() -> Result<()> {
        let fastqs = find_flowcell_fastqs(&UniversalPath::from("tests/filenames/bcl_processor"))?;
        assert_eq!(fastqs.len(), 44);
        Ok(())
    }

    /// The same scan as `load_dir`, but reaching the directory through
    /// `object_store` rather than `std::fs`.
    #[test]
    fn load_dir_over_the_object_store() -> Result<()> {
        let path = "tests/filenames/bcl_processor";
        let fastqs = find_flowcell_fastqs(&file_url(path))?;
        assert_eq!(fastqs.len(), 44);
        assert!(fastqs[0].1.r1.is_remote());
        assert!(
            fastqs
                .iter()
                .all(|(_, set)| set.r1.to_string().starts_with(&file_url_prefix(path)))
        );
        Ok(())
    }

    #[test]
    fn query_all_lanes() -> Result<()> {
        let path = UniversalPath::from("tests/filenames/bcl_processor");

        let fqs = find_fastqs(&path, &"TCGAATGATC".into(), &LaneSpec::Any)?;

        assert_eq!(fqs.len(), 2);
        Ok(())
    }

    #[test]
    fn query_one_lane() -> Result<()> {
        let path = "tests/filenames/bcl_processor";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"TCGAATGATC".into(),
            &LaneSpec::Lanes(vec![2].into_iter().collect()),
        )?;
        assert_eq!(fqs.len(), 1);
        assert_eq!(
            fqs[0].r1.to_string(),
            "tests/filenames/bcl_processor/read-RA_si-TCGAATGATC_lane-002-chunk-001.fastq.gz"
        );
        Ok(())
    }

    /// The same query as `query_one_lane`, over the object store.
    #[test]
    fn query_one_lane_over_the_object_store() -> Result<()> {
        let path = "tests/filenames/bcl_processor";

        let fqs = find_fastqs(
            &file_url(path),
            &"TCGAATGATC".into(),
            &LaneSpec::Lanes(vec![2].into_iter().collect()),
        )?;
        assert_eq!(fqs.len(), 1);
        assert!(fqs[0].r1.is_remote());
        assert_eq!(
            fqs[0].r1.to_string(),
            format!(
                "{}/read-RA_si-TCGAATGATC_lane-002-chunk-001.fastq.gz",
                file_url_prefix(path)
            )
        );
        Ok(())
    }

    #[test]
    fn test_si_any() {
        let fqs = find_fastqs(
            &UniversalPath::from("tests/filenames/bcl_processor/"),
            &SampleIndexSpec::Any,
            &LaneSpec::Any,
        )
        .unwrap();
        assert_eq!(fqs.len(), 44);
    }
}

// The following tests are based on the tests in tenkit: lib/python/tenkit/test/test_fasta.py
#[cfg(test)]
mod tests_from_tenkit {
    use super::*;
    use pretty_assertions::assert_eq;

    #[test]
    fn test_find_input_fastq_files_10x_preprocess() -> Result<()> {
        let path = "tests/filenames/bcl_processor_2";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"ACAGCAAC".into(),
            &LaneSpec::Lanes(vec![1, 2].into_iter().collect()),
        )?;

        let expected = vec![
            FastqSet {
                r1: format!("{path}/read-RA_si-ACAGCAAC_lane-001-chunk-001.fastq.gz").into(),
                r2: None,
                i1: Some(format!("{path}/read-I1_si-ACAGCAAC_lane-001-chunk-001.fastq.gz").into()),
                i2: Some(format!("{path}/read-I2_si-ACAGCAAC_lane-001-chunk-001.fastq.gz").into()),
                r1_interleaved: true,
            },
            FastqSet {
                r1: format!("{path}/read-RA_si-ACAGCAAC_lane-002-chunk-000.fastq.gz").into(),
                r2: None,
                i1: Some(format!("{path}/read-I1_si-ACAGCAAC_lane-002-chunk-000.fastq.gz").into()),
                i2: Some(format!("{path}/read-I2_si-ACAGCAAC_lane-002-chunk-000.fastq.gz").into()),
                r1_interleaved: true,
            },
        ];

        assert_eq!(fqs, expected);

        Ok(())
    }

    #[test]
    fn test_ra_missing() -> Result<()> {
        let path = "tests/filenames/bcl_processor_3";
        let fastqs = find_fastqs(
            &UniversalPath::from(path),
            &"ACAGCAAC".into(),
            &LaneSpec::Lanes(vec![1, 2].into_iter().collect()),
        )?;
        let expected = vec![FastqSet {
            r1: format!("{path}/read-RA_si-ACAGCAAC_lane-001-chunk-001.fastq.gz").into(),
            r2: None,
            i1: Some(format!("{path}/read-I1_si-ACAGCAAC_lane-001-chunk-001.fastq.gz").into()),
            i2: Some(format!("{path}/read-I2_si-ACAGCAAC_lane-001-chunk-001.fastq.gz").into()),
            r1_interleaved: true,
        }];
        assert_eq!(fastqs, expected);

        Ok(())
    }
}
