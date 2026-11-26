//! Utilities for finding groups of FASTQ produced by `bcl2fastq` from Illumina.

use crate::filenames::{LaneMode, LaneSpec};
use crate::read_pair_iter::FastqSet;
use anyhow::Result;
use lazy_static::lazy_static;
use regex::Regex;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use universal_io::UniversalPath;

lazy_static! {
    static ref BCL2FASTQ_REGEX: Regex =
        Regex::new(r"^([\w_-]+)_S(\d+)_L(\d+)_([RI][A123])_(\d+)\.fastq(\.gz|\.lz4|\.zst)?$")
            .unwrap();
    static ref BCL2FASTQ_NO_LANE_SPLIT_REGEX: Regex =
        Regex::new(r"^([\w_-]+)_S(\d+)_([RI][A123])_(\d+)\.fastq(\.gz|\.lz4|\.zst)?$").unwrap();
}

/// Different ways to specify sample names for the `Bcl2FastqDef`
#[derive(Deserialize, Serialize, Clone, PartialEq, Eq, Debug)]
pub enum SampleNameSpec {
    /// All the samples within the fastq directory
    Any,
    /// Only consider a known set of names
    Names(HashSet<String>),
}

/// SampleNameSpec for a single sample name
impl From<&str> for SampleNameSpec {
    fn from(sample_name: &str) -> Self {
        let mut names = HashSet::default();
        names.insert(sample_name.to_string());
        SampleNameSpec::Names(names)
    }
}

impl SampleNameSpec {
    /// Check if the given sample name matches the spec.
    pub fn contains(&self, sample_name: &str) -> bool {
        match self {
            SampleNameSpec::Any => true,
            SampleNameSpec::Names(names) => names.contains(sample_name),
        }
    }
}

/// Gather a set of FASTQ files on disk,
/// using the Illumina `bcl2fastq` naming conventions.
/// Finds FASTQ files
/// of the form `heart_1k_v3_S1_L002_R2_001.fastq.gz`
/// with an optional `.gz` suffix.
pub fn find_fastqs(
    read_path: &UniversalPath,
    sample_name_spec: &SampleNameSpec,
    lane_spec: &LaneSpec,
) -> Result<Vec<FastqSet>> {
    let all_fastqs = find_flowcell_fastqs(read_path)?;

    let mut res = Vec::new();
    for (info, fastqs) in all_fastqs {
        if sample_name_spec.contains(&info.sample) && lane_spec.contains(info.lane_mode) {
            res.push(fastqs);
        }
    }

    res.sort();
    Ok(res)
}

/// Metadata for a group of FASTQ files representing the different read components
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct IlmnFastqFileGroup {
    pub sample: String,
    pub s: usize,
    pub lane_mode: LaneMode,
    pub chunk: usize,
}

/// A parsed representation of an FASTQ file produced by
/// Illumina's bcl2fastq tool.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct IlmnFastqFile {
    group: IlmnFastqFileGroup,
    read: String,
    path: UniversalPath,
}

/// Parse the ILMN fastq filename to get the read name, lane, read group,
/// and S field. We expect a filename of the form
/// <path>/<prefix>_S0_L001_R1_001.fastq
impl IlmnFastqFile {
    /// Attempt to parse `path` as an Illumina bcl2fastq-produced
    /// FASTQ file.
    pub fn new(path: &UniversalPath) -> Option<IlmnFastqFile> {
        let filename = path.file_name()?.to_str();

        if let Some(f) = filename {
            if let Some(cap) = BCL2FASTQ_REGEX.captures(f) {
                let sample = cap[1].to_string();
                let s: usize = cap[2].parse().unwrap();
                let lane: usize = cap[3].parse().unwrap();
                let read = cap[4].to_string();
                let chunk: usize = cap[5].parse().unwrap();

                let r = Some(IlmnFastqFile {
                    group: IlmnFastqFileGroup {
                        sample,
                        s,
                        lane_mode: LaneMode::SingleLane(lane),
                        chunk,
                    },
                    read,
                    path: path.clone(),
                });

                return r;
            }

            // Try out the no lane split version next
            if let Some(cap) = BCL2FASTQ_NO_LANE_SPLIT_REGEX.captures(f) {
                let sample = cap[1].to_string();
                let s: usize = cap[2].parse().unwrap();
                let read = cap[3].to_string();
                let chunk: usize = cap[4].parse().unwrap();

                let r = Some(IlmnFastqFile {
                    group: IlmnFastqFileGroup {
                        sample,
                        s,
                        lane_mode: LaneMode::NoLaneSplitting,
                        chunk,
                    },
                    read,
                    path: path.clone(),
                });

                return r;
            }
        }

        None
    }
}

/// Find all the bcl2fastq FASTQ files present in `path`.
fn get_bcl2fastq_files(path: &UniversalPath) -> Result<Vec<IlmnFastqFile>> {
    Ok(path
        .list_dir()?
        .filter_map(|f| IlmnFastqFile::new(&f))
        .collect())
}

/// Find all the sets of bcl2fastq FASTQ files present in `path` as well as directories directly
/// underneath `path`. Corresponding R1/R2/I1/I2 files are grouped together and reported in an
/// `FastqSet`, along with a representative `IlmnFastqFile` struct.
pub(crate) fn find_flowcell_fastqs(
    path: &UniversalPath,
) -> Result<Vec<(IlmnFastqFileGroup, FastqSet)>> {
    let mut res = Vec::new();

    let mut files = get_bcl2fastq_files(path)?;
    // Collect the files which are within the directories underneath `path`.
    // This typically means `path` corresponds to the project folder in the `mkfastq` outs.
    for child in path.list_dir()? {
        if IlmnFastqFile::new(&child).is_none() && child.is_dir()? {
            files.extend(get_bcl2fastq_files(&child)?);
        }
    }
    files.sort();

    for files in files.chunk_by(|x, y| x.group == y.group) {
        let mut my_files: HashMap<_, _> = files
            .iter()
            .map(|info| (info.read.as_str(), info.path.clone()))
            .collect();

        let fastqs = match my_files.remove("R1") {
            Some(r1) => match my_files.remove("R3") {
                Some(r3) =>
                // Account for the confusing R1/R2/R3 convention that is used in SC3pv1, ATAC etc
                {
                    FastqSet {
                        r1,
                        r2: Some(r3),
                        i1: my_files.remove("R2"),
                        i2: my_files.remove("I1"),
                        r1_interleaved: false,
                    }
                }
                None => FastqSet {
                    r1,
                    r2: my_files.remove("R2"),
                    i1: my_files.remove("I1"),
                    i2: my_files.remove("I2"),
                    r1_interleaved: false,
                },
            },
            None => {
                // We will tolerate a missing R1 file here -- this
                // could be due to a copying error & unrelated to the
                // sample we're interested in, so we don't want to
                // throw an error just yet.
                continue;
            }
        };

        res.push((files[0].group.clone(), fastqs));
    }

    res.sort();
    Ok(res)
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::filenames::test_util::{file_url, file_url_prefix};
    use itertools::assert_equal;
    use pretty_assertions::assert_eq;

    #[test]
    fn a_symlink_loop_beside_the_fastqs_is_skipped() {
        let dir = tempfile::TempDir::new().unwrap();
        for read in ["R1", "R2"] {
            std::fs::write(
                dir.path().join(format!("s_S1_L001_{read}_001.fastq.gz")),
                b"",
            )
            .unwrap();
        }
        let link = dir.path().join("loop");
        std::os::unix::fs::symlink(&link, &link).unwrap();
        let found = find_flowcell_fastqs(&UniversalPath::from(dir.path())).unwrap();
        assert_eq!(found.len(), 1);
    }

    #[test]
    fn test_parse() {
        let filename = UniversalPath::from("heart_1k_v3_S1_L002_R2_001.fastq.gz");
        let r = IlmnFastqFile::new(&filename);
        let expected = IlmnFastqFile {
            path: filename.clone(),
            read: "R2".to_string(),
            group: IlmnFastqFileGroup {
                sample: "heart_1k_v3".to_string(),
                s: 1,
                lane_mode: 2.into(),
                chunk: 1,
            },
        };
        assert_eq!(r.unwrap(), expected);
    }

    #[test]
    fn test_parse_hyphen() {
        let filename = UniversalPath::from("heart-1k-v3_S1_L002_R2_001.fastq.gz");
        let r = IlmnFastqFile::new(&filename);
        let expected = IlmnFastqFile {
            path: filename.clone(),
            read: "R2".to_string(),
            group: IlmnFastqFileGroup {
                sample: "heart-1k-v3".to_string(),
                s: 1,
                lane_mode: 2.into(),
                chunk: 1,
            },
        };
        assert_eq!(r.unwrap(), expected);
    }

    #[test]
    fn test_parse_r3() {
        let filename = UniversalPath::from("heart_1k_v3_S1_L002_R3_001.fastq.gz");
        let r = IlmnFastqFile::new(&filename);
        let expected = IlmnFastqFile {
            path: filename.clone(),
            read: "R3".to_string(),
            group: IlmnFastqFileGroup {
                sample: "heart_1k_v3".to_string(),
                s: 1,
                lane_mode: 2.into(),
                chunk: 1,
            },
        };
        assert_eq!(r.unwrap(), expected);
    }

    #[test]
    fn test_parse_no_lane_split() {
        let filename = UniversalPath::from("tests/filenames/test_sample_S1_R1_001.fastq.gz");
        let r = IlmnFastqFile::new(&filename);
        let expected = IlmnFastqFile {
            path: filename.clone(),
            read: "R1".to_string(),
            group: IlmnFastqFileGroup {
                sample: "test_sample".to_string(),
                s: 1,
                lane_mode: LaneMode::NoLaneSplitting,
                chunk: 1,
            },
        };
        assert_eq!(r.unwrap(), expected);
    }

    /// A remote path is parsed from the same trailing file name a local one is.
    #[test]
    fn test_parse_remote() {
        let filename = UniversalPath::from("s3://bucket/run/heart_1k_v3_S1_L002_R2_001.fastq.gz");
        assert!(filename.is_remote());
        let r = IlmnFastqFile::new(&filename).unwrap();
        assert_eq!(r.read, "R2");
        assert_eq!(r.group.sample, "heart_1k_v3");
        assert_eq!(r.group.lane_mode, LaneMode::SingleLane(2));
        assert_eq!(
            r.path.to_string(),
            "s3://bucket/run/heart_1k_v3_S1_L002_R2_001.fastq.gz"
        );
    }

    #[test]
    fn test_bad() {
        let r = IlmnFastqFile::new(&UniversalPath::from("heart_1k_v3_S1_LA_R2_001.fastq.gz"));
        assert!(r.is_none());

        let r = IlmnFastqFile::new(&UniversalPath::from("heart_1k_v3_S1_L002_XX_001.fastq.gz"));
        assert!(r.is_none());
    }

    #[test]
    fn query_bcl2fastq() -> Result<()> {
        let path = "tests/filenames/bcl2fastq";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"Infected".into(),
            &LaneSpec::Any,
        )?;

        assert_eq!(fqs.len(), 2);
        assert_eq!(
            fqs[0].r1.to_string(),
            "tests/filenames/bcl2fastq/Infected_S3_L001_R1_001.fastq"
        );
        assert_eq!(
            fqs[1].r1.to_string(),
            "tests/filenames/bcl2fastq/Infected_S3_L002_R1_001.fastq"
        );
        Ok(())
    }

    /// The same scan as `query_bcl2fastq`, but reaching the directory through
    /// `object_store` rather than `std::fs`.
    #[test]
    fn query_bcl2fastq_over_the_object_store() -> Result<()> {
        let path = "tests/filenames/bcl2fastq";
        let prefix = file_url_prefix(path);

        let fqs = find_fastqs(&file_url(path), &"Infected".into(), &LaneSpec::Any)?;

        assert_eq!(fqs.len(), 2);
        assert!(fqs[0].r1.is_remote());
        assert_equal(
            fqs.iter().map(|x| x.r1.to_string()),
            [
                format!("{prefix}/Infected_S3_L001_R1_001.fastq"),
                format!("{prefix}/Infected_S3_L002_R1_001.fastq"),
            ],
        );
        // The whole set is remote, not just R1.
        assert_eq!(
            fqs[0].r2.as_ref().unwrap().to_string(),
            format!("{prefix}/Infected_S3_L001_R2_001.fastq")
        );
        Ok(())
    }

    #[test]
    fn query_bcl2fastq_lz4() -> Result<()> {
        let path = "tests/filenames/bcl2fastq_lz4";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"Infected".into(),
            &LaneSpec::Any,
        )?;

        assert_eq!(fqs.len(), 2);
        assert_eq!(
            fqs[0].r1.to_string(),
            "tests/filenames/bcl2fastq_lz4/Infected_S3_L001_R1_001.fastq.lz4"
        );
        assert_eq!(
            fqs[1].r1.to_string(),
            "tests/filenames/bcl2fastq_lz4/Infected_S3_L002_R1_001.fastq.lz4"
        );
        Ok(())
    }

    #[test]
    fn query_bcl2fastq_zst() -> Result<()> {
        let fastqs = find_fastqs(
            &UniversalPath::from("tests/filenames/bcl2fastq_zst"),
            &SampleNameSpec::from("Infected"),
            &LaneSpec::Any,
        )?;
        assert_equal(
            fastqs.iter().map(|x| x.r1.to_string()),
            [
                "tests/filenames/bcl2fastq_zst/Infected_S3_L001_R1_001.fastq.zst",
                "tests/filenames/bcl2fastq_zst/Infected_S3_L002_R1_001.fastq.zst",
            ],
        );
        Ok(())
    }

    #[test]
    fn query_bcl2fastq_lanes() -> Result<()> {
        let path = "tests/filenames/bcl2fastq";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"Infected".into(),
            &LaneSpec::Lanes(vec![2].into_iter().collect()),
        )?;
        assert_eq!(fqs.len(), 1);
        assert_eq!(
            fqs[0].r1.to_string(),
            "tests/filenames/bcl2fastq/Infected_S3_L002_R1_001.fastq"
        );
        Ok(())
    }

    #[test]
    fn test_bcl2fastq_no_lane_split() -> Result<()> {
        let path = "tests/filenames/bcl2fastq_no_lane_split";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"test_sample".into(),
            &LaneSpec::Any,
        )?;
        // NOTE: R3 is not used
        let expected = vec![FastqSet {
            r1: format!("{path}/test_sample_S1_R1_001.fastq.gz").into(),
            r2: Some(format!("{path}/test_sample_S1_R2_001.fastq.gz").into()),
            i1: Some(format!("{path}/test_sample_S1_I1_001.fastq.gz").into()),
            i2: None,
            r1_interleaved: false,
        }];
        assert_eq!(fqs, expected);
        Ok(())
    }

    /// A `FastqSet` built by a remote scan round-trips through serde as the
    /// plain path strings an MRO `path` field holds.
    #[test]
    fn a_remote_fastq_set_round_trips_through_serde() -> Result<()> {
        let path = "tests/filenames/bcl2fastq_no_lane_split";
        let prefix = file_url_prefix(path);

        let fqs = find_fastqs(&file_url(path), &"test_sample".into(), &LaneSpec::Any)?;
        let json = serde_json::to_value(&fqs[0])?;
        assert_eq!(
            json["r1"],
            serde_json::json!(format!("{prefix}/test_sample_S1_R1_001.fastq.gz"))
        );
        assert_eq!(json["i2"], serde_json::Value::Null);
        assert_eq!(serde_json::from_value::<FastqSet>(json)?, fqs[0]);
        Ok(())
    }
}

// The following tests are based on the tests in tenkit: lib/python/tenkit/test/test_fasta.py
#[cfg(test)]
mod tests_from_tenkit {
    use super::*;
    use crate::filenames::test_util::{file_url, file_url_prefix};
    use pretty_assertions::assert_eq;

    /// The FASTQ sets `test_sample` has under a project directory laid out like
    /// `tests/filenames/project_dir`, rooted at `prefix`.
    fn project_dir_expected(prefix: &str) -> Vec<FastqSet> {
        vec![
            FastqSet {
                r1: format!("{prefix}/s1/test_sample_S1_L001_R1_001.fastq.gz").into(),
                r2: Some(format!("{prefix}/s1/test_sample_S1_L001_R3_001.fastq.gz").into()),
                i1: Some(format!("{prefix}/s1/test_sample_S1_L001_R2_001.fastq.gz").into()),
                i2: Some(format!("{prefix}/s1/test_sample_S1_L001_I1_001.fastq.gz").into()),
                r1_interleaved: false,
            },
            FastqSet {
                r1: format!("{prefix}/s2/test_sample_S2_L001_R1_001.fastq.gz").into(),
                r2: Some(format!("{prefix}/s2/test_sample_S2_L001_R3_001.fastq.gz").into()),
                i1: Some(format!("{prefix}/s2/test_sample_S2_L001_R2_001.fastq.gz").into()),
                i2: Some(format!("{prefix}/s2/test_sample_S2_L001_I1_001.fastq.gz").into()),
                r1_interleaved: false,
            },
        ]
    }

    #[test]
    fn test_find_input_fastq_files_bcl2fastq_demult() -> Result<()> {
        let path = "tests/filenames/bcl2fastq_2";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"test_sample".into(),
            &LaneSpec::Any,
        )?;
        let expected = vec![FastqSet {
            r1: format!("{path}/test_sample_S1_L001_R1_001.fastq.gz").into(),
            r2: Some(format!("{path}/test_sample_S1_L001_R3_001.fastq.gz").into()),
            i1: Some(format!("{path}/test_sample_S1_L001_R2_001.fastq.gz").into()),
            i2: Some(format!("{path}/test_sample_S1_L001_I1_001.fastq.gz").into()),
            r1_interleaved: false,
        }];
        assert_eq!(fqs, expected);
        Ok(())
    }

    #[test]
    fn test_find_input_fastq_files_bc2fastq_demult_project_1() -> Result<()> {
        let path = "tests/filenames/project_dir";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"test_sample".into(),
            &LaneSpec::Any,
        )?;
        assert_eq!(fqs, project_dir_expected(path));
        Ok(())
    }

    /// The one level of subdirectory recursion works over an object store too,
    /// where there are prefixes rather than real directories to descend into.
    #[test]
    fn test_find_input_fastq_files_project_dir_over_the_object_store() -> Result<()> {
        let path = "tests/filenames/project_dir";

        let fqs = find_fastqs(&file_url(path), &"test_sample".into(), &LaneSpec::Any)?;
        assert!(fqs[0].r1.is_remote());
        assert_eq!(fqs, project_dir_expected(&file_url_prefix(path)));
        Ok(())
    }

    #[test]
    fn test_find_input_fastq_files_bc2fastq_demult_project_2() -> Result<()> {
        let path = "tests/filenames/project_dir";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &"test_sample2".into(),
            &LaneSpec::Any,
        )?;
        let expected = vec![FastqSet {
            r1: format!("{path}/s1/test_sample2_S1_L001_R1_001.fastq.gz").into(),
            r2: Some(format!("{path}/s1/test_sample2_S1_L001_R3_001.fastq.gz").into()),
            i1: Some(format!("{path}/s1/test_sample2_S1_L001_R2_001.fastq.gz").into()),
            i2: Some(format!("{path}/s1/test_sample2_S1_L001_I1_001.fastq.gz").into()),
            r1_interleaved: false,
        }];
        assert_eq!(fqs, expected);
        Ok(())
    }

    #[test]
    fn test_sample_name_verification() -> Result<()> {
        let path = "tests/filenames/tenkit91";
        for &s in &["test_sample", "test_sample_suffix"] {
            let fqs = find_fastqs(&UniversalPath::from(path), &s.into(), &LaneSpec::Any)?;
            let expected = vec![FastqSet {
                r1: format!("{path}/{s}_S1_L001_R1_001.fastq.gz").into(),
                r2: Some(format!("{path}/{s}_S1_L001_R3_001.fastq.gz").into()),
                i1: Some(format!("{path}/{s}_S1_L001_R2_001.fastq.gz").into()),
                i2: Some(format!("{path}/{s}_S1_L001_I1_001.fastq.gz").into()),
                r1_interleaved: false,
            }];
            assert_eq!(fqs, expected);
        }
        Ok(())
    }

    #[test]
    fn test_sample_name_any() -> Result<()> {
        let path = "tests/filenames/tenkit91";

        let fqs = find_fastqs(
            &UniversalPath::from(path),
            &SampleNameSpec::Any,
            &LaneSpec::Any,
        )?;
        let expected = vec![
            FastqSet {
                r1: format!("{path}/test_sample_S1_L001_R1_001.fastq.gz").into(),
                r2: Some(format!("{path}/test_sample_S1_L001_R3_001.fastq.gz").into()),
                i1: Some(format!("{path}/test_sample_S1_L001_R2_001.fastq.gz").into()),
                i2: Some(format!("{path}/test_sample_S1_L001_I1_001.fastq.gz").into()),
                r1_interleaved: false,
            },
            FastqSet {
                r1: format!("{path}/test_sample_suffix_S1_L001_R1_001.fastq.gz").into(),
                r2: Some(format!("{path}/test_sample_suffix_S1_L001_R3_001.fastq.gz").into()),
                i1: Some(format!("{path}/test_sample_suffix_S1_L001_R2_001.fastq.gz").into()),
                i2: Some(format!("{path}/test_sample_suffix_S1_L001_I1_001.fastq.gz").into()),
                r1_interleaved: false,
            },
        ];
        assert_eq!(fqs, expected);
        Ok(())
    }
}
