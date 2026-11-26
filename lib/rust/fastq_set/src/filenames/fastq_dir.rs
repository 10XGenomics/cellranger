//! Scan a directory of FASTQ file & provide access a subset of files based on lane or sample name.

use crate::filenames::bcl_processor::{self, BclProcessorFileGroup};
use crate::filenames::bcl2fastq::{self, IlmnFastqFileGroup, SampleNameSpec};
use crate::filenames::{LaneMode, LaneSpec};
use crate::read_pair_iter::FastqSet;
use crate::sample_index_map::SAMPLE_INDEX_MAP;
use anyhow::{Context, Result, ensure};
use itertools::Itertools;
use std::collections::HashSet;
use universal_io::UniversalPath;

/// Check that `fastq_path` exists and is a directory, naming whichever it fails.
fn ensure_is_directory(fastq_path: &UniversalPath) -> Result<()> {
    ensure!(fastq_path.exists()?, "{fastq_path} does not exist");
    ensure!(fastq_path.is_dir()?, "{fastq_path} is not a directory");
    Ok(())
}

struct Bcl2FastqDir {
    fastq_data: Vec<(IlmnFastqFileGroup, FastqSet)>,
    samples: HashSet<String>,
}

impl Bcl2FastqDir {
    /// Create a new `Bcl2FastqDir` from the given FASTQ path.
    pub fn new(fastq_path: &UniversalPath) -> Result<Self> {
        ensure_is_directory(fastq_path)?;

        let fastq_data = bcl2fastq::find_flowcell_fastqs(fastq_path)?;

        if fastq_data.is_empty() {
            // The caller chooses what to do if the directory has no fastq files.
            return Ok(Bcl2FastqDir {
                fastq_data,
                samples: HashSet::default(),
            });
        }

        let no_mixed_lane_split = fastq_data
            .iter()
            .map(|(g, _)| match g.lane_mode {
                LaneMode::NoLaneSplitting => false,
                LaneMode::SingleLane(_) => true,
            })
            .dedup()
            .exactly_one()
            .is_ok();
        ensure!(
            no_mixed_lane_split,
            "Some files in the fastq path {fastq_path} are split by lane, while some are not. \
                 This is not supported.",
        );

        let samples = fastq_data.iter().map(|(g, _)| g.sample.clone()).collect();

        Ok(Bcl2FastqDir {
            fastq_data,
            samples,
        })
    }

    /// Check if the FASTQ data is empty.
    pub fn is_empty(&self) -> bool {
        self.fastq_data.is_empty()
    }

    /// Get the set of available samples.
    pub fn samples(&self) -> &HashSet<String> {
        &self.samples
    }

    /// Filter FASTQ data by sample name and lane specification.
    pub fn filtered_fastq_data<'a>(
        &'a self,
        sample_name_spec: &'a SampleNameSpec,
        lane_spec: &'a LaneSpec,
    ) -> impl Iterator<Item = &'a (IlmnFastqFileGroup, FastqSet)> + 'a {
        self.fastq_data.iter().filter(move |(g, _)| {
            sample_name_spec.contains(&g.sample) && lane_spec.contains(g.lane_mode)
        })
    }
}

/// Directory of BclProcessor FASTQ files.
pub struct BclProcessorDir {
    fastq_data: Vec<(BclProcessorFileGroup, FastqSet)>,
    sample_indices: HashSet<String>,
    lanes: HashSet<usize>,
}

impl BclProcessorDir {
    /// Create a new `BclProcessorDir` from the given FASTQ path.
    pub fn new(fastq_path: &UniversalPath) -> Result<Self> {
        ensure_is_directory(fastq_path)?;

        let fastq_data = bcl_processor::find_flowcell_fastqs(fastq_path)?;
        let (sample_indices, lanes) = fastq_data
            .iter()
            .map(|(x, _)| (x.si.clone(), x.lane))
            .unzip();
        Ok(BclProcessorDir {
            fastq_data,
            sample_indices,
            lanes,
        })
    }

    /// Check if the FASTQ data is empty.
    pub fn is_empty(&self) -> bool {
        self.fastq_data.is_empty()
    }

    /// Check if the sample index is present in the data.
    pub fn contains_index(&self, index: &str) -> bool {
        if let Some(seqs) = SAMPLE_INDEX_MAP.get(index) {
            seqs.iter().any(|&seq| self.sample_indices.contains(seq))
        } else {
            self.sample_indices.contains(index)
        }
    }

    /// Check if the lane is present in the data.
    pub fn contains_lane(&self, lane: usize) -> bool {
        self.lanes.contains(&lane)
    }

    /// Check if the sample index is present in the data for a given lane.
    pub fn contains_index_with_lane(&self, index: &str, lane: usize) -> bool {
        if let Some(seqs) = SAMPLE_INDEX_MAP.get(index) {
            seqs.iter().any(|&seq| {
                self.fastq_data
                    .iter()
                    .any(|(x, _)| x.si == seq && x.lane == lane)
            })
        } else {
            self.fastq_data
                .iter()
                .any(|(x, _)| x.si == index && x.lane == lane)
        }
    }
}

/// Check that the specified FASTQ files are present.
pub struct FastqChecker;

impl FastqChecker {
    /// Find the samples in `fastqs` for a single 'project resolved' fastq path that are
    /// compatible with `requested_samples`.
    ///
    /// Throw an error if none of the requested samples are found, or if no sample request
    /// was made, but multiple samples are present.
    pub fn bcl2fastq_check_and_infer_sample_names(
        fastq_path: &UniversalPath,
        requested_samples: Option<&[String]>,
        lanes: Option<&[usize]>,
        help_text: &str,
    ) -> Result<HashSet<String>> {
        let bcl_dir = Bcl2FastqDir::new(fastq_path).context("Reading FASTQ directory")?;
        ensure!(!bcl_dir.is_empty(), "{help_text}");

        // >=1 samples due to the check above
        let available_samples = bcl_dir.samples();
        let available_samples_str = available_samples.iter().sorted().join("\n");

        let sample_name_spec = match requested_samples {
            None => {
                ensure!(
                    available_samples.len() == 1,
                    "The --sample argument must be specified if multiple samples were \
                     demultiplexed in a run folder. Available samples:\n{available_samples_str}",
                );
                SampleNameSpec::Names(available_samples.clone())
            }
            Some(names) => {
                let available_and_requested: HashSet<_> = names
                    .iter()
                    .filter(|&name| available_samples.contains(name))
                    .cloned()
                    .collect();
                ensure!(
                    !available_and_requested.is_empty(),
                    // Quoted explicitly: this used to be `{fastq_path:?}` on a
                    // `Path`, and the message is snapshot-tested downstream.
                    "Requested sample(s) not found in fastq directory {fastq_path:?}\n\
                     Available samples:\n{available_samples_str}",
                );
                SampleNameSpec::Names(available_and_requested)
            }
        };

        let lane_spec = match lanes {
            None => LaneSpec::Any,
            Some(l) => LaneSpec::Lanes(l.iter().copied().collect()),
        };

        ensure!(
            bcl_dir
                .filtered_fastq_data(&sample_name_spec, &lane_spec)
                .next()
                .is_some(),
            "{help_text}"
        );

        Ok(match sample_name_spec {
            SampleNameSpec::Names(names) => names,
            SampleNameSpec::Any => unreachable!(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::filenames::test_util::file_url;

    const BCL2FASTQ_DIR: &str = "tests/filenames/bcl2fastq";
    const BCL_PROCESSOR_DIR: &str = "tests/filenames/bcl_processor";

    /// Both a local directory and the same directory reached through
    /// `object_store`, so every test below covers the remote code path too.
    fn both_ways(path: &str) -> [UniversalPath; 2] {
        [UniversalPath::from(path), file_url(path)]
    }

    #[test]
    fn a_local_and_a_remote_directory_both_exist() {
        for path in both_ways(BCL2FASTQ_DIR) {
            assert!(path.is_dir().unwrap(), "{path}");
        }
        assert!(
            !UniversalPath::from("tests/filenames/no_such_directory")
                .is_dir()
                .unwrap()
        );
        // A bucket this test has no access to (and which does not exist) is
        // reported as an error, not as `false` -- `UniversalPath::is_dir` cannot
        // tell "absent" apart from "unreachable" for a real object store.
        assert!(
            UniversalPath::from("s3://bucket/no/such/prefix")
                .is_dir()
                .is_err()
        );
    }

    #[test]
    fn bcl2fastq_dir_finds_its_samples() -> Result<()> {
        for path in both_ways(BCL2FASTQ_DIR) {
            let dir = Bcl2FastqDir::new(&path)?;
            assert!(!dir.is_empty(), "{path}");
            assert_eq!(
                dir.samples(),
                &HashSet::from([
                    "Bystander".to_string(),
                    "Infected".to_string(),
                    "Mock".to_string(),
                ]),
                "{path}"
            );
            assert_eq!(
                dir.filtered_fastq_data(&"Infected".into(), &LaneSpec::Any)
                    .count(),
                2,
                "{path}"
            );
            assert_eq!(
                dir.filtered_fastq_data(&"Uninfected".into(), &LaneSpec::Any)
                    .count(),
                0,
                "{path}"
            );
        }
        Ok(())
    }

    /// Build a path that does not exist and one that is an existing regular
    /// file, both under `dir`, and assert that `new` reports the former as
    /// missing and the latter as not a directory.
    fn assert_rejects_missing_path_and_regular_file<T>(
        dir: &std::path::Path,
        new: impl Fn(&UniversalPath) -> Result<T>,
    ) {
        let missing = dir.join("no_such_directory").to_str().unwrap().to_string();
        let file = dir.join("reads.fastq");
        std::fs::File::create(&file).unwrap();
        let file = file.to_str().unwrap().to_string();

        let err = new(&UniversalPath::from(missing.as_str()))
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains(&format!("{missing} does not exist")), "{err}");

        let err = new(&UniversalPath::from(file.as_str()))
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains(&format!("{file} is not a directory")), "{err}");
    }

    #[test]
    fn bcl2fastq_dir_rejects_a_missing_path_and_a_file() {
        let dir = tempfile::tempdir().unwrap();
        assert_rejects_missing_path_and_regular_file(dir.path(), Bcl2FastqDir::new);
    }

    #[test]
    fn bcl_processor_dir_finds_its_indices_and_lanes() -> Result<()> {
        for path in both_ways(BCL_PROCESSOR_DIR) {
            let dir = BclProcessorDir::new(&path)?;
            assert!(!dir.is_empty(), "{path}");
            assert!(dir.contains_index("TCGAATGATC"), "{path}");
            assert!(!dir.contains_index("AAAAAAAAAA"), "{path}");
            assert!(dir.contains_lane(2), "{path}");
            assert!(!dir.contains_lane(9), "{path}");
            assert!(dir.contains_index_with_lane("TCGAATGATC", 2), "{path}");
            assert!(!dir.contains_index_with_lane("TCGAATGATC", 9), "{path}");
        }
        Ok(())
    }

    #[test]
    fn bcl_processor_dir_rejects_a_missing_path_and_a_file() {
        let dir = tempfile::tempdir().unwrap();
        assert_rejects_missing_path_and_regular_file(dir.path(), BclProcessorDir::new);
    }

    #[test]
    fn infer_sample_names_locally_and_remotely() -> Result<()> {
        for path in both_ways(BCL2FASTQ_DIR) {
            let names = FastqChecker::bcl2fastq_check_and_infer_sample_names(
                &path,
                Some(&["Infected".to_string(), "Absent".to_string()]),
                None,
                "no fastqs",
            )?;
            // Only the requested sample that is actually present comes back.
            assert_eq!(names, HashSet::from(["Infected".to_string()]), "{path}");

            // With no request and several samples present, the caller is told
            // to pick one.
            let err = FastqChecker::bcl2fastq_check_and_infer_sample_names(
                &path,
                None,
                None,
                "no fastqs",
            )
            .err()
            .unwrap()
            .to_string();
            assert!(
                err.contains("The --sample argument must be specified"),
                "{err}"
            );

            let err = FastqChecker::bcl2fastq_check_and_infer_sample_names(
                &path,
                Some(&["Missing".to_string()]),
                None,
                "no fastqs",
            )
            .err()
            .unwrap()
            .to_string();
            assert!(
                err.contains(&format!(
                    "Requested sample(s) not found in fastq directory {path:?}"
                )),
                "{err}"
            );
        }
        Ok(())
    }
}
