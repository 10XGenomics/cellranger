//! Gathering passing BAM files from Oxford Nanopore (Dorado/Guppy) basecaller output.

use crate::read_pair_iter::FastqSet;
use anyhow::{Result, ensure};
use regex::bytes::Regex;
use std::sync::LazyLock;
use universal_io::UniversalPath;

/// Gather passing BAMs from an ONT basecaller output directory.
///
/// `read_path` is expected to point directly at the `bam_pass` subdirectory; only
/// files whose name contains `_pass_` and ends in `.bam` in that directory are
/// collected.
///
/// Fails if `read_path` is remote. BAM decoding is local-only --
/// `rust_htslib::bam::Reader::from_path` has no generic-reader entry point to
/// route a remote object through -- so this is rejected here, where the
/// `FastqSet`s are first constructed, rather than surfacing deep inside
/// `FastqSet::read_iter` once a caller actually tries to read one.
pub fn find_bams(read_path: &UniversalPath) -> Result<Vec<FastqSet>> {
    ensure!(
        !read_path.is_remote(),
        "reading a remote BAM file is not supported: {read_path}"
    );
    let mut bams: Vec<FastqSet> = read_path
        .list_dir()?
        .filter(|child| BAM_REGEX.is_match(child.to_string().as_bytes()))
        .map(|r1| FastqSet {
            r1,
            r2: None,
            i1: None,
            i2: None,
            r1_interleaved: false,
        })
        .collect();
    bams.sort_unstable();
    Ok(bams)
}

static BAM_REGEX: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"_pass_.*\.bam$").unwrap());

#[cfg(test)]
mod tests {
    use super::*;
    use crate::filenames::test_util::file_url;
    use tempfile::TempDir;

    /// A `bam_pass` directory: two passing BAMs (out of name order, so the
    /// result's sort is exercised) and one failing BAM and one non-BAM file
    /// to be ignored.
    fn bam_pass_dir() -> TempDir {
        let dir = TempDir::new().unwrap();
        std::fs::write(dir.path().join("run_pass_2.bam"), b"x").unwrap();
        std::fs::write(dir.path().join("run_pass_1.bam"), b"x").unwrap();
        std::fs::write(dir.path().join("run_fail_1.bam"), b"x").unwrap();
        std::fs::write(dir.path().join("summary.txt"), b"x").unwrap();
        dir
    }

    #[test]
    fn finds_only_passing_bams_sorted_by_path() {
        let dir = bam_pass_dir();
        let bams = find_bams(&UniversalPath::from(dir.path())).unwrap();
        let names: Vec<_> = bams
            .iter()
            .map(|f| f.r1.file_name().unwrap().to_str().unwrap().to_string())
            .collect();
        assert_eq!(names, ["run_pass_1.bam", "run_pass_2.bam"]);
    }

    /// BAM decoding is local-only, so a remote `read_path` is rejected
    /// up front rather than being scanned only to fail later on read.
    #[test]
    fn rejects_a_remote_read_path() {
        let dir = bam_pass_dir();
        let err = find_bams(&file_url(dir.path().to_str().unwrap())).unwrap_err();
        assert!(err.to_string().contains("remote BAM file is not supported"));
    }
}
