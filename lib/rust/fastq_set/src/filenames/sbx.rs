//! Gathering FASTQ files from Roche SBX sequencers.

use crate::read_pair_iter::FastqSet;
use anyhow::Result;
use regex::bytes::Regex;
use std::sync::LazyLock;
use universal_io::UniversalPath;

/// Gather FASTQs from a Roche SBX output directory, local or remote.
///
/// This currently just grabs every fastq it finds in all subdirectories.
pub fn find_fastqs(read_path: &UniversalPath) -> Result<Vec<FastqSet>> {
    let mut fastqs = vec![];
    for child in read_path.list_dir()? {
        if FASTQ_REGEX.is_match(child.to_string().as_bytes()) {
            fastqs.push(FastqSet {
                r1: child,
                r2: None,
                i1: None,
                i2: None,
                r1_interleaved: false,
            });
        } else if child.is_dir()? {
            fastqs.extend(find_fastqs(&child)?);
        }
    }
    Ok(fastqs)
}

static FASTQ_REGEX: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"\.fastq(\.gz|\.lz4|\.zst)?$").unwrap());

#[cfg(test)]
mod tests {
    use super::*;
    use crate::filenames::test_util::file_url;
    use tempfile::TempDir;

    /// A directory laid out like a real SBX output tree: a top-level fastq,
    /// a non-fastq file to be ignored, and one level of nested subdirectory
    /// with another fastq -- so both the leaf-file and recursion branches of
    /// `find_fastqs` are exercised.
    fn sbx_dir() -> TempDir {
        let dir = TempDir::new().unwrap();
        std::fs::write(dir.path().join("run_R1.fastq.gz"), b"x").unwrap();
        std::fs::write(dir.path().join("summary.txt"), b"x").unwrap();
        std::fs::create_dir(dir.path().join("sub")).unwrap();
        std::fs::write(dir.path().join("sub/run2_R1.fastq"), b"x").unwrap();
        dir
    }

    #[test]
    fn finds_fastqs_recursively() {
        let dir = sbx_dir();
        let fastqs = find_fastqs(&UniversalPath::from(dir.path())).unwrap();
        let mut names: Vec<_> = fastqs
            .iter()
            .map(|f| f.r1.file_name().unwrap().to_str().unwrap().to_string())
            .collect();
        names.sort();
        assert_eq!(names, ["run2_R1.fastq", "run_R1.fastq.gz"]);
    }

    /// The same scan, reached through `object_store` rather than `std::fs`.
    #[test]
    fn finds_fastqs_recursively_over_the_object_store() {
        let dir = sbx_dir();
        let fastqs = find_fastqs(&file_url(dir.path().to_str().unwrap())).unwrap();
        assert_eq!(fastqs.len(), 2);
        assert!(fastqs.iter().all(|f| f.r1.is_remote()));
        let mut names: Vec<_> = fastqs
            .iter()
            .map(|f| f.r1.file_name().unwrap().to_str().unwrap().to_string())
            .collect();
        names.sort();
        assert_eq!(names, ["run2_R1.fastq", "run_R1.fastq.gz"]);
    }
}
