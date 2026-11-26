//! Gathering segmented BAM files from PacBio (Kinnex/Revio) output.

use crate::read_pair_iter::FastqSet;
use anyhow::{Context, Result, bail, ensure};
use regex::bytes::Regex;
use rust_htslib::bam::{self, Read};
use std::sync::LazyLock;
use universal_io::UniversalPath;

/// Gather segmented BAMs from a PacBio output directory.
///
/// Files in `read_path` named `segmented-<N>.bam` are collected. When `fastq_id`
/// is `Some`, every collected BAM must have at least one `@RG` header line, and
/// every `@RG` line must carry an `SM` tag equal to it; a BAM with a different
/// or missing `SM` is an error. When `None`, the headers are not inspected.
///
/// Fails if `read_path` is remote. BAM decoding is local-only --
/// `rust_htslib::bam::Reader::from_path` has no generic-reader entry point to
/// route a remote object through -- so this is rejected here, where the
/// `FastqSet`s are first constructed, rather than surfacing deep inside
/// `FastqSet::read_iter` once a caller actually tries to read one.
pub fn find_bams(read_path: &UniversalPath, fastq_id: Option<&str>) -> Result<Vec<FastqSet>> {
    ensure!(
        !read_path.is_remote(),
        "reading a remote BAM file is not supported: {read_path}"
    );
    let mut bams: Vec<FastqSet> = read_path
        .list_dir()?
        .filter(|child| BAM_REGEX.is_match(child.to_string().as_bytes()))
        .map(|r1| {
            if let Some(id) = fastq_id {
                check_sample_name(&r1, id)?;
            }
            Ok(FastqSet {
                r1,
                r2: None,
                i1: None,
                i2: None,
                r1_interleaved: false,
            })
        })
        .collect::<Result<_>>()?;
    bams.sort_unstable();
    Ok(bams)
}

static BAM_REGEX: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(^|/)segmented-\d+\.bam$").unwrap());

/// Fails unless the header of the local BAM at `bam` has at least one `@RG` line
/// and every `@RG` line has `SM` equal to `sample`.
fn check_sample_name(bam: &UniversalPath, sample: &str) -> Result<()> {
    let path = bam
        .local_path()
        .expect("find_bams rejects remote read paths, so every child is local");
    let reader =
        bam::Reader::from_path(path).with_context(|| format!("failed to open BAM file {bam}"))?;
    let header = bam::Header::from_template(reader.header()).to_hashmap();
    let read_groups = header.get("RG").map_or(&[][..], Vec::as_slice);
    ensure!(
        !read_groups.is_empty(),
        "BAM file {bam} has no @RG header line"
    );
    for rg in read_groups {
        match rg.get("SM") {
            None => bail!("BAM file {bam} has an @RG header line with no SM tag"),
            Some(sm) => ensure!(
                sm == sample,
                "BAM file {bam} has SM tag {sm:?}, which does not match fastq_id {sample:?}"
            ),
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::HeaderRecord;
    use std::path::Path;
    use tempfile::TempDir;

    /// Write an empty unaligned BAM at `path` with one `@RG` line per entry of `samples`.
    fn write_bam(path: &Path, samples: &[&str]) {
        let mut header = bam::Header::new();
        for (i, sm) in samples.iter().enumerate() {
            header.push_record(
                HeaderRecord::new(b"RG")
                    .push_tag(b"ID", format!("rg{i}"))
                    .push_tag(b"SM", sm),
            );
        }
        bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    }

    /// A directory with two segmented BAMs for sample `a` (out of name order, so the
    /// result's sort is exercised) and unrelated files to ignore.
    fn pacbio_dir() -> TempDir {
        let dir = TempDir::new().unwrap();
        write_bam(&dir.path().join("segmented-2.bam"), &["a"]);
        write_bam(&dir.path().join("segmented-1.bam"), &["a"]);
        write_bam(&dir.path().join("unsegmented.bam"), &["other"]);
        std::fs::write(dir.path().join("summary.txt"), b"x").unwrap();
        dir
    }

    fn names(bams: &[FastqSet]) -> Vec<String> {
        bams.iter()
            .map(|f| f.r1.file_name().unwrap().to_str().unwrap().to_string())
            .collect()
    }

    #[test]
    fn finds_segmented_bams_sorted_without_fastq_id() {
        let dir = pacbio_dir();
        let bams = find_bams(&UniversalPath::from(dir.path()), None).unwrap();
        assert_eq!(names(&bams), ["segmented-1.bam", "segmented-2.bam"]);
    }

    #[test]
    fn errors_when_sm_does_not_match_fastq_id() {
        let dir = TempDir::new().unwrap();
        let bam = dir.path().join("segmented-1.bam");
        write_bam(&bam, &["a"]);
        let err = find_bams(&UniversalPath::from(dir.path()), Some("b")).unwrap_err();
        assert_eq!(
            err.to_string(),
            format!(
                "BAM file {} has SM tag \"a\", which does not match fastq_id \"b\"",
                bam.display()
            )
        );
    }

    #[test]
    fn errors_on_a_mixture_of_sample_names() {
        let dir = pacbio_dir();
        let odd = dir.path().join("segmented-3.bam");
        write_bam(&odd, &["b"]);
        let err = find_bams(&UniversalPath::from(dir.path()), Some("a")).unwrap_err();
        assert_eq!(
            err.to_string(),
            format!(
                "BAM file {} has SM tag \"b\", which does not match fastq_id \"a\"",
                odd.display()
            )
        );
    }
}
