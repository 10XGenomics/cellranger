//! BAM file, and BAI and CSI index file I/O operations.

use anyhow::{Context, Result, anyhow};
use io::hard_link_file;
use rust_htslib::bam::index::Type;
use rust_htslib::bam::{Header, HeaderView, Read, Reader};
use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::process::Command;

// See https://www.htslib.org/doc/samtools-index.html
const DEFAULT_CSI_MIN_SHIFT: u32 = 14;

mod filetypes {
    #![expect(missing_docs)]
    use martian_derive::martian_filetype;
    use serde::{Deserialize, Serialize};
    martian_filetype!(BamFile, "bam");
    martian_filetype!(BaiIndexFile, "bam.bai");
    martian_filetype!(CsiIndexFile, "bam.csi");
}
pub use filetypes::BamFile;
pub(crate) use filetypes::{BaiIndexFile, CsiIndexFile};

impl BamFile {
    /// Return a `HeaderView` for this BAM file.
    fn header_view(&self) -> Result<HeaderView> {
        Ok(Reader::from_path(self)
            .with_context(|| self.display().to_string())?
            .header()
            .clone())
    }

    /// Return a `Header` for this BAM file.
    pub(crate) fn header(&self) -> Result<Header> {
        Ok(Header::from_template(&self.header_view()?))
    }
}

/// Concatenate BAM files.
pub(crate) fn concat_bams(paths: &[&BamFile], out: &Path) -> Result<()> {
    // Pass the input through to the output if there's only one file.
    if let [path] = paths {
        hard_link_file(path, out)?;
        return Ok(());
    }

    let fofn = out.with_extension("fofn");
    {
        let mut handle = File::create(&fofn)?;
        for path in paths {
            handle.write_all(path.as_ref().to_str().unwrap().as_bytes())?;
            handle.write_all(b"\n")?;
        }
    }

    Command::new("samtools")
        .args([
            "cat",
            "-b",
            fofn.to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
        ])
        .status()
        .map_err(|e| anyhow!(e))
        .and_then(|status| {
            if status.success() {
                std::fs::remove_file(&fofn)?;
                Ok(())
            } else {
                Err(anyhow!("failed {status}"))
            }
        })
        .with_context(|| format!("samtools cat -b {fofn:?} -o {out:?}"))
}

/// Choose BAI or CSI index type for a BAM file based on its header.
/// Use BAI for a header with no @SQ records.
/// The maximum sequence length of a BAI file is 2^29 - 1.
/// The maximum sequence length of a CSI file is 2^31 - 1.
/// See https://www.htslib.org/doc/samtools-index.html
pub(crate) fn choose_bam_index_type(header: &Header) -> Type {
    const BAI_MAX_SEQ_LEN: usize = 2usize.pow(29);

    let headers = header.to_hashmap();
    let Some(sq_records) = headers.get("SQ") else {
        return Type::Bai;
    };

    if sq_records
        .iter()
        .any(|sq| sq["LN"].parse::<usize>().unwrap() >= BAI_MAX_SEQ_LEN)
    {
        Type::Csi(DEFAULT_CSI_MIN_SHIFT)
    } else {
        Type::Bai
    }
}

/// Index an unaligned BAM file with no @SQ headers.
/// File contents of the BAI file:
/// - magic number "BAI\x01"
/// - number of @SQ sequence headers (zero)
/// - number of unaligned records in the BAM file (little-endian)
fn index_unaligned_bam(num_records: usize, bam_index: &Path) -> Result<()> {
    const MAGIC_AND_ZERO_HEADERS: [u8; 8] = *b"BAI\x01\0\0\0\0";
    let bai = [MAGIC_AND_ZERO_HEADERS, (num_records as u64).to_le_bytes()];
    std::fs::write(bam_index, bai.as_flattened()).with_context(|| bam_index.display().to_string())
}

impl BaiIndexFile {
    /// Build a BAI index of a BAM file.
    ///
    /// If the BAM file has no @SQ records, then every record is unaligned,
    /// and the index is written from `num_records` without reading the BAM file.
    pub(crate) fn build_index(
        &self,
        bam: &BamFile,
        threads: usize,
        num_records: usize,
    ) -> Result<()> {
        let reader = Reader::from_path(bam).with_context(|| bam.display().to_string())?;
        if reader.header().target_count() == 0 {
            return index_unaligned_bam(num_records, self);
        }

        rust_htslib::bam::index::build(
            bam.to_str().unwrap(),
            Some(self.to_str().unwrap()),
            Type::Bai,
            threads as u32,
        )
        .with_context(|| {
            format!(
                "failed indexing BAM file {} with BAI index {}",
                bam.display(),
                self.display(),
            )
        })
    }
}

impl CsiIndexFile {
    /// Build a CSI index of a BAM file.
    pub(crate) fn build_index(&self, bam: &BamFile, threads: usize) -> Result<()> {
        rust_htslib::bam::index::build(
            bam.to_str().unwrap(),
            Some(self.to_str().unwrap()),
            Type::Csi(DEFAULT_CSI_MIN_SHIFT),
            threads as u32,
        )
        .with_context(|| {
            format!(
                "failed indexing BAM file {} with CSI index {}",
                bam.display(),
                self.display(),
            )
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::record::{Cigar, CigarString};
    use rust_htslib::bam::{Format, IndexedReader, Record, Writer};

    fn header_with_references(lengths: &[usize]) -> Header {
        let mut header = Header::new();
        for (i, length) in lengths.iter().enumerate() {
            header.push_record(
                HeaderRecord::new(b"SQ")
                    .push_tag(b"SN", format!("chr{i}"))
                    .push_tag(b"LN", length),
            );
        }
        header
    }

    /// Write a BAM file of `num_records` records with the given references.
    /// The records are unmapped when there are no references,
    /// and otherwise are mapped to the first reference.
    fn write_bam(path: &Path, lengths: &[usize], num_records: usize) {
        let mut writer =
            Writer::from_path(path, &header_with_references(lengths), Format::Bam).unwrap();
        for i in 0..num_records {
            let mut record = Record::new();
            if lengths.is_empty() {
                record.set(b"read", None, b"ACGT", b"IIII");
                record.set_unmapped();
            } else {
                record.set(
                    b"read",
                    Some(&CigarString(vec![Cigar::Match(4)])),
                    b"ACGT",
                    b"IIII",
                );
                record.set_tid(0);
                record.set_pos(i64::try_from(10 * i).unwrap());
            }
            writer.write(&record).unwrap();
        }
    }

    #[test]
    fn test_choose_bam_index_type() {
        assert!(matches!(
            choose_bam_index_type(&header_with_references(&[])),
            Type::Bai
        ));
        assert!(matches!(
            choose_bam_index_type(&header_with_references(&[1000, 2usize.pow(29) - 1])),
            Type::Bai
        ));
        assert!(matches!(
            choose_bam_index_type(&header_with_references(&[1000, 2usize.pow(29)])),
            Type::Csi(_)
        ));
    }

    /// The index of an unaligned BAM file is identical to that written by `samtools index`.
    #[test]
    fn test_build_unaligned_bai_index() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let bam = BamFile::from(tmp_dir.path().join("unaligned.bam"));
        write_bam(&bam, &[], 3);

        let bai = BaiIndexFile::from(tmp_dir.path().join("unaligned.bam.bai"));
        bai.build_index(&bam, 1, 3).unwrap();

        let expected = tmp_dir.path().join("expected.bam.bai");
        assert!(
            Command::new("samtools")
                .args(["index", "-b"])
                .arg::<&Path>(bam.as_ref())
                .arg(&expected)
                .status()
                .unwrap()
                .success()
        );
        assert_eq!(
            std::fs::read(&bai).unwrap(),
            std::fs::read(expected).unwrap()
        );
    }

    #[test]
    fn test_build_bai_index() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let bam = BamFile::from(tmp_dir.path().join("aligned.bam"));
        write_bam(&bam, &[1000], 3);

        let bai = BaiIndexFile::from(tmp_dir.path().join("aligned.bam.bai"));
        bai.build_index(&bam, 1, 3).unwrap();

        let mut reader =
            IndexedReader::from_path_and_index::<&Path>(bam.as_ref(), bai.as_ref()).unwrap();
        reader.fetch(("chr0", 0, 1000)).unwrap();
        assert_eq!(reader.records().count(), 3);
    }

    #[test]
    fn test_build_csi_index() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let bam = BamFile::from(tmp_dir.path().join("aligned.bam"));
        write_bam(&bam, &[1000], 3);

        let csi = CsiIndexFile::from(tmp_dir.path().join("aligned.bam.csi"));
        csi.build_index(&bam, 1).unwrap();

        let mut reader =
            IndexedReader::from_path_and_index::<&Path>(bam.as_ref(), csi.as_ref()).unwrap();
        reader.fetch(("chr0", 0, 1000)).unwrap();
        assert_eq!(reader.records().count(), 3);
    }
}
