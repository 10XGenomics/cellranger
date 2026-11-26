//! Read sequencing data from an unaligned BAM file and yield [`ReadPair`] items
//! with the entire BAM record's sequence and quality placed in [`WhichRead::R1`].

use crate::read_pair::{
    MAX_READ_LEN, MutReadPair, ReadHeader, ReadPair, ReadPairStorage, WhichRead,
};
use crate::record_sampler::RecordSampler;
use anyhow::{Context, Result, anyhow, ensure};
use bytes::{BufMut, BytesMut};
use fastq::Record;
use json_report_derive::JsonReport;
use metric::{CountMetric, Metric};
use metric_derive::Metric;
use rust_htslib::bam::{self, Read};
use serde::{Deserialize, Serialize};
use std::io::Write;
use std::path::{Path, PathBuf};

const BUF_SIZE: usize = 4096 * 4;

/// Metrics accumulated by [`BamReadIter`] during iteration.
#[derive(Debug, Clone, Default, Deserialize, Serialize, Metric, JsonReport)]
pub struct BamReadMetrics {
    /// BAM records whose sequence/quality were truncated to [`MAX_READ_LEN`].
    pub oversized_trimmed: CountMetric,
}

/// Streaming iterator over `ReadPair` items decoded from an unaligned BAM file.
///
/// Each BAM record contributes one `ReadPair` whose `WhichRead::R1` slot holds
/// the record's full sequence (ASCII `ACGTN`) and ASCII-Phred+33 quality.
/// `WhichRead::R2`/`I1`/`I2` are unset. Single-ended by construction.
pub struct BamReadIter<'metrics> {
    reader: bam::Reader,
    record: bam::Record,
    path: PathBuf,
    buffer: BytesMut,
    qual_ascii: Vec<u8>,
    sampler: RecordSampler,
    storage: ReadPairStorage,
    header_handling: ReadHeader,
    metrics: &'metrics mut BamReadMetrics,
}

impl<'metrics> BamReadIter<'metrics> {
    pub(crate) const IS_SINGLE_ENDED: bool = true;

    /// Open a BAM file and return an iterator over its records.
    ///
    /// `allowed_bgzf_threads` is forwarded to rust-htslib's worker pool when
    /// `Some(n)` with `n > 1`; on any failure the call falls back to the
    /// single-threaded decoder.
    ///
    /// `metrics` is updated during iteration: records whose sequence exceeds
    /// `MAX_READ_LEN` are truncated and counted in `metrics.oversized_trimmed`.
    pub fn new(
        bam_path: &Path,
        header_handling: ReadHeader,
        num_reader_threads: usize,
        metrics: &'metrics mut BamReadMetrics,
    ) -> Result<Self> {
        let mut reader = bam::Reader::from_path(bam_path)
            .map_err(|e| anyhow!("opening BAM file {}: {e}", bam_path.display()))?;
        if num_reader_threads > 1 {
            reader.set_threads(num_reader_threads).map_err(|e| {
                anyhow!(
                    "setting BAM decompression threads for {}: {e}",
                    bam_path.display()
                )
            })?;
        }
        Ok(Self {
            reader,
            record: bam::Record::new(),
            path: bam_path.to_path_buf(),
            buffer: BytesMut::with_capacity(BUF_SIZE),
            qual_ascii: Vec::with_capacity(256),
            sampler: RecordSampler::default(),
            storage: ReadPairStorage::default(),
            header_handling,
            metrics,
        })
    }

    /// Reseed the subsampling RNG. Matches the builder shape of `FastqReadPairIter::seed`.
    pub fn seed(mut self, seed: u64) -> Self {
        self.sampler = self.sampler.with_seed(seed);
        self
    }

    /// Set the fraction of reads kept (Bernoulli, evaluated before decoding seq/qual).
    pub fn subsample_rate(mut self, rate: f64) -> Self {
        self.sampler = self.sampler.with_rate(rate);
        self
    }

    /// Configure how the emitted `ReadPair` buffers are owned. Mirrors `FastqReadPairIter::storage`.
    pub fn storage(mut self, storage: ReadPairStorage) -> Self {
        self.storage = storage;
        self
    }

    fn get_next(&mut self) -> Result<Option<ReadPair>> {
        if self.buffer.remaining_mut() < 512 {
            self.buffer = BytesMut::with_capacity(BUF_SIZE);
        }
        debug_assert!(self.buffer.is_empty());

        loop {
            if self
                .reader
                .read(&mut self.record)
                .transpose()
                .with_context(|| format!("reading BAM file {}", self.path.display()))?
                .is_none()
            {
                return Ok(None);
            }

            if !self.sampler.should_keep() {
                continue;
            }

            // FIXME: adjust how MutReadPair::push_read works to avoid this allocation.
            let mut seq = self.record.seq().as_bytes();

            // Truncate records the rest of the pipeline can't represent.
            if seq.len() > MAX_READ_LEN {
                seq.truncate(MAX_READ_LEN);
                self.metrics.oversized_trimmed.increment();
            }

            self.qual_ascii.clear();
            self.qual_ascii.extend(
                self.record
                    .qual()
                    .iter()
                    .take(seq.len())
                    .map(|&q| if q == 0xFF { b'!' } else { q + 33 }),
            );
            ensure!(
                self.qual_ascii.len() == seq.len(),
                "BAM record {} has seq/qual length mismatch ({} vs {}) in {}",
                String::from_utf8_lossy(self.record.qname()),
                seq.len(),
                self.qual_ascii.len(),
                self.path.display(),
            );

            let adapter = BamRecordAdapter {
                head: self.record.qname(),
                seq: &seq,
                qual: &self.qual_ascii,
            };

            // BAM can legitimately carry IUPAC ambiguity codes from upstream
            // basecallers, which the rest of the pipeline does not expect.
            ensure!(
                Record::validate_dnan(&adapter),
                "BAM record {} contains sequence base with character other than [ACGTN] in {}",
                String::from_utf8_lossy(self.record.qname()),
                self.path.display(),
            );

            let mut rp = MutReadPair::empty(&mut self.buffer).storage(self.storage);
            rp.push_read(&adapter, WhichRead::R1)
                .map_err(super::read_pair::PushReadError::into_anyhow)?;
            return Ok(Some(rp.freeze(self.header_handling)));
        }
    }
}

impl Iterator for BamReadIter<'_> {
    type Item = Result<ReadPair>;

    fn next(&mut self) -> Option<Result<ReadPair>> {
        self.get_next().transpose()
    }
}

/// Borrowed-slice adapter so a BAM record can be pushed into a `MutReadPair`
/// without going through the `fastq` crate's owned `Record` types. Mirrors
/// `SliceRecord` in [`crate::read_pair`].
struct BamRecordAdapter<'a> {
    head: &'a [u8],
    seq: &'a [u8],
    qual: &'a [u8],
}

impl Record for BamRecordAdapter<'_> {
    fn head(&self) -> &[u8] {
        self.head
    }
    fn seq(&self) -> &[u8] {
        self.seq
    }
    fn qual(&self) -> &[u8] {
        self.qual
    }
    fn write<W: Write>(&self, _writer: &mut W) -> std::io::Result<usize> {
        unimplemented!("BamRecordAdapter::write is not needed")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read_pair::ReadPart;
    use rust_htslib::bam::{Format, Header, Writer};
    use tempfile::tempdir;

    fn write_test_bam(path: &Path, records: &[(&[u8], &[u8], &[u8])]) {
        let header = Header::new();
        let mut writer = Writer::from_path(path, &header, Format::Bam).unwrap();
        let mut rec = bam::Record::new();
        for (qname, seq, qual) in records {
            rec.set(qname, None, seq, qual);
            writer.write(&rec).unwrap();
        }
    }

    #[test]
    fn whole_record_into_r1() {
        let dir = tempdir().unwrap();
        let bam_path = dir.path().join("test.bam");
        let qual_raw = [20u8; 8];
        write_test_bam(
            &bam_path,
            &[
                (b"read1", b"ACGTACGT", &qual_raw),
                (b"read2", b"AAACCCGG", &qual_raw),
                (b"read3", b"NNNNNNNN", &qual_raw),
            ],
        );

        let mut metrics = BamReadMetrics::default();
        let iter = BamReadIter::new(&bam_path, ReadHeader::KeepId, 0, &mut metrics).unwrap();
        let pairs: Vec<ReadPair> = iter.map(Result::unwrap).collect();
        assert_eq!(pairs.len(), 3);

        let p1 = &pairs[0];
        assert_eq!(p1.id().unwrap(), b"read1");
        assert_eq!(p1.get(WhichRead::R1, ReadPart::Seq).unwrap(), b"ACGTACGT");
        // BAM raw qual 20 → ASCII Phred+33 = b'5'
        assert_eq!(p1.get(WhichRead::R1, ReadPart::Qual).unwrap(), b"55555555");
        assert!(p1.get(WhichRead::R2, ReadPart::Seq).is_none());
        assert!(p1.get(WhichRead::I1, ReadPart::Seq).is_none());
        assert!(p1.get(WhichRead::I2, ReadPart::Seq).is_none());
    }

    #[test]
    fn missing_quality_becomes_bang() {
        let dir = tempdir().unwrap();
        let bam_path = dir.path().join("noqual.bam");
        write_test_bam(&bam_path, &[(b"r", b"ACGT", &[0xFFu8; 4])]);
        let mut metrics = BamReadMetrics::default();
        let p = BamReadIter::new(&bam_path, ReadHeader::KeepId, 0, &mut metrics)
            .unwrap()
            .next()
            .unwrap()
            .unwrap();
        assert_eq!(p.get(WhichRead::R1, ReadPart::Qual).unwrap(), b"!!!!");
    }

    #[test]
    fn subsample_zero_yields_nothing() {
        let dir = tempdir().unwrap();
        let bam_path = dir.path().join("sub.bam");
        write_test_bam(
            &bam_path,
            &[
                (b"a", b"AAA", &[20u8; 3]),
                (b"b", b"CCC", &[20u8; 3]),
                (b"c", b"GGG", &[20u8; 3]),
            ],
        );
        let mut metrics = BamReadMetrics::default();
        let iter = BamReadIter::new(&bam_path, ReadHeader::KeepId, 0, &mut metrics)
            .unwrap()
            .subsample_rate(0.0);
        assert_eq!(iter.count(), 0);
    }

    #[test]
    fn iupac_base_rejected() {
        // BAM 4-bit code 5 = 'R' (IUPAC purine ambiguity) — must trigger the
        // shared validate_dnan check, same as the FASTQ path would.
        let dir = tempdir().unwrap();
        let bam_path = dir.path().join("iupac.bam");
        write_test_bam(&bam_path, &[(b"read1", b"ACRT", &[20u8; 4])]);
        let mut metrics = BamReadMetrics::default();
        let err = BamReadIter::new(&bam_path, ReadHeader::KeepId, 0, &mut metrics)
            .unwrap()
            .next()
            .unwrap()
            .unwrap_err();
        let msg = format!("{err}");
        assert!(
            msg.contains(
                "BAM record read1 contains sequence base with character other than [ACGTN]"
            ),
        );
    }

    #[test]
    fn oversized_record_is_trimmed() {
        let dir = tempdir().unwrap();
        let bam_path = dir.path().join("oversized.bam");
        let seq = vec![b'A'; MAX_READ_LEN + 100];
        let qual = vec![20u8; MAX_READ_LEN + 100];
        write_test_bam(&bam_path, &[(b"read1", &seq, &qual)]);

        let mut metrics = BamReadMetrics::default();
        let p = BamReadIter::new(&bam_path, ReadHeader::KeepId, 0, &mut metrics)
            .unwrap()
            .next()
            .unwrap()
            .unwrap();
        assert_eq!(
            p.get(WhichRead::R1, ReadPart::Seq).unwrap().len(),
            MAX_READ_LEN
        );
        assert_eq!(metrics.oversized_trimmed.count(), 1);
    }
}
