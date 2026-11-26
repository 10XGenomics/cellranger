//! Read a set of FASTQs, convert into an Iterator over ReadPairs.

use crate::ERROR_CODE_INFO;
use crate::bam_read_iter::{BamReadIter, BamReadMetrics};
use crate::read_pair::{MutReadPair, ReadHeader, ReadPair, ReadPairStorage, ReadPart, WhichRead};
use crate::record_sampler::RecordSampler;
use anyhow::{Context, Result, anyhow, bail, ensure};
use bytes::{BufMut, BytesMut};
use fastq::{self, OwnedRecord, Record, RecordRefIter};
use itertools::{Itertools, zip_eq};
use martian_derive::MartianType;
use serde::{Deserialize, Serialize};
use std::io::{BufRead, BufReader, Cursor, ErrorKind, Read};
use std::sync::{Arc, Mutex, PoisonError};
use universal_io::{Location, UniversalPath};

const GZ_BUF_SIZE: usize = 1 << 16;

/// Format a FASTQ error message.
///
/// The path is manually quoted: `UniversalPath`'s `Display` is a plain string,
/// unlike `Path`'s `Debug` (which these messages used before `UniversalPath`),
/// so without this the path's boundaries are ambiguous in a message
/// containing whitespace.
fn format_error(message: &str, path: &UniversalPath, line: usize) -> anyhow::Error {
    anyhow!("{message}: {path:?} line {line}")
}

/// The FASTQ open error message, shared by both `FileIoError` impls below so the
/// error-code deduplication check (one occurrence of each code in source)
/// only ever sees it once.
/// `detail` names the file and what went wrong, e.g. `"r1.fastq.gz": Permission denied`.
fn open_err_message(detail: impl std::fmt::Display) -> anyhow::Error {
    anyhow!("TXRNGR10010: Error opening FASTQ file: {detail}. {ERROR_CODE_INFO}")
}

/// The FASTQ IO error message, shared for the same reason as [`open_err_message`].
fn fastq_io_err_message(
    path: &UniversalPath,
    line: usize,
    err: impl std::fmt::Display,
) -> anyhow::Error {
    anyhow!(
        "TXRNGR10011: IO error in FASTQ file: {path:?} line {line}: {err}. \
         {ERROR_CODE_INFO}"
    )
}

trait FileIoError<T> {
    fn open_err(self, path: &UniversalPath) -> Result<T>;
    fn fastq_err(self, path: &UniversalPath, line: usize) -> Result<T>;
}

impl<T> FileIoError<T> for std::io::Result<T> {
    fn open_err(self, path: &UniversalPath) -> Result<T> {
        self.map_err(|err| open_err_message(format!("{path:?}: {err}")))
    }

    fn fastq_err(self, path: &UniversalPath, line: usize) -> Result<T> {
        self.map_err(|err| {
            if err.kind() == ErrorKind::InvalidData {
                anyhow!("TXRNGR10012: {err}: {path:?} line {line}. {ERROR_CODE_INFO}")
            } else {
                fastq_io_err_message(path, line, err)
            }
        })
    }
}

/// As above, for the `anyhow::Error` a [`UniversalPath`] method reports (opening
/// or detecting the format of a remote object can fail for reasons — a stalled
/// network read, a missing bucket — that have no `std::io::Error` to hang off
/// of). Such an error already names the path, so only its chain is printed.
impl<T> FileIoError<T> for Result<T> {
    fn open_err(self, _path: &UniversalPath) -> Result<T> {
        self.map_err(|err| open_err_message(format!("{err:#}")))
    }

    fn fastq_err(self, path: &UniversalPath, line: usize) -> Result<T> {
        self.map_err(|err| fastq_io_err_message(path, line, err.root_cause()))
    }
}

/// A set of corresponding FASTQ representing the different read components from a set of flowcell 'clusters'
/// All reads are optional except for R1. For an interleaved R1/R2 file, set the filename in the `r1` field,
/// and set `r1_interleaved = true`.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, MartianType)]
pub struct FastqSet {
    /// Path to R1 FASTQ file.
    pub r1: UniversalPath,
    /// Path to R2 FASTQ file.
    pub r2: Option<UniversalPath>,
    /// Path to I1 FASTQ file.
    pub i1: Option<UniversalPath>,
    /// Path to I2 FASTQ file.
    pub i2: Option<UniversalPath>,
    /// Whether R1 file contains interleaved R1/R2 reads.
    pub r1_interleaved: bool,
}

/// Detect whether a gzip file uses BGZF block structure.
///
/// Reads up to 4 gzip members and checks each for the BGZF extra subfield
/// (SI1=0x42, SI2=0x43, SLEN=2). Returns true only if all members inspected
/// carry the BGZF tag; returns false on the first non-BGZF member or if the
/// file has no extra field.
fn is_bgzf(path: &UniversalPath) -> Result<bool> {
    // A fresh, disposable stream: this detection-only read is never shared
    // with the reader that goes on to actually parse the file.
    let mut file = path.open_stream()?;
    const MAX_MEMBERS: usize = 4;

    for i in 0..MAX_MEMBERS {
        let mut hdr = [0u8; 10];
        match file.read_exact(&mut hdr) {
            Ok(()) => {}
            Err(e) if i > 0 && e.kind() == ErrorKind::UnexpectedEof => return Ok(true),
            Err(e) => return Err(e.into()),
        }
        if hdr[0] != 0x1f || hdr[1] != 0x8b {
            return Ok(false);
        }
        let flags = hdr[3];
        if flags & 4 == 0 {
            // No FEXTRA field → cannot be BGZF
            return Ok(false);
        }
        let mut xlen_buf = [0u8; 2];
        file.read_exact(&mut xlen_buf)?;
        let xlen = u16::from_le_bytes(xlen_buf) as usize;
        let mut extra = vec![0u8; xlen];
        file.read_exact(&mut extra)?;

        // Walk subfields looking for SI1=B(0x42) SI2=C(0x43) SLEN=2
        let mut bsize: Option<usize> = None;
        let mut i = 0;
        while i + 4 <= extra.len() {
            let slen = u16::from_le_bytes([extra[i + 2], extra[i + 3]]) as usize;
            if extra[i] == 0x42 && extra[i + 1] == 0x43 && slen == 2 && i + 6 <= extra.len() {
                bsize = Some(u16::from_le_bytes([extra[i + 4], extra[i + 5]]) as usize + 1);
                break;
            }
            i += 4 + slen;
        }
        let Some(bs) = bsize else {
            return Ok(false);
        };

        // Advance to the next member. BGZF BSIZE covers the entire block,
        // including header, deflate data and trailer, so the distance still to
        // cover is the block size less the header bytes already consumed.
        // The remainder is read and discarded rather than seeked over, so that
        // this detection only requires a sequential reader. Stopping short at
        // end of file is fine: the next member header read then reports
        // `UnexpectedEof` and the loop above handles it.
        let header_len = hdr.len() + xlen_buf.len() + xlen;
        let skip = bs.saturating_sub(header_len) as u64;
        std::io::copy(&mut file.by_ref().take(skip), &mut std::io::sink())?;
    }
    Ok(true)
}

/// A `Read` adapter that records every byte read from an inner reader.
///
/// Handles are cloneable and share a single inner reader and recording buffer.
/// A clone can therefore be given to a consumer that takes ownership of its
/// reader, while the original handle retains access both to the bytes that
/// consumer read and to the inner reader's remaining contents.
#[derive(Clone)]
struct TeeReader(Arc<Mutex<TeeState>>);

struct TeeState {
    inner: Box<dyn Read + Send>,
    captured: Vec<u8>,
}

impl TeeReader {
    fn new(inner: Box<dyn Read + Send>) -> Self {
        TeeReader(Arc::new(Mutex::new(TeeState {
            inner,
            captured: Vec::new(),
        })))
    }

    /// Return the bytes read through this tee, plus the inner reader positioned
    /// immediately after them.
    ///
    /// Returns `None` if any other handle to the same tee is still alive.
    fn into_parts(self) -> Option<(Vec<u8>, Box<dyn Read + Send>)> {
        let state = Arc::into_inner(self.0)?
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner);
        Some((state.captured, state.inner))
    }
}

impl Read for TeeReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let mut guard = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        let state = &mut *guard;
        let n = state.inner.read(buf)?;
        state.captured.extend_from_slice(&buf[..n]);
        Ok(n)
    }
}

/// How a chunk's reads will be produced.
#[derive(Debug, Clone, Copy, PartialEq, Eq, MartianType, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ReaderMode {
    /// Unaligned BAM file, read via htslib's multithreaded BGZF reader.
    Bam,
    /// BGZF-compressed FASTQ, read via a multithreaded bgzf reader.
    BgzfFastq,
    /// Uncompressed or gzip-compressed FASTQ, read with single-threaded decompression.
    PlainFastq,
}

impl FastqSet {
    /// Classify how this input will be read, to drive reader- and worker-thread
    /// budgeting decisions.
    pub fn reader_mode(&self) -> Result<ReaderMode> {
        Ok(if self.is_bam_path() {
            ReaderMode::Bam
        } else if self.has_bgzf_fastqs()? {
            ReaderMode::BgzfFastq
        } else {
            ReaderMode::PlainFastq
        })
    }

    /// Returns true if this input should use multithreaded decompression.
    ///
    /// BAM files are always BGZF-compressed, so this returns `true` immediately
    /// for BAM inputs. For FASTQ inputs, the files are inspected for BGZF magic bytes.
    /// Used by stage split logic to decide whether to request extra decompression threads.
    pub fn has_bgzf_fastqs(&self) -> Result<bool> {
        for path in [
            Some(&self.r1),
            self.r2.as_ref(),
            self.i1.as_ref(),
            self.i2.as_ref(),
        ]
        .into_iter()
        .flatten()
        {
            if is_bgzf(path).fastq_err(path, 0)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Open an iterator over the reads in this set of fastq files.
    ///
    /// `buf_size` overrides the `fastq::Parser`'s internal buffer size when
    /// `Some(N)`; this only matters for long-read FASTQ inputs (SBX)
    /// whose records exceed the parser default. Ignored for BAM inputs.
    ///
    /// When `allowed_bgzf_threads` is Some(N) and the input files are BGZF-compressed,
    /// a multithreaded bgzf reader is used instead of flate2. Use N
    /// workers for decompression.
    ///
    /// If `r1` ends in `.bam`, a `BamReadIter` is opened instead and the other
    /// read positions must be unset. `bam_metrics` is required for BAM inputs
    /// and updated during iteration; it is ignored for FASTQ inputs.
    pub fn read_iter<'metrics>(
        &self,
        header_handling: ReadHeader,
        num_reader_threads: Option<usize>,
        buf_size: Option<usize>,
        bam_metrics: Option<&'metrics mut BamReadMetrics>,
    ) -> Result<ReadPairSourceIter<'metrics>> {
        if self.is_bam_path() {
            ensure!(
                self.r2.is_none() && self.i1.is_none() && self.i2.is_none() && !self.r1_interleaved,
                "BAM input must be a single file with no R2/I1/I2 or interleaving",
            );
            let metrics = bam_metrics
                .ok_or_else(|| anyhow!("bam_metrics is required for BAM input: {}", self.r1))?;
            // `rust_htslib::bam::Reader::from_path` only accepts a local `&Path` --
            // there is no generic-reader entry point to route a remote object
            // through it -- so BAM input stays local-only. This is a permanent
            // limitation of the underlying BAM decoder, not a placeholder awaiting
            // further work: S3 support for BAM (ONT) input is out of scope for this
            // feature. `ont::find_bams, pacbio::find_bams` already rejects a remote path when it
            // constructs the `FastqSet` in the first place; this is a
            // belt-and-suspenders check against any other path to this method.
            let local_r1 = match self.r1.location() {
                Location::Remote(_) => {
                    bail!("reading a remote BAM file is not supported: {}", self.r1)
                }
                Location::Local(local) => local,
            };
            return Ok(ReadPairSourceIter::Bam(BamReadIter::new(
                local_r1,
                header_handling,
                num_reader_threads.unwrap_or(0),
                metrics,
            )?));
        }
        Ok(ReadPairSourceIter::Fastq(FastqReadPairIter::new(
            Some(self.r1.clone()),
            self.r2.clone(),
            self.i1.clone(),
            self.i2.clone(),
            self.r1_interleaved,
            header_handling,
            buf_size,
            num_reader_threads,
        )?))
    }

    /// Check if the R1 path is a BAM file.
    pub fn is_bam_path(&self) -> bool {
        let r1 = self.r1.to_string();
        r1.rsplit('.')
            .next()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("bam"))
    }
}

/// Iterator over sequencing reads from either a FASTQ-set or a BAM file,
/// yielding `Result<ReadPair>`. Returned by `FastqSet::read_iter`.
pub enum ReadPairSourceIter<'metrics> {
    /// Iterator over a parallel set of FASTQ files.
    Fastq(FastqReadPairIter),
    /// Iterator over a single unaligned BAM file (ONT).
    Bam(BamReadIter<'metrics>),
}

impl<'metrics> ReadPairSourceIter<'metrics> {
    /// Reseed the subsampling RNG. Builder; consumes and returns self.
    pub fn seed(self, seed: u64) -> Self {
        match self {
            Self::Fastq(it) => Self::Fastq(it.seed(seed)),
            Self::Bam(it) => Self::Bam(it.seed(seed)),
        }
    }

    /// Set the Bernoulli subsampling rate (1.0 = keep all).
    pub fn subsample_rate(self, rate: f64) -> Self {
        match self {
            Self::Fastq(it) => Self::Fastq(it.subsample_rate(rate)),
            Self::Bam(it) => Self::Bam(it.subsample_rate(rate)),
        }
    }

    /// Choose `SharedBuffer` (faster but higher peak memory usage) or `PerReadAllocation` (default).
    pub fn storage(self, storage: ReadPairStorage) -> Self {
        match self {
            Self::Fastq(it) => Self::Fastq(it.storage(storage)),
            Self::Bam(it) => Self::Bam(it.storage(storage)),
        }
    }

    /// True if no R2 file is present (FASTQ) or always (BAM inputs are single-stranded).
    pub fn get_is_single_ended(&self) -> bool {
        match self {
            Self::Fastq(it) => it.get_is_single_ended(),
            Self::Bam(_it) => BamReadIter::IS_SINGLE_ENDED,
        }
    }
}

impl Iterator for ReadPairSourceIter<'_> {
    type Item = Result<ReadPair>;

    fn next(&mut self) -> Option<Result<ReadPair>> {
        match self {
            Self::Fastq(it) => it.next(),
            Self::Bam(it) => it.next(),
        }
    }
}

const BUF_SIZE: usize = 4096 * 4;

/// Track the number of reads read from a FASTQ file.
/// Provides a helper method for getting an accurate line number for a specific
/// part of the read.
#[derive(Default, Clone, Copy)]
pub(crate) struct RecordCount(usize);

impl RecordCount {
    /// Return a line number, starting from 1, pointing to the specified part
    /// of the read.
    ///
    /// Note: since this type stores a count of "the number of records read",
    /// the appropriate line number for the current state will be one less than
    /// the current count - if we've read one read, then any reporting about
    /// the last read read should be for "record 0".
    pub(crate) fn line_number(&self, which: Option<ReadPart>) -> usize {
        let record_index = self.0.saturating_sub(1);
        let header_line = (record_index * 4) + 1;
        header_line
            + match which {
                None => 0,
                Some(ReadPart::Seq) => 1,
                Some(ReadPart::Qual) => 3,
            }
    }

    /// Increment the record count.
    fn increment(&mut self) {
        self.0 += 1;
    }
}

struct ReadPairIterSet {
    pub iters: [Option<RecordRefIter<Box<dyn BufRead + Send>>>; 4],
    pub paths: [Option<UniversalPath>; 4],
    pub records_read: [RecordCount; 4],
}

/// Read sequencing data from a parallel set of FASTQ files.
/// Illumina sequencers typically emit a parallel set of FASTQ files, with one file
/// for each read component taken by the sequencer. Up to 4 reads are possible (R1, R2, I1, and I2).
/// The reader supports any combination of R1/R2/I1/I2 read files,
/// as well as an interleaved R1/R2 file. Supports plain, gzip, lz4, or zstd compressed
/// FASTQ files, which will be detected based on the filename extension.
pub struct FastqReadPairIter {
    // Each input file can interleave up to 2 -- declare those here
    r1_interleaved: bool,
    buffer: BytesMut,
    sampler: RecordSampler,
    storage: ReadPairStorage,
    iters: Box<ReadPairIterSet>,
    is_single_ended: bool,
    /// Keep or discard read IDs; read IDs will still be checked for concurrence.
    header_handling: ReadHeader,
    /// Set once iteration has returned an error or reached the end; all later
    /// calls to `next` return `None`.
    done: bool,
}

impl FastqReadPairIter {
    /// Open a FASTQ stream that is uncompressed or gzip, lz4, or zstd compressed.
    /// The extension of the file is ignored & the filetype is determined by looking
    /// for magic bytes at the start of the stream. `path` names the source of
    /// `source`, and is used for error reporting and for BGZF detection.
    ///
    /// `source` is only ever read forwards; it need not be seekable.
    ///
    /// If bgzf is detected and allowed_bgzf_threads is Some(N), use N worker
    /// threads for decompression.
    fn open_fastq_from_reader(
        path: &UniversalPath,
        mut source: Box<dyn Read + Send>,
        allowed_bgzf_threads: Option<usize>,
    ) -> Result<Box<dyn BufRead + Send>> {
        let mut buf = [0u8; 4];
        source.read_exact(&mut buf[..]).fastq_err(path, 0)?;
        // Replay the sniffed magic bytes in front of the rest of the stream.
        let file = Cursor::new(buf).chain(source);

        let reader: Box<dyn BufRead + Send> = if buf[0..2] == [0x1F, 0x8B] {
            if let Some(n_workers) = allowed_bgzf_threads
                && is_bgzf(path).fastq_err(path, 0)?
            {
                let _ = rayon::ThreadPoolBuilder::new()
                    .num_threads(n_workers)
                    .build_global();
                Box::new(BufReader::with_capacity(
                    GZ_BUF_SIZE,
                    noodles_bgzf::io::MultithreadedReader::new(file),
                ))
            } else {
                Box::new(BufReader::with_capacity(
                    GZ_BUF_SIZE,
                    flate2::read::MultiGzDecoder::new(file),
                ))
            }
        } else if buf[0..4] == [0x04, 0x22, 0x4D, 0x18] {
            Box::new(BufReader::with_capacity(
                GZ_BUF_SIZE,
                lz4::Decoder::new(file).fastq_err(path, 0)?,
            ))
        } else if buf[0..4] == [0x28, 0xB5, 0x2F, 0xFD] {
            Box::new(BufReader::with_capacity(
                GZ_BUF_SIZE,
                zstd::Decoder::new(file).fastq_err(path, 0)?,
            ))
        } else if buf[0] == b'@' {
            Box::new(BufReader::with_capacity(32 * 1024, file))
        } else {
            bail!(
                "FASTQ file does not appear to be valid. Input FASTQ file must be gzip, lz4, or \
                 zstd compressed, or must begin with the '@' symbol: {path:?}",
            );
        };
        Ok(reader)
    }

    /// Open a (possibly gzip, lz4, or zstd compressed) FASTQ file & read some records
    /// to confirm that the format looks good.
    fn open_fastq_confirm_fmt(
        p: &UniversalPath,
        allowed_bgzf_threads: Option<usize>,
    ) -> Result<Box<dyn BufRead + Send>> {
        let stream = p.open_stream().open_err(p)?;
        // Record everything the validation pass consumes, so that those bytes
        // can be replayed to the real reader instead of re-reading the file
        // from the start. Re-opening the path would be less performant (for a
        // local file, it would share the i/o cache less effectively and make
        // more round trips to the underlying filesystem; for a remote one, it
        // would be a second full network fetch) and also technically
        // incorrect, since the object at that path could have changed.
        //
        // Note: always use allowed_bgzf_threads=None for the validation pass. Its
        // reader shares the underlying reader with this tee, so it must be fully
        // dropped before the remaining stream is handed to the real reader; bgzf
        // worker threads would keep it alive past that point.
        let tee = TeeReader::new(stream);
        {
            let reader = Self::open_fastq_from_reader(p, Box::new(tee.clone()), None)?;
            let parser = fastq::Parser::new(reader);

            // make sure we can successfully read some records
            // try and give a useful message if we can't
            let mut iter = parser.ref_iter();

            for rec in 0..10 {
                iter.advance().fastq_err(p, rec * 4)?;
                let rec = iter.get();
                if rec.is_none() {
                    break;
                }
            }
        }

        // replay the bytes the validation pass consumed, so the real reader sees
        // the whole file
        let (consumed, rest) = tee
            .into_parts()
            .expect("the FASTQ validation reader outlived the validation pass");
        Self::open_fastq_from_reader(
            p,
            Box::new(Cursor::new(consumed).chain(rest)),
            allowed_bgzf_threads,
        )
    }

    fn is_single_ended(
        r1: Option<&UniversalPath>,
        r2: Option<&UniversalPath>,
        r1_interleaved: bool,
    ) -> Result<bool> {
        if !r1_interleaved {
            // We only allow parsing single ended RA files
            Ok(r2.is_none())
        } else if let Some(p) = r1 {
            let rdr = Self::open_fastq_confirm_fmt(p, None)?;
            let parser = fastq::Parser::new(rdr);
            let mut r1_iter = parser.ref_iter();
            r1_iter
                .advance()
                .with_context(|| format_error("Reading first read", p, 0))?;
            let first_read_header = r1_iter.get().and_then(|x| {
                x.head()
                    .split(|&x| matches!(x, b' ' | b'/'))
                    .next()
                    .map(Vec::from)
            });
            r1_iter
                .advance()
                .with_context(|| format_error("Reading second read", p, 4))?;
            let second_read_header = r1_iter.get().and_then(|x| {
                x.head()
                    .split(|&x| matches!(x, b' ' | b'/'))
                    .next()
                    .map(Vec::from)
            });
            Ok(first_read_header != second_read_header)
        } else {
            Ok(false)
        }
    }

    /// Open a `ReadPairIter` given of FASTQ files.
    /// For interleaved R1/R2 files, set `r2 = None`, and set
    /// `r1_interleaved = true`.
    #[expect(clippy::too_many_arguments)]
    pub(crate) fn new(
        r1: Option<UniversalPath>,
        r2: Option<UniversalPath>,
        i1: Option<UniversalPath>,
        i2: Option<UniversalPath>,
        r1_interleaved: bool,
        header_handling: ReadHeader,
        buffer_size: Option<usize>,
        allowed_bgzf_threads: Option<usize>,
    ) -> Result<FastqReadPairIter> {
        let is_single_ended = Self::is_single_ended(r1.as_ref(), r2.as_ref(), r1_interleaved)?;
        let paths = [r1, r2, i1, i2];

        let mut iters = [None, None, None, None];

        for (idx, r) in paths.iter().enumerate() {
            if let Some(p) = r {
                let rdr = Self::open_fastq_confirm_fmt(p, allowed_bgzf_threads)?;
                let parser = if let Some(buf_size) = buffer_size {
                    fastq::Parser::with_buf_size(rdr, buf_size)
                } else {
                    fastq::Parser::new(rdr)
                };
                iters[idx] = Some(parser.ref_iter());
            }
        }

        let buffer = BytesMut::with_capacity(BUF_SIZE);

        Ok(FastqReadPairIter {
            r1_interleaved,
            buffer,
            sampler: RecordSampler::default(),
            storage: ReadPairStorage::default(),
            iters: Box::new(ReadPairIterSet {
                paths,
                iters,
                records_read: [RecordCount::default(); 4],
            }),
            is_single_ended,
            header_handling,
            done: false,
        })
    }

    /// Set the storage strategy.
    pub fn storage(mut self, storage: ReadPairStorage) -> Self {
        self.storage = storage;
        self
    }

    /// Set the random seed for subsampling.
    pub fn seed(mut self, seed: u64) -> Self {
        self.sampler = self.sampler.with_seed(seed);
        self
    }

    /// Return whether this is single-ended (no R2).
    pub fn get_is_single_ended(&self) -> bool {
        self.is_single_ended
    }

    /// Set the subsampling rate.
    pub fn subsample_rate(mut self, subsample_rate: f64) -> Self {
        self.sampler = self.sampler.with_rate(subsample_rate);
        self
    }

    fn get_next(&mut self) -> Result<Option<ReadPair>> {
        // Recycle the buffer if it's almost full.
        if self.buffer.remaining_mut() < 512 {
            self.buffer = BytesMut::with_capacity(BUF_SIZE);
        }
        assert!(self.buffer.is_empty());

        // need these local reference to avoid borrow checker problem
        let iters = &mut *self.iters;
        let paths = &iters.paths;
        let rec_num = &mut iters.records_read;
        let iters = &mut iters.iters;

        let mut rp = MutReadPair::empty(&mut self.buffer).storage(self.storage);

        loop {
            // If we're subsampling, decide whether or not we'll be skipping
            // this record.
            let sample = self.sampler.should_keep();

            // Track which reader was the first to finish.
            let mut iter_ended = [false; 4];

            for (idx, iter_opt) in iters.iter_mut().enumerate() {
                let Some(ref mut iter) = *iter_opt else {
                    continue;
                };
                rec_num[idx].increment();
                iter.advance()
                    .fastq_err(paths[idx].as_ref().unwrap(), rec_num[idx].line_number(None))?;

                let current_read_record = {
                    let record = iter.get();

                    // Check for non-ACGTN characters
                    if let Some(ref rec) = record {
                        ensure!(
                            Record::validate_dnan(rec),
                            format_error(
                                "FASTQ contains sequence base with character other than [ACGTN].",
                                paths[idx].as_ref().unwrap(),
                                rec_num[idx].line_number(Some(ReadPart::Seq)),
                            )
                        );
                        if sample {
                            let which = WhichRead::read_types()[idx];
                            rp.push_read(rec, which)
                                .map_err(|err| err.augment_id_mismatch(rec_num, paths))?;
                        }
                    } else {
                        // track which reader finished
                        iter_ended[idx] = true;
                    }

                    record
                };

                // If R1 is interleaved, read another entry
                // and store it as R2
                if idx == 0 && self.r1_interleaved && !iter_ended[idx] {
                    if !self.is_single_ended {
                        rec_num[idx].increment();
                        iter.advance().fastq_err(
                            paths[idx].as_ref().unwrap(),
                            rec_num[idx].line_number(None),
                        )?;
                        let record = iter.get();

                        // Check for non-ACGTN characters
                        if let Some(rec) = &record {
                            ensure!(
                                Record::validate_dnan(rec),
                                format_error(
                                    "FASTQ contains sequence base with character other than [ACGTN].",
                                    paths[idx].as_ref().unwrap(),
                                    rec_num[idx].line_number(Some(ReadPart::Seq)),
                                )
                            );

                            if sample {
                                let which = WhichRead::read_types()[idx + 1];
                                rp.push_read(rec, which)
                                    .map_err(|err| err.augment_id_mismatch(rec_num, paths))?;
                            }
                        } else {
                            // We should only hit this if the FASTQ has an odd number of records.
                            bail!(format_error(
                                "Input FASTQ file was input as interleaved R1 and R2, \
                                     but contains an odd number of records",
                                paths[idx].as_ref().unwrap(),
                                rec_num[idx].line_number(None),
                            ));
                        }
                    } else if let Some(current_read_record) = current_read_record
                        && sample
                    {
                        let fake_r2_read = OwnedRecord {
                            head: current_read_record.head().to_owned(),
                            sep: None,
                            seq: vec![],
                            qual: vec![],
                        };
                        rp.push_read(&fake_r2_read, WhichRead::R2)
                            .map_err(|err| err.augment_id_mismatch(rec_num, paths))?;
                    }
                }
            }

            // At least one of the readers got to the end -- make sure they all did.
            if let Some((ended_index, _)) = iter_ended.iter().find_position(|&&x| x) {
                // Are there any incomplete iterators?
                let all_complete =
                    zip_eq(iter_ended, paths).all(|(ended, path)| ended || path.is_none());
                ensure!(
                    all_complete,
                    format_error(
                        "Input FASTQ file ended prematurely",
                        paths[ended_index].as_ref().unwrap(),
                        rec_num[ended_index].line_number(None),
                    )
                );
                return Ok(None);
            }

            if sample {
                return Ok(Some(rp.freeze(self.header_handling)));
            }
        }
    }
}

impl Iterator for FastqReadPairIter {
    type Item = Result<ReadPair>;

    /// Iterate over ReadPair objects.
    ///
    /// The iterator is fused: after the first error or the end of input, every
    /// later call returns `None`. An error can occur partway through assembling
    /// a read pair, which leaves the per-file parsers desynchronized, so no
    /// further records can be paired reliably.
    fn next(&mut self) -> Option<Result<ReadPair>> {
        if self.done {
            return None;
        }
        let result = self.get_next();
        if !matches!(result, Ok(Some(_))) {
            self.done = true;
        }
        result.transpose()
    }
}

impl std::iter::FusedIterator for FastqReadPairIter {}

#[cfg(test)]
mod test_read_pair_iter {
    use super::*;

    #[test]
    fn an_open_error_shows_the_quoted_path_and_the_os_error_once() {
        let dir = tempfile::TempDir::new().unwrap();
        let path = UniversalPath::from(dir.path().join("absent_R1_001.fastq.gz"));
        let err = path
            .open_stream()
            .open_err(&path)
            .err()
            .unwrap()
            .to_string();
        let quoted = format!("{path:?}");
        assert!(
            err.contains(&format!(
                "Error opening FASTQ file: {quoted}: No such file or directory (os error 2)."
            )),
            "{err}"
        );
        assert_eq!(err.matches(&quoted).count(), 1, "{err}");
    }
    use file_diff::diff_files;
    use std::fs::File;
    use std::io::Write;
    use std::path::PathBuf;

    fn read_pair_iter(
        r1: Option<&str>,
        r2: Option<&str>,
        i1: Option<&str>,
        i2: Option<&str>,
        interleaved: bool,
    ) -> Result<FastqReadPairIter> {
        FastqReadPairIter::new(
            r1.map(PathBuf::from).map(UniversalPath::from),
            r2.map(PathBuf::from).map(UniversalPath::from),
            i1.map(PathBuf::from).map(UniversalPath::from),
            i2.map(PathBuf::from).map(UniversalPath::from),
            interleaved,
            ReadHeader::KeepId,
            None,
            None,
        )
    }

    // Verify that we can parse and write to the identical FASTQ.
    // Verify that we can parse and write to the identical FASTQ. Note that this
    // test works because we have removed the non-ID read metadata from good-RA.fastq
    #[test]
    fn test_round_trip() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/good-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();
        let res: Result<Vec<ReadPair>> = it.collect();
        let res = res.unwrap();

        {
            {
                let mut output = File::create("tests/fastq_round_trip.fastq").unwrap();
                for rec in res {
                    rec.write_fastq(WhichRead::R1, &mut output).unwrap();
                    rec.write_fastq(WhichRead::R2, &mut output).unwrap();
                }
                output.flush().unwrap();
            }

            let mut output = File::open("tests/fastq_round_trip.fastq").unwrap();
            let mut input = File::open("tests/read_pair_iter/good-RA.fastq").unwrap();
            assert!(diff_files(&mut input, &mut output));
        }

        std::fs::remove_file("tests/fastq_round_trip.fastq").unwrap();
    }

    #[test]
    fn test_correct() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/good-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        assert!(!it.get_is_single_ended());

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_ok());
        assert_eq!(res.unwrap().len(), 8);
    }

    #[test]
    fn test_single_ended_correct() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA-single-end.fastq"),
            None,
            None,
            None,
            true,
        )
        .unwrap();

        assert!(it.get_is_single_ended());

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_ok());
        println!("{res:#?}");
        assert_eq!(res.unwrap().len(), 8);
    }

    /// The same FASTQ set read entirely through `object_store`, via `file://`
    /// URLs `UniversalPath` classifies as remote -- the same code path an
    /// `s3://` input takes, without needing a bucket.
    #[test]
    fn test_remote_round_trip() {
        use crate::filenames::test_util::file_url;

        let it = FastqReadPairIter::new(
            Some(file_url("tests/read_pair_iter/good-RA.fastq")),
            None,
            Some(file_url("tests/read_pair_iter/good-I1.fastq")),
            Some(file_url("tests/read_pair_iter/good-I2.fastq")),
            true,
            ReadHeader::KeepId,
            None,
            None,
        )
        .unwrap();

        assert!(!it.get_is_single_ended());
        let res: Result<Vec<ReadPair>> = it.collect();
        assert_eq!(res.unwrap().len(), 8);
    }

    /// BGZF and plain-gzip inputs read remotely, exercising `is_bgzf`'s own
    /// fresh `open_stream()` and the multithreaded bgzf reader over a remote
    /// source.
    #[test]
    fn test_remote_bgzf_and_gzip() {
        use crate::filenames::test_util::file_url;

        for r1 in [
            "tests/read_pair_iter/good-gzipped-RA.fastq.gz",
            "tests/read_pair_iter/not-gzipped-RA.fastq.gz",
        ] {
            let it = FastqReadPairIter::new(
                Some(file_url(r1)),
                None,
                Some(file_url("tests/read_pair_iter/good-I1.fastq")),
                Some(file_url("tests/read_pair_iter/good-I2.fastq")),
                true,
                ReadHeader::KeepId,
                None,
                Some(2),
            )
            .unwrap();
            let res: Result<Vec<ReadPair>> = it.collect();
            assert!(res.is_ok(), "{r1}: {res:?}");
        }
    }

    #[test]
    fn test_mgi() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/slash1.fastq"),
            Some("tests/read_pair_iter/slash2.fastq"),
            None,
            None,
            false,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_ok());
        assert_eq!(res.unwrap().len(), 6);
    }

    #[test]
    fn test_csi_1376() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/csi-1376-R1.fastq"),
            Some("tests/read_pair_iter/csi-1376-R2.fastq"),
            None,
            None,
            false,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        println!("res: {res:?}");
        assert!(res.is_ok());
        assert_eq!(res.unwrap().len(), 3);
    }

    #[test]
    fn test_not_gzipped() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/not-gzipped-RA.fastq.gz"),
            None,
            Some("tests/read_pair_iter/good-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_ok());
    }

    #[test]
    fn test_gzipped() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-gzipped-RA.fastq.gz"),
            None,
            Some("tests/read_pair_iter/good-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_ok());
    }

    #[test]
    fn test_lz4() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-lz4-RA.fastq.lz4"),
            None,
            Some("tests/read_pair_iter/good-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_ok());
    }

    #[test]
    fn test_zstd() {
        assert!(
            read_pair_iter(
                Some("tests/read_pair_iter/good-zstd-RA.fastq.zst"),
                None,
                None,
                None,
                true,
            )
            .unwrap()
            .all(|x| x.is_ok())
        );
    }

    #[test]
    fn test_missing_pair() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/short-RA.fastq"),
            None,
            Some("tests/read_pair_iter/good-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_err());
    }

    #[test]
    fn test_missing_single_end() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/imbalanced-RA.fastq"),
            None,
            Some("tests/read_pair_iter/good-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_err());
    }

    #[test]
    fn test_short_i1() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/short-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_err());
    }

    #[test]
    fn test_next_after_error_returns_none() {
        let mut it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/short-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let mut n_ok = 0;
        let err = loop {
            match it.next() {
                Some(Ok(_)) => n_ok += 1,
                Some(Err(e)) => break e,
                None => panic!("expected an error before the end of input"),
            }
        };
        assert_eq!(n_ok, 7);
        assert!(format!("{err:#}").contains("ended prematurely"));
        assert!(it.next().is_none());
        assert!(it.next().is_none());
    }

    #[test]
    fn test_background_error_propagates() {
        use crate::background_iterator::BackgroundIteratorExt;

        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/short-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        // The batch size exceeds the record count, so the error is buffered
        // mid-batch and the worker keeps pulling after it.
        let res: Result<Vec<ReadPair>> = it.background(64).flatten().collect();
        let err = res.unwrap_err();
        assert!(format!("{err:#}").contains("ended prematurely"));
    }

    #[test]
    fn test_truncated_gzip_r2() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use tempfile::NamedTempFile;

        const N_RECORDS: usize = 10_000;
        const READ_LEN: usize = 100;
        // Pseudo-random bases keep the data from compressing to a tiny stream.
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next_base = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize]
        };
        let mut r1 = Vec::new();
        let mut r2 = Vec::new();
        for i in 0..N_RECORDS {
            for out in [&mut r1, &mut r2] {
                let seq: Vec<u8> = (0..READ_LEN).map(|_| next_base()).collect();
                writeln!(out, "@read{i}").unwrap();
                out.extend_from_slice(&seq);
                writeln!(out, "\n+\n{}", "I".repeat(READ_LEN)).unwrap();
            }
        }

        let r1_file = NamedTempFile::new().unwrap();
        std::fs::write(r1_file.path(), &r1).unwrap();

        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(&r2).unwrap();
        let r2_gz = encoder.finish().unwrap();
        let r2_file = NamedTempFile::new().unwrap();
        std::fs::write(r2_file.path(), &r2_gz[..r2_gz.len() / 2]).unwrap();

        let mut it = read_pair_iter(
            Some(r1_file.path().to_str().unwrap()),
            Some(r2_file.path().to_str().unwrap()),
            None,
            None,
            false,
        )
        .unwrap();

        let mut n_ok = 0;
        loop {
            match it.next() {
                Some(Ok(_)) => n_ok += 1,
                Some(Err(_)) => break,
                None => panic!("expected an error from the truncated R2 file"),
            }
        }
        assert!(n_ok > 0 && n_ok < N_RECORDS);
        assert!(it.next().is_none());
        assert!(it.next().is_none());
    }

    #[test]
    fn test_bad_char_i1() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/bad-char-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_err());
    }

    #[test]
    fn test_short_i2() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/good-I1.fastq"),
            Some("tests/read_pair_iter/short-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_err());
    }

    #[test]
    fn test_mismatched_header() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/bad-header-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        )
        .unwrap();

        let res: Result<Vec<ReadPair>> = it.collect();
        assert!(res.is_err());
    }

    #[test]
    fn test_mismatched_fastq_error() {
        let it = read_pair_iter(
            Some("tests/read_pair_iter/good-RA.fastq"),
            None,
            Some("tests/read_pair_iter/bad-format-I1.fastq"),
            Some("tests/read_pair_iter/good-I2.fastq"),
            true,
        );

        // this error gets caught in the opening pre-check
        assert!(it.is_err());
    }

    #[cfg(target_os = "linux")]
    fn get_rss_pages() -> u64 {
        std::fs::read_to_string("/proc/self/statm")
            .unwrap()
            .split_ascii_whitespace()
            .nth(1)
            .unwrap()
            .parse::<u64>()
            .unwrap()
    }

    #[cfg(target_os = "linux")]
    fn test_mem_single(every: usize, storage: ReadPairStorage) -> Result<u64> {
        let iter = read_pair_iter(
            Some("tests/read_pair_iter/vdj_micro_50k.fastq"),
            None,
            None,
            None,
            true,
        )
        .unwrap()
        .storage(storage)
        .step_by(every);
        let rss_before = get_rss_pages();
        let rp: Vec<ReadPair> = iter.try_collect()?;
        let rss_after = get_rss_pages();
        let elements = rp.len();
        drop(rp);
        let rss_after_drop = get_rss_pages();

        // BUG: This test is incorrect.  Process RSS usage will generally not go
        // down after a deallocation, because most malloc implementations
        // will hang on to recently-freed memory for a little while in case
        // it can be reused for subsequent allications.  So rss_used, measured
        // this way, will almost always show 0.
        let rss_used = rss_after.saturating_sub(rss_after_drop);

        let ps = rustix::param::page_size() as u64;
        println!(
            "{:<10} {:<10} {:<12} {:<12} {:<12} {:<12}",
            every,
            elements,
            ps * rss_before / 1024,
            ps * rss_after / 1024,
            ps * rss_used / 1024,
            ps * rss_after_drop / 1024
        );
        Ok(ps * rss_used)
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn test_mem_usage() {
        println!(
            "{:10} {:10} {:12} {:12} {:12} {:12}",
            "Every", "Elements", "Before(kB)", "After(kB)", "Diff(kB)", "Drop(kB)"
        );
        let every = 4;
        let used_rss = test_mem_single(every, ReadPairStorage::PerReadAllocation).unwrap();
        // let used_rss = test_mem_single(every, ReadPairStorage::SharedBuffer).unwrap(); // This fails

        // 50k lines = 6250 reads,
        // With approx 1kB per read the total memory should be ~ 6.25MB / every
        let max_used_rss = 7 * 1024 * 1024 / (every as u64);
        assert!(
            used_rss <= max_used_rss,
            "Used {used_rss} kB whereas max is {max_used_rss}"
        );
    }

    #[test]
    fn test_bgzf_detection_positive() {
        use noodles_bgzf as bgzf;
        use std::io::Write as _;
        use tempfile::NamedTempFile;

        let tmp = NamedTempFile::new().unwrap();
        let path = tmp.path().to_path_buf();
        {
            let mut writer = bgzf::io::Writer::new(File::create(&path).unwrap());
            writer.write_all(b"ACGT").unwrap();
        }
        let _ = tmp; // keep alive so the path isn't deleted
        assert!(is_bgzf(&UniversalPath::from(path)).unwrap());
    }

    /// A FASTQ shorter than the four magic bytes is rejected as an I/O error.
    #[test]
    fn test_shorter_than_magic_bytes() {
        use tempfile::NamedTempFile;

        for contents in [b"".as_slice(), b"@".as_slice(), b"@a\n".as_slice()] {
            let mut tmp = NamedTempFile::new().unwrap();
            tmp.write_all(contents).unwrap();
            tmp.flush().unwrap();

            let err = read_pair_iter(Some(tmp.path().to_str().unwrap()), None, None, None, false)
                .err()
                .unwrap_or_else(|| panic!("expected an error for {contents:?}"));
            assert!(
                err.to_string().contains("IO error in FASTQ file"),
                "unexpected error for {contents:?}: {err}"
            );
        }
    }

    /// Write `data` as BGZF and return the file, kept alive by the caller.
    fn write_bgzf(data: &[u8]) -> tempfile::NamedTempFile {
        use noodles_bgzf as bgzf;
        use std::io::Write as _;

        let tmp = tempfile::NamedTempFile::new().unwrap();
        {
            let mut writer = bgzf::io::Writer::new(File::create(tmp.path()).unwrap());
            writer.write_all(data).unwrap();
        }
        tmp
    }

    /// Pseudo-random, poorly compressible bytes, so that BGZF blocks fill up.
    fn incompressible(len: usize) -> Vec<u8> {
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        (0..len)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                (state >> 33) as u8
            })
            .collect()
    }

    /// Every member header past the first is only reachable if the skip between
    /// members lands exactly on the next member boundary.
    #[test]
    fn test_bgzf_detection_many_members() {
        let tmp = write_bgzf(&incompressible(512 * 1024));
        assert!(is_bgzf(&UniversalPath::from(tmp.path())).unwrap());
    }

    /// A file truncated in the middle of a member's payload runs out of data
    /// part way through the skip to the next member.
    #[test]
    fn test_bgzf_detection_truncated_member() {
        let payload = incompressible(512 * 1024);
        let full_len = std::fs::metadata(write_bgzf(&payload).path())
            .unwrap()
            .len();
        assert!(full_len > 3 * 64 * 1024, "expected a multi-block BGZF file");

        // Truncate part way into the first member, and into a later one.
        for truncate_to in [1024, 70_000, full_len / 2, full_len - 1] {
            let tmp = write_bgzf(&payload);
            File::options()
                .write(true)
                .open(tmp.path())
                .unwrap()
                .set_len(truncate_to)
                .unwrap();
            assert!(
                is_bgzf(&UniversalPath::from(tmp.path())).unwrap(),
                "truncated to {truncate_to} bytes"
            );
        }
    }

    /// The bytes the validation pass consumes are replayed to the real reader
    /// exactly, for every supported compression format.
    #[test]
    fn test_validation_replay_is_byte_identical() {
        for path in [
            "tests/read_pair_iter/good-RA.fastq",
            "tests/read_pair_iter/good-gzipped-RA.fastq.gz",
            "tests/read_pair_iter/good-lz4-RA.fastq.lz4",
            "tests/read_pair_iter/good-zstd-RA.fastq.zst",
        ] {
            let p = UniversalPath::from(path);

            let mut direct = Vec::new();
            FastqReadPairIter::open_fastq_from_reader(&p, p.open_stream().unwrap(), None)
                .unwrap()
                .read_to_end(&mut direct)
                .unwrap();
            assert!(!direct.is_empty(), "{path}");

            let mut validated = Vec::new();
            FastqReadPairIter::open_fastq_confirm_fmt(&p, None)
                .unwrap()
                .read_to_end(&mut validated)
                .unwrap();

            assert_eq!(direct, validated, "{path}");
        }
    }

    #[test]
    fn test_bgzf_detection_negative() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use std::io::Write as _;
        use tempfile::NamedTempFile;

        let tmp = NamedTempFile::new().unwrap();
        let path = tmp.path().to_path_buf();
        {
            let mut encoder = GzEncoder::new(File::create(&path).unwrap(), Compression::default());
            encoder.write_all(b"ACGT").unwrap();
            encoder.finish().unwrap();
        }
        let _ = tmp; // keep alive so the path isn't deleted
        assert!(!is_bgzf(&UniversalPath::from(path)).unwrap());
    }
}
