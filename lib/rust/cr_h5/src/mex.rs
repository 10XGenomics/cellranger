//! Writer for the gzip-compressed body of a Matrix Market (MEX) file.

use anyhow::{Result, ensure};
use flate2::write::GzEncoder;
use flate2::{Compression, Crc};
use itertools::zip_eq;
use std::fmt::Display;
use std::fs::File;
use std::io::{Seek, SeekFrom, Write};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

#[expect(missing_docs)]
mod filetypes {
    use martian_derive::martian_filetype;
    use serde::{Deserialize, Serialize};
    martian_filetype!(MexMatrixFile, "mtx.gz");
}
pub use filetypes::MexMatrixFile;

/// The approximate number of bytes of text compressed as one gzip member.
const BLOCK_BYTES: usize = 24 << 20;

/// Compress `text` into a single gzip member. Concatenated gzip members decompress to the
/// concatenation of their contents.
pub fn gzip_member(text: &[u8], level: u32) -> Result<Vec<u8>> {
    let mut encoder = GzEncoder::new(Vec::new(), Compression::new(level));
    encoder.write_all(text)?;
    Ok(encoder.finish()?)
}

/// The size in bytes of the gzip member that holds the header of a matrix that is written by
/// `MexWriter::create_with_deferred_header`.
const HEADER_MEMBER_BYTES: usize = 512;

/// Return a gzip member of exactly `HEADER_MEMBER_BYTES` bytes whose content is `header`.
/// The header is stored without compression, and the extra field of the gzip header is padded to
/// fill the member, so that the member can be written over a placeholder of a fixed size.
fn padded_header_member(header: &[u8]) -> Result<Vec<u8>> {
    // The fixed fields: 10 bytes of gzip header, 2 bytes of extra field length, 5 bytes of stored
    // block header and 8 bytes of trailer. The extra field is one subfield with a 4 byte header.
    const FIXED_BYTES: usize = 25;
    const SUBFIELD_HEADER_BYTES: usize = 4;
    ensure!(
        FIXED_BYTES + SUBFIELD_HEADER_BYTES + header.len() <= HEADER_MEMBER_BYTES,
        "The MEX header of {} bytes is too long",
        header.len()
    );
    let extra_len = HEADER_MEMBER_BYTES - FIXED_BYTES - header.len();
    let subfield_len = u16::try_from(extra_len - SUBFIELD_HEADER_BYTES)?;
    let header_len = u16::try_from(header.len())?;

    let mut crc = Crc::new();
    crc.update(header);
    let member = [
        // Magic, deflate, the extra field flag, no modification time, no extra flags, unknown OS.
        &[0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 255][..],
        &u16::try_from(extra_len)?.to_le_bytes(),
        b"pd",
        &subfield_len.to_le_bytes(),
        &vec![0; usize::from(subfield_len)],
        // A final stored block.
        &[1],
        &header_len.to_le_bytes(),
        &(!header_len).to_le_bytes(),
        header,
        &crc.sum().to_le_bytes(),
        &u32::from(header_len).to_le_bytes(),
    ]
    .concat();
    assert_eq!(member.len(), HEADER_MEMBER_BYTES);
    Ok(member)
}

/// Return `[f(0), f(1), ..., f(count - 1)]`, computed on up to `num_threads` threads.
fn parallel_map<T: Send>(
    count: usize,
    num_threads: usize,
    f: impl Fn(usize) -> Result<T> + Sync,
) -> Result<Vec<T>> {
    let num_threads = num_threads.min(count);
    if num_threads <= 1 {
        return (0..count).map(f).collect();
    }
    let next = AtomicUsize::new(0);
    let results: Vec<Mutex<Option<Result<T>>>> = (0..count).map(|_| Mutex::new(None)).collect();
    std::thread::scope(|scope| {
        for _ in 0..num_threads {
            scope.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= count {
                        break;
                    }
                    *results[i].lock().unwrap() = Some(f(i));
                }
            });
        }
    });
    results
        .into_iter()
        .map(|result| result.into_inner().unwrap().unwrap())
        .collect()
}

/// Compress each block into its own gzip member using up to `num_threads` threads.
/// Return the members in the order of the blocks.
fn gzip_members(blocks: &[Vec<u8>], level: u32, num_threads: usize) -> Result<Vec<Vec<u8>>> {
    parallel_map(blocks.len(), num_threads, |i| {
        gzip_member(&blocks[i], level)
    })
}

/// The approximate number of nonzero entries formatted and compressed as one gzip member by
/// `write_csc_gz`.
const ENTRIES_PER_BLOCK: usize = 1 << 21;

/// Return the column ranges `[start, end)` that partition the matrix into blocks of roughly
/// `entries_per_block` nonzero entries. A single column is never split.
fn column_blocks(indptr: &[usize], entries_per_block: usize) -> Vec<(usize, usize)> {
    let num_cols = indptr.len() - 1;
    let mut blocks = Vec::new();
    let mut start = 0;
    while start < num_cols {
        let target = indptr[start] + entries_per_block;
        let end = (start + 1 + indptr[start + 1..].partition_point(|&p| p < target)).min(num_cols);
        blocks.push((start, end));
        start = end;
    }
    blocks
}

/// Format the entries of columns `[start, end)` as `row col value\n` lines with 1-based
/// coordinates and compress them into a single gzip member.
fn compress_columns<I, D>(
    indptr: &[usize],
    indices: &[I],
    data: &[D],
    (start, end): (usize, usize),
    level: u32,
) -> Result<Vec<u8>>
where
    I: Copy + Into<i64>,
    D: Display,
{
    // Roughly 12 bytes of text per entry.
    let mut text = Vec::with_capacity((indptr[end] - indptr[start]) * 12);
    for col in start..end {
        let col1 = col + 1;
        let (lo, hi) = (indptr[col], indptr[col + 1]);
        for (&row, value) in zip_eq(&indices[lo..hi], &data[lo..hi]) {
            writeln!(text, "{} {col1} {value}", row.into() + 1)?;
        }
    }
    gzip_member(&text, level)
}

/// Write `header` followed by the entries of a CSC matrix to `file` as concatenated gzip members.
/// The decompressed content is `header` followed by one `row col value` line per entry, in
/// column-major order, with 1-based row and column.
/// `indptr`: the offset of each column in `indices` and `data`, which must be non-decreasing.
/// `num_threads`: the number of threads that format and compress blocks of columns.
pub fn write_csc_gz<I, D>(
    file: &MexMatrixFile,
    header: &[u8],
    indptr: &[i64],
    indices: &[I],
    data: &[D],
    level: u32,
    num_threads: usize,
) -> Result<()>
where
    I: Copy + Into<i64> + Sync,
    D: Display + Sync,
{
    write_csc_gz_with_block_size(
        file,
        header,
        indptr,
        indices,
        data,
        level,
        num_threads,
        ENTRIES_PER_BLOCK,
    )
}

/// Write a CSC matrix like `write_csc_gz`, formatting and compressing about
/// `entries_per_block` entries per gzip member.
#[expect(clippy::too_many_arguments)]
fn write_csc_gz_with_block_size<I, D>(
    file: &MexMatrixFile,
    header: &[u8],
    indptr: &[i64],
    indices: &[I],
    data: &[D],
    level: u32,
    num_threads: usize,
    entries_per_block: usize,
) -> Result<()>
where
    I: Copy + Into<i64> + Sync,
    D: Display + Sync,
{
    let indptr: Vec<usize> = indptr
        .iter()
        .map(|&offset| usize::try_from(offset).unwrap())
        .collect();

    let mut out = File::create(file)?;
    out.write_all(&gzip_member(header, level)?)?;
    let blocks = column_blocks(&indptr, entries_per_block);
    // Bound the memory held in compressed-but-unwritten blocks.
    for batch in blocks.chunks(num_threads * 4) {
        let members = parallel_map(batch.len(), num_threads, |i| {
            compress_columns(&indptr, indices, data, batch[i], level)
        })?;
        for member in members {
            out.write_all(&member)?;
        }
    }
    out.flush()?;
    Ok(())
}

/// Write a MEX matrix: a header followed by one `row col value` line per nonzero entry.
/// Entries are formatted into blocks of text, and each block is compressed as an independent
/// gzip member on up to `num_threads` threads. The decompressed content is the header followed by
/// the lines in the order that they were pushed.
pub struct MexWriter {
    out: File,
    level: u32,
    num_threads: usize,
    /// The block of text being filled.
    text: Vec<u8>,
    /// Full blocks of text awaiting compression.
    blocks: Vec<Vec<u8>>,
}

impl MexWriter {
    /// Create `file`, whose decompressed content begins with `header`.
    pub fn create(
        file: &MexMatrixFile,
        header: &[u8],
        level: u32,
        num_threads: usize,
    ) -> Result<Self> {
        let mut text = Vec::with_capacity(BLOCK_BYTES + 1024);
        text.extend_from_slice(header);
        Ok(Self {
            out: File::create(file)?,
            level,
            num_threads,
            text,
            blocks: Vec::new(),
        })
    }

    /// Create `file`, whose decompressed content begins with a header that is given later, to
    /// `finish_with_header`. Use this when the header depends on the entries, such as when it
    /// has the number of entries.
    pub fn create_with_deferred_header(
        file: &MexMatrixFile,
        level: u32,
        num_threads: usize,
    ) -> Result<Self> {
        let mut writer = Self::create(file, b"", level, num_threads)?;
        writer.out.write_all(&[0; HEADER_MEMBER_BYTES])?;
        Ok(writer)
    }

    /// Write one entry. `row` and `column` are 1-based.
    pub fn push(&mut self, row: usize, column: usize, count: impl Display) -> Result<()> {
        writeln!(self.text, "{row} {column} {count}")?;
        if self.text.len() >= BLOCK_BYTES {
            let full = std::mem::replace(&mut self.text, Vec::with_capacity(BLOCK_BYTES + 1024));
            self.blocks.push(full);
            // Bound the memory held by blocks that have not yet been compressed.
            if self.blocks.len() >= 2 * self.num_threads {
                self.write_blocks()?;
            }
        }
        Ok(())
    }

    /// Compress and write all full blocks.
    fn write_blocks(&mut self) -> Result<()> {
        for member in gzip_members(&self.blocks, self.level, self.num_threads)? {
            self.out.write_all(&member)?;
        }
        self.blocks.clear();
        Ok(())
    }

    /// Write all remaining entries and flush the file.
    pub fn finish(mut self) -> Result<()> {
        self.finish_entries()
    }

    /// Write all remaining entries, and then the header of a writer that was created by
    /// `create_with_deferred_header`.
    pub fn finish_with_header(mut self, header: &[u8]) -> Result<()> {
        self.finish_entries()?;
        self.out.seek(SeekFrom::Start(0))?;
        self.out.write_all(&padded_header_member(header)?)?;
        self.out.flush()?;
        Ok(())
    }

    fn finish_entries(&mut self) -> Result<()> {
        self.blocks.push(std::mem::take(&mut self.text));
        self.write_blocks()?;
        self.out.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use martian::MartianFileType;
    use std::io::Read;

    fn gunzip(file: &MexMatrixFile) -> Result<String> {
        let mut text = String::new();
        MultiGzDecoder::new(File::open(file)?).read_to_string(&mut text)?;
        Ok(text)
    }

    #[test]
    fn test_blocks_are_written_in_order() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let file = MexMatrixFile::new(dir.path(), "matrix");
        let num_entries = 6_000_000;
        let mut writer = MexWriter::create(&file, b"header\n", 1, 3)?;
        for i in 0..num_entries {
            writer.push(i % 1000 + 1, i / 1000 + 1, i % 7)?;
        }
        writer.finish()?;

        let actual = gunzip(&file)?;
        let expected: String = std::iter::once("header\n".to_string())
            .chain(
                (0..num_entries).map(|i| format!("{} {} {}\n", i % 1000 + 1, i / 1000 + 1, i % 7)),
            )
            .collect();
        assert!(actual.len() > 2 * BLOCK_BYTES);
        assert_eq!(actual, expected);
        Ok(())
    }

    #[test]
    fn test_csc_blocks_are_written_in_order() -> Result<()> {
        // A dense matrix of 1000 rows and 5000 columns, written with a small block size, so that
        // many blocks are compressed on several threads and must be written in column order.
        let num_cols = 5000;
        let per_col = 1000;
        let indptr: Vec<i64> = (0..=num_cols).map(|c| i64::from(c * per_col)).collect();
        let indices: Vec<i32> = (0..num_cols * per_col).map(|k| k % per_col).collect();
        let data: Vec<u32> = (0..num_cols * per_col).map(|k| (k % 7) as u32).collect();
        let expected: String = std::iter::once("hdr\n".to_string())
            .chain(
                (0..num_cols * per_col)
                    .map(|k| format!("{} {} {}\n", k % per_col + 1, k / per_col + 1, k % 7)),
            )
            .collect();
        let offsets: Vec<usize> = indptr
            .iter()
            .map(|&offset| usize::try_from(offset).unwrap())
            .collect();
        assert!(column_blocks(&offsets, 50_000).len() > 50);

        let dir = tempfile::tempdir()?;
        for num_threads in [1, 4] {
            let file = MexMatrixFile::new(dir.path(), format!("matrix_{num_threads}"));
            write_csc_gz_with_block_size(
                &file,
                b"hdr\n",
                &indptr,
                &indices,
                &data,
                1,
                num_threads,
                50_000,
            )?;
            assert_eq!(gunzip(&file)?, expected);
        }
        Ok(())
    }

    #[test]
    fn test_csc_with_empty_column() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let file = MexMatrixFile::new(dir.path(), "matrix");
        write_csc_gz(
            &file,
            b"hdr\n",
            &[0i64, 2, 2, 3],
            &[0i32, 2, 1],
            &[5u32, 6, 7],
            2,
            2,
        )?;
        assert_eq!(gunzip(&file)?, "hdr\n1 1 5\n3 1 6\n2 3 7\n");
        Ok(())
    }

    #[test]
    fn test_deferred_header() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let file = MexMatrixFile::new(dir.path(), "matrix");
        let num_entries = 3_000_000;
        let mut writer = MexWriter::create_with_deferred_header(&file, 1, 2)?;
        for i in 0..num_entries {
            writer.push(i % 100 + 1, i / 100 + 1, i % 5)?;
        }
        let header =
            format!("%%MatrixMarket matrix coordinate integer general\n100 30000 {num_entries}\n");
        writer.finish_with_header(header.as_bytes())?;

        let expected: String = std::iter::once(header)
            .chain((0..num_entries).map(|i| format!("{} {} {}\n", i % 100 + 1, i / 100 + 1, i % 5)))
            .collect();
        assert_eq!(gunzip(&file)?, expected);
        Ok(())
    }

    #[test]
    fn test_padded_header_member_sizes() -> Result<()> {
        for len in [0, 1, 120, 483] {
            let header = vec![b'x'; len];
            let member = padded_header_member(&header)?;
            assert_eq!(member.len(), HEADER_MEMBER_BYTES);
            let mut text = Vec::new();
            MultiGzDecoder::new(member.as_slice()).read_to_end(&mut text)?;
            assert_eq!(text, header);
        }
        assert!(padded_header_member(&[b'x'; 484]).is_err());
        Ok(())
    }

    #[test]
    fn test_header_only() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let file = MexMatrixFile::new(dir.path(), "matrix");
        MexWriter::create(&file, b"header\n", 1, 1)?.finish()?;
        assert_eq!(gunzip(&file)?, "header\n");
        Ok(())
    }
}
