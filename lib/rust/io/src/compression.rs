//! Open possibly-compressed files, gzip or zstd.

use anyhow::{Context, Result, ensure};
use niffler::Format;
use std::fs::File;
use std::io::{BufRead, BufReader, Cursor, Read};
use std::path::Path;

/// The number of leading bytes `niffler` needs in order to sniff a magic number.
const MAGIC_LEN: usize = 5;

/// Identify the compression format from a path's extension.
fn format_from_extension(path: &Path) -> Format {
    match path.extension().and_then(|x| x.to_str()) {
        Some("bz2") => Format::Bzip,
        Some("gz") => Format::Gzip,
        Some("zst") => Format::Zstd,
        _ => Format::No,
    }
}

/// A human-readable description of a compression format.
fn format_as_str(format: Format) -> &'static str {
    match format {
        Format::Bzip => "bz2",
        Format::Gzip => "gz",
        Format::Lzma => "lzma",
        Format::Zstd => "zst",
        Format::No => "uncompressed",
    }
}

/// Open a possibly-compressed file and return a buffered reader of its
/// uncompressed contents. The compression format is detected from the file's
/// extension and magic number, which must agree.
pub fn open_maybe_compressed(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| path.display().to_string())?;
    wrap_maybe_compressed(file, path)
}

/// Wrap a reader of possibly-compressed bytes in a buffered reader of its
/// uncompressed contents. The compression format is detected from `path`'s
/// extension and from the stream's magic number, which must agree; `path` is
/// used only for that extension check and for error messages, never to open
/// anything, so the bytes may come from any source.
pub fn wrap_maybe_compressed(reader: impl Read + 'static, path: &Path) -> Result<Box<dyn BufRead>> {
    let mut reader = BufReader::new(reader);
    // niffler::get_reader requires at least MAGIC_LEN bytes to sniff and
    // consumes them even when it fails, so read them here instead: a stream is
    // not necessarily re-openable. Shorter inputs are treated as uncompressed
    // so callers see a more useful downstream error.
    let mut magic_bytes = Vec::with_capacity(MAGIC_LEN);
    (&mut reader)
        .take(MAGIC_LEN as u64)
        .read_to_end(&mut magic_bytes)
        .with_context(|| path.display().to_string())?;
    let (decoded, magic): (Box<dyn Read>, Format) = if magic_bytes.len() < MAGIC_LEN {
        (Box::new(Cursor::new(magic_bytes)), Format::No)
    } else {
        niffler::get_reader(Box::new(Cursor::new(magic_bytes).chain(reader)))
            .with_context(|| path.display().to_string())?
    };
    let ext = format_from_extension(path);
    ensure!(
        ext == magic,
        "file has extension '{ext}', but its contents are {magic}: {path}",
        ext = path.extension().map_or("", |x| x.to_str().unwrap()),
        magic = format_as_str(magic),
        path = path.display(),
    );
    Ok(Box::new(BufReader::new(decoded)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    const PAYLOAD: &str = "hello,world\n1,2\n";

    fn read_to_string(path: &Path) -> String {
        let mut s = String::new();
        open_maybe_compressed(path)
            .unwrap()
            .read_to_string(&mut s)
            .unwrap();
        s
    }

    #[test]
    fn plain() {
        let mut f = NamedTempFile::with_suffix(".csv").unwrap();
        f.write_all(PAYLOAD.as_bytes()).unwrap();
        assert_eq!(read_to_string(f.path()), PAYLOAD);
    }

    #[test]
    fn gzip() {
        let mut f = NamedTempFile::with_suffix(".csv.gz").unwrap();
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(PAYLOAD.as_bytes()).unwrap();
        f.write_all(&enc.finish().unwrap()).unwrap();
        assert_eq!(read_to_string(f.path()), PAYLOAD);
    }

    #[test]
    fn zstd_roundtrip() {
        let mut f = NamedTempFile::with_suffix(".csv.zst").unwrap();
        let compressed = zstd::encode_all(PAYLOAD.as_bytes(), 3).unwrap();
        f.write_all(&compressed).unwrap();
        assert_eq!(read_to_string(f.path()), PAYLOAD);
    }

    #[test]
    fn shorter_than_a_magic_number() {
        let mut f = NamedTempFile::with_suffix(".csv").unwrap();
        f.write_all(b"ab").unwrap();
        assert_eq!(read_to_string(f.path()), "ab");
    }

    /// Exactly `MAGIC_LEN` bytes: the boundary between the short-file branch,
    /// which never asks `niffler` to sniff anything, and the normal one,
    /// which always does. Also the boundary of what `Take::read_to_end` fills
    /// in one saturated read versus one that hits its limit early.
    #[test]
    fn exactly_a_magic_number() {
        let mut f = NamedTempFile::with_suffix(".csv").unwrap();
        assert_eq!(MAGIC_LEN, 5);
        f.write_all(b"abcde").unwrap();
        assert_eq!(read_to_string(f.path()), "abcde");
    }

    #[test]
    fn empty() {
        let f = NamedTempFile::with_suffix(".csv").unwrap();
        assert_eq!(read_to_string(f.path()), "");
    }

    #[test]
    fn mismatched_extension_is_rejected() {
        let mut f = NamedTempFile::with_suffix(".csv.gz").unwrap();
        f.write_all(PAYLOAD.as_bytes()).unwrap();
        let err = open_maybe_compressed(f.path()).err().unwrap().to_string();
        assert!(err.contains("gz"), "{err}");
        assert!(err.contains("uncompressed"), "{err}");
    }
}
