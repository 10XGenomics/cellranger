//! Read inputs that live either on a local filesystem or in an object store.
//!
//! [`UniversalPath`] holds a path or URI that may name either a local file or an
//! object such as `s3://bucket/key`. It can be constructed at the call site
//! that is about to do a read, or carried further upstream — it serializes to
//! and from a plain string and declares itself as Martian's `path` type, so it
//! can be used directly as a stage input or output field to make explicit that
//! a value is not merely a local file path.
//!
//! Wherever it is held, it deliberately does not convert into a
//! [`std::path::Path`], so a remote input cannot silently reach [`std::fs`].
#![deny(missing_docs)]

mod cli;
mod stores;

use anyhow::{Context, Result, anyhow, bail};
use bytes::Bytes;
pub use cli::CliUniversalPath;
use futures::{StreamExt, TryStreamExt};
use martian::{AsMartianPrimaryType, MartianPrimaryType};
use object_store::path::Path as ObjectPath;
use object_store::{ObjectStore, ObjectStoreExt};
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::collections::HashSet;
use std::ffi::OsStr;
use std::fmt::{Debug, Display, Formatter};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, sync_channel};
use std::sync::{Arc, OnceLock};
use stores::parse_url;
use tokio::runtime::Runtime;
use url::Url;

/// Number of object-store chunks fetched ahead of the consumer.
///
/// This trades memory against how much object-store latency the read-ahead can
/// hide. `object_store` hands out whatever chunks the HTTP body arrives in, so
/// a chunk is on the order of tens to a few hundred KiB; eight of them bounds a
/// single open stream at roughly a megabyte of buffered data. That bound is the
/// binding constraint, because stages open many streams at once — one per FASTQ
/// file, across many samples — and an unbounded (or merely large) read-ahead
/// would turn into many megabytes of resident memory per stage for no benefit.
///
/// Eight is enough depth to cover the case this exists for: a consumer that
/// stalls for a stretch — a decompressor or FASTQ parser doing CPU work — while
/// the fetch thread continues to drain the response, so the consumer's next
/// read is served from memory rather than waiting a full request round trip.
/// Depth beyond that stops helping, because a single sequential GET is then
/// bandwidth-bound rather than latency-bound; going faster needs concurrent
/// ranged GETs, not a deeper queue.
const PREFETCH_CHUNKS: usize = 8;

/// Maximum number of objects [`UniversalPath::fetch_dir_to_local`] downloads at
/// once.
///
/// A reference directory holds a few multi-gigabyte files (the STAR index and
/// FASTA) and many small ones; each sequential GET is bandwidth-bound, so a
/// handful in flight keeps the link busy without opening an unbounded number
/// of connections for a prefix with many objects.
pub const FETCH_DIR_CONCURRENCY: usize = 8;

/// The Tokio runtime used to drive `object_store`'s async API to completion.
///
/// A single lazily-created runtime is shared by the whole process; object-store
/// requests are the only thing scheduled on it.
fn runtime() -> &'static Runtime {
    static RUNTIME: OnceLock<Runtime> = OnceLock::new();
    RUNTIME.get_or_init(|| {
        tokio::runtime::Builder::new_multi_thread()
            .enable_all()
            .build()
            .expect("failed to create the tokio runtime used for remote I/O")
    })
}

/// A local filesystem path or a URI naming an object in an object store.
///
/// A string with a URL scheme, such as `s3://bucket/key`, is remote; anything
/// else is a local path.
///
/// This type has no `AsRef<Path>`, `Deref<Target = Path>` or `Borrow<Path>`
/// impl, by design: code that can only work locally must call [`Self::local_path`]
/// and handle the `None` case rather than passing a remote input to
/// [`std::fs::File::open`] or [`std::fs::read_dir`]. The compiler enforces
/// that, so none of the following compile:
///
/// ```compile_fail
/// let path = universal_io::UniversalPath::from(std::path::PathBuf::from("s3://bucket/key"));
/// std::fs::File::open(&path).unwrap();
/// ```
///
/// ```compile_fail
/// fn takes_a_path(_: impl AsRef<std::path::Path>) {}
/// takes_a_path(universal_io::UniversalPath::from(std::path::PathBuf::from("/tmp/x")));
/// ```
///
/// ```compile_fail
/// let path = universal_io::UniversalPath::from(std::path::PathBuf::from("/tmp/x"));
/// let _: &std::path::Path = &path;
/// ```
///
/// # Equality
///
/// Two values are equal when they are both local and name the same
/// [`PathBuf`], or both remote and name the same [`Url`]. A local path is
/// never equal to a remote one, even a `file://` URL naming the same file.
///
/// Neither side resolves anything against the filesystem or the object store:
/// this is textual identity after each representation's own normalization, so
/// two paths that are unequal may still name the same bytes (a symlink, or an
/// `s3://` URL against the same bucket reached by a different endpoint). The
/// two representations normalize differently, which is worth knowing before
/// relying on equality to deduplicate inputs:
///
/// - **A trailing slash is significant when remote and not when local.**
///   [`Path`] compares by component, so `dir/` and `dir` are equal, while
///   [`Url`] keeps the trailing slash, so `s3://b/dir/` and `s3://b/dir` are
///   not. That matches S3, where the trailing slash is simply part of the key
///   and `dir/` may be a real, separate zero-byte object.
/// - **`.` and `..` segments are removed from a URL and kept in a local path.**
///   [`Url::parse`] resolves them, so `s3://b/a/../k` equals `s3://b/k`, while
///   `a/../k` and `k` are distinct local paths. This happens at construction,
///   not comparison: the resolved form is what is stored, displayed and
///   requested from the object store.
/// - **The scheme is case-insensitive; the bucket is not.** `S3://b/k` equals
///   `s3://b/k` because [`Url`] lowercases the scheme, but it does not
///   lowercase the host of a non-special scheme such as `s3`, so `s3://B/k`
///   and `s3://b/k` differ. S3 bucket names cannot contain uppercase letters,
///   so an uppercase one is a malformed input either way.
/// - **Percent-encoding is normalized**, so `s3://b/k%20ey` equals
///   `s3://b/k ey`.
///
/// # Use as a Martian stage field
///
/// [`AsMartianPrimaryType`] reports this as Martian's `path` type and the serde
/// impls round-trip it through the same plain string that [`Display`] produces,
/// so it can be used directly as a stage input or output field.
///
/// It deliberately does not implement [`martian::MartianFileType`]: that trait
/// has `AsRef<Path>` as a supertrait, so implementing it would reintroduce
/// exactly the silent decay into [`Path`] that the compile-fail cases above
/// exist to prevent. Nothing about being usable as a stage field requires it —
/// `MartianFileType` additionally supplies an extension for MRO naming and
/// `File`-backed readers and writers, neither of which is meaningful for a path
/// that may name a remote object.
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct UniversalPath(Location);

/// What a [`UniversalPath`] names: a local filesystem path or a URI naming an
/// object in an object store.
///
/// Returned by [`UniversalPath::location`] for exhaustive pattern matching, in
/// place of a boolean check (such as [`UniversalPath::is_remote`]) paired with
/// an `.expect()` that assumes which case applies -- an assumption the
/// compiler cannot check, unlike a `match` on this enum.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Location {
    /// A local filesystem path.
    Local(PathBuf),
    /// A URI naming an object in an object store.
    Remote(Url),
}

/// Classify `s` as remote if it starts with `scheme://`, and local otherwise.
///
/// Requiring `://` keeps strings like `sample:reads.fastq` (a valid relative
/// filename that `Url::parse` reads as scheme `sample`) and Windows drive
/// letters local. A URL whose scheme we cannot read is still remote, so it
/// fails with an "unsupported URL scheme" error rather than as a missing
/// local file.
fn classify(s: &str) -> Location {
    let has_scheme_delimiter = |url: &Url| {
        let prefix = format!("{}://", url.scheme());
        s.get(..prefix.len())
            .is_some_and(|start| start.eq_ignore_ascii_case(&prefix))
    };
    match Url::parse(s).ok().filter(has_scheme_delimiter) {
        Some(url) => Location::Remote(url),
        None => Location::Local(PathBuf::from(s)),
    }
}

impl From<PathBuf> for UniversalPath {
    fn from(path: PathBuf) -> Self {
        // A non-UTF-8 path cannot be a URL, so it is local.
        match path.to_str().map(classify) {
            Some(Location::Remote(url)) => Self(Location::Remote(url)),
            _ => Self(Location::Local(path)),
        }
    }
}

impl From<&Path> for UniversalPath {
    fn from(path: &Path) -> Self {
        Self::from(path.to_path_buf())
    }
}

impl From<&str> for UniversalPath {
    fn from(s: &str) -> Self {
        Self(classify(s))
    }
}

impl From<String> for UniversalPath {
    fn from(s: String) -> Self {
        Self::from(s.as_str())
    }
}

impl Default for UniversalPath {
    /// An empty local path, the same default an empty [`PathBuf`] gives.
    fn default() -> Self {
        Self(Location::Local(PathBuf::default()))
    }
}

impl AsMartianPrimaryType for UniversalPath {
    fn as_martian_primary_type() -> MartianPrimaryType {
        MartianPrimaryType::Path
    }
}

impl Serialize for UniversalPath {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match &self.0 {
            // Delegate so that a non-UTF-8 local path is rejected the same way
            // serializing a plain `PathBuf` would reject it.
            Location::Local(path) => path.serialize(serializer),
            Location::Remote(url) => serializer.serialize_str(url.as_str()),
        }
    }
}

impl<'de> Deserialize<'de> for UniversalPath {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        // Re-runs the local-or-remote classification, so a round trip through
        // serde is equivalent to constructing from the string in the first place.
        Ok(Self::from(PathBuf::deserialize(deserializer)?))
    }
}

impl Display for UniversalPath {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match &self.0 {
            Location::Local(path) => write!(f, "{}", path.display()),
            Location::Remote(url) => write!(f, "{url}"),
        }
    }
}

/// Prints like the path or URL itself (a quoted string, as `PathBuf` does);
/// a remote path is recognizable by its scheme.
impl Debug for UniversalPath {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match &self.0 {
            Location::Local(path) => Debug::fmt(path, f),
            Location::Remote(url) => Debug::fmt(url.as_str(), f),
        }
    }
}

impl PartialOrd for UniversalPath {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for UniversalPath {
    /// Compares each variant on its own terms -- a local path by [`PathBuf`]'s
    /// component-based ordering, a remote one by [`Url`]'s -- rather than by
    /// the string [`Display`] produces. That distinction matters: `Eq` is
    /// derived through the same two orderings, and `Path`'s component-based
    /// equality does not agree with a raw string comparison (`"a/b"` and
    /// `"a/b/"` are equal `Path`s but different strings), so comparing by
    /// `to_string()` would let two paths be `Eq` without `cmp`-ing as
    /// [`std::cmp::Ordering::Equal`] -- a real `Eq`/`Ord` contract violation.
    /// A local path sorts before a remote one in the cross-variant case:
    /// arbitrary, since the two are never equal and so have no natural
    /// relative order, but consistent with `Eq`, and free (just a
    /// discriminant compare).
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        match (&self.0, &other.0) {
            (Location::Local(a), Location::Local(b)) => a.cmp(b),
            (Location::Remote(a), Location::Remote(b)) => a.cmp(b),
            (Location::Local(_), Location::Remote(_)) => std::cmp::Ordering::Less,
            (Location::Remote(_), Location::Local(_)) => std::cmp::Ordering::Greater,
        }
    }
}

impl UniversalPath {
    /// This path's classification, for exhaustive matching.
    ///
    /// Whether a caller can construct a [`Location`] does not matter: no
    /// other part of this type's API is defined in terms of it, so
    /// constructing one and discarding it accomplishes nothing. The point of
    /// this method is `match`: it lets a caller write the local and remote
    /// cases as two arms the compiler checks are exhaustive, instead of a
    /// boolean check (such as [`Self::is_remote`]) paired with an
    /// `.expect()` on [`Self::local_path`] that merely assumes which case
    /// applies.
    pub fn location(&self) -> &Location {
        &self.0
    }

    /// Whether this names an object store rather than the local filesystem.
    pub fn is_remote(&self) -> bool {
        matches!(self.0, Location::Remote(_))
    }

    /// Whether this is the empty local path, i.e. `UniversalPath::default()`.
    ///
    /// A remote path is never empty: parsing a URL always requires at least a
    /// scheme.
    pub fn is_empty(&self) -> bool {
        match &self.0 {
            Location::Local(path) => path.as_os_str().is_empty(),
            Location::Remote(_) => false,
        }
    }

    /// The local filesystem path, or `None` if this is remote.
    pub fn local_path(&self) -> Option<&Path> {
        match &self.0 {
            Location::Local(path) => Some(path),
            Location::Remote(_) => None,
        }
    }

    /// This path with `relative` appended, as [`Path::join`] does locally or
    /// as a deeper key under this prefix remotely.
    ///
    /// `relative` is a `/`-separated relative path such as `fasta/genome.fa`.
    pub fn join(&self, relative: &str) -> Self {
        assert!(
            !relative.starts_with('/'),
            "not a relative path: {relative}"
        );
        match &self.0 {
            Location::Local(path) => Self(Location::Local(path.join(relative))),
            Location::Remote(url) => {
                let mut url = url.clone();
                let path = format!("{}/{relative}", url.path().trim_end_matches('/'));
                url.set_path(&path);
                Self(Location::Remote(url))
            }
        }
    }

    /// The final component of this path, such as `reads_R1_001.fastq.gz`.
    pub fn file_name(&self) -> Option<&OsStr> {
        self.as_str_path().file_name()
    }

    /// This path viewed as a [`Path`] for naming purposes only: extension
    /// sniffing, file names and error messages.
    ///
    /// For a remote path this is the URI text, which is not openable, so this
    /// stays private — it is exactly the decay this type exists to prevent.
    fn as_str_path(&self) -> &Path {
        match &self.0 {
            Location::Local(path) => path,
            Location::Remote(url) => Path::new(url.as_str()),
        }
    }

    /// Open a sequential reader over this path's contents.
    ///
    /// For a remote path the object is fetched by a background thread that
    /// stays up to [`PREFETCH_CHUNKS`] chunks ahead of the consumer, so a
    /// consumer's small reads do not each become a network round trip.
    ///
    /// Any error is reported with this path attached, so a caller does not
    /// need to add its own `.with_context(|| path...)` to name what failed.
    pub fn open_stream(&self) -> Result<Box<dyn Read + Send>> {
        self.open_stream_inner()
            .with_context(|| format!("{self:?}"))
    }

    /// Read this path's entire contents into a string.
    ///
    /// Like [`Self::open_stream`], any error is reported with this path attached.
    pub fn read_to_string(&self) -> Result<String> {
        let mut s = String::new();
        self.open_stream()?
            .read_to_string(&mut s)
            .with_context(|| format!("{self:?}"))?;
        Ok(s)
    }

    fn open_stream_inner(&self) -> Result<Box<dyn Read + Send>> {
        match &self.0 {
            Location::Local(path) => {
                let file = File::open(path)?;
                Ok(Box::new(BufReader::new(file)))
            }
            Location::Remote(url) => {
                let (store, path) = parse_url(url)?;
                Ok(Box::new(prefetch_reader(store, &path)?))
            }
        }
    }

    /// Copy this path's contents to `dst`, returning the path written.
    ///
    /// If `dst` is an existing directory, this path's file name is appended to
    /// it. A local source is hard-linked, falling back to a copy, so that
    /// Martian's volatile data removal does not delete a still-referenced
    /// upstream output.
    pub fn fetch_to_local(&self, dst: &Path) -> Result<PathBuf> {
        let dst = if dst.is_dir() {
            let name = self
                .file_name()
                .ok_or_else(|| anyhow!("no file name to copy to {}: {self}", dst.display()))?;
            dst.join(name)
        } else {
            dst.to_path_buf()
        };
        match &self.0 {
            Location::Local(src) => io::hard_link_file(src, &dst)?,
            Location::Remote(_) => {
                let mut reader = self.open_stream()?;
                let mut file = File::create(&dst).with_context(|| dst.display().to_string())?;
                std::io::copy(&mut reader, &mut file)
                    .with_context(|| format!("copying {self} to {}", dst.display()))?;
            }
        }
        Ok(dst)
    }

    /// Download every object under this remote prefix into the local
    /// directory `dst`, keeping each object's path relative to the prefix.
    ///
    /// `dst` and any intermediate directories are created as needed. Objects
    /// are fetched concurrently, at most [`FETCH_DIR_CONCURRENCY`] at a time.
    /// Each is written to a temporary name beside its destination and renamed
    /// into place only once complete, so a failed or interrupted fetch never
    /// leaves a truncated file under its final name.
    ///
    /// A local path is an error: there is nothing to fetch, and the caller
    /// should read the directory where it is rather than copy it.
    pub fn fetch_dir_to_local(&self, dst: &Path) -> Result<()> {
        let url = match &self.0 {
            Location::Local(path) => bail!(
                "{} is a local directory; read it in place rather than fetching it",
                path.display()
            ),
            Location::Remote(url) => url,
        };
        let (store, prefix) = parse_url(url)?;
        fetch_prefix(store, &prefix, dst).with_context(|| format!("fetching {self:?} to {dst:?}"))
    }

    /// List the immediate children of this path, treating it as a directory or
    /// as an object-store prefix.
    ///
    /// The listing itself is retrieved eagerly — an object store returns a page
    /// of children in one request, and doing it up front keeps a listing error
    /// on this call rather than surfacing partway through iteration — but the
    /// children are handed back as an iterator in unspecified order, so callers
    /// collect, filter or sort them however they need.
    ///
    /// Any error is reported with this path attached, so a caller does not
    /// need to add its own `.with_context(|| path...)` to name what failed.
    pub fn list_dir(&self) -> Result<impl Iterator<Item = Self>> {
        self.list_dir_inner().with_context(|| format!("{self:?}"))
    }

    fn list_dir_inner(&self) -> Result<std::vec::IntoIter<Self>> {
        let entries = match &self.0 {
            Location::Local(dir) => {
                let mut entries = Vec::new();
                for entry in std::fs::read_dir(dir)? {
                    entries.push(Self(Location::Local(entry?.path())));
                }
                entries
            }
            Location::Remote(url) => {
                let (store, prefix) = parse_url(url)?;
                list_children(store.as_ref(), &prefix)?
                    .iter()
                    .map(|child| child_of(url, child))
                    .collect()
            }
        };
        Ok(entries.into_iter())
    }

    /// Whether this path names a directory, or a prefix, that has any
    /// contents.
    ///
    /// Locally, this mirrors [`Path::is_dir`] -- true for a directory, empty
    /// or not, false for a plain file or for a path with nothing at it -- but
    /// does not swallow a hard error the way [`Path::is_dir`] does; see
    /// [`Self::is_file`]'s doc for why that matters. Remotely, an object
    /// store's keyspace is flat, so the only existence question it can answer
    /// is whether some object lies under a prefix -- a single complete object
    /// key is therefore reported as having *no* contents, since nothing is
    /// listed under a full key. A caller with a path that might name either a
    /// whole file or a directory of files needs a check that means "some
    /// object is reachable here", which is what this method gives for the
    /// remote case.
    ///
    /// The consequence to hold onto is that remotely "absent" and "present
    /// but empty" are indistinguishable -- both follow from the object store
    /// having nothing else to report. A caller that needs distinct messages
    /// for the two — the local FASTQ preflight checks do — keeps those on the
    /// local branch via [`Self::local_path`], which it already needs for the
    /// equally local-only question of whether the path is absolute.
    pub fn is_dir(&self) -> Result<bool> {
        match &self.0 {
            Location::Local(path) => match path.metadata() {
                Ok(metadata) => Ok(metadata.is_dir()),
                Err(err) if names_nothing_usable(&err) => Ok(false),
                Err(err) => Err(err).with_context(|| format!("{path:?}")),
            },
            Location::Remote(url) => {
                let (store, prefix) = parse_url(url)?;
                has_any_child(store.as_ref(), &prefix)
                    .with_context(|| format!("{:?}", url.as_str()))
            }
        }
    }

    /// Whether this path names a plain file, as opposed to a directory or a
    /// prefix with children.
    ///
    /// Locally, this mirrors [`Path::is_file`] -- false for a directory, and
    /// false for a path with nothing at it -- but does not swallow a hard
    /// error the way [`Path::is_file`] does: that method maps every `stat`
    /// failure, including a permission error, to plain `false`, which would
    /// silently misreport a file this process cannot introspect as simply
    /// absent. Remotely, this checks the object's metadata with
    /// `object_store`'s `head`, a metadata-only request -- deliberately not
    /// [`Self::open_stream`], since the point of this method is answering
    /// existence without paying for a stream's thread spawn, prefetch buffer
    /// and teardown just to throw the body away. A missing object is
    /// `false`; any other failure -- including one against a prefix, which
    /// has no single object to describe -- is an error.
    pub fn is_file(&self) -> Result<bool> {
        match &self.0 {
            Location::Local(path) => match path.metadata() {
                Ok(metadata) => Ok(metadata.is_file()),
                Err(err) if names_nothing_usable(&err) => Ok(false),
                Err(err) => Err(err).with_context(|| format!("{path:?}")),
            },
            Location::Remote(url) => {
                let (store, path) = parse_url(url)?;
                match runtime().block_on(store.head(&path)) {
                    Ok(_) => Ok(true),
                    Err(object_store::Error::NotFound { .. }) => Ok(false),
                    Err(err) => Err(err).with_context(|| format!("{:?}", url.as_str())),
                }
            }
        }
    }

    /// Whether there is anything at all at this path: a file, or a directory
    /// or prefix with any contents.
    ///
    /// Composed from the two unambiguous questions [`Self::is_file`] and
    /// [`Self::is_dir`] answer separately. Unlike the `exists` method this
    /// replaces, it is not hiding an asymmetric local/remote question behind
    /// one name -- it is simply asking both known questions and reporting
    /// whether either one came back `true`.
    pub fn exists(&self) -> Result<bool> {
        Ok(self.is_file()? || self.is_dir()?)
    }

    /// Open this possibly-compressed path and return a buffered reader of its
    /// uncompressed contents. The compression format is detected from the
    /// path's extension and magic number, which must agree.
    pub fn open_maybe_compressed(&self) -> Result<Box<dyn BufRead>> {
        io::wrap_maybe_compressed(self.open_stream()?, self.as_str_path())
    }
}

/// Whether a local `stat` failure means nothing usable is at the path, so
/// it is reported as "not a file / not a directory" rather than as an error:
/// nothing there or a dangling symlink (`NotFound`), a symlink loop
/// (`FilesystemLoop`), or a path running through a regular file
/// (`NotADirectory`). Every other failure, e.g. a permission error, is real
/// and propagates.
fn names_nothing_usable(err: &std::io::Error) -> bool {
    use std::io::ErrorKind::{NotADirectory, NotFound};
    // `ErrorKind::FilesystemLoop` is not yet stable, so test ELOOP directly.
    matches!(err.kind(), NotFound | NotADirectory) || err.raw_os_error() == Some(libc::ELOOP)
}

/// Build the [`UniversalPath`] naming `child` within the same store as `base`.
fn child_of(base: &Url, child: &ObjectPath) -> UniversalPath {
    let mut url = base.clone();
    url.set_path(&format!("/{child}"));
    UniversalPath(Location::Remote(url))
}

/// List the immediate children — objects and common prefixes — of `prefix`.
fn list_children(store: &dyn ObjectStore, prefix: &ObjectPath) -> Result<Vec<ObjectPath>> {
    let listing = runtime().block_on(store.list_with_delimiter(Some(prefix)))?;
    Ok(listing
        .objects
        .into_iter()
        .map(|object| object.location)
        .chain(listing.common_prefixes)
        .collect())
}

/// Whether any object lies under `prefix`, without listing more than the one
/// needed to find out.
///
/// Unlike [`list_children`], which lists (and pays for) the complete set of
/// immediate children through `list_with_delimiter`, this drives
/// [`ObjectStore::list`]'s lazy stream only as far as its first item. A
/// prefix with many objects under it -- a busy bucket, for a caller that only
/// asked "is this empty" -- is answered from the first page fetched, not
/// every page the full listing would have required.
fn has_any_child(store: &dyn ObjectStore, prefix: &ObjectPath) -> Result<bool> {
    Ok(runtime()
        .block_on(store.list(Some(prefix)).next())
        .transpose()?
        .is_some())
}

/// Download every object under `prefix` in `store` into `dst`; see
/// [`UniversalPath::fetch_dir_to_local`].
fn fetch_prefix(store: Arc<dyn ObjectStore>, prefix: &ObjectPath, dst: &Path) -> Result<()> {
    std::fs::create_dir_all(dst).with_context(|| dst.display().to_string())?;
    runtime().block_on(async {
        let objects: Vec<_> = store.list(Some(prefix)).try_collect().await?;
        let files: Vec<(ObjectPath, PathBuf)> = objects
            .into_iter()
            .map(|object| {
                let relative: PathBuf = object
                    .location
                    .prefix_match(prefix)
                    .ok_or_else(|| anyhow!("{} is not under {prefix}", object.location))?
                    .map(|part| part.as_ref().to_string())
                    .collect();
                Ok((object.location, relative))
            })
            .collect::<Result<_>>()?;
        // Skip directory placeholders, such as the empty `fasta/` objects some
        // S3 tools create: they name the prefix itself or a parent of another object.
        let dirs: HashSet<&Path> = files
            .iter()
            .flat_map(|(_, rel)| rel.ancestors().skip(1))
            .collect();
        let files: Vec<_> = files
            .iter()
            .filter(|(_, rel)| !rel.as_os_str().is_empty() && !dirs.contains(rel.as_path()))
            .collect();
        futures::stream::iter(files)
            .map(|(location, relative)| {
                let store = store.clone();
                async move {
                    let stream = store.get(location).await?.into_stream();
                    write_atomically(stream, &dst.join(relative)).await
                }
            })
            .buffer_unordered(FETCH_DIR_CONCURRENCY)
            .try_collect::<()>()
            .await
    })
}

/// Write `chunks` to a temporary file beside `dst`, then rename it to `dst`.
///
/// On any error the temporary file is removed and `dst` is left untouched.
async fn write_atomically(
    mut chunks: impl futures::Stream<Item = object_store::Result<Bytes>> + Unpin,
    dst: &Path,
) -> Result<()> {
    let dir = dst
        .parent()
        .ok_or_else(|| anyhow!("no parent directory for {}", dst.display()))?;
    std::fs::create_dir_all(dir).with_context(|| dir.display().to_string())?;
    let name = dst
        .file_name()
        .ok_or_else(|| anyhow!("no file name in {}", dst.display()))?;
    let mut tmp_name = std::ffi::OsString::from(".");
    tmp_name.push(name);
    tmp_name.push(".partial");
    let tmp = dir.join(tmp_name);
    let result = async {
        let mut file = File::create(&tmp)?;
        while let Some(chunk) = chunks.next().await {
            file.write_all(&chunk?)?;
        }
        file.sync_all()?;
        std::fs::rename(&tmp, dst)?;
        anyhow::Ok(())
    }
    .await
    .with_context(|| format!("writing {}", dst.display()));
    if result.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    result
}

/// Open a reader over `path` in `store`, fetched ahead of the consumer by a
/// background thread.
fn prefetch_reader(store: Arc<dyn ObjectStore>, path: &ObjectPath) -> Result<PrefetchReader> {
    // Issue the GET synchronously so that a missing or unreadable object is
    // reported here rather than on the consumer's first read.
    let mut stream = runtime().block_on(store.get(path))?.into_stream();
    let (sender, receiver) = sync_channel(PREFETCH_CHUNKS);
    std::thread::Builder::new()
        .name("universal_io-prefetch".to_string())
        .spawn(move || {
            // The store is kept alive by this closure for as long as the
            // stream is being consumed.
            let _store = store;
            // Each chunk is awaited on its own so that the blocking send,
            // which is what applies backpressure, happens outside the runtime.
            while let Some(chunk) = runtime().block_on(stream.next()) {
                let failed = chunk.is_err();
                let chunk = chunk.map_err(std::io::Error::other);
                let send_failed = sender.send(Some(chunk)).is_err();
                if send_failed || failed {
                    // Either the consumer is gone, or the stream failed and the
                    // error has just been handed over. Nothing more to send, and
                    // in particular not the end-of-stream sentinel.
                    return;
                }
            }
            // The stream ended normally. Sending the sentinel is what tells the
            // consumer this is a complete read; see `PrefetchReader::read`.
            let _ = sender.send(None);
        })
        .context("spawning the remote read-ahead thread")?;
    Ok(PrefetchReader {
        receiver,
        current: Bytes::new(),
        finished: false,
    })
}

/// A reader over chunks fetched by a background thread.
///
/// The channel carries `None` as an explicit end-of-stream sentinel rather than
/// relying on the sender being dropped. A dropped sender is ambiguous: it is
/// what happens when the fetch thread finishes normally, but also when it
/// panics. Treating that as a clean end of file would report a panicked fetch
/// as a successful, complete read and silently truncate the object.
struct PrefetchReader {
    receiver: Receiver<Option<std::io::Result<Bytes>>>,
    current: Bytes,
    /// Whether the stream has terminated, normally or otherwise. Latched so
    /// that a read past the end does not mistake the by-then-dropped sender for
    /// a panicked fetch thread.
    finished: bool,
}

impl Read for PrefetchReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        // A zero-length read asks for nothing, so it must not block on the
        // network waiting for a chunk that isn't needed to satisfy it.
        if buf.is_empty() {
            return Ok(0);
        }
        while self.current.is_empty() {
            if self.finished {
                return Ok(0);
            }
            match self.receiver.recv() {
                Ok(Some(Ok(chunk))) => self.current = chunk,
                Ok(Some(Err(err))) => {
                    self.finished = true;
                    return Err(err);
                }
                // The sentinel: the object has been read in full.
                Ok(None) => {
                    self.finished = true;
                    return Ok(0);
                }
                // The sender was dropped without sending the sentinel, so the
                // fetch thread died partway through -- it panicked, since every
                // other exit sends either an error or the sentinel first.
                Err(_) => {
                    self.finished = true;
                    return Err(std::io::Error::other(
                        "the remote read-ahead thread terminated unexpectedly, \
                         so this object was only partly read",
                    ));
                }
            }
        }
        let len = self.current.len().min(buf.len());
        buf[..len].copy_from_slice(&self.current[..len]);
        self.current = self.current.slice(len..);
        Ok(len)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use object_store::memory::InMemory;
    use std::io::Write;
    use std::os::unix::fs::MetadataExt;
    use tempfile::TempDir;

    const PAYLOAD: &str = "hello,world\n1,2\n";

    /// A `file://` URL for `path`, which `UniversalPath` treats as remote and so
    /// reads through `object_store` rather than through `std::fs`.
    fn file_url(path: &Path) -> UniversalPath {
        UniversalPath::from(PathBuf::from(format!("file://{}", path.display())))
    }

    fn write(dir: &TempDir, name: &str, contents: &[u8]) -> PathBuf {
        let path = dir.path().join(name);
        std::fs::write(&path, contents).unwrap();
        path
    }

    fn gzip(contents: &str) -> Vec<u8> {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(contents.as_bytes()).unwrap();
        encoder.finish().unwrap()
    }

    fn decompress_to_string(path: &UniversalPath) -> String {
        let mut s = String::new();
        path.open_maybe_compressed()
            .unwrap()
            .read_to_string(&mut s)
            .unwrap();
        s
    }

    /// The children of `path`, sorted, since `list_dir` does not order them.
    fn sorted_children(path: &UniversalPath) -> Vec<UniversalPath> {
        let mut children: Vec<UniversalPath> = path.list_dir().unwrap().collect();
        children.sort_by_cached_key(ToString::to_string);
        children
    }

    #[test]
    fn only_a_leading_scheme_delimiter_makes_a_url() {
        // A colon and a later `://` in a relative path do not make it a URL.
        assert!(!UniversalPath::from("sample:reads://fastq").is_remote());
        assert!(!UniversalPath::from("sample:reads.fastq").is_remote());
        // The scheme match is case-insensitive.
        assert!(UniversalPath::from("S3://bucket/key").is_remote());
        assert!(UniversalPath::from("ftp://host/x").is_remote());
    }

    #[test]
    fn local_paths_are_not_remote() {
        let dir = TempDir::new().unwrap();
        let path = UniversalPath::from(dir.path().join("x.csv"));
        assert!(!path.is_remote());
        assert_eq!(path.local_path(), Some(dir.path().join("x.csv").as_path()));
        assert_eq!(path.file_name().unwrap(), "x.csv");
        assert_eq!(
            path.to_string(),
            dir.path().join("x.csv").display().to_string()
        );
    }

    #[test]
    fn relative_paths_are_not_remote() {
        let path = UniversalPath::from(PathBuf::from("refdata/genes.gtf.gz"));
        assert!(!path.is_remote());
        assert_eq!(path.local_path(), Some(Path::new("refdata/genes.gtf.gz")));
    }

    #[test]
    fn s3_uris_are_remote() {
        let path = UniversalPath::from(PathBuf::from("s3://bucket/dir/reads.fastq.gz"));
        assert!(path.is_remote());
        assert_eq!(path.local_path(), None);
        assert_eq!(path.file_name().unwrap(), "reads.fastq.gz");
        assert_eq!(path.to_string(), "s3://bucket/dir/reads.fastq.gz");
    }

    /// `Url::parse` alone accepts these as URLs (a multi-character scheme
    /// followed by `:`), but none names a scheme `object_store` recognizes,
    /// so each is a local filename that merely contains a colon.
    #[test]
    fn a_relative_filename_with_a_colon_is_not_remote() {
        for name in ["sample:reads.fastq", "c:/windows/style/path", "note:1"] {
            let path = UniversalPath::from(name);
            assert!(!path.is_remote(), "{name} was classified as remote");
            assert_eq!(path.local_path(), Some(Path::new(name)));
        }
    }

    #[test]
    fn open_stream_local() {
        let dir = TempDir::new().unwrap();
        let path = write(&dir, "plain.csv", PAYLOAD.as_bytes());
        assert_eq!(UniversalPath::from(path).read_to_string().unwrap(), PAYLOAD);
    }

    #[test]
    fn open_stream_local_file_system_backend() {
        let dir = TempDir::new().unwrap();
        let path = write(&dir, "plain.csv", PAYLOAD.as_bytes());
        let remote = file_url(&path);
        assert!(remote.is_remote());
        assert_eq!(remote.read_to_string().unwrap(), PAYLOAD);
    }

    #[test]
    fn open_stream_reports_a_missing_object() {
        let dir = TempDir::new().unwrap();
        let err = file_url(&dir.path().join("absent.csv"))
            .open_stream()
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains("absent.csv"), "{err}");
    }

    #[test]
    fn prefetch_reader_reads_a_whole_object_in_order() {
        // Larger than the prefetch depth times the chunk size the store hands
        // out, so the read-ahead thread must block on the channel and resume.
        let contents: Vec<u8> = (0..1 << 20).map(|i| (i % 251) as u8).collect();
        let store = InMemory::new();
        let path = ObjectPath::from("dir/big.bin");
        runtime()
            .block_on(store.put(&path, Bytes::from(contents.clone()).into()))
            .unwrap();
        let mut got = Vec::new();
        prefetch_reader(Arc::new(store), &path)
            .unwrap()
            .read_to_end(&mut got)
            .unwrap();
        assert_eq!(got, contents);
    }

    /// A `PrefetchReader` fed by a thread that sends `chunks` and then runs
    /// `finish`, which decides how the stream terminates.
    fn prefetch_reader_from(
        chunks: Vec<&'static [u8]>,
        finish: fn(&std::sync::mpsc::SyncSender<Option<std::io::Result<Bytes>>>),
    ) -> PrefetchReader {
        let (sender, receiver) = sync_channel(PREFETCH_CHUNKS);
        std::thread::spawn(move || {
            for chunk in chunks {
                sender.send(Some(Ok(Bytes::from_static(chunk)))).unwrap();
            }
            finish(&sender);
        });
        PrefetchReader {
            receiver,
            current: Bytes::new(),
            finished: false,
        }
    }

    /// A zero-length read must return `Ok(0)` without waiting on the channel:
    /// if it did, this test would hang forever, since the sender here is kept
    /// alive without ever sending anything.
    #[test]
    fn reading_into_an_empty_buffer_does_not_block() {
        let (_sender, receiver) = sync_channel(PREFETCH_CHUNKS);
        let mut reader = PrefetchReader {
            receiver,
            current: Bytes::new(),
            finished: false,
        };
        assert_eq!(reader.read(&mut []).unwrap(), 0);
    }

    #[test]
    fn a_panicking_prefetch_thread_is_an_error_not_a_silent_truncation() {
        // The panic message this deliberately provokes is expected test output.
        let mut reader = prefetch_reader_from(vec![b"partial"], |_| {
            panic!("simulated failure in the read-ahead thread")
        });
        let mut got = Vec::new();
        let err = reader.read_to_end(&mut got).unwrap_err();
        // The consumer must see the failure rather than a clean, short read.
        assert_eq!(got, b"partial");
        assert!(err.to_string().contains("terminated unexpectedly"), "{err}");
    }

    #[test]
    fn the_sentinel_marks_a_complete_read() {
        let mut reader = prefetch_reader_from(vec![b"all", b"-there"], |sender| {
            sender.send(None).unwrap();
        });
        let mut got = Vec::new();
        reader.read_to_end(&mut got).unwrap();
        assert_eq!(got, b"all-there");
        // Reading past the end stays a clean EOF, even though by now the sender
        // has been dropped too.
        assert_eq!(reader.read(&mut [0; 8]).unwrap(), 0);
    }

    #[test]
    fn a_stream_error_is_reported_once_then_reads_as_eof() {
        let mut reader = prefetch_reader_from(vec![b"head"], |sender| {
            sender
                .send(Some(Err(std::io::Error::other("the object store failed"))))
                .unwrap();
        });
        let mut got = [0; 4];
        reader.read_exact(&mut got).unwrap();
        assert_eq!(&got, b"head");
        let err = reader.read(&mut [0; 8]).unwrap_err();
        assert!(err.to_string().contains("the object store failed"), "{err}");
        assert_eq!(reader.read(&mut [0; 8]).unwrap(), 0);
    }

    #[test]
    fn is_a_martian_path_typed_field() {
        assert_eq!(
            UniversalPath::as_martian_primary_type(),
            MartianPrimaryType::Path
        );
    }

    #[test]
    fn serde_round_trips_through_a_plain_string() {
        for text in [
            "s3://bucket/dir/reads.fastq.gz",
            "/mnt/refs/GRCh38",
            "refdata/genes.gtf.gz",
        ] {
            let path = UniversalPath::from(PathBuf::from(text));
            let json = serde_json::to_string(&path).unwrap();
            // A string, not a struct, so it drops straight into an MRO `path`.
            assert_eq!(json, format!("{text:?}"));
            assert_eq!(serde_json::from_str::<UniversalPath>(&json).unwrap(), path);
        }
    }

    #[test]
    fn list_children_of_an_in_memory_store() {
        let store = InMemory::new();
        for key in ["dir/a.csv", "dir/b.csv", "dir/sub/c.csv", "other/d.csv"] {
            runtime()
                .block_on(store.put(&ObjectPath::from(key), Bytes::from_static(b"x").into()))
                .unwrap();
        }
        let mut children: Vec<String> = list_children(&store, &ObjectPath::from("dir"))
            .unwrap()
            .iter()
            .map(ToString::to_string)
            .collect();
        children.sort();
        assert_eq!(children, ["dir/a.csv", "dir/b.csv", "dir/sub"]);
    }

    #[test]
    fn list_dir_local_and_through_the_object_store() {
        let dir = TempDir::new().unwrap();
        write(&dir, "a.csv", b"a");
        write(&dir, "b.csv", b"b");
        std::fs::create_dir(dir.path().join("sub")).unwrap();
        write(&dir, "sub/c.csv", b"c");

        let names = |path: &UniversalPath| -> Vec<String> {
            sorted_children(path)
                .iter()
                .map(|p| p.file_name().unwrap().to_str().unwrap().to_string())
                .collect()
        };
        assert_eq!(
            names(&UniversalPath::from(dir.path().to_path_buf())),
            ["a.csv", "b.csv", "sub"]
        );
        assert_eq!(names(&file_url(dir.path())), ["a.csv", "b.csv", "sub"]);
    }

    #[test]
    fn list_dir_children_are_openable() {
        let dir = TempDir::new().unwrap();
        write(&dir, "a.csv", PAYLOAD.as_bytes());
        let children = sorted_children(&file_url(dir.path()));
        assert_eq!(children.len(), 1);
        assert!(children[0].is_remote());
        assert_eq!(children[0].read_to_string().unwrap(), PAYLOAD);
    }

    #[test]
    fn fetch_to_local_from_a_local_path() {
        let dir = TempDir::new().unwrap();
        let src = write(&dir, "src.csv", PAYLOAD.as_bytes());
        let dst = dir.path().join("dst.csv");
        let written = UniversalPath::from(src.clone())
            .fetch_to_local(&dst)
            .unwrap();
        assert_eq!(written, dst);
        assert_eq!(std::fs::read_to_string(&dst).unwrap(), PAYLOAD);
        // Hard-linked rather than copied, as Martian's VDR requires.
        assert_eq!(
            std::fs::metadata(&src).unwrap().ino(),
            std::fs::metadata(&dst).unwrap().ino()
        );
    }

    #[test]
    fn fetch_to_local_through_the_object_store() {
        let dir = TempDir::new().unwrap();
        let src = write(&dir, "src.csv", PAYLOAD.as_bytes());
        let dst_dir = TempDir::new().unwrap();
        let written = file_url(&src).fetch_to_local(dst_dir.path()).unwrap();
        assert_eq!(written, dst_dir.path().join("src.csv"));
        assert_eq!(std::fs::read_to_string(&written).unwrap(), PAYLOAD);
    }

    /// Every file under `root`, as relative paths mapped to their contents.
    fn read_tree(root: &Path) -> std::collections::BTreeMap<PathBuf, Vec<u8>> {
        fn walk(root: &Path, dir: &Path, out: &mut std::collections::BTreeMap<PathBuf, Vec<u8>>) {
            for entry in std::fs::read_dir(dir).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    walk(root, &path, out);
                } else {
                    let relative = path.strip_prefix(root).unwrap().to_path_buf();
                    out.insert(relative, std::fs::read(&path).unwrap());
                }
            }
        }
        let mut out = std::collections::BTreeMap::new();
        walk(root, root, &mut out);
        out
    }

    #[test]
    fn fetch_dir_to_local_copies_a_nested_tree_byte_for_byte() {
        let src = TempDir::new().unwrap();
        std::fs::create_dir_all(src.path().join("star/sub")).unwrap();
        std::fs::create_dir_all(src.path().join("fasta")).unwrap();
        let big: Vec<u8> = (0..3_000_000u32).map(|i| (i % 251) as u8).collect();
        write(&src, "reference.json", b"{\"genomes\": []}");
        write(&src, "fasta/genome.fa", &big);
        write(&src, "star/SA", b"sa");
        write(&src, "star/sub/deep.txt", b"deep");
        write(&src, "empty", b"");

        let dst = TempDir::new().unwrap();
        let out = dst.path().join("reference");
        file_url(src.path()).fetch_dir_to_local(&out).unwrap();
        assert_eq!(read_tree(&out), read_tree(src.path()));
    }

    #[test]
    fn fetch_prefix_skips_directory_placeholders() {
        let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
        runtime().block_on(async {
            for (key, body) in [
                ("ref/", ""),
                ("ref/fasta/", ""),
                ("ref/fasta/genome.fa", "ACGT"),
            ] {
                store
                    .put(&ObjectPath::from(key), body.into())
                    .await
                    .unwrap();
            }
        });
        let dst = tempfile::tempdir().unwrap();
        fetch_prefix(store, &ObjectPath::from("ref"), dst.path()).unwrap();
        assert_eq!(
            std::fs::read_to_string(dst.path().join("fasta/genome.fa")).unwrap(),
            "ACGT"
        );
    }

    #[test]
    fn fetch_dir_to_local_refuses_a_local_path() {
        let src = TempDir::new().unwrap();
        write(&src, "a", b"a");
        let dst = TempDir::new().unwrap();
        let out = dst.path().join("copy");
        assert!(
            UniversalPath::from(src.path())
                .fetch_dir_to_local(&out)
                .is_err()
        );
        assert!(!out.exists());
    }

    #[test]
    fn an_interrupted_write_leaves_no_complete_looking_file() {
        let dir = TempDir::new().unwrap();
        let dst = dir.path().join("genome.fa");
        let chunks = futures::stream::iter(vec![
            Ok(Bytes::from_static(b"ACGT")),
            Err(object_store::Error::Generic {
                store: "test",
                source: "connection reset".into(),
            }),
        ]);
        assert!(runtime().block_on(write_atomically(chunks, &dst)).is_err());
        assert!(std::fs::read_dir(dir.path()).unwrap().next().is_none());
    }

    #[test]
    fn join_appends_a_relative_path() {
        assert_eq!(
            UniversalPath::from("/refs/GRCh38").join("fasta/genome.fa"),
            UniversalPath::from("/refs/GRCh38/fasta/genome.fa")
        );
        for base in ["s3://bucket/refs/GRCh38", "s3://bucket/refs/GRCh38/"] {
            assert_eq!(
                UniversalPath::from(base).join("fasta/genome.fa"),
                UniversalPath::from("s3://bucket/refs/GRCh38/fasta/genome.fa")
            );
        }
    }

    #[test]
    fn clone_is_an_independent_equal_value() {
        for text in ["s3://bucket/dir/reads.fastq.gz", "/mnt/refs/GRCh38"] {
            let path = UniversalPath::from(PathBuf::from(text));
            let clone = path.clone();
            assert_eq!(path, clone);
            assert_eq!(clone.to_string(), text);
            assert_eq!(path.is_remote(), clone.is_remote());
        }
    }

    #[test]
    fn equality_is_by_local_path_or_url() {
        let same = |a: &str, b: &str| {
            UniversalPath::from(PathBuf::from(a)) == UniversalPath::from(PathBuf::from(b))
        };
        assert!(same("s3://bucket/key", "s3://bucket/key"));
        assert!(same("/mnt/refs/GRCh38", "/mnt/refs/GRCh38"));
        assert!(!same("s3://bucket/key", "s3://bucket/other"));
        assert!(!same("s3://bucket/key", "s3://other/key"));
        assert!(!same("/mnt/refs/GRCh38", "/mnt/refs/GRCm39"));
        // A local path and a remote one never match, even for the same file.
        assert!(!same("/tmp/x", "file:///tmp/x"));
    }

    /// The normalization differences called out in `UniversalPath`'s docs, pinned
    /// here so that a change in `url`'s parsing shows up as a test failure
    /// rather than as inputs quietly ceasing to deduplicate.
    #[test]
    fn equality_normalizes_urls_and_local_paths_differently() {
        let same = |a: &str, b: &str| {
            UniversalPath::from(PathBuf::from(a)) == UniversalPath::from(PathBuf::from(b))
        };
        // A trailing slash is part of an S3 key, but not part of a local path.
        assert!(!same("s3://bucket/dir", "s3://bucket/dir/"));
        assert!(same("/mnt/fastqs", "/mnt/fastqs/"));
        // `url` resolves dot segments at parse time; `Path` keeps them.
        assert!(same("s3://bucket/a/../key", "s3://bucket/key"));
        assert!(same("s3://bucket/./key", "s3://bucket/key"));
        assert!(!same("/mnt/a/../fastqs", "/mnt/fastqs"));
        assert!(!same("./fastqs", "fastqs"));
        // The scheme is case-insensitive; the bucket of a non-special scheme
        // is not.
        assert!(same("S3://bucket/key", "s3://bucket/key"));
        assert!(!same("s3://BUCKET/key", "s3://bucket/key"));
        // Percent-encoding is normalized.
        assert!(same("s3://bucket/k ey", "s3://bucket/k%20ey"));
        assert_eq!(
            UniversalPath::from(PathBuf::from("s3://bucket/k ey")).to_string(),
            "s3://bucket/k%20ey"
        );
    }

    #[test]
    fn default_is_an_empty_local_path() {
        let path = UniversalPath::default();
        assert!(!path.is_remote());
        assert!(path.is_empty());
        assert_eq!(path.local_path(), Some(Path::new("")));
    }

    #[test]
    fn is_empty_matches_the_string_representation() {
        assert!(UniversalPath::default().is_empty());
        assert!(UniversalPath::from(PathBuf::from("")).is_empty());
        assert!(!UniversalPath::from(PathBuf::from("x")).is_empty());
        assert!(!UniversalPath::from(PathBuf::from("s3://bucket/key")).is_empty());
    }

    #[test]
    fn from_str_and_from_string_match_from_path_buf() {
        for text in ["s3://bucket/dir/reads.fastq.gz", "/mnt/refs/GRCh38"] {
            let from_path_buf = UniversalPath::from(PathBuf::from(text));
            let from_str = UniversalPath::from(text);
            let from_string = UniversalPath::from(text.to_string());
            assert_eq!(from_path_buf, from_str);
            assert_eq!(from_path_buf, from_string);
            assert_eq!(from_str.is_remote(), from_path_buf.is_remote());
        }
    }

    #[test]
    fn ord_sorts_local_before_remote_each_by_its_own_ordering() {
        let mut paths: Vec<UniversalPath> = ["s3://b/z", "/a/b", "s3://b/a", "/a/a"]
            .into_iter()
            .map(UniversalPath::from)
            .collect();
        paths.sort();
        let sorted: Vec<String> = paths.iter().map(ToString::to_string).collect();
        // Every local path sorts before every remote one, and each group is
        // ordered by its own representation.
        assert_eq!(sorted, ["/a/a", "/a/b", "s3://b/a", "s3://b/z"]);
    }

    /// The regression this closes: comparing by `to_string()` let two values
    /// be `Eq` (via `Path`'s component-based equality) without `cmp`-ing as
    /// `Equal`, since a trailing slash changes the string but not the `Path`.
    #[test]
    fn ord_agrees_with_eq_for_a_trailing_slash() {
        let a = UniversalPath::from("a/b");
        let b = UniversalPath::from("a/b/");
        assert_eq!(a, b);
        assert_eq!(a.cmp(&b), std::cmp::Ordering::Equal);
        assert_eq!(a.partial_cmp(&b), Some(std::cmp::Ordering::Equal));
    }

    #[test]
    fn is_dir_local() {
        let dir = TempDir::new().unwrap();
        write(&dir, "f.csv", b"x");
        std::fs::create_dir(dir.path().join("empty")).unwrap();

        let is_dir = |p: PathBuf| UniversalPath::from(p).is_dir().unwrap();
        assert!(is_dir(dir.path().to_path_buf()));
        // An empty directory is still a directory.
        assert!(is_dir(dir.path().join("empty")));
        assert!(!is_dir(dir.path().join("absent")));
        // A plain file is not a directory.
        assert!(!is_dir(dir.path().join("f.csv")));
    }

    #[test]
    fn is_dir_remote_is_a_non_empty_prefix() {
        let dir = TempDir::new().unwrap();
        write(&dir, "f.csv", b"x");
        std::fs::create_dir(dir.path().join("empty")).unwrap();

        assert!(file_url(dir.path()).is_dir().unwrap());
        assert!(!file_url(&dir.path().join("absent")).is_dir().unwrap());
        // Unlike the local case, an empty directory does not exist remotely --
        // nothing is stored under the prefix -- and neither does a complete
        // object key, which has no children.
        assert!(!file_url(&dir.path().join("empty")).is_dir().unwrap());
        assert!(!file_url(&dir.path().join("f.csv")).is_dir().unwrap());
    }

    /// The same three cases against an object store proper, rather than
    /// `object_store`'s local-filesystem backend.
    #[test]
    fn is_dir_in_an_object_store() {
        let store = InMemory::new();
        runtime()
            .block_on(store.put(&ObjectPath::from("fastqs/r1.fastq.gz"), Bytes::new().into()))
            .unwrap();
        let non_empty = |prefix: &str| {
            !list_children(&store, &ObjectPath::from(prefix))
                .unwrap()
                .is_empty()
        };
        assert!(non_empty("fastqs"));
        assert!(!non_empty("absent"));
        assert!(!non_empty("fastqs/r1.fastq.gz"));
    }

    #[test]
    fn a_symlink_loop_is_neither_a_file_nor_a_dir() {
        let dir = TempDir::new().unwrap();
        let link = dir.path().join("loop");
        std::os::unix::fs::symlink(&link, &link).unwrap();
        let path = UniversalPath::from(link);
        assert!(!path.is_dir().unwrap());
        assert!(!path.is_file().unwrap());
        assert!(!path.exists().unwrap());
    }

    #[test]
    fn a_path_through_a_regular_file_is_neither_a_file_nor_a_dir() {
        let dir = TempDir::new().unwrap();
        let file = write(&dir, "f.csv", b"x");
        let path = UniversalPath::from(file.join("child"));
        assert!(!path.is_dir().unwrap());
        assert!(!path.is_file().unwrap());
        assert!(!path.exists().unwrap());
    }

    #[test]
    fn is_file_local() {
        let dir = TempDir::new().unwrap();
        let path = write(&dir, "f.csv", b"x");
        assert!(UniversalPath::from(path).is_file().unwrap());
        assert!(
            !UniversalPath::from(dir.path().to_path_buf())
                .is_file()
                .unwrap()
        );
        assert!(
            !UniversalPath::from(dir.path().join("absent"))
                .is_file()
                .unwrap()
        );
    }

    #[test]
    fn is_file_remote() {
        let dir = TempDir::new().unwrap();
        let path = write(&dir, "f.csv", b"x");
        assert!(file_url(&path).is_file().unwrap());
        // A directory -- a prefix with contents -- is not a file.
        assert!(!file_url(dir.path()).is_file().unwrap());
        assert!(!file_url(&dir.path().join("absent")).is_file().unwrap());
    }

    /// The same cases against an object store proper, rather than
    /// `object_store`'s local-filesystem backend.
    #[test]
    fn is_file_in_an_object_store() {
        let store = InMemory::new();
        runtime()
            .block_on(store.put(&ObjectPath::from("fastqs/r1.fastq.gz"), Bytes::new().into()))
            .unwrap();
        let head_ok = |key: &str| {
            runtime()
                .block_on(store.head(&ObjectPath::from(key)))
                .is_ok()
        };
        assert!(head_ok("fastqs/r1.fastq.gz"));
        // A prefix is not itself an object with metadata to fetch.
        assert!(!head_ok("fastqs"));
        assert!(!head_ok("absent"));
    }

    #[test]
    fn exists_composes_is_file_and_is_dir() {
        let dir = TempDir::new().unwrap();
        write(&dir, "f.csv", b"x");
        std::fs::create_dir(dir.path().join("empty")).unwrap();

        let exists = |p: PathBuf| UniversalPath::from(p).exists().unwrap();
        assert!(exists(dir.path().join("f.csv")));
        // A local empty directory exists via is_dir(), even though is_file()
        // says no.
        assert!(exists(dir.path().join("empty")));
        assert!(exists(dir.path().to_path_buf()));
        assert!(!exists(dir.path().join("absent")));

        assert!(file_url(&dir.path().join("f.csv")).exists().unwrap());
        assert!(file_url(dir.path()).exists().unwrap());
        // Unlike the local case, a remote empty directory is indistinguishable
        // from an absent one -- neither is_file() nor is_dir() has anything
        // to find.
        assert!(!file_url(&dir.path().join("empty")).exists().unwrap());
        assert!(!file_url(&dir.path().join("absent")).exists().unwrap());
    }

    #[test]
    fn open_maybe_compressed_plain() {
        let dir = TempDir::new().unwrap();
        let path = write(&dir, "plain.csv", PAYLOAD.as_bytes());
        assert_eq!(
            decompress_to_string(&UniversalPath::from(path.clone())),
            PAYLOAD
        );
        assert_eq!(decompress_to_string(&file_url(&path)), PAYLOAD);
    }

    #[test]
    fn open_maybe_compressed_gzip() {
        let dir = TempDir::new().unwrap();
        let path = write(&dir, "payload.csv.gz", &gzip(PAYLOAD));
        assert_eq!(
            decompress_to_string(&UniversalPath::from(path.clone())),
            PAYLOAD
        );
        assert_eq!(decompress_to_string(&file_url(&path)), PAYLOAD);
    }

    #[test]
    fn open_maybe_compressed_zstd() {
        let dir = TempDir::new().unwrap();
        let compressed = zstd::encode_all(PAYLOAD.as_bytes(), 3).unwrap();
        let path = write(&dir, "payload.csv.zst", &compressed);
        assert_eq!(
            decompress_to_string(&UniversalPath::from(path.clone())),
            PAYLOAD
        );
        assert_eq!(decompress_to_string(&file_url(&path)), PAYLOAD);
    }

    #[test]
    fn open_maybe_compressed_rejects_a_mismatched_extension() {
        let dir = TempDir::new().unwrap();
        let path = write(&dir, "payload.csv.gz", PAYLOAD.as_bytes());
        for path in [UniversalPath::from(path.clone()), file_url(&path)] {
            let err = path.open_maybe_compressed().err().unwrap().to_string();
            assert!(err.contains("gz"), "{err}");
            assert!(err.contains("uncompressed"), "{err}");
        }
    }

    #[test]
    fn open_maybe_compressed_gzip_larger_than_the_prefetch_depth() {
        let dir = TempDir::new().unwrap();
        let payload = PAYLOAD.repeat(1 << 16);
        let path = write(&dir, "big.csv.gz", &gzip(&payload));
        assert_eq!(decompress_to_string(&file_url(&path)), payload);
    }
}
