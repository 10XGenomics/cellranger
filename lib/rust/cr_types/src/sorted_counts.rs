//! Counts of keys stored on disk as key-sorted `(key, count)` streams.
//!
//! Key-sorted streams can be merged and summed with a k-way merge whose memory
//! is bounded by the number of streams rather than by the number of distinct
//! keys. [`SpillingHistogram`] builds such streams while counting, so that a
//! histogram over an unbounded key space never holds more than a fixed number
//! of keys in memory.

use anyhow::Result;
use itertools::Itertools;
use martian::MartianFileType;
use martian_filetypes::bin_file::BinaryFormat;
use martian_filetypes::{LazyFileTypeIO, LazyWrite};
use metric::{Histogram, OrderedHistogram, SimpleHistogram};
use serde::Serialize;
use serde::de::DeserializeOwned;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::hash::Hash;
use std::iter::Peekable;
use std::marker::PhantomData;
use std::ops::AddAssign;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

/// A file of `(key, count)` pairs in ascending key order, with each key at most
/// once. The pairs can be streamed item by item.
pub type SortedCountsFile<F, K> = BinaryFormat<F, Vec<(K, usize)>>;

/// Write `items`, which must be in strictly ascending key order, to `path`.
pub fn write_sorted_counts<F, K>(
    items: impl Iterator<Item = (K, usize)>,
    path: &Path,
) -> Result<SortedCountsFile<F, K>>
where
    F: MartianFileType + 'static,
    K: Serialize + DeserializeOwned + 'static,
{
    let file: SortedCountsFile<F, K> = path.into();
    let mut writer = file.lazy_writer()?;
    for item in items {
        writer.write_item(&item)?;
    }
    writer.finish()?;
    Ok(file)
}

/// Write an [`OrderedHistogram`] to `path`.
pub fn write_sorted_counts_from_ordered_histogram<F, K>(
    hist: &OrderedHistogram<K>,
    path: &Path,
) -> Result<SortedCountsFile<F, K>>
where
    F: MartianFileType + 'static,
    K: Ord + Hash + Clone + Serialize + DeserializeOwned + 'static,
{
    write_sorted_counts(
        hist.iter()
            .map(|(key, count)| (key.clone(), count.count() as usize)),
        path,
    )
}

/// Write a [`SimpleHistogram`] to `path` in ascending key order.
///
/// Sorts a vector of references to the keys alone (8 bytes per key) and looks
/// up each count while writing, so the only additional memory is that vector.
pub fn write_sorted_counts_from_histogram<F, K>(
    hist: &SimpleHistogram<K>,
    path: &Path,
) -> Result<SortedCountsFile<F, K>>
where
    F: MartianFileType + 'static,
    K: Ord + Hash + Clone + Serialize + DeserializeOwned + 'static,
{
    let mut keys: Vec<&K> = hist.iter().map(|(key, _)| key).collect();
    keys.sort_unstable();
    write_sorted_counts(
        keys.into_iter()
            .map(|key| (key.clone(), hist.get(key) as usize)),
        path,
    )
}

/// Merge sorted count files into one at `path`, summing the counts of keys that
/// appear in more than one input. Memory is bounded by the number of inputs.
pub fn merge_sorted_counts_files<F, K>(
    files: &[SortedCountsFile<F, K>],
    path: &Path,
) -> Result<SortedCountsFile<F, K>>
where
    F: MartianFileType + 'static,
    K: Ord + Serialize + DeserializeOwned + 'static,
{
    let readers: Vec<_> = files
        .iter()
        .map(LazyFileTypeIO::lazy_reader)
        .try_collect()?;
    MergeSortedCounts::from_readers(readers)
        .process_results(|counts| write_sorted_counts(counts, path))?
}

/// Sum the counts of each key across sorted count files and return the `n` keys
/// with the greatest total count, in no particular order.
///
/// Among keys with equal counts, greater keys are preferred, matching
/// [`Histogram::top_n`]. Memory is bounded by the number of files and `n`.
pub fn top_n_sorted_counts<F, K>(
    files: &[SortedCountsFile<F, K>],
    n: usize,
) -> Result<Vec<(K, usize)>>
where
    F: MartianFileType + 'static,
    K: Ord + Serialize + DeserializeOwned + 'static,
{
    let readers: Vec<_> = files
        .iter()
        .map(LazyFileTypeIO::lazy_reader)
        .try_collect()?;

    // Min-heap of the greatest `(count, key)` pairs seen so far.
    let mut top = BinaryHeap::with_capacity(n + 1);
    for item in MergeSortedCounts::from_readers(readers) {
        let (key, count) = item?;
        top.push(Reverse((count, key)));
        if top.len() > n {
            let _ = top.pop();
        }
    }
    Ok(top
        .into_iter()
        .map(|Reverse((count, key))| (key, count))
        .collect())
}

/// K-way merge key-sorted readers into one key-sorted stream. An `Err` is
/// always yielded ahead of any pending item so that errors surface promptly.
pub(crate) fn merge_sorted_readers<K, C, R>(readers: Vec<R>) -> impl Iterator<Item = Result<(K, C)>>
where
    K: Ord,
    R: Iterator<Item = Result<(K, C)>> + 'static,
{
    readers.into_iter().kmerge_by(|a, b| match (a, b) {
        (Err(_), _) => true,
        (_, Err(_)) => false,
        (Ok((a, _)), Ok((b, _))) => a < b,
    })
}

/// An iterator that merges multiple fallible streams of key-sorted counts,
/// yielding each distinct key once, in ascending order, with its counts summed.
pub struct MergeSortedCounts<K, C = usize> {
    #[expect(clippy::type_complexity)]
    merged_reader: Peekable<Box<dyn Iterator<Item = Result<(K, C)>>>>,
}

impl<K: Ord + 'static, C: AddAssign + 'static> MergeSortedCounts<K, C> {
    /// Create a count merger from a collection of individually sorted readers.
    pub fn from_readers<T>(readers: Vec<T>) -> Self
    where
        T: Iterator<Item = Result<(K, C)>> + 'static,
    {
        Self {
            merged_reader: (Box::new(merge_sorted_readers(readers))
                as Box<dyn Iterator<Item = Result<(K, C)>>>)
                .peekable(),
        }
    }

    /// Create a count merger from a single sorted reader.
    pub fn new<T>(sorted_reader: T) -> Self
    where
        T: Iterator<Item = Result<(K, C)>> + 'static,
    {
        Self {
            merged_reader: (Box::new(sorted_reader) as Box<dyn Iterator<Item = Result<(K, C)>>>)
                .peekable(),
        }
    }
}

// Groups adjacent equal keys without consuming the whole stream, and returns an
// error as soon as it is encountered rather than emitting a partial sum.
impl<K: Ord, C: AddAssign> Iterator for MergeSortedCounts<K, C> {
    type Item = Result<(K, C)>;

    fn next(&mut self) -> Option<Self::Item> {
        // Get the first item in the next group.
        let (key, mut count) = match self.merged_reader.next() {
            None => {
                // End of iteration.
                return None;
            }
            Some(Err(err)) => {
                // Encountered an error.
                return Some(Err(err));
            }
            Some(Ok(item)) => item,
        };

        // Consume items as long as they match the current key, or are errors.
        while let Some(next_result) = self.merged_reader.next_if(|next_result| match next_result {
            Ok((next_key, _)) => *next_key == key,
            Err(_) => true,
        }) {
            match next_result {
                Err(err) => {
                    return Some(Err(err));
                }
                Ok((_, next_count)) => {
                    count += next_count;
                }
            }
        }

        Some(Ok((key, count)))
    }
}

/// Allocates distinct paths for the sorted runs written by the
/// [`SpillingHistogram`]s of one [`SpillingHistogramFactory`].
#[derive(Debug)]
struct RunPaths {
    prefix: PathBuf,
    next: AtomicUsize,
}

impl RunPaths {
    fn next_path(&self) -> PathBuf {
        let i = self.next.fetch_add(1, Ordering::Relaxed);
        let mut name = self.prefix.file_name().unwrap_or_default().to_owned();
        name.push(format!("_{i}"));
        self.prefix.with_file_name(name)
    }
}

/// The maximum number of sorted runs that [`SpillingHistogram::finish`] opens at
/// once. More runs are merged in rounds, which bounds open file descriptors.
const MAX_RUNS_PER_MERGE: usize = 64;

/// Creates [`SpillingHistogram`]s that share a key limit and a run-path
/// allocator, for example one histogram per worker thread. Histograms from the
/// same factory never write to the same path, so they can be combined with
/// [`SpillingHistogram::merge`].
pub struct SpillingHistogramFactory<F, K> {
    max_keys_in_memory: usize,
    run_paths: Arc<RunPaths>,
    phantom: PhantomData<fn() -> (F, K)>,
}

impl<F, K> Clone for SpillingHistogramFactory<F, K> {
    fn clone(&self) -> Self {
        Self {
            max_keys_in_memory: self.max_keys_in_memory,
            run_paths: Arc::clone(&self.run_paths),
            phantom: PhantomData,
        }
    }
}

impl<F, K> SpillingHistogramFactory<F, K>
where
    F: MartianFileType + 'static,
    K: Ord + Hash + Clone + Serialize + DeserializeOwned + 'static,
{
    /// Each histogram holds at most `max_keys_in_memory` distinct keys in its
    /// active histogram. Sorted runs are written to paths formed by appending
    /// `_<n>` and the file type's extension to `run_path_prefix`.
    pub fn new(max_keys_in_memory: usize, run_path_prefix: PathBuf) -> Self {
        assert!(max_keys_in_memory > 0);
        Self {
            max_keys_in_memory,
            run_paths: Arc::new(RunPaths {
                prefix: run_path_prefix,
                next: AtomicUsize::new(0),
            }),
            phantom: PhantomData,
        }
    }

    /// Create an empty histogram.
    pub fn create(&self) -> SpillingHistogram<F, K> {
        SpillingHistogram {
            active: SimpleHistogram::default(),
            runs: Vec::new(),
            max_keys_in_memory: self.max_keys_in_memory,
            run_paths: Arc::clone(&self.run_paths),
        }
    }
}

/// A histogram that holds at most `max_keys_in_memory` distinct keys in memory
/// while counting.
///
/// When the active histogram reaches that size it is written to disk as a
/// sorted run, emptied, and reused. [`SpillingHistogram::finish`] k-way merges
/// the runs into a single sorted count file, so the total counts equal those of
/// one in-memory [`SimpleHistogram`] fed the same keys.
///
/// Several histograms from one [`SpillingHistogramFactory`] can be combined
/// with [`SpillingHistogram::merge`], for example to fold per-worker counts.
#[derive(Debug)]
pub struct SpillingHistogram<F, K>
where
    F: MartianFileType,
    K: Ord + Hash + Serialize + DeserializeOwned,
{
    /// The histogram currently being counted into; always holds fewer than
    /// `max_keys_in_memory` keys between calls.
    active: SimpleHistogram<K>,
    /// Sorted runs written so far.
    runs: Vec<SortedCountsFile<F, K>>,
    max_keys_in_memory: usize,
    run_paths: Arc<RunPaths>,
}

impl<F, K> SpillingHistogram<F, K>
where
    F: MartianFileType + 'static,
    K: Ord + Hash + Clone + Serialize + DeserializeOwned + 'static,
{
    /// Create a single histogram. Use a [`SpillingHistogramFactory`] for
    /// histograms that will be combined with [`SpillingHistogram::merge`].
    pub fn new(max_keys_in_memory: usize, run_path_prefix: PathBuf) -> Self {
        SpillingHistogramFactory::new(max_keys_in_memory, run_path_prefix).create()
    }

    /// Count one occurrence of `key`, writing a sorted run if the active
    /// histogram reaches its size limit.
    pub fn observe_owned(&mut self, key: K) -> Result<()> {
        self.active.observe_owned(key);
        self.spill_if_full()
    }

    /// Return true if no keys have been counted.
    pub fn is_empty(&self) -> bool {
        self.active.is_empty() && self.runs.is_empty()
    }

    /// Add the counts and runs of `other`, which must come from the same
    /// [`SpillingHistogramFactory`]. Writes a sorted run whenever the active
    /// histogram reaches its size limit, as [`SpillingHistogram::observe_owned`]
    /// does.
    pub fn merge(&mut self, other: Self) -> Result<()> {
        assert!(
            Arc::ptr_eq(&self.run_paths, &other.run_paths),
            "only SpillingHistograms from the same factory may be merged"
        );
        self.runs.extend(other.runs);
        for (key, count) in other.active {
            self.active.observe_by_owned(key, count.count());
            self.spill_if_full()?;
        }
        Ok(())
    }

    /// Write the active histogram as a sorted run if it has reached its size
    /// limit, then empty it while keeping its allocation for the next run.
    fn spill_if_full(&mut self) -> Result<()> {
        if self.active.len() >= self.max_keys_in_memory {
            self.runs.push(write_sorted_counts_from_histogram(
                &self.active,
                &self.run_paths.next_path(),
            )?);
            self.active.retain(|_, _| false);
        }
        Ok(())
    }

    /// Write all counts to a single sorted count file at `path` and delete the
    /// intermediate runs. The file is written even when there are no counts.
    /// If an error is returned, intermediate runs may remain on disk.
    pub fn finish(self, path: &Path) -> Result<SortedCountsFile<F, K>> {
        let Self {
            active,
            mut runs,
            run_paths,
            ..
        } = self;
        if runs.is_empty() {
            return write_sorted_counts_from_histogram(&active, path);
        }
        if !active.is_empty() {
            runs.push(write_sorted_counts_from_histogram(
                &active,
                &run_paths.next_path(),
            )?);
        }
        while runs.len() > MAX_RUNS_PER_MERGE {
            let batch: Vec<_> = runs.drain(..MAX_RUNS_PER_MERGE).collect();
            runs.push(merge_sorted_counts_files(&batch, &run_paths.next_path())?);
            remove_files(batch)?;
        }
        let file = merge_sorted_counts_files(&runs, path)?;
        remove_files(runs)?;
        Ok(file)
    }
}

fn remove_files<F: MartianFileType, K>(files: Vec<SortedCountsFile<F, K>>) -> Result<()> {
    for file in files {
        std::fs::remove_file(&file)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use martian_derive::martian_filetype;
    use metric::Metric;
    use serde::Deserialize;

    martian_filetype!(TestCounts, "tc");

    fn read_all(file: &SortedCountsFile<TestCounts, String>) -> Result<Vec<(String, usize)>> {
        file.lazy_reader()?.try_collect()
    }

    fn sorted_expected(keys: &[&str]) -> Vec<(String, usize)> {
        let mut hist = SimpleHistogram::default();
        for key in keys {
            hist.observe_owned((*key).to_string());
        }
        hist.into_iter()
            .map(|(key, count)| (key, count.count() as usize))
            .sorted()
            .collect()
    }

    #[test]
    fn test_write_sorted_counts_from_histogram_sorts_keys() -> Result<()> {
        let keys = ["GGG", "AAA", "CCC", "AAA", "TTT", "GGG", "AAA"];
        let dir = tempfile::tempdir()?;
        let mut hist = SimpleHistogram::default();
        for key in keys {
            hist.observe_owned(key.to_string());
        }
        let file: SortedCountsFile<TestCounts, String> =
            write_sorted_counts_from_histogram(&hist, &dir.path().join("out"))?;
        assert_eq!(read_all(&file)?, sorted_expected(&keys));
        Ok(())
    }

    #[test]
    fn test_merge_sorted_counts_files_sums_counts() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let chunks: [&[&str]; 3] = [
            &["AAA", "AAA", "CCC", "GGG", "TTT", "TTT"],
            &["AAA", "ACG", "GGG", "TGA", "TGA", "TTT"],
            &[],
        ];
        let mut files = Vec::new();
        for (i, chunk) in chunks.iter().enumerate() {
            let mut hist = SimpleHistogram::default();
            for key in *chunk {
                hist.observe_owned((*key).to_string());
            }
            files.push(write_sorted_counts_from_histogram(
                &hist,
                &dir.path().join(format!("{i}")),
            )?);
        }
        let merged = merge_sorted_counts_files(&files, &dir.path().join("out"))?;
        let all: Vec<&str> = chunks.concat();
        assert_eq!(read_all(&merged)?, sorted_expected(&all));
        Ok(())
    }

    #[test]
    fn test_spilling_histogram_matches_in_memory_counts() -> Result<()> {
        let keys = [
            "GGG", "AAA", "CCC", "AAA", "TTT", "GGG", "ACG", "AAA", "CAT", "TTT", "TGA", "CCC",
            "GTA", "AAA", "CTA",
        ];
        let expected = sorted_expected(&keys);

        for max_keys in [1, 2, 3, 5, 100] {
            for n_workers in [1, 2, 3] {
                let dir = tempfile::tempdir()?;
                let factory: SpillingHistogramFactory<TestCounts, String> =
                    SpillingHistogramFactory::new(max_keys, dir.path().join("run"));
                let mut workers: Vec<_> = (0..n_workers).map(|_| factory.create()).collect();
                for (i, key) in keys.iter().enumerate() {
                    workers[i % n_workers].observe_owned((*key).to_string())?;
                }
                let mut merged = factory.create();
                for worker in workers {
                    merged.merge(worker)?;
                }
                let file = merged.finish(&dir.path().join("out"))?;

                assert_eq!(
                    read_all(&file)?,
                    expected,
                    "max_keys = {max_keys}, n_workers = {n_workers}"
                );
                // Only the output file remains.
                assert_eq!(std::fs::read_dir(dir.path())?.count(), 1);
            }
        }
        Ok(())
    }

    #[test]
    fn test_spilling_histogram_merges_runs_in_rounds() -> Result<()> {
        let keys: Vec<String> = (0..(3 * MAX_RUNS_PER_MERGE + 5))
            .flat_map(|i| [format!("{i:05}"), format!("{:05}", i / 2)])
            .collect();
        let key_refs: Vec<&str> = keys.iter().map(String::as_str).collect();

        let dir = tempfile::tempdir()?;
        let mut hist: SpillingHistogram<TestCounts, String> =
            SpillingHistogram::new(1, dir.path().join("run"));
        for key in &keys {
            hist.observe_owned(key.clone())?;
        }
        assert!(hist.runs.len() > 2 * MAX_RUNS_PER_MERGE);
        let file = hist.finish(&dir.path().join("out"))?;

        assert_eq!(read_all(&file)?, sorted_expected(&key_refs));
        assert_eq!(std::fs::read_dir(dir.path())?.count(), 1);
        Ok(())
    }

    #[test]
    fn test_spilling_histogram_empty_writes_empty_file() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let hist: SpillingHistogram<TestCounts, String> =
            SpillingHistogram::new(4, dir.path().join("run"));
        let file = hist.finish(&dir.path().join("out"))?;
        assert!(file.exists());
        assert!(read_all(&file)?.is_empty());
        Ok(())
    }

    #[test]
    fn test_top_n_sorted_counts_matches_histogram_top_n() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let chunks: [&[&str]; 3] = [
            &["AAA", "AAA", "CCC", "GGG", "TTT", "TTT"],
            &["AAA", "ACG", "GGG", "TGA", "TGA", "TTT"],
            &["CAT", "CAT", "CCC", "CCC"],
        ];
        let mut files = Vec::new();
        let mut all: SimpleHistogram<String> = SimpleHistogram::default();
        for (i, chunk) in chunks.iter().enumerate() {
            let mut hist = SimpleHistogram::default();
            for key in *chunk {
                hist.observe_owned((*key).to_string());
            }
            files.push(write_sorted_counts_from_histogram::<TestCounts, _>(
                &hist,
                &dir.path().join(format!("{i}")),
            )?);
            all.merge(hist);
        }
        for n in [0, 1, 2, 3, 4, 100] {
            let actual: Vec<_> = top_n_sorted_counts(&files, n)?
                .into_iter()
                .sorted()
                .collect();
            let expected: Vec<_> = all
                .top_n(n)
                .into_iter()
                .map(|(key, count)| (key, count.count() as usize))
                .sorted()
                .collect();
            assert_eq!(actual, expected, "n = {n}");
        }
        Ok(())
    }
}
