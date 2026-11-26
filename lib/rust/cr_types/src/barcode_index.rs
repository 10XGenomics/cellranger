//! Types for dealing with 10x barcodes.

use crate::LibraryType;
use crate::sorted_counts::{
    MergeSortedCounts, SortedCountsFile, SpillingHistogram, merge_sorted_counts_files,
    merge_sorted_readers, write_sorted_counts_from_ordered_histogram,
};
use anyhow::{Result, anyhow};
use barcode::Barcode;
use io::hard_link_file;
use itertools::Itertools;
use martian::{AsMartianBlanketType, AsMartianPrimaryType, MartianBlanketType};
use martian_derive::MartianStruct;
use martian_filetypes::bin_file::BinaryFormat;
use martian_filetypes::{LazyFileTypeIO, LazyWrite};
use metric::{OrderedHistogram, TxHashMap, TxHashSet};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

mod filetypes {
    use martian_derive::martian_filetype;
    use serde::{Deserialize, Serialize};
    martian_filetype!(BarcodeIndexFile, "bi");
    martian_filetype!(SortedBarcodeCount, "sbc");
}
pub use filetypes::{BarcodeIndexFile, SortedBarcodeCount};

/// Barcode counts in ascending barcode order.
pub type SortedBarcodeCountFile = SortedCountsFile<SortedBarcodeCount, Barcode>;

/// A barcode histogram that spills to disk and finishes as a [`SortedBarcodeCountFile`].
pub type SpillingBarcodeHistogram = SpillingHistogram<SortedBarcodeCount, Barcode>;

/// A map of library type to sorted barcode count file for that library type.
///
/// The purpose of this type is to permit streaming all of the barcode counts
/// in sorted order in constant memory, as well as merging two or more collections
/// of counts in a constant-memory stream.
#[derive(Clone, Serialize, Deserialize)]
pub struct PerLibrarySortedBarcodeCounts(TxHashMap<LibraryType, SortedBarcodeCountFile>);

// Need to manually implement this since derive doesn't handle newtype structs.
impl AsMartianBlanketType for PerLibrarySortedBarcodeCounts {
    fn as_martian_blanket_type() -> MartianBlanketType {
        MartianBlanketType::TypedMap(Box::new(SortedBarcodeCountFile::as_martian_blanket_type()))
    }
}

impl PerLibrarySortedBarcodeCounts {
    /// Return an iterator of sorted barcode counts for the provided library type.
    ///
    /// Returns Err if the library type isn't in the collection.
    pub fn iter_for_library(
        &self,
        library_type: LibraryType,
    ) -> Result<impl Iterator<Item = Result<(Barcode, usize)>> + use<>> {
        self.0
            .get(&library_type)
            .ok_or_else(|| anyhow!("sorted barcode counts not present for {library_type}"))?
            .lazy_reader()
    }

    /// Return iterators of sorted barcode counts for all library types.
    pub fn iter_each_lib(
        &self,
    ) -> Result<TxHashMap<LibraryType, impl Iterator<Item = Result<(Barcode, usize)>> + use<>>>
    {
        self.0
            .iter()
            .map(|(lib_type, f)| anyhow::Ok((*lib_type, f.lazy_reader()?)))
            .collect()
    }

    /// Return an iterator of sorted barcodes from all library types.
    /// The barcodes will be deduplicated.
    pub fn iter_barcodes(&self) -> Result<impl Iterator<Item = Result<Barcode>> + use<>> {
        Ok(merge_sorted_readers(self.readers()?)
            .map(|result| result.map(|(barcode, _count)| barcode))
            .dedup_by(dedup_results))
    }

    /// Return an iterator that merges all barcode counts from all library types.
    /// The counts will come in barcode-sorted order.
    pub fn iter_counts(&self) -> Result<MergeSortedCounts<Barcode>> {
        Ok(MergeSortedCounts::from_readers(self.readers()?))
    }

    /// Return an iterator over the library types.
    pub fn library_types(&self) -> impl Iterator<Item = LibraryType> + '_ {
        self.0.keys().copied()
    }

    /// Open readers for all files, in a consistent order.
    fn readers(&self) -> Result<Vec<impl Iterator<Item = Result<(Barcode, usize)>> + use<>>> {
        Ok(self
            .iter_each_lib()?
            .into_iter()
            .sorted_by_key(|(lib_type, _)| *lib_type)
            .map(|(_, r)| r)
            .collect())
    }

    /// Write a collection of ordered count histograms to disk.
    ///
    /// Call the provided make_path closure to create paths for each file.
    pub fn write_histograms(
        histograms: &TxHashMap<LibraryType, OrderedHistogram<Barcode>>,
        make_path: impl Fn(LibraryType) -> PathBuf,
    ) -> Result<Self> {
        let mut files = TxHashMap::default();
        for (library_type, hist) in histograms {
            let file = write_sorted_counts_from_ordered_histogram(hist, &make_path(*library_type))?;
            files.insert(*library_type, file);
        }
        Ok(Self(files))
    }

    /// Merge a collection of per-lib input counts into a single output collection.
    ///
    /// This operation may hardlink the input files directly into output paths
    /// for any library type that only has one input file, avoiding the need to
    /// stream anything.
    ///
    /// This is streamed directly from/to disk in constant memory.
    /// Call the provided make_path closure to create paths for each file.
    pub fn merge(
        per_libs: impl Iterator<Item = Self>,
        make_path: impl Fn(LibraryType) -> PathBuf,
    ) -> Result<Self> {
        Self::merge_from_iter(
            per_libs.flat_map(|per_lib| per_lib.0.into_iter()),
            make_path,
        )
    }

    /// Merge an iterator of per-lib input counts into a single output collection.
    ///
    /// This operation may hardlink the input files directly into output paths
    /// for any library type that only has one input file, avoiding the need to
    /// stream anything.
    ///
    /// This is streamed directly from/to disk in constant memory.
    /// Call the provided make_path closure to create paths for each file.
    pub fn merge_from_iter(
        collections: impl Iterator<Item = (LibraryType, SortedBarcodeCountFile)>,
        make_path: impl Fn(LibraryType) -> PathBuf,
    ) -> Result<Self> {
        // Collect all of the input files for each library type.
        let files_by_lib_type = collections.into_group_map();

        let mut output_files = TxHashMap::default();
        for (library_type, input_files) in files_by_lib_type {
            let path = SortedBarcodeCountFile::from(make_path(library_type));
            // Optimization - if we only have one input file, there's no neeed to merge.
            // Hardlink the file into the output path, falling back to copy if
            // unsupported.
            let output_file = if let [input_file] = input_files.as_slice() {
                hard_link_file(input_file, &path)?;
                path
            } else {
                // Merge-stream the input files.
                merge_sorted_counts_files(&input_files, &path)?
            };
            output_files.insert(library_type, output_file);
        }
        Ok(Self(output_files))
    }

    /// Return the underlying file map.
    pub fn files(&self) -> &TxHashMap<LibraryType, SortedBarcodeCountFile> {
        &self.0
    }
}

/// A function to pass to Itertools::dedup_by that handles deduping
/// a stream of Result<T> by never deduping Err.
///
/// The items in each Ok are deduped by direct comparison.
pub fn dedup_results<T: Eq, E>(a: &Result<T, E>, b: &Result<T, E>) -> bool {
    match (a, b) {
        (Err(_), _) | (_, Err(_)) => false,
        (Ok(bc0), Ok(bc1)) => bc0 == bc1,
    }
}

/// Martian file type for a binary barcode index.
pub type BarcodesFormat = BinaryFormat<BarcodeIndexFile, Vec<Barcode>>;

/// On-disk representation of the BarcodeIndex.
///
/// By storing as a streamable sorted vec, we can write the index in constant
/// memory from a pre-sorted collection, and we can also stream the index if
/// we don't need the by-barcode lookup.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BarcodeIndexFormat(BarcodesFormat);

impl BarcodeIndexFormat {
    /// Write the barcode index from a sorted iterator of barcodes.
    ///
    /// Return the path, and the total number of barcodes.
    pub fn write(
        path: &Path,
        sorted_bc_iter: impl Iterator<Item = Barcode>,
    ) -> Result<BarcodeIndexOutput> {
        let file: BinaryFormat<BarcodeIndexFile, Vec<Barcode>> = path.into();
        let mut writer = file.lazy_writer()?;
        // FIXME: the writer already tracks count privately
        let mut count = 0;
        for bc in sorted_bc_iter {
            writer.write_item(&bc)?;
            count += 1;
        }
        writer.finish()?;
        Ok(BarcodeIndexOutput {
            index: Self(file),
            num_barcodes: count,
        })
    }

    /// Read the barcode index.
    pub fn read(&self) -> Result<BarcodeIndex> {
        self.0
            .lazy_reader()?
            .process_results(|bc_iter| BarcodeIndex::from_sorted(bc_iter))
    }

    /// Stream the sorted barcodes from disk item by item.
    pub fn lazy_reader(&self) -> Result<impl Iterator<Item = Result<Barcode>> + use<>> {
        self.0.lazy_reader()
    }
}

impl AsMartianPrimaryType for BarcodeIndexFormat {
    fn as_martian_primary_type() -> martian::MartianPrimaryType {
        BarcodesFormat::as_martian_primary_type()
    }
}

impl AsRef<Path> for BarcodeIndexFormat {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

/// A data structure to assist with looking up the numeric index for a barcode.
///
/// The index is created by enumerating all sorted barcodes.
#[derive(Debug, Clone)]
pub struct BarcodeIndex {
    index: BTreeMap<Barcode, usize>,
}

impl BarcodeIndex {
    /// Construct a barcode index from a unique, sorted iterator of barcodes.
    ///
    /// The caller must ensure that the iterator is producing sorted, deduped barcodes.
    pub fn from_sorted(bc_iter: impl IntoIterator<Item = Barcode>) -> Self {
        Self {
            index: bc_iter
                .into_iter()
                .enumerate()
                .map(|(index, bc)| (bc, index))
                .collect(),
        }
    }

    /// Return the numerical index of the specified barcode.
    pub fn get(&self, barcode: &Barcode) -> Option<usize> {
        self.index.get(barcode).copied()
    }

    /// Return the numerical index of the specified barcode.
    ///
    /// Panic if the barcode is not in the index.
    pub fn must_get(&self, barcode: &Barcode) -> usize {
        self.get(barcode)
            .ok_or_else(|| format!("barcode {barcode} not in index"))
            .unwrap()
    }

    /// Return an iterator of the sorted barcodes in index order.
    pub fn sorted_barcodes(&self) -> impl Iterator<Item = Barcode> + '_ {
        self.index.keys().copied()
    }

    /// Return an indicator vector corresponding to a set of barcodes
    /// A vector of bools returned where index i is true if
    /// sorted_barcodes[i] is in the set. Else false.
    /// If the set contains barcodes not in the BarcodeIndex, this is
    /// not caught
    pub fn into_indicator_vec(&self, filter_set: &TxHashSet<Barcode>) -> Vec<bool> {
        self.index.keys().map(|x| filter_set.contains(x)).collect()
    }

    /// Return whether this index contains no barcodes.
    pub fn is_empty(&self) -> bool {
        self.index.is_empty()
    }

    /// Return the number of barcodes.
    pub fn len(&self) -> usize {
        self.index.len()
    }
}

/// Data structure returned after construction of BarcodeIndex.
/// Includes the total number of barcodes in the index.
#[expect(missing_docs)]
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct BarcodeIndexOutput {
    pub index: BarcodeIndexFormat,
    pub num_barcodes: usize,
}

impl BarcodeIndexOutput {
    /// Hardlink or copy this output into a new path.
    pub fn hardlink_or_copy(&self, path: &Path) -> Result<Self> {
        let path = BarcodesFormat::from(path);
        hard_link_file(self.index.as_ref(), &path)?;
        Ok(Self {
            index: BarcodeIndexFormat(path),
            num_barcodes: self.num_barcodes,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use barcode::BcSeq;
    use metric::Histogram;
    use same_file::is_same_file;

    fn bc(seq: &[u8]) -> Barcode {
        Barcode::with_seq(1, BcSeq::from_bytes(seq), true)
    }

    #[test]
    fn test_into_indicator_vec() {
        let vec_of_barcodes = vec![bc(b"A"), bc(b"G"), bc(b"T")];

        let query_vec_of_barcodes = vec![bc(b"G"), bc(b"A"), bc(b"C")];
        let b_index = BarcodeIndex::from_sorted(vec_of_barcodes);
        let set_of_barcodes = TxHashSet::from_iter(query_vec_of_barcodes);
        assert_eq!(
            b_index.into_indicator_vec(&set_of_barcodes),
            vec![true, true, false]
        );
    }

    fn make_hist(count_pairs: &[(Barcode, usize)]) -> OrderedHistogram<Barcode> {
        let mut hist = OrderedHistogram::default();
        for (bc, count) in count_pairs {
            hist.observe_by(bc, *count as i64);
        }
        hist
    }

    /// Test all key functions of sorted barcode counts.
    #[test]
    fn test_per_library_sorted_barcode_counts() -> Result<()> {
        let counts0 = [(bc(b"A"), 1), (bc(b"C"), 3), (bc(b"G"), 4)];
        let counts1 = [(bc(b"G"), 1), (bc(b"T"), 7)];
        let counts2 = [(bc(b"AA"), 11), (bc(b"CC"), 13)];

        let hists: TxHashMap<_, _> = [
            (LibraryType::Gex, make_hist(&counts0)),
            (LibraryType::Antibody, make_hist(&counts1)),
            (LibraryType::Crispr, make_hist(&counts2)),
        ]
        .into_iter()
        .collect();

        let dir = tempfile::tempdir()?;

        let per_lib = PerLibrarySortedBarcodeCounts::write_histograms(
            &hists,
            path_maker(dir.path(), "hists"),
        )?;

        let assert_lib_eq = |lib_type, counts| {
            let pulled_counts: Vec<_> = per_lib
                .iter_for_library(lib_type)
                .unwrap()
                .try_collect()
                .unwrap();
            assert_eq!(counts, pulled_counts.as_slice());
        };

        assert_lib_eq(LibraryType::GeneExpression, counts0.as_slice());
        assert_lib_eq(LibraryType::Antibody, counts1.as_slice());
        assert_lib_eq(LibraryType::Crispr, counts2.as_slice());

        // Ensure we merge correctly.
        let counts: Vec<_> = per_lib.iter_counts()?.try_collect()?;

        let expected_counts = vec![
            (bc(b"A"), 1),
            (bc(b"AA"), 11),
            (bc(b"C"), 3),
            (bc(b"CC"), 13),
            (bc(b"G"), 5),
            (bc(b"T"), 7),
        ];

        assert_eq!(counts, expected_counts);

        let barcodes: Vec<_> = per_lib.iter_barcodes()?.try_collect()?;
        let expected_barcodes = vec![bc(b"A"), bc(b"AA"), bc(b"C"), bc(b"CC"), bc(b"G"), bc(b"T")];
        assert_eq!(barcodes, expected_barcodes);

        // Merge the counts collection with itself, ensure we get double the counts.
        let merged = PerLibrarySortedBarcodeCounts::merge(
            [per_lib.clone(), per_lib.clone()].into_iter(),
            path_maker(dir.path(), "merged"),
        )?;

        let counts_merged: Vec<_> = merged.iter_counts()?.try_collect()?;
        let expected_counts_merged: Vec<_> = expected_counts
            .iter()
            .copied()
            .map(|(bc, count)| (bc, count * 2))
            .collect();
        assert_eq!(counts_merged, expected_counts_merged);

        // Test the hardlink optimization where a merge will hardlink a file
        // instead of stream-merging it if a library type only has a single file.
        // Do this by merging an empty collection with our original.
        let moved = PerLibrarySortedBarcodeCounts::merge(
            [
                per_lib.clone(),
                PerLibrarySortedBarcodeCounts(TxHashMap::default()),
            ]
            .into_iter(),
            path_maker(dir.path(), "moved"),
        )?;
        for (lib, file) in &per_lib.0 {
            let merged_file = moved.0.get(lib).unwrap();
            assert!(file.exists());
            assert!(merged_file.exists());
            assert!(file != merged_file);
            assert!(is_same_file(file, merged_file).unwrap());
        }

        let counts_moved: Vec<_> = moved.iter_counts()?.try_collect()?;
        assert_eq!(counts_moved, expected_counts);
        Ok(())
    }

    fn path_maker(dir: &Path, ctx: &str) -> impl Fn(LibraryType) -> PathBuf + use<> {
        let dir = dir.to_path_buf();
        let ctx = ctx.to_string();
        move |lib_type: LibraryType| -> PathBuf {
            let mut path = PathBuf::new();
            path.push(&dir);
            path.push(format!("{lib_type}_{ctx}"));
            path
        }
    }
}
