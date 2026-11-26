//! Write a subset of the barcodes of a count matrix as an HDF5 file and a MEX directory.

use crate::count_matrix::{
    DATASET_BARCODE_COUNT_OFFSETS, DATASET_BARCODES, DATASET_DATA, DATASET_FEATURE_INDICES,
    H5_CHEMISTRY_DESC_KEY, MATRIX_H5_VERSION, MATRIX_SHAPE_DATASET, write_matrix_file_attributes,
};
use crate::mex::{MexMatrixFile, MexWriter, gzip_member};
use crate::{
    BarcodeCountOffset, BarcodeWithGemGroup, ChunkedWriter, ColumnAction, Count, CountMatrix,
    CountMatrixFile, FEATURE_REF_GROUP, FeatureIdx, MAT_H5_BUF_SZ, MATRIX_GROUP,
    feature_reference_to_h5, write_column_ds,
};
use anyhow::{Context, Result};
use cr_types::FeatureReference;
use hdf5::types::{VarLenAscii, VarLenUnicode};
use itertools::zip_eq;
use martian::MartianFileType;
use std::fs::create_dir_all;
use std::io::Write;
use std::path::Path;

/// The gzip compression level of the MEX files.
const MEX_GZIP_LEVEL: u32 = 2;

/// The chemistry description recorded when a matrix does not have one.
const UNKNOWN_CHEMISTRY: &str = "Unknown";

impl CountMatrixFile {
    /// Return the chemistry description recorded in the file, or "Unknown" if it has none.
    pub fn read_chemistry_description(&self) -> Result<String> {
        let file = hdf5::File::open(self).with_context(|| format!("While opening {self:?}"))?;
        let Ok(attr) = file.attr(H5_CHEMISTRY_DESC_KEY) else {
            return Ok(UNKNOWN_CHEMISTRY.to_string());
        };
        // The description is written as either an ASCII or a UTF-8 string.
        let unicode: hdf5::Result<VarLenUnicode> = attr.read_scalar();
        if let Ok(description) = unicode {
            return Ok(description.as_str().to_string());
        }
        let ascii: VarLenAscii = attr.read_scalar()?;
        Ok(ascii.as_str().to_string())
    }
}

/// File-level attributes to record in a matrix subset.
pub struct SubsetAttributes<'a> {
    /// The library ID, which is recorded once for each GEM group.
    pub library_id: &'a str,
    /// The distinct GEM groups of the barcodes.
    pub gem_groups: &'a [u16],
    /// The chemistry description.
    pub chemistry_description: &'a str,
    /// The version of the software that wrote the file.
    pub software_version: &'a str,
}

/// Collect the entries of the barcodes of a subset, one column at a time, and write them to the
/// HDF5 and MEX files.
struct SubsetSink {
    data: ChunkedWriter<Count>,
    indices: ChunkedWriter<BarcodeCountOffset>,
    mex: MexWriter,
    /// The number of entries in each column that was written.
    column_nnz: Vec<usize>,
    /// The (feature index, count) entries of the column being collected.
    column: Vec<(usize, Count)>,
}

impl SubsetSink {
    /// Write the entries of the column that was collected, which has index `column_idx` in the
    /// subset.
    fn finish_column(&mut self, column_idx: usize) -> Result<()> {
        // The matrix is expected to be sorted by feature within each barcode.
        if !self
            .column
            .is_sorted_by_key(|&(feature_idx, _)| feature_idx)
        {
            self.column
                .sort_unstable_by_key(|&(feature_idx, _)| feature_idx);
        }
        for &(feature_idx, count) in &self.column {
            self.data.write(count)?;
            self.indices.write(feature_idx as BarcodeCountOffset)?;
            self.mex.push(feature_idx + 1, column_idx + 1, count)?;
        }
        self.column_nnz[column_idx] = self.column.len();
        self.column.clear();
        Ok(())
    }
}

/// Return the index of each item in the subset of the items for which `keep` is true, or `None`
/// for an item that is not in the subset.
fn index_in_subset(keep: impl Iterator<Item = bool>) -> Vec<Option<usize>> {
    keep.scan(0, |next, keep| {
        Some(keep.then(|| {
            *next += 1;
            *next - 1
        }))
    })
    .collect()
}

/// Write the barcodes of `matrix` for which `keep_barcode` is true, in their original order, to
/// the HDF5 file `h5` and to the MEX directory `mex_dir`. The matrix is read once, as a stream.
/// `keep_feature`: if given, whether to keep each feature, indexed by feature. The features that
/// are not kept are omitted from the feature reference and the entries, and the other features
/// are renumbered in their original order.
/// `mex_threads`: the number of threads that compress the MEX matrix.
pub fn write_matrix_subset(
    matrix: &CountMatrixFile,
    keep_barcode: impl Fn(&BarcodeWithGemGroup) -> bool,
    keep_feature: Option<&[bool]>,
    h5: &CountMatrixFile,
    mex_dir: &Path,
    attributes: &SubsetAttributes<'_>,
    mex_threads: usize,
) -> Result<()> {
    let streaming = matrix.read_streaming_async()?;
    let barcodes = streaming.barcodes();
    let selected_feature_ref =
        keep_feature.map(|keep| streaming.feature_reference().select_features(keep));
    let feature_ref = selected_feature_ref
        .as_ref()
        .unwrap_or_else(|| streaming.feature_reference());
    // The index of each feature in the subset, if it is in the subset.
    let feature_index: Option<Vec<Option<usize>>> =
        keep_feature.map(|keep| index_in_subset(keep.iter().copied()));

    // The index of each barcode in the subset, if it is in the subset.
    let subset_index: Vec<Option<usize>> = index_in_subset(barcodes.iter().map(keep_barcode));
    let num_kept = subset_index.iter().flatten().count();
    let kept_barcodes = || {
        zip_eq(barcodes, &subset_index)
            .filter(|(_, index)| index.is_some())
            .map(|(barcode, _)| *barcode)
    };

    create_dir_all(mex_dir).with_context(|| mex_dir.display().to_string())?;
    let file = hdf5::File::create(h5).with_context(|| h5.display().to_string())?;
    let group = file.create_group(MATRIX_GROUP)?;
    feature_reference_to_h5(feature_ref, &mut group.create_group(FEATURE_REF_GROUP)?)?;
    ChunkedWriter::write_all(
        &group,
        DATASET_BARCODES,
        MAT_H5_BUF_SZ,
        ColumnAction::CreateNew,
        kept_barcodes(),
    )?;

    let mut sink = SubsetSink {
        data: ChunkedWriter::in_group(
            &group,
            DATASET_DATA,
            MAT_H5_BUF_SZ,
            ColumnAction::CreateNew,
        )?,
        indices: ChunkedWriter::in_group(
            &group,
            DATASET_FEATURE_INDICES,
            MAT_H5_BUF_SZ,
            ColumnAction::CreateNew,
        )?,
        mex: MexWriter::create_with_deferred_header(
            &MexMatrixFile::new(mex_dir, "matrix"),
            MEX_GZIP_LEVEL,
            mex_threads,
        )?,
        column_nnz: vec![0; num_kept],
        column: Vec::new(),
    };

    // The stream omits barcodes without any counts.
    let mut current: Option<(usize, usize)> = None;
    for count in streaming.raw_counts()? {
        let count = count?;
        let Some(column_idx) = subset_index[count.barcode_idx] else {
            continue;
        };
        let feature_idx = match &feature_index {
            Some(feature_index) => match feature_index[count.feature_idx] {
                Some(feature_idx) => feature_idx,
                None => continue,
            },
            None => count.feature_idx,
        };
        if let Some((barcode_idx, previous_column_idx)) = current
            && barcode_idx != count.barcode_idx
        {
            sink.finish_column(previous_column_idx)?;
        }
        current = Some((count.barcode_idx, column_idx));
        sink.column.push((feature_idx, count.count));
    }
    if let Some((_, column_idx)) = current {
        sink.finish_column(column_idx)?;
    }

    let SubsetSink {
        mut data,
        mut indices,
        mex,
        column_nnz,
        ..
    } = sink;
    data.flush()?;
    indices.flush()?;

    let mut total = 0;
    let indptr: Vec<BarcodeCountOffset> = std::iter::once(0)
        .chain(column_nnz.iter().map(|nnz| {
            total += nnz;
            total as BarcodeCountOffset
        }))
        .collect();
    let mex_header = format!(
        "%%MatrixMarket matrix coordinate integer general\n\
         %metadata_json: {{\"software_version\": {}, \"format_version\": {MATRIX_H5_VERSION}}}\n\
         {} {num_kept} {total}\n",
        serde_json::to_string(attributes.software_version)?,
        feature_ref.num_features(),
    );
    mex.finish_with_header(mex_header.as_bytes())?;
    write_column_ds(&group, DATASET_BARCODE_COUNT_OFFSETS, &indptr)?;
    write_column_ds(
        &group,
        MATRIX_SHAPE_DATASET,
        &[
            FeatureIdx::try_from(feature_ref.num_features()).unwrap(),
            FeatureIdx::try_from(num_kept).unwrap(),
        ],
    )?;
    let gem_groups: Vec<isize> = attributes.gem_groups.iter().map(|&g| g as isize).collect();
    let library_ids = vec![attributes.library_id; gem_groups.len()];
    write_matrix_file_attributes(
        &file,
        attributes.software_version,
        attributes.chemistry_description,
        &library_ids,
        &gem_groups,
    )?;
    file.close()?;

    write_features_tsv(mex_dir, feature_ref)?;
    write_barcodes_tsv(mex_dir, kept_barcodes())?;
    Ok(())
}

/// Write `features.tsv.gz` in `mex_dir`: the ID, name, and type of each feature.
fn write_features_tsv(mex_dir: &Path, feature_ref: &FeatureReference) -> Result<()> {
    let mut text = Vec::new();
    for feature in &feature_ref.feature_defs {
        writeln!(
            text,
            "{}\t{}\t{}",
            feature.id,
            feature.name,
            feature.feature_type.as_str()
        )?;
    }
    let path = mex_dir.join("features.tsv.gz");
    std::fs::write(&path, gzip_member(&text, MEX_GZIP_LEVEL)?)
        .with_context(|| path.display().to_string())
}

/// Write `barcodes.tsv.gz` in `mex_dir`: one barcode per line.
fn write_barcodes_tsv(
    mex_dir: &Path,
    barcodes: impl Iterator<Item = BarcodeWithGemGroup>,
) -> Result<()> {
    let mut text = Vec::new();
    for barcode in barcodes {
        writeln!(text, "{}", barcode.as_str())?;
    }
    let path = mex_dir.join("barcodes.tsv.gz");
    std::fs::write(&path, gzip_member(&text, MEX_GZIP_LEVEL)?)
        .with_context(|| path.display().to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use std::collections::{HashMap, HashSet};
    use std::io::Read;

    fn gunzip(path: &Path) -> Result<String> {
        let mut text = String::new();
        MultiGzDecoder::new(std::fs::File::open(path)?).read_to_string(&mut text)?;
        Ok(text)
    }

    fn source_matrix() -> CountMatrixFile {
        CountMatrixFile::from_path(Path::new("../cr_h5/test/h5/diff_test_fbm_a.h5"))
    }

    #[test]
    fn test_write_matrix_subset() -> Result<()> {
        let matrix = source_matrix();
        let source = matrix.read()?;

        // Keep every third barcode, which includes barcodes that have no counts.
        let kept: HashSet<BarcodeWithGemGroup> = source
            .barcodes()
            .iter()
            .enumerate()
            .filter(|(i, _)| i % 3 == 0)
            .map(|(_, barcode)| *barcode)
            .collect();
        let kept_with_counts: HashSet<_> = source
            .counts()
            .map(|count| *count.barcode)
            .filter(|barcode| kept.contains(barcode))
            .collect();
        assert!(!kept_with_counts.is_empty());
        assert!(kept_with_counts.len() < kept.len());

        let dir = tempfile::tempdir()?;
        let h5 = CountMatrixFile::new(dir.path(), "subset");
        let mex_dir = dir.path().join("subset_mex");
        write_matrix_subset(
            &matrix,
            |barcode| kept.contains(barcode),
            None,
            &h5,
            &mex_dir,
            &SubsetAttributes {
                library_id: "sample_1",
                gem_groups: &[1],
                chemistry_description: "Flex v2",
                software_version: "test-1.0",
            },
            2,
        )?;

        // The HDF5 file contains the kept barcodes, in their original order, and their counts.
        let subset = h5.read()?;
        let expected_barcodes: Vec<_> = source
            .barcodes()
            .iter()
            .filter(|barcode| kept.contains(*barcode))
            .copied()
            .collect();
        assert_eq!(subset.barcodes(), expected_barcodes);
        assert_eq!(subset.num_features(), source.num_features());
        let expected_counts: Vec<_> = source
            .counts()
            .filter(|count| kept.contains(count.barcode))
            .collect();
        let subset_counts: Vec<_> = subset.counts().collect();
        assert_eq!(subset_counts, expected_counts);
        let dimensions = h5.load_dimensions()?;
        assert_eq!(dimensions.num_barcodes, expected_barcodes.len());
        assert_eq!(dimensions.num_non_zeros, expected_counts.len());
        assert_eq!(h5.read_chemistry_description()?, "Flex v2");

        // The MEX files describe the same matrix.
        let mtx = gunzip(&mex_dir.join("matrix.mtx.gz"))?;
        let mut lines = mtx.lines();
        assert_eq!(
            lines.next(),
            Some("%%MatrixMarket matrix coordinate integer general")
        );
        assert_eq!(
            lines.next(),
            Some("%metadata_json: {\"software_version\": \"test-1.0\", \"format_version\": 2}")
        );
        assert_eq!(
            lines.next().unwrap(),
            format!(
                "{} {} {}",
                source.num_features(),
                expected_barcodes.len(),
                expected_counts.len()
            )
        );
        let column_of: HashMap<_, _> = expected_barcodes
            .iter()
            .enumerate()
            .map(|(i, barcode)| (*barcode, i + 1))
            .collect();
        let expected_triplets: Vec<String> = expected_counts
            .iter()
            .map(|count| {
                format!(
                    "{} {} {}",
                    count.feature.index + 1,
                    column_of[count.barcode],
                    count.count
                )
            })
            .collect();
        let triplets: Vec<&str> = lines.collect();
        assert_eq!(triplets, expected_triplets);

        let barcodes_tsv = gunzip(&mex_dir.join("barcodes.tsv.gz"))?;
        let tsv_barcodes: Vec<&str> = barcodes_tsv.lines().collect();
        let expected_tsv_barcodes: Vec<&str> = expected_barcodes
            .iter()
            .map(BarcodeWithGemGroup::as_str)
            .collect();
        assert_eq!(tsv_barcodes, expected_tsv_barcodes);
        let features_tsv = gunzip(&mex_dir.join("features.tsv.gz"))?;
        assert_eq!(features_tsv.lines().count(), source.num_features());
        let first_feature = &source.feature_reference().feature_defs[0];
        assert_eq!(
            features_tsv.lines().next().unwrap(),
            format!(
                "{}\t{}\t{}",
                first_feature.id,
                first_feature.name,
                first_feature.feature_type.as_str()
            )
        );
        Ok(())
    }

    #[test]
    fn test_write_matrix_subset_with_features() -> Result<()> {
        let matrix = source_matrix();
        let source = matrix.read()?;
        let num_features = source.num_features();
        // Drop every third feature.
        let keep: Vec<bool> = (0..num_features).map(|i| i % 3 != 0).collect();
        let new_index = index_in_subset(keep.iter().copied());
        let num_kept_features = keep.iter().filter(|&&keep| keep).count();

        // Keep every second barcode.
        let kept: HashSet<BarcodeWithGemGroup> = source
            .barcodes()
            .iter()
            .enumerate()
            .filter(|(i, _)| i % 2 == 0)
            .map(|(_, barcode)| *barcode)
            .collect();
        let dir = tempfile::tempdir()?;
        let h5 = CountMatrixFile::new(dir.path(), "subset");
        let mex_dir = dir.path().join("subset_mex");
        write_matrix_subset(
            &matrix,
            |barcode| kept.contains(barcode),
            Some(&keep),
            &h5,
            &mex_dir,
            &SubsetAttributes {
                library_id: "sample_1",
                gem_groups: &[1],
                chemistry_description: "Flex v2",
                software_version: "test-1.0",
            },
            2,
        )?;

        let subset = h5.read()?;
        assert_eq!(subset.num_features(), num_kept_features);
        let feature_defs = &subset.feature_reference().feature_defs;
        let expected_ids: Vec<_> = source
            .feature_reference()
            .feature_defs
            .iter()
            .zip(&keep)
            .filter(|(_, keep)| **keep)
            .map(|(feature_def, _)| feature_def.id.clone())
            .collect();
        let ids: Vec<_> = feature_defs
            .iter()
            .map(|feature_def| feature_def.id.clone())
            .collect();
        assert_eq!(ids, expected_ids);
        assert!(feature_defs.iter().enumerate().all(|(i, f)| f.index == i));

        // The entries of the kept features of the kept barcodes, with renumbered features.
        let expected_counts: Vec<(String, usize, Count)> = source
            .counts()
            .filter(|count| kept.contains(count.barcode))
            .filter_map(|count| {
                Some((
                    count.barcode.as_str().to_string(),
                    new_index[count.feature.index]?,
                    count.count,
                ))
            })
            .collect();
        let subset_counts: Vec<_> = subset
            .counts()
            .map(|count| {
                (
                    count.barcode.as_str().to_string(),
                    count.feature.index,
                    count.count,
                )
            })
            .collect();
        assert_eq!(subset_counts, expected_counts);
        assert_eq!(h5.load_dimensions()?.num_non_zeros, expected_counts.len());

        // The MEX header has the numbers of features and entries after the feature subset.
        let mtx = gunzip(&mex_dir.join("matrix.mtx.gz"))?;
        let header = mtx.lines().nth(2).unwrap();
        assert_eq!(
            header,
            format!(
                "{num_kept_features} {} {}",
                kept.len(),
                expected_counts.len()
            )
        );
        assert_eq!(mtx.lines().count(), 3 + expected_counts.len());
        let features_tsv = gunzip(&mex_dir.join("features.tsv.gz"))?;
        assert_eq!(features_tsv.lines().count(), num_kept_features);
        Ok(())
    }

    #[test]
    fn test_write_matrix_subset_with_no_barcodes() -> Result<()> {
        let matrix = source_matrix();
        let dir = tempfile::tempdir()?;
        let h5 = CountMatrixFile::new(dir.path(), "subset");
        write_matrix_subset(
            &matrix,
            |_| false,
            None,
            &h5,
            &dir.path().join("subset_mex"),
            &SubsetAttributes {
                library_id: "sample_1",
                gem_groups: &[1, 2],
                chemistry_description: "Flex v2",
                software_version: "test-1.0",
            },
            1,
        )?;
        let dimensions = h5.load_dimensions()?;
        assert_eq!(dimensions.num_barcodes, 0);
        assert_eq!(dimensions.num_non_zeros, 0);
        Ok(())
    }
}
