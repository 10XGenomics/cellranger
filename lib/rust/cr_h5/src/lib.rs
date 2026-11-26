//! cr_h5
#![deny(missing_docs)]
use anyhow::{Result, ensure};
use hdf5::{Dataset, Extents, Group, H5Type};

mod compare;
mod count_matrix;
mod feature_reference_io;
mod iter;
mod matrix_subset;
mod mex;
mod molecule_info;
mod probe_columns;
mod probe_reference_io;

pub use self::count_matrix::{
    BarcodeCountOffset, BarcodeWithGemGroup, Count, CountMatrix, CountMatrixEager, CountMatrixFile,
    CountMatrixStreaming, FEATURE_REF_GROUP, FeatureIdx, MAT_H5_BUF_SZ, MATRIX_GROUP,
    MatrixDimensions, RawCount, write_barcodes_column, write_matrix_h5,
};
pub use self::feature_reference_io::{
    FA_LEN, feature_reference_from_h5, feature_reference_to_h5, make_fixed_ascii,
    write_target_set_group,
};
pub use self::matrix_subset::{SubsetAttributes, write_matrix_subset};
pub use self::mex::{MexMatrixFile, MexWriter, gzip_member, write_csc_gz};
pub use self::molecule_info::{
    BarcodeIdxType, BarcodeInfo, FeatureIdxType, FullUmiCount, GemGroupType, LibraryIdxType,
    MOL_INFO_BUFFER_SZ, MoleculeInfoIterator, MoleculeInfoReader, MoleculeInfoWriter,
    PerLibrarySubSampler, RetainedMoleculeInfoWriter, UniformDownSampler, bin_barcodes,
    open_for_modification, trim_barcodes,
};
pub use self::probe_columns::ProbeColumns;
pub use self::probe_reference_io::PROBE_DATA_LEN;

/// Write a scalar attribute to the given group, with the given attribute name.
pub fn scalar_attribute<T: H5Type>(group: &Group, name: &str, value: T) -> Result<()> {
    let attr = group.new_attr::<T>().shape(()).create(name)?;

    let v = ndarray::Array0::from_shape_vec((), vec![value])?;
    attr.as_writer().write(&v)?;
    Ok(())
}

/// Extend the dataset `ds` with the data in slice `data`. `ds` must have type `T` and be
/// 1-dimensional.
pub fn extend_dataset<T: H5Type>(ds: &Dataset, data: &[T]) -> Result<()> {
    let sz = ds.shape()[0];
    let new_sz = sz + data.len();

    ds.resize([new_sz])?;
    ds.as_writer().write_slice(data, sz..new_sz)?;

    Ok(())
}

/// Number of items in one HDF5 chunk of a column created by `make_column_ds`.
pub const COLUMN_CHUNK_SZ: usize = 1 << 16;

/// Create a resizable column dataset with the standard chunking and compression settings.
///
/// The column must be filled by forward appends (see `extend_dataset`). Its dataset handle's raw
/// data chunk cache holds at most one uncompressed chunk, which suits that pattern: an append that
/// ends mid-chunk leaves that chunk cached for the next append, and a chunk is evicted only once
/// it is complete. This bounds the uncompressed data each open column keeps in memory, which
/// matters when many columns are open at once.
pub fn make_column_ds<T: H5Type>(group: &Group, name: &str) -> Result<Dataset> {
    let chunk_bytes = COLUMN_CHUNK_SZ * T::type_descriptor().size();
    let ds = group
        .new_dataset::<T>()
        .chunk_cache(1, chunk_bytes, 1.0)
        .shuffle()
        .deflate(1)
        .chunk(COLUMN_CHUNK_SZ)
        .shape(Extents::resizable((0).into()))
        .create(name)?;

    Ok(ds)
}

/// Create a HDF5 dataset for one column of the molecule info file, with the appropriate chunking and
/// compression settings.
pub fn write_column_ds<T: H5Type>(group: &Group, name: &str, data: &[T]) -> Result<()> {
    let dataset = group.new_dataset::<T>().shape(data.len());
    if data.is_empty() {
        // Filters are not permitted for an empty dataset.
        dataset.create(name)?;
    } else {
        dataset.shuffle().deflate(1).create(name)?.write(data)?;
    }
    Ok(())
}

/// Action to take when creating a new column.
#[derive(Clone, Copy, Debug)]
pub enum ColumnAction {
    /// Create a new column, ensuring it does not already exist.
    CreateNew,
    /// Replace an existing column. If the column does not exist, it is created.
    ReplaceExisting,
}

/// Check or clear the column name in `group` according to `action`.
fn prepare_column(group: &Group, name: &str, action: ColumnAction) -> Result<()> {
    match action {
        ColumnAction::CreateNew => {
            ensure!(
                !group.link_exists(name),
                "Dataset {} already exists in group {}",
                name,
                group.name()
            );
        }
        ColumnAction::ReplaceExisting => {
            if group.link_exists(name) {
                group.unlink(name)?;
            }
        }
    }
    Ok(())
}

/// Handle buffered writing to a HDF5 dataset.
struct ChunkedWriter<T: H5Type> {
    dataset: Dataset,
    buf: Vec<T>,
    buf_size: usize,
}

impl<T: H5Type> ChunkedWriter<T> {
    /// Use chunked writing to write out an entire iterator of items.
    ///
    /// See the `in_group` constructor for parameter reference.
    pub fn write_all(
        group: &Group,
        name: &str,
        buf_size: usize,
        action: ColumnAction,
        items: impl Iterator<Item = T>,
    ) -> Result<()> {
        let mut writer = Self::in_group(group, name, buf_size, action)?;
        for item in items {
            writer.write(item)?;
        }
        writer.flush()?;
        Ok(())
    }

    /// Initialize a chunked writer in the given group with column name.
    ///
    /// Use the provided buffer size.
    /// Returns an error if the dataset already exists in the group and `action` is `CreateNew`.
    pub fn in_group(
        group: &Group,
        name: &str,
        buf_size: usize,
        action: ColumnAction,
    ) -> Result<Self> {
        prepare_column(group, name, action)?;
        Ok(Self::new(make_column_ds::<T>(group, name)?, buf_size))
    }

    /// Initialize a chunked writer for the provided dataset.
    ///
    /// Use the provided buffer size.
    pub fn new(dataset: Dataset, buf_size: usize) -> Self {
        Self {
            dataset,
            buf_size,
            buf: Vec::with_capacity(buf_size),
        }
    }

    /// Write an item.
    ///
    /// Flushes to disk if the buffer is full.
    pub fn write(&mut self, item: T) -> Result<()> {
        self.buf.push(item);
        if self.buf.len() >= self.buf_size {
            self.flush()?;
        }
        Ok(())
    }

    /// Flush all current buffer contents to disk.
    ///
    /// This method should be called manually after all items have been written.
    pub fn flush(&mut self) -> Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        extend_dataset(&self.dataset, &self.buf)?;
        self.buf.clear();
        Ok(())
    }
}

impl<T: H5Type> Drop for ChunkedWriter<T> {
    fn drop(&mut self) {
        // Follow the pattern of BufWriter. IO errors are lost if they occur
        let _ = self.flush();
    }
}
