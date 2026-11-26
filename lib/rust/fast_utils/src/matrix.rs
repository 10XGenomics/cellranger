use cr_h5::{
    BarcodeCountOffset, BarcodeWithGemGroup, Count, CountMatrixFile, CountMatrixStreaming,
    FeatureIdx, MatrixDimensions,
};
use cr_types::FeatureType;
use numpy::{IntoPyArray, PyArray1};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use std::iter;
use std::mem::size_of;
use std::path::Path;
use std::str::FromStr;

/// A function that loads an H5 Matrix while filtering out certain feature types during loading.
///
/// We stored matrices as column sparse so to filter to certain features/rows is very inefficient.
/// In python land, we would usually accomplish this by loading the whole matrix, and then making a
/// subset copy, which can use a lot of memory and take a lot of time.  If only one feature type
/// is needed, this function allows you to do the feature subsetting during loading and uses an
/// async reader with ~2 threads to load the file as well, leading to much better performance.
#[expect(clippy::type_complexity)]
#[pyfunction]
pub(super) fn load_matrix_by_filtered_feature_type<'py>(
    py: Python<'py>,
    matrix_path: String,
    feature_type: String,
) -> PyResult<(
    Bound<'py, PyArray1<BarcodeCountOffset>>,
    Bound<'py, PyArray1<FeatureIdx>>,
    Bound<'py, PyArray1<Count>>,
)> {
    let feature_type_resolved = FeatureType::from_str(&feature_type);
    match feature_type_resolved {
        Ok(ft) => {
            // Make our vectors, with capacity up to the max size
            let matrix_file = CountMatrixFile::from(Path::new(&matrix_path));
            let mat_dims: MatrixDimensions = matrix_file
                .load_dimensions()
                .expect("Could not read matrix dimension sfrom file.");

            let mut row_indices = Vec::with_capacity(mat_dims.num_non_zeros);
            let mut data = Vec::with_capacity(mat_dims.num_non_zeros);
            let mut indptr_increments = vec![0; mat_dims.num_barcodes];
            {
                let matrix_streaming: CountMatrixStreaming = matrix_file
                    .read_streaming_async()
                    .expect("Could not open matrix file.");

                let is_selected_feature: Vec<bool> = matrix_streaming
                    .bcs_and_features
                    .feature_reference
                    .feature_defs
                    .iter()
                    .map(|x| x.feature_type == ft)
                    .collect();
                for raw_cnt_res in matrix_streaming
                    .raw_counts()
                    .expect("Could not build iterator over matrix")
                {
                    let raw_cnt = raw_cnt_res.expect("Could not get raw count");
                    let bc = raw_cnt.barcode_idx;
                    if is_selected_feature[raw_cnt.feature_idx] {
                        row_indices.push(raw_cnt.feature_idx as FeatureIdx);
                        data.push(raw_cnt.count);
                        indptr_increments[bc] += 1;
                    }
                }
            }
            let indptr: Vec<_> = iter::once(0)
                .chain(indptr_increments)
                .scan(0, |partial_sum, item| {
                    *partial_sum += item;
                    Some(*partial_sum)
                })
                .collect();
            row_indices.shrink_to_fit();
            data.shrink_to_fit();
            Ok((
                indptr.into_pyarray(py),
                row_indices.into_pyarray(py),
                data.into_pyarray(py),
            ))
        }
        Err(e) => Err(PyErr::new::<PyTypeError, _>(format!(
            "Failed to convert FeatureType {feature_type}: {e}"
        ))),
    }
}

/// Probe barcode sequences as the bytes they are compared with in the matrix's barcodes.
///
/// The Python signatures take `str`, so `bytes`, or a bare string in place of a list, is a
/// `TypeError` at the boundary rather than being converted.
fn into_byte_seqs(seqs: Vec<String>) -> Vec<Vec<u8>> {
    seqs.into_iter().map(String::into_bytes).collect()
}

/// Load the columns of a matrix H5 whose barcode probe window is in `probe_bc_seqs`.
///
/// Returns `(barcodes, width, indptr, indices, data)`. `barcodes` is the selected barcodes as
/// NUL-padded fixed-width rows flattened to bytes, which Python views as an `S` array of the
/// returned width. `indptr` starts at 0. Count buffers are bounded; only selected
/// columns are retained in the output.
#[expect(clippy::type_complexity)]
#[pyfunction]
pub(super) fn load_matrix_for_probe_barcodes<'py>(
    py: Python<'py>,
    matrix_path: String,
    probe_bc_seqs: Vec<String>,
    probe_bc_offset: usize,
    probe_bc_length: usize,
) -> pyanyhow::Result<(
    Bound<'py, PyArray1<u8>>,
    usize,
    Bound<'py, PyArray1<BarcodeCountOffset>>,
    Bound<'py, PyArray1<FeatureIdx>>,
    Bound<'py, PyArray1<Count>>,
)> {
    let cols = CountMatrixFile::from(Path::new(&matrix_path)).read_probe_barcode_columns(
        probe_bc_offset,
        probe_bc_length,
        &into_byte_seqs(probe_bc_seqs),
    )?;
    let width = size_of::<BarcodeWithGemGroup>();
    let mut barcodes = Vec::with_capacity(cols.barcodes.len() * width);
    for bc in &cols.barcodes {
        // `as_bytes` stops at the first NUL, so pad each row back out to the fixed width.
        let bytes = bc.as_bytes();
        barcodes.extend_from_slice(bytes);
        barcodes.resize(barcodes.len() + width - bytes.len(), 0);
    }
    Ok((
        barcodes.into_pyarray(py),
        width,
        cols.indptr.into_pyarray(py),
        cols.indices.into_pyarray(py),
        cols.data.into_pyarray(py),
    ))
}

/// Count `(num_barcodes, nnz)` for each set of probe barcode sequences, without reading counts.
#[pyfunction]
pub(super) fn nnz_by_probe_barcode_sets(
    matrix_path: String,
    probe_bc_offset: usize,
    probe_bc_length: usize,
    probe_bc_seq_sets: Vec<Vec<String>>,
) -> pyanyhow::Result<Vec<(usize, u64)>> {
    Ok(
        CountMatrixFile::from(Path::new(&matrix_path)).nnz_by_probe_barcode_sets(
            probe_bc_offset,
            probe_bc_length,
            &probe_bc_seq_sets
                .into_iter()
                .map(into_byte_seqs)
                .collect::<Vec<_>>(),
        )?,
    )
}
