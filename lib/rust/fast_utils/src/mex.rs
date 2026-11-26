//! Write a CSC sparse matrix as the gzip-compressed body of a Matrix Market file.

use cr_h5::{MexMatrixFile, write_csc_gz};
use martian::MartianFileType;
use numpy::PyReadonlyArray1;
use pyanyhow::PyAnyhowError;
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use std::path::Path;

/// Try each listed element type in turn, and run `$body` with the first one that `$array`
/// holds.
macro_rules! dispatch_dtype {
    ($array:expr, $name:literal, $bound:ident, [$($ty:ty),+], $body:expr) => {{
        $(
            if let Ok($bound) = {
                let extracted: Result<PyReadonlyArray1<'_, $ty>, _> = $array.extract();
                extracted
            } {
                $body
            } else
        )+
        {
            return Err(PyTypeError::new_err(format!(
                "unsupported dtype for {}: {}", $name, $array.getattr("dtype")?
            )));
        }
    }};
}

/// Write a CSC matrix to `path` as concatenated gzip members whose decompressed content is
/// `header` followed by one `row col value` line per nonzero entry (1-based, column-major).
/// `indptr`: int64. `indices`: int32 or int64. `data`: uint32, int32, uint64 or int64.
#[pyfunction]
#[pyo3(signature = (path, header, indptr, indices, data, level=2, num_threads=1))]
#[expect(clippy::too_many_arguments)]
pub fn write_mex_gz_triplets(
    py: Python<'_>,
    path: &str,
    header: &[u8],
    indptr: PyReadonlyArray1<'_, i64>,
    indices: &Bound<'_, PyAny>,
    data: &Bound<'_, PyAny>,
    level: u32,
    num_threads: usize,
) -> PyResult<()> {
    let indptr = indptr.as_slice()?;
    let file = MexMatrixFile::from_path(Path::new(path));
    macro_rules! run {
        ($indices:expr, $data:expr) => {{
            let (indices, data) = ($indices.as_slice()?, $data.as_slice()?);
            py.detach(|| write_csc_gz(&file, header, indptr, indices, data, level, num_threads))
                .map_err(PyAnyhowError::from)?;
        }};
    }
    macro_rules! with_data {
        ($indices:expr) => {
            dispatch_dtype!(data, "data", d, [u32, i32, u64, i64], run!($indices, d))
        };
    }
    dispatch_dtype!(indices, "indices", i, [i32, i64], with_data!(i));
    Ok(())
}
