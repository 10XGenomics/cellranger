//! Barcodes which are defined based on binning geometry

use anyhow::{anyhow, ensure};
use pyo3::{pyclass, pymethods};
use serde::{Deserialize, Serialize};
use std::fmt::{Display, Formatter};
use std::str::FromStr;

/// A row or column index in a square binning scheme.
#[derive(Serialize, Deserialize, Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Hash, Debug)]
pub struct SquareBinRowOrColumnIndex {
    /// The row or column index.
    pub index: usize,
    /// The bin size in micrometers.
    pub size_um: u32,
}

/// A 2D index into a square binning scheme, uniquely identifying a bin.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize, Debug)]
#[pyclass(from_py_object, str, get_all)]
pub struct SquareBinIndex {
    /// The row index of the bin.
    pub row: usize,
    /// The column index of the bin.
    pub col: usize,
    /// The bin size in micrometers.
    pub size_um: u32,
}

impl SquareBinIndex {
    /// Return the bin scale factor given the pitch in micrometers.
    pub fn scale(self, pitch_um: u32) -> u32 {
        self.size_um / pitch_um
    }

    /// Parse a SquareBinIndex from a byte slice.
    pub fn from_bytes(bytes: &[u8]) -> anyhow::Result<Self> {
        Self::from_str(std::str::from_utf8(bytes)?)
    }

    /// Extracts binned barcode from unbinned HD barcode
    pub fn binned(self, bin_scale: u32) -> SquareBinIndex {
        SquareBinIndex {
            row: self.row / bin_scale as usize,
            col: self.col / bin_scale as usize,
            size_um: self.size_um * bin_scale,
        }
    }
}

#[pymethods]
impl SquareBinIndex {
    /// Create a new SquareBinIndex from a barcode string or row/col/size_um.
    #[new]
    #[pyo3(signature = (barcode=None, row=None, col=None, size_um=None))]
    pub fn new(
        barcode: Option<String>,
        row: Option<usize>,
        col: Option<usize>,
        size_um: Option<u32>,
    ) -> pyanyhow::Result<Self> {
        match (barcode, row, col, size_um) {
            (Some(barcode), None, None, None) => Ok(barcode.parse()?),
            (None, Some(row), Some(col), Some(size_um)) => Ok(SquareBinIndex { row, col, size_um }),
            bad_args => Err(anyhow!("Invalid arguments: {bad_args:?}").into()),
        }
    }

    /// Return the barcode string with the default gem group suffix "-1".
    pub fn with_default_gem_group(&self) -> String {
        format!("{self}-1")
    }
}

pub const SQUARE_BIN_PREFIX: &str = "s";
const MICROMETER: &str = "um";

impl Display for SquareBinIndex {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{SQUARE_BIN_PREFIX}_{:03}{MICROMETER}_{:05}_{:05}",
            self.size_um, self.row, self.col
        )
    }
}

impl FromStr for SquareBinIndex {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        fn error(s: &str) -> anyhow::Error {
            anyhow!("Unable to parse {s} as a spatial barcode.")
        }

        let s = match s.split_once('-') {
            Some((barcode, _gem_group)) => barcode,
            None => s,
        };
        let mut parts = s.split('_');
        let prefix = parts.next().ok_or_else(|| error(s))?;
        ensure!(
            prefix == SQUARE_BIN_PREFIX,
            "Square-barcodes should have the prefix {SQUARE_BIN_PREFIX}. Found square-barcode {s} which has prefix {prefix}"
        );

        let size = parts
            .next()
            .and_then(|p| p.strip_suffix(MICROMETER))
            .map(str::parse)
            .transpose()?
            .ok_or_else(|| error(s))?;
        let row = parts
            .next()
            .map(str::parse)
            .transpose()?
            .ok_or_else(|| error(s))?;
        let col = parts
            .next()
            .map(str::parse)
            .transpose()?
            .ok_or_else(|| error(s))?;

        Ok(SquareBinIndex {
            row,
            col,
            size_um: size,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_square_bin() {
        let b = SquareBinIndex {
            row: 1,
            col: 2,
            size_um: 16,
        };
        assert_eq!(b.to_string(), "s_016um_00001_00002");
        assert_eq!(b.with_default_gem_group(), "s_016um_00001_00002-1");
        assert_eq!(b, "s_016um_00001_00002".parse().unwrap());
        assert_eq!(b, "s_016um_00001_00002-1".parse().unwrap());
    }

    proptest::proptest! {
        #[test]
        fn test_roundtrip(row in 0..5000usize, col in 0..5000usize, size_um in 0..200u32) {
            let barcode = SquareBinIndex { row, col, size_um };
            assert_eq!(barcode, barcode.to_string().parse().unwrap());
        }
    }
}
