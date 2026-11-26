//! Per-barcode tallies of the read-subsampling tasks over a chunk of the molecule info.

use ndarray::{Array2, ArrayView1, ArrayView2};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::ops::Range;
use std::str::FromStr;
use strum::EnumString;

/// How a subsampling task groups and tallies molecules.
#[derive(Clone, Copy, PartialEq, Eq, EnumString)]
#[strum(serialize_all = "snake_case")]
enum Mode {
    /// Tally every cell-associated barcode.
    Cells,
    /// Tally only the barcodes that are cells for the genome.
    RawCells,
    /// Tally all molecules as a single barcode.
    Bulk,
}

/// The molecules of a chunk, as columns indexed by molecule.
#[derive(Clone, Copy)]
struct Molecules<'a> {
    /// The subsampled read pairs of each molecule.
    draws: &'a [i64],
    feature_idx: &'a [u32],
    genome_idx: &'a [u16],
}

impl<'a> Molecules<'a> {
    fn slice(&self, range: Range<usize>) -> Molecules<'a> {
        Molecules {
            draws: &self.draws[range.clone()],
            feature_idx: &self.feature_idx[range.clone()],
            genome_idx: &self.genome_idx[range],
        }
    }

    /// The `(draw, feature, genome)` of each molecule.
    fn iter(&self) -> impl Iterator<Item = (i64, usize, usize)> {
        self.draws
            .iter()
            .zip(self.feature_idx)
            .zip(self.genome_idx)
            .map(|((&draw, &feature), &genome)| (draw, feature as usize, usize::from(genome)))
    }
}

/// The runs of consecutive molecules that share a barcode.
struct Groups<'a> {
    /// Group `i` is the molecules `starts[i]..starts[i + 1]`.
    starts: &'a [i64],
    /// `cells[[group, genome]]` is the output column of the group's barcode, or negative when the
    /// barcode is not a cell for the genome.
    cells: ArrayView2<'a, i64>,
}

impl Groups<'_> {
    /// The molecules of each group, and the group's output column of each genome.
    fn iter(&self) -> impl Iterator<Item = (Range<usize>, ArrayView1<'_, i64>)> {
        self.starts
            .windows(2)
            .zip(self.cells.rows())
            .map(|(bounds, cells)| {
                let start = usize::try_from(bounds[0]).unwrap();
                let end = usize::try_from(bounds[1]).unwrap();
                (start..end, cells)
            })
    }

    /// The number of output columns, which is one more than the largest column of any group.
    fn num_columns(&self) -> usize {
        let largest = self.cells.iter().max().copied().unwrap_or(-1);
        usize::try_from(largest + 1).unwrap()
    }
}

/// The tallies of one subsampling task for one genome.
struct GenomeTally {
    /// Indexed by output column.
    umis_per_cell: Vec<i64>,
    /// Indexed by output column.
    read_pairs_per_cell: Vec<i64>,
    /// Indexed by output column.
    features_per_cell: Vec<i64>,
    /// Indexed by feature.
    feature_detected: Vec<bool>,
    read_pairs: i64,
    umis: i64,
    /// Scratch: the last group, plus one, in which each feature was seen.
    last_seen: Vec<usize>,
}

impl GenomeTally {
    fn new(num_columns: usize, num_features: usize) -> Self {
        GenomeTally {
            umis_per_cell: vec![0; num_columns],
            read_pairs_per_cell: vec![0; num_columns],
            features_per_cell: vec![0; num_columns],
            feature_detected: vec![false; num_features],
            read_pairs: 0,
            umis: 0,
            last_seen: vec![0; num_features],
        }
    }

    /// Tally the molecules of one barcode that belong to `genome`.
    ///
    /// `column` is the output column of the barcode, if it is a cell for the genome.
    /// `group_number` is one more than the index of the group, which tells a feature seen in this
    /// group apart from one seen in an earlier group.
    fn add_group(
        &mut self,
        mode: Mode,
        genome: usize,
        column: Option<usize>,
        group_number: usize,
        group: &Molecules<'_>,
    ) {
        let (mut read_pairs, mut umis, mut features) = (0, 0, 0);
        for (draw, feature, molecule_genome) in group.iter() {
            if molecule_genome != genome {
                continue;
            }
            read_pairs += draw;
            if draw <= 0 {
                continue;
            }
            umis += 1;
            if self.last_seen[feature] != group_number {
                self.last_seen[feature] = group_number;
                features += 1;
            }
            if mode == Mode::Bulk || column.is_some() {
                self.feature_detected[feature] = true;
            }
        }
        match (mode, column) {
            (Mode::Bulk, _) => {
                self.umis_per_cell[0] = umis;
                self.read_pairs_per_cell[0] = read_pairs;
            }
            (_, Some(column)) => {
                self.umis_per_cell[column] = umis;
                self.read_pairs_per_cell[column] = read_pairs;
                self.features_per_cell[column] = features;
            }
            (_, None) => (),
        }
        self.read_pairs += read_pairs;
        self.umis += umis;
    }
}

/// The tallies of one subsampling task, for each genome.
struct TaskTally {
    genomes: Vec<GenomeTally>,
}

impl TaskTally {
    /// Tally a subsampling task. The tallies of a group replace those of an earlier group with the
    /// same cell.
    fn compute(
        mode: Mode,
        molecules: &Molecules<'_>,
        groups: &Groups<'_>,
        num_features: usize,
    ) -> Self {
        let num_columns = groups.num_columns();
        let mut genomes: Vec<_> = (0..groups.cells.ncols())
            .map(|_| GenomeTally::new(num_columns, num_features))
            .collect();
        for (group_index, (range, group_cells)) in groups.iter().enumerate() {
            let group = molecules.slice(range);
            for (genome, (tally, &cell)) in genomes.iter_mut().zip(group_cells).enumerate() {
                let column = usize::try_from(cell).ok();
                if mode == Mode::RawCells && column.is_none() {
                    continue;
                }
                tally.add_group(mode, genome, column, group_index + 1, &group);
            }
        }
        TaskTally { genomes }
    }

    /// Stack a vector of each genome into an array of shape `(genomes, length)`.
    fn stack<T: Copy>(&self, per_genome: impl Fn(&GenomeTally) -> &[T]) -> Array2<T> {
        let length = self
            .genomes
            .first()
            .map_or(0, |genome| per_genome(genome).len());
        let values = self
            .genomes
            .iter()
            .flat_map(|genome| per_genome(genome).iter().copied())
            .collect();
        Array2::from_shape_vec((self.genomes.len(), length), values).unwrap()
    }

    fn totals(&self, total: impl Fn(&GenomeTally) -> i64) -> Vec<i64> {
        self.genomes.iter().map(total).collect()
    }
}

type TallyArrays<'py> = (
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<bool>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
);

/// The molecules of a chunk, grouped into runs of equal barcode, to tally subsampling tasks of.
///
/// Group `i` is the molecules `[group_starts[i], group_starts[i + 1])`. `cells[i, genome]` is the
/// column in the per-cell outputs of the group's barcode, or -1 when it is not a cell for the
/// genome. The columns are `0..n` for the cells present, so `n` is one more than the largest.
#[pyclass(frozen, module = "cellranger.fast_utils")]
pub struct GroupedMolecules {
    feature_idx: Py<PyArray1<u32>>,
    genome_idx: Py<PyArray1<u16>>,
    group_starts: Py<PyArray1<i64>>,
    cells: Py<PyArray2<i64>>,
    num_features: usize,
}

#[pymethods]
impl GroupedMolecules {
    #[new]
    fn new(
        feature_idx: Bound<'_, PyArray1<u32>>,
        genome_idx: Bound<'_, PyArray1<u16>>,
        group_starts: Bound<'_, PyArray1<i64>>,
        cells: Bound<'_, PyArray2<i64>>,
        num_features: usize,
    ) -> Self {
        GroupedMolecules {
            feature_idx: feature_idx.unbind(),
            genome_idx: genome_idx.unbind(),
            group_starts: group_starts.unbind(),
            cells: cells.unbind(),
            num_features,
        }
    }

    /// Tally a subsampling task, given the subsampled read counts `draws` of the molecules.
    ///
    /// `mode` is `cells`, `raw_cells` or `bulk`. In bulk mode all molecules must form one group
    /// and one column is used.
    ///
    /// Returns `(umis_per_cell, read_pairs_per_cell, features_per_cell, feature_detected,
    /// read_pairs, umis)`. The per-cell arrays have shape `(genomes, columns)`,
    /// `feature_detected` has shape `(genomes, num_features)`, and `read_pairs` and `umis` are
    /// the totals per genome.
    fn tally<'py>(
        &self,
        py: Python<'py>,
        mode: &str,
        draws: PyReadonlyArray1<'py, i64>,
    ) -> PyResult<TallyArrays<'py>> {
        let mode = Mode::from_str(mode).map_err(|_| {
            PyValueError::new_err(format!("mode must be cells, raw_cells or bulk, got {mode}"))
        })?;
        let feature_idx = self.feature_idx.bind(py).readonly();
        let genome_idx = self.genome_idx.bind(py).readonly();
        let group_starts = self.group_starts.bind(py).readonly();
        let cells = self.cells.bind(py).readonly();
        let molecules = Molecules {
            draws: draws.as_slice()?,
            feature_idx: feature_idx.as_slice()?,
            genome_idx: genome_idx.as_slice()?,
        };
        let groups = Groups {
            starts: group_starts.as_slice()?,
            cells: cells.as_array(),
        };
        let tally = py.detach(|| TaskTally::compute(mode, &molecules, &groups, self.num_features));
        Ok((
            tally.stack(|genome| &genome.umis_per_cell).into_pyarray(py),
            tally
                .stack(|genome| &genome.read_pairs_per_cell)
                .into_pyarray(py),
            tally
                .stack(|genome| &genome.features_per_cell)
                .into_pyarray(py),
            tally
                .stack(|genome| &genome.feature_detected)
                .into_pyarray(py),
            tally.totals(|genome| genome.read_pairs).into_pyarray(py),
            tally.totals(|genome| genome.umis).into_pyarray(py),
        ))
    }
}
