//! Load or count the columns of a count matrix that belong to one probe-barcode sample.
//!
//! Matrix barcodes sort on the full sequence, so the columns of one Flex sample are
//! interleaved with every other sample's. A column belongs to a sample when the
//! `length` bytes of its barcode starting at `offset` equal one of the sample's probe
//! barcode sequences. Barcode metadata and count entries have separate read budgets,
//! so transient memory does not grow with the number of entries per barcode.

use crate::count_matrix::{
    DATASET_BARCODE_COUNT_OFFSETS, DATASET_BARCODES, DATASET_DATA, DATASET_FEATURE_INDICES,
};
use crate::{BarcodeCountOffset, BarcodeWithGemGroup, Count, CountMatrixFile, FeatureIdx};
use anyhow::{Result, ensure};
use hdf5::Group;
use ndarray::Array1;
use std::collections::{HashMap, HashSet};

/// Barcode columns read per block.
const BARCODE_BLOCK_SIZE: usize = 1 << 20;

/// Maximum entries in each count-array read (64 MiB for both int32 arrays).
const MAX_NNZ_PER_READ: usize = 1 << 23;

/// The columns of a count matrix that belong to one probe-barcode sample.
pub struct ProbeColumns {
    /// Barcodes of the selected columns, in original column order.
    pub barcodes: Vec<BarcodeWithGemGroup>,
    /// Offsets into `indices` and `data` for each selected column. Starts at 0.
    pub indptr: Vec<BarcodeCountOffset>,
    /// Feature index of each entry of the selected columns.
    pub indices: Vec<FeatureIdx>,
    /// Count of each entry of the selected columns.
    pub data: Vec<Count>,
}

/// One piece of a count-matrix column.
struct Column<'a> {
    barcode: &'a BarcodeWithGemGroup,
    /// True for the first piece of a column, including a column with no entries.
    starts_column: bool,
    /// Count of each entry of the column.
    data: &'a [Count],
    /// Feature index of each entry of the column.
    indices: &'a [FeatureIdx],
}

/// The `length` bytes of a barcode starting at `offset`, or `None` if it is shorter.
fn probe_window(barcode: &BarcodeWithGemGroup, offset: usize, length: usize) -> Option<&[u8]> {
    barcode.as_bytes().get(offset..offset.checked_add(length)?)
}

/// The probe sequences that can match a window of `length` bytes.
fn probe_set(probe_bc_seqs: &[Vec<u8>], length: usize) -> HashSet<&[u8]> {
    probe_bc_seqs
        .iter()
        .filter(|seq| seq.len() == length)
        .map(Vec::as_slice)
        .collect()
}

/// Call `f(barcodes, indptr)` for consecutive blocks of `block_size` columns. `indptr` has
/// one more element than `barcodes` and overlaps the next block's by one.
fn for_each_barcode_block(
    group: &Group,
    block_size: usize,
    mut f: impl FnMut(&[BarcodeWithGemGroup], &[BarcodeCountOffset]) -> Result<()>,
) -> Result<()> {
    ensure!(block_size > 0, "barcode block size must be positive");
    let barcodes_ds = group.dataset(DATASET_BARCODES)?;
    let indptr_ds = group.dataset(DATASET_BARCODE_COUNT_OFFSETS)?;
    let num_barcodes = barcodes_ds.size();
    ensure!(
        indptr_ds.size() == num_barcodes + 1,
        "indptr length {} does not match {num_barcodes} barcodes",
        indptr_ds.size()
    );
    for lo in (0..num_barcodes).step_by(block_size) {
        let hi = (lo + block_size).min(num_barcodes);
        let barcodes: Array1<BarcodeWithGemGroup> = barcodes_ds.read_slice_1d(lo..hi)?;
        let indptr: Array1<BarcodeCountOffset> = indptr_ds.read_slice_1d(lo..=hi)?;
        let (Some(barcodes), Some(indptr)) = (barcodes.as_slice(), indptr.as_slice()) else {
            unreachable!("1-D reads are contiguous");
        };
        // Catches overflowed offsets. The one-element overlap covers the whole array.
        ensure!(
            indptr[0] >= 0 && indptr.is_sorted(),
            "indptr must be nonnegative and monotonically increasing"
        );
        f(barcodes, indptr)?;
    }
    Ok(())
}

/// Call `f` with pieces of selected columns in column order.
///
/// Metadata is read in blocks of `block_size` columns. Count buffers contain at most
/// `nnz_budget` entries each, including when one column exceeds the budget. A buffer
/// may include unselected columns between selected ones. Empty columns emit one piece.
/// Returns the largest count-array buffer actually read.
fn for_each_selected_column(
    group: &Group,
    block_size: usize,
    nnz_budget: usize,
    is_selected: impl Fn(&BarcodeWithGemGroup) -> bool,
    mut f: impl FnMut(Column<'_>),
) -> Result<usize> {
    ensure!(nnz_budget > 0, "nonzero read budget must be positive");
    let data_ds = group.dataset(DATASET_DATA)?;
    let indices_ds = group.dataset(DATASET_FEATURE_INDICES)?;
    let mut max_read = 0;
    for_each_barcode_block(group, block_size, |barcodes, indptr| {
        let selected: Vec<usize> = (0..barcodes.len())
            .filter(|&i| is_selected(&barcodes[i]))
            .collect();
        let Some(&last) = selected.last() else {
            return Ok(());
        };
        let last_end = indptr[last + 1] as usize;
        let mut buffer: Option<(usize, Array1<Count>, Array1<FeatureIdx>)> = None;
        for i in selected {
            let (start, end) = (indptr[i] as usize, indptr[i + 1] as usize);
            if start == end {
                f(Column {
                    barcode: &barcodes[i],
                    starts_column: true,
                    data: &[],
                    indices: &[],
                });
            }
            let mut pos = start;
            while pos < end {
                if buffer
                    .as_ref()
                    .is_none_or(|(lo, data, _)| pos >= lo + data.len())
                {
                    drop(buffer.take());
                    let hi = pos.saturating_add(nnz_budget).min(last_end);
                    let data: Array1<Count> = data_ds.read_slice_1d(pos..hi)?;
                    let indices: Array1<FeatureIdx> = indices_ds.read_slice_1d(pos..hi)?;
                    max_read = max_read.max(data.len()).max(indices.len());
                    buffer = Some((pos, data, indices));
                }
                let (lo, data, indices) = buffer.as_ref().unwrap();
                let hi = end.min(lo + data.len());
                let (Some(data), Some(indices)) = (data.as_slice(), indices.as_slice()) else {
                    unreachable!("1-D reads are contiguous");
                };
                f(Column {
                    barcode: &barcodes[i],
                    starts_column: pos == start,
                    data: &data[pos - lo..hi - lo],
                    indices: &indices[pos - lo..hi - lo],
                });
                pos = hi;
            }
        }
        Ok(())
    })?;
    Ok(max_read)
}

impl CountMatrixFile {
    /// Load the columns whose barcode probe window is in `probe_bc_seqs`.
    ///
    /// The window is `length` bytes starting at `offset`. Columns come back in original
    /// order, with `indptr` rebuilt to start at 0.
    pub fn read_probe_barcode_columns(
        &self,
        offset: usize,
        length: usize,
        probe_bc_seqs: &[Vec<u8>],
    ) -> Result<ProbeColumns> {
        self.read_probe_barcode_columns_in_blocks(
            offset,
            length,
            probe_bc_seqs,
            BARCODE_BLOCK_SIZE,
            MAX_NNZ_PER_READ,
        )
    }

    fn read_probe_barcode_columns_in_blocks(
        &self,
        offset: usize,
        length: usize,
        probe_bc_seqs: &[Vec<u8>],
        block_size: usize,
        nnz_budget: usize,
    ) -> Result<ProbeColumns> {
        let probes = probe_set(probe_bc_seqs, length);
        let mut cols = ProbeColumns {
            barcodes: Vec::new(),
            indptr: vec![0],
            indices: Vec::new(),
            data: Vec::new(),
        };
        for_each_selected_column(
            &self.matrix_group()?,
            block_size,
            nnz_budget,
            |bc| probe_window(bc, offset, length).is_some_and(|w| probes.contains(w)),
            |col| {
                if col.starts_column {
                    cols.barcodes.push(*col.barcode);
                    cols.indptr.push(cols.data.len() as BarcodeCountOffset);
                }
                cols.data.extend_from_slice(col.data);
                cols.indices.extend_from_slice(col.indices);
                *cols.indptr.last_mut().unwrap() = cols.data.len() as BarcodeCountOffset;
            },
        )?;
        Ok(cols)
    }

    /// Count the barcodes and nonzero entries of each set of probe barcode sequences.
    ///
    /// Reads barcodes and `indptr` once for all sets and never reads `data` or `indices`.
    /// Entry `i` of the result is `(num_barcodes, nnz)` for `probe_bc_seq_sets[i]`, using
    /// the same window match as [`Self::read_probe_barcode_columns`]. Sets that share a
    /// sequence each count its columns.
    pub fn nnz_by_probe_barcode_sets(
        &self,
        offset: usize,
        length: usize,
        probe_bc_seq_sets: &[Vec<Vec<u8>>],
    ) -> Result<Vec<(usize, u64)>> {
        self.nnz_by_probe_barcode_sets_in_blocks(
            offset,
            length,
            probe_bc_seq_sets,
            BARCODE_BLOCK_SIZE,
        )
    }

    fn nnz_by_probe_barcode_sets_in_blocks(
        &self,
        offset: usize,
        length: usize,
        probe_bc_seq_sets: &[Vec<Vec<u8>>],
        block_size: usize,
    ) -> Result<Vec<(usize, u64)>> {
        let mut probe_index: HashMap<&[u8], usize> = HashMap::new();
        for seq in probe_bc_seq_sets.iter().flatten() {
            if seq.len() == length {
                let next = probe_index.len();
                probe_index.entry(seq.as_slice()).or_insert(next);
            }
        }
        let mut stats = vec![(0usize, 0u64); probe_index.len()];
        if !probe_index.is_empty() {
            for_each_barcode_block(&self.matrix_group()?, block_size, |block_bcs, indptr| {
                for (bc, span) in block_bcs.iter().zip(indptr.windows(2)) {
                    if let Some(&idx) =
                        probe_window(bc, offset, length).and_then(|w| probe_index.get(w))
                    {
                        stats[idx].0 += 1;
                        stats[idx].1 += (span[1] - span[0]) as u64;
                    }
                }
                Ok(())
            })?;
        }
        Ok(probe_bc_seq_sets
            .iter()
            .map(|seqs| {
                let mut distinct: Vec<usize> = seqs
                    .iter()
                    .filter_map(|seq| probe_index.get(seq.as_slice()).copied())
                    .collect();
                distinct.sort_unstable();
                distinct.dedup();
                distinct
                    .into_iter()
                    .fold((0, 0), |(n, nnz), i| (n + stats[i].0, nnz + stats[i].1))
            })
            .collect())
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use martian::MartianFileType;
    use std::path::PathBuf;

    const OFFSET: usize = 2;
    const LENGTH: usize = 4;

    fn matrix() -> CountMatrixFile {
        CountMatrixFile::from_path(&PathBuf::from("../cr_h5/test/h5/diff_test_fbm_a.h5"))
    }

    /// The distinct probe windows of the fixture's barcodes, in file order.
    fn windows(bcs: &[BarcodeWithGemGroup]) -> Vec<Vec<u8>> {
        let mut seen = Vec::new();
        for bc in bcs {
            let w = probe_window(bc, OFFSET, LENGTH).unwrap().to_vec();
            if !seen.contains(&w) {
                seen.push(w);
            }
        }
        seen
    }

    /// A probe list in non-file order, one window, and every window.
    fn probe_cases(all_windows: &[Vec<u8>]) -> [Vec<Vec<u8>>; 3] {
        assert!(all_windows.len() > 1, "fixture needs several probe windows");
        [
            vec![all_windows[1].clone(), all_windows[0].clone()],
            vec![all_windows[0].clone()],
            all_windows.to_vec(),
        ]
    }

    fn assert_same_columns(actual: &ProbeColumns, expected: &ProbeColumns) {
        assert_eq!(actual.barcodes, expected.barcodes);
        assert_eq!(actual.indptr, expected.indptr);
        assert_eq!(actual.data, expected.data);
        assert_eq!(actual.indices, expected.indices);
    }

    #[test]
    fn test_probe_columns_match_eager_selection() -> Result<()> {
        let file = matrix();
        let eager = file.read()?;
        let bcs = &eager.bcs_and_features.barcodes;
        let offsets = &eager.bcs_and_features.barcode_count_offsets;
        let group = file.matrix_group()?;
        let all_data: Vec<Count> = group.dataset(DATASET_DATA)?.read_raw()?;
        let all_indices: Vec<FeatureIdx> = group.dataset(DATASET_FEATURE_INDICES)?.read_raw()?;

        for probes in probe_cases(&windows(bcs)) {
            let cols = file.read_probe_barcode_columns(OFFSET, LENGTH, &probes)?;
            let mut want = ProbeColumns {
                barcodes: Vec::new(),
                indptr: vec![0],
                indices: Vec::new(),
                data: Vec::new(),
            };
            for (i, bc) in bcs.iter().enumerate() {
                if probes
                    .iter()
                    .any(|p| probe_window(bc, OFFSET, LENGTH) == Some(p))
                {
                    let (s, e) = (offsets[i] as usize, offsets[i + 1] as usize);
                    want.barcodes.push(*bc);
                    want.data.extend_from_slice(&all_data[s..e]);
                    want.indices.extend_from_slice(&all_indices[s..e]);
                    want.indptr.push(want.data.len() as BarcodeCountOffset);
                }
            }
            assert_same_columns(&cols, &want);
        }
        Ok(())
    }

    /// Blocks that split the columns differently give the same result as one block, including
    /// blocks with no selected column and selected columns with no entries.
    #[test]
    fn test_block_size_does_not_change_the_result() -> Result<()> {
        let file = matrix();
        let eager = file.read()?;
        let num_barcodes = eager.bcs_and_features.barcodes.len();
        let all_windows = windows(&eager.bcs_and_features.barcodes);
        let sets: Vec<_> = probe_cases(&all_windows)
            .into_iter()
            .map(|probes| vec![probes])
            .collect();
        // Many blocks with a partial last one, a prime size, and sizes around the whole file.
        for block_size in [
            1 << 16,
            100_003,
            num_barcodes - 1,
            num_barcodes,
            num_barcodes + 1,
        ] {
            for probes in probe_cases(&all_windows) {
                let want = file.read_probe_barcode_columns(OFFSET, LENGTH, &probes)?;
                let got = file.read_probe_barcode_columns_in_blocks(
                    OFFSET,
                    LENGTH,
                    &probes,
                    block_size,
                    MAX_NNZ_PER_READ,
                )?;
                assert_same_columns(&got, &want);
            }
            assert_eq!(
                file.nnz_by_probe_barcode_sets_in_blocks(
                    OFFSET,
                    LENGTH,
                    &sets.concat(),
                    block_size
                )?,
                file.nnz_by_probe_barcode_sets(OFFSET, LENGTH, &sets.concat())?
            );
        }
        Ok(())
    }

    #[test]
    fn test_probe_columns_no_match_and_wrong_length() -> Result<()> {
        let file = matrix();
        for probes in [vec![b"ZZZZ".to_vec()], vec![b"AC".to_vec()], vec![]] {
            let cols = file.read_probe_barcode_columns(OFFSET, LENGTH, &probes)?;
            assert!(cols.barcodes.is_empty() && cols.data.is_empty());
            assert_eq!(cols.indptr, vec![0]);
        }
        Ok(())
    }

    #[test]
    fn test_nnz_by_probe_barcode_sets() -> Result<()> {
        let file = matrix();
        let eager = file.read()?;
        let all_windows = windows(&eager.bcs_and_features.barcodes);
        let sets = vec![
            vec![all_windows[0].clone()],
            vec![all_windows[1].clone(), all_windows[1].clone()],
            vec![all_windows[0].clone(), all_windows[1].clone()],
            vec![b"ZZZZ".to_vec()],
        ];
        let stats = file.nnz_by_probe_barcode_sets(OFFSET, LENGTH, &sets)?;
        for (set, got) in sets.iter().zip(&stats) {
            let cols = file.read_probe_barcode_columns(OFFSET, LENGTH, set)?;
            assert_eq!(*got, (cols.barcodes.len(), cols.data.len() as u64));
        }
        // Overlapping sets each count the shared columns.
        assert_eq!(stats[2].0, stats[0].0 + stats[1].0);
        assert_eq!(stats[3], (0, 0));
        Ok(())
    }

    fn small_matrix(
        barcodes: &[&str],
        indptr: &[BarcodeCountOffset],
        data: &[Count],
    ) -> Result<(tempfile::TempDir, CountMatrixFile)> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("matrix.h5");
        let group = hdf5::File::create(&path)?.create_group("matrix")?;
        let barcodes: Vec<BarcodeWithGemGroup> = barcodes
            .iter()
            .map(BarcodeWithGemGroup::from_ascii)
            .collect::<Result<_, _>>()?;
        group
            .new_dataset_builder()
            .with_data(&barcodes)
            .create(DATASET_BARCODES)?;
        group
            .new_dataset_builder()
            .with_data(indptr)
            .create(DATASET_BARCODE_COUNT_OFFSETS)?;
        group
            .new_dataset_builder()
            .with_data(data)
            .create(DATASET_DATA)?;
        group
            .new_dataset_builder()
            .with_data(&vec![0 as FeatureIdx; data.len()])
            .create(DATASET_FEATURE_INDICES)?;
        Ok((dir, CountMatrixFile::from_path(&path)))
    }

    #[test]
    fn test_count_reads_obey_budget_with_oversized_and_empty_columns() -> Result<()> {
        let data: Vec<Count> = (1..=28).collect();
        let (_dir, file) = small_matrix(
            &["AAxx", "AByy", "ACxx", "ADyy", "AExx", "AFxx"],
            &[0, 0, 9, 22, 23, 23, 28],
            &data,
        )?;
        let probes = [b"xx".to_vec()];
        for block_size in [1, 3, 6] {
            for budget in [1, 2, 7, 28] {
                let got =
                    file.read_probe_barcode_columns_in_blocks(2, 2, &probes, block_size, budget)?;
                assert_eq!(got.indptr, [0, 0, 13, 13, 18]);
                assert_eq!(got.data, [&data[9..22], &data[23..28]].concat());
                assert_eq!(
                    got.barcodes
                        .iter()
                        .map(BarcodeWithGemGroup::as_str)
                        .collect::<Vec<_>>(),
                    ["AAxx", "ACxx", "AExx", "AFxx"]
                );
                let max_read = for_each_selected_column(
                    &file.matrix_group()?,
                    block_size,
                    budget,
                    |bc| probe_window(bc, 2, 2) == Some(b"xx"),
                    |_| {},
                )?;
                assert!(max_read > 0 && max_read <= budget, "{max_read} > {budget}");
            }
        }
        let max_read = for_each_selected_column(
            &file.matrix_group()?,
            6,
            1,
            |_| false,
            |_| panic!("no selected columns"),
        )?;
        assert_eq!(max_read, 0);
        Ok(())
    }

    #[test]
    fn test_empty_matrix_and_malformed_offsets() -> Result<()> {
        let probes = [b"xx".to_vec()];
        let (_dir, empty) = small_matrix(&[], &[0], &[])?;
        assert_eq!(empty.read_probe_barcode_columns(2, 2, &probes)?.indptr, [0]);
        assert_eq!(
            empty.nnz_by_probe_barcode_sets(2, 2, &[probes.to_vec()])?,
            [(0, 0)]
        );
        for offsets in [vec![0, 1], vec![-1, 0, 1], vec![0, 2, 1]] {
            let (_dir, file) = small_matrix(&["AAxx", "BBxx"], &offsets, &[1, 2])?;
            assert!(file.read_probe_barcode_columns(2, 2, &probes).is_err());
            assert!(
                file.nnz_by_probe_barcode_sets(2, 2, &[probes.to_vec()])
                    .is_err()
            );
        }
        Ok(())
    }

    #[test]
    fn test_nnz_is_exact_at_float64_boundary() -> Result<()> {
        let limit = 1_i64 << 53;
        for total in [limit - 1, limit, limit + 1] {
            let (_dir, file) = small_matrix(&["AAxx", "BBxx"], &[0, total - 1, total], &[])?;
            assert_eq!(
                file.nnz_by_probe_barcode_sets(2, 2, &[vec![b"xx".to_vec()]])?,
                [(2, total as u64)]
            );
        }
        Ok(())
    }
}
