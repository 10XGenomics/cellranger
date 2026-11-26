//! Probe barcode matrix I/O

use crate::gdna_utils::{apply_gdna_filter, per_probe_metrics_from_counts};
use anyhow::{Context, Result, ensure};
use barcode::Barcode;
use cr_h5::{
    FA_LEN, MAT_H5_BUF_SZ, extend_dataset, make_column_ds, make_fixed_ascii, write_barcodes_column,
    write_column_ds, write_target_set_group,
};
#[cfg(test)]
use cr_types::TargetSetPath;
use cr_types::{
    BarcodeIndex, CountShardFile, GenomeName, H5File, Probe, ProbeBarcodeCount, ProbeRegion,
    ProbeSetReference, ProbeType, TargetSet, is_deprecated_probe,
};
use hdf5::types::FixedAscii;
use hdf5::{File, Group};
use itertools::{Itertools, zip_eq};
use martian_filetypes::FileTypeWrite;
use martian_filetypes::tabular_file::CsvFile;
use metric::{TxHashMap, TxHashSet, TxHasher};
use ndarray::{Array1, s};
use serde::{Deserialize, Serialize};
use shardio::ShardReader;
use std::collections::hash_map::Entry;
use std::path::Path;
use transcriptome::Gene;

const MATRIX_GROUP: &str = "matrix";

/// HDF5 group name of the probe set reference
const PROBE_SET_REF_GROUP: &str = "features";
const PROBE_SET_FEATURE_TYPE_NAME: &str = "Gene Expression";

#[derive(Serialize, Deserialize, Clone)]
/// Struct of a probe_idx, probe and probe_count to write out in
/// per_probe_metrics.csv
pub struct ProbeCounts {
    pub probe_idx: usize,
    pub probe_id: String,
    pub gene_name: String,
    pub gene_id: String,
    pub included: bool,
    pub region: Option<ProbeRegion>,
    pub umis_in_all_barcodes: usize,
    pub umis_in_filtered_barcodes: usize,
    pub pass_filter: bool,
    pub probe_type: ProbeType,
    pub ref_sequence_name: String,
    pub ref_sequence_pos: Option<usize>,
    pub cigar_string: String,
    pub genome: GenomeName,
}

impl ProbeCounts {
    /// Return true if this probe ID is excluded based on its probe ID or
    /// if the probe the included field is false.
    pub fn is_excluded(&self) -> bool {
        is_deprecated_probe(&self.probe_id) || !self.included
    }

    /// Return true if the Probe is spliced
    pub fn is_spliced(&self) -> bool {
        self.region == Some(ProbeRegion::Spliced)
    }

    /// Return true if the Probe is unspliced
    pub fn is_unspliced(&self) -> bool {
        self.region == Some(ProbeRegion::Unspliced)
    }
}

impl From<ProbeCounts> for Probe {
    /// Convert a ProbeCounts object to a Probe.
    fn from(probe: ProbeCounts) -> Probe {
        Probe {
            probe_id: probe.probe_id,
            probe_seq: String::new(),
            gene: Gene {
                name: probe.gene_name,
                id: probe.gene_id,
            },
            included: probe.included,
            region: probe.region,
            probe_type: probe.probe_type,
            ref_sequence_name: probe.ref_sequence_name,
            ref_sequence_pos: probe.ref_sequence_pos,
            cigar_string: probe.cigar_string,
            genome: probe.genome,
        }
    }
}

/// Write out a Probe Set Reference as a group into the h5 matrix
/// filtered_probes_set is a Set of Probe IDs which are filtered
/// The written out group is as follows
///     /probes
///         /gene_id         (ID of gene that the probe measures)
///         /gene_name       (Name of gene that the probe measures)
///         /genome          (Name of genome)
///         /id              (ID of the Probe)
///         /name            (Name of the Probe)
///         /probe_region    (Region of the probe: 'spliced' or 'unspliced'. In addition has 'other' or 'null')
///         /filtered_probes (boolean column which is TRUE if the probe is filtered)
fn write_probe_columns(
    group: &mut Group,
    psr: &ProbeSetReference,
    filtered_probe_set: &TxHashSet<String>,
    probe_set_name: &str,
) -> Result<()> {
    // Obtain probes from the probe set reference
    let probes: Vec<_> = psr.sorted_probes();

    // Each string column is built and written before the next is built, so at
    // most one column of FA_LEN-byte strings is resident at a time.
    let write_ascii_column = |name: &str, value: &dyn Fn(&Probe) -> &str| -> Result<()> {
        let column: Vec<_> = probes
            .iter()
            .map(|&probe| make_fixed_ascii(value(probe)))
            .try_collect()?;
        write_column_ds::<FixedAscii<FA_LEN>>(group, name, &column)
    };

    write_column_ds::<FixedAscii<FA_LEN>>(
        group,
        "_all_tag_keys",
        &[
            FixedAscii::from_ascii(b"gene_id")?,
            FixedAscii::from_ascii(b"gene_name")?,
            FixedAscii::from_ascii(b"genome")?,
            FixedAscii::from_ascii(b"probe_region")?,
        ],
    )?;

    write_ascii_column("genome", &|probe| &probe.genome)?;
    write_ascii_column("gene_id", &|probe| &probe.gene.id)?;
    write_ascii_column("gene_name", &|probe| &probe.gene.name)?;
    write_ascii_column("id", &|probe| &probe.probe_id)?;
    // The probe ID is GENE_ID|GENE_NAME|HASH. The probe name is GENE_NAME|HASH.
    write_ascii_column("name", &|probe| {
        probe
            .probe_id
            .split_once('|')
            .map_or(probe.probe_id.as_str(), |(_gene_id, probe_name)| probe_name)
    })?;
    write_ascii_column("feature_type", &|_probe| PROBE_SET_FEATURE_TYPE_NAME)?;
    // 'spliced' and 'unspliced' are the usual regions; 'other' and 'none' are handled separately.
    write_ascii_column("probe_region", &|probe| {
        probe.region.as_ref().map_or("none", |x| x.as_str())
    })?;

    // A probe passes the filter if it is in filtered_probe_set.
    let probes_pass_filter: Vec<_> = probes
        .iter()
        .map(|probe| filtered_probe_set.contains(&probe.probe_id))
        .collect();
    write_column_ds::<bool>(group, "filtered_probes", &probes_pass_filter)?;

    let probes_included: Vec<_> = probes
        .iter()
        .map(|probe| !probe.is_excluded_probe())
        .collect();
    write_target_set_group(
        group,
        &TargetSet::from_bools(probe_set_name, &probes_included),
    )?;

    Ok(())
}

/// Writer of per probe UMI counts in the Cell Ranger HDF5 sparse matrix format.
/// The `matrix` group receives:
///     /data (int32 count values)
///     /indices (int64 probe indices)
///     /indptr (int64 index into data for each barcode)
///     /shape (number of probes and barcodes)
///
/// Columns may be appended in any order, but each at most once, and the
/// entries of all appended columns are stored in append order. Appending
/// columns in increasing order yields a valid CSC matrix.
struct ProbeMatrixWriter {
    group: Group,
    data: hdf5::Dataset,
    indices: hdf5::Dataset,
    data_buf: Vec<i32>,
    indices_buf: Vec<i32>,
    records_per_barcode: Vec<i64>,
    buffer_entries: usize,
}

impl ProbeMatrixWriter {
    /// Create the count datasets of a matrix with `columns` barcodes.
    /// At most `buffer_entries` entries are buffered before being written.
    fn new(group: Group, columns: usize, buffer_entries: usize) -> Result<Self> {
        ensure!(buffer_entries > 0, "matrix buffer must not be empty");
        Ok(Self {
            data: make_column_ds::<i32>(&group, "data")?,
            indices: make_column_ds::<i64>(&group, "indices")?,
            group,
            data_buf: Vec::with_capacity(buffer_entries),
            indices_buf: Vec::with_capacity(buffer_entries),
            records_per_barcode: vec![0; columns],
            buffer_entries,
        })
    }

    fn flush(&mut self) -> Result<()> {
        extend_dataset(&self.data, &self.data_buf)?;
        extend_dataset(&self.indices, &self.indices_buf)?;
        self.data_buf.clear();
        self.indices_buf.clear();
        Ok(())
    }

    /// Append the records of the barcode in `column`.
    fn append(&mut self, column: usize, records: &[ProbeBarcodeCount]) -> Result<()> {
        // Each barcode occurs once in the shards, which are sorted by barcode.
        assert_eq!(self.records_per_barcode[column], 0);
        self.records_per_barcode[column] = records.len() as i64;
        for count in records {
            self.data_buf.push(count.umi_count as i32);
            self.indices_buf.push(count.probe_idx as i32);
            if self.data_buf.len() == self.buffer_entries {
                self.flush()?;
            }
        }
        Ok(())
    }

    /// Write the remaining entries, indptr and shape, and return the matrix group.
    fn finish(mut self, num_probes: usize) -> Result<Group> {
        self.flush()?;
        let columns = self.records_per_barcode.len();
        // Prefix sums replace record counts so finalization needs only one column-sized vector.
        let mut total = 0i64;
        for records in &mut self.records_per_barcode {
            let count = *records;
            *records = total;
            total += count;
        }
        self.records_per_barcode.push(total);
        write_column_ds(&self.group, "indptr", &self.records_per_barcode)?;
        write_column_ds(&self.group, "shape", &[num_probes as i32, columns as i32])?;
        Ok(self.group)
    }
}

/// Writing a probe barcode matrix in h5 format
/// All probes are written into the matrix, with filtered_probes being annotated
/// filtered_probes_set is a Set of the probe_ids of probes that are filtered
/// Uses a barcode index of barcodes to include in the H5 matrix
/// `barcode_counts`: the barcodes in barcode order, each with all of its records.
/// Only barcodes in `bc_index` are written to the matrix.
pub fn write_probe_bc_matrix(
    psr: &ProbeSetReference,
    h5_path: &Path,
    bc_index: &BarcodeIndex,
    filtered_probe_set: &TxHashSet<String>,
    filtered_barcodes: &[bool],
    probe_set_name: &str,
    barcode_counts: impl Iterator<Item = (Barcode, Vec<ProbeBarcodeCount>)>,
) -> Result<()> {
    let f = File::create(h5_path).with_context(|| h5_path.display().to_string())?;
    let group = f.create_group(MATRIX_GROUP)?;
    write_barcodes_column(&group, "barcodes", bc_index.sorted_barcodes())?;
    write_column_ds(&group, "filtered_barcodes", filtered_barcodes)?;
    let mut probe_group = group.create_group(PROBE_SET_REF_GROUP)?;
    write_probe_columns(&mut probe_group, psr, filtered_probe_set, probe_set_name)?;
    let mut writer = ProbeMatrixWriter::new(group, bc_index.len(), MAT_H5_BUF_SZ)?;
    for (barcode, records) in barcode_counts {
        if let Some(column) = bc_index.get(&barcode) {
            writer.append(column, &records)?;
        }
    }
    writer.finish(psr.number_of_probes())?;
    Ok(())
}

/// Call `f` with the probe-barcode counts of the shards, grouped by barcode in barcode order.
/// Return the result of `f`, or the first error of reading the shards.
/// The shards are expected to be sorted by barcode.
pub fn with_barcode_counts<T>(
    shards: &[CountShardFile],
    f: impl FnOnce(&mut dyn Iterator<Item = (Barcode, Vec<ProbeBarcodeCount>)>) -> Result<T>,
) -> Result<T> {
    let reader: ShardReader<ProbeBarcodeCount> = ShardReader::open_set(shards)?;
    reader.iter()?.process_results(|records| {
        let groups = records.chunk_by(|x| x.barcode);
        f(&mut groups
            .into_iter()
            .map(|(barcode, counts)| (barcode, counts.collect())))
    })?
}

/// Maximum number of entries buffered in each sample's count columns.
pub(crate) const DEMUX_BUFFER_ENTRIES: usize = cr_h5::COLUMN_CHUNK_SZ;

/// One matrix destination, followed by any additional destinations for its barcode.
#[derive(Clone, Copy)]
struct ProbeMatrixRoute {
    sample: u32,
    column: u32,
    next: u32,
}

struct ProbeMatrixRoutes {
    primary: TxHashMap<Barcode, ProbeMatrixRoute>,
    overflow: Vec<ProbeMatrixRoute>,
}

impl ProbeMatrixRoutes {
    fn new(memberships: usize) -> Self {
        Self {
            primary: TxHashMap::with_capacity_and_hasher(memberships, TxHasher),
            overflow: Vec::new(),
        }
    }

    fn insert(&mut self, barcode: Barcode, sample: usize, column: usize) -> Result<()> {
        let mut route = ProbeMatrixRoute {
            sample: sample.try_into()?,
            column: column.try_into()?,
            next: u32::MAX,
        };
        match self.primary.entry(barcode) {
            Entry::Vacant(entry) => {
                entry.insert(route);
            }
            Entry::Occupied(mut entry) => {
                route.next = entry.get().next;
                let next = u32::try_from(self.overflow.len())?;
                ensure!(next != u32::MAX, "too many shared barcode memberships");
                self.overflow.push(route);
                entry.get_mut().next = next;
            }
        }
        Ok(())
    }

    fn get(&self, barcode: &Barcode) -> impl Iterator<Item = &ProbeMatrixRoute> {
        std::iter::successors(self.primary.get(barcode), |route| {
            (route.next != u32::MAX).then(|| &self.overflow[route.next as usize])
        })
    }
}

/// Conservative bytes for a preallocated routing table and shared-membership overflow.
pub(crate) fn probe_matrix_routing_bytes(memberships: usize) -> usize {
    if memberships == 0 {
        return 0;
    }
    let buckets = (memberships * 8).div_ceil(7).next_power_of_two().max(4);
    buckets * (size_of::<(Barcode, ProbeMatrixRoute)>() + 1)
        + 2 * memberships * size_of::<ProbeMatrixRoute>()
}

/// Barcodes and output paths for one sample. Cell membership is independent of matrix membership.
pub(crate) struct SampleProbeMatrix {
    pub barcodes: Vec<Barcode>,
    pub cell_barcodes: Vec<Barcode>,
    pub matrix: H5File,
    pub metrics: CsvFile<ProbeCounts>,
}

struct SampleProbeMatrixWriter {
    matrix: ProbeMatrixWriter,
    filtered_umis: Vec<usize>,
    metrics: CsvFile<ProbeCounts>,
}

impl SampleProbeMatrixWriter {
    /// Finish the matrix, then write the sample's gDNA-filtered per-probe metrics
    /// and the probe annotations they determine.
    fn finish(self, psr: &ProbeSetReference, all_umis: &[usize], name: &str) -> Result<()> {
        let group = self.matrix.finish(psr.number_of_probes())?;
        let metrics = apply_gdna_filter(per_probe_metrics_from_counts(
            &psr.sorted_probes(),
            all_umis,
            &self.filtered_umis,
        ));
        let passed = metrics
            .iter()
            .filter(|x| x.pass_filter)
            .map(|x| x.probe_id.clone())
            .collect();
        let mut features = group.create_group(PROBE_SET_REF_GROUP)?;
        write_probe_columns(&mut features, psr, &passed, name)?;
        self.metrics.write(&metrics)?;
        group.file()?.flush()?;
        Ok(())
    }
}

/// Write all samples in one shard traversal, with independent matrix and cell routing.
/// Counts from every shard barcode contribute once to the library-wide probe totals.
/// Each sample buffers at most `buffer_entries` matrix entries.
pub(crate) fn write_sample_probe_matrices(
    psr: &ProbeSetReference,
    shards: &[CountShardFile],
    samples: Vec<SampleProbeMatrix>,
    probe_set_name: &str,
    buffer_entries: usize,
) -> Result<()> {
    if samples.is_empty() {
        return Ok(());
    }
    let mut matrix_routes = ProbeMatrixRoutes::new(samples.iter().map(|x| x.barcodes.len()).sum());
    let mut cell_routes =
        ProbeMatrixRoutes::new(samples.iter().map(|x| x.cell_barcodes.len()).sum());
    let mut writers = Vec::with_capacity(samples.len());
    for (sample, mut spec) in samples.into_iter().enumerate() {
        spec.barcodes.sort_unstable();
        ensure!(
            spec.barcodes.windows(2).all(|x| x[0] != x[1]),
            "duplicate matrix barcode"
        );
        let cells: TxHashSet<_> = spec.cell_barcodes.into_iter().collect();
        let file = File::create(&spec.matrix)?;
        let group = file.create_group(MATRIX_GROUP)?;
        write_barcodes_column(&group, "barcodes", spec.barcodes.iter().copied())?;
        let indicator: Vec<_> = spec.barcodes.iter().map(|bc| cells.contains(bc)).collect();
        write_column_ds(&group, "filtered_barcodes", &indicator)?;
        let columns = spec.barcodes.len();
        for (column, barcode) in spec.barcodes.into_iter().enumerate() {
            matrix_routes.insert(barcode, sample, column)?;
        }
        for barcode in cells {
            cell_routes.insert(barcode, sample, 0)?;
        }
        writers.push(SampleProbeMatrixWriter {
            matrix: ProbeMatrixWriter::new(group, columns, buffer_entries)?,
            filtered_umis: vec![0; psr.number_of_probes()],
            metrics: spec.metrics,
        });
    }
    let mut all_umis = vec![0usize; psr.number_of_probes()];
    with_barcode_counts(shards, |barcodes| {
        for (barcode, records) in barcodes {
            for record in &records {
                all_umis[record.probe_idx as usize] += record.umi_count as usize;
            }
            for route in cell_routes.get(&barcode) {
                for record in &records {
                    writers[route.sample as usize].filtered_umis[record.probe_idx as usize] +=
                        record.umi_count as usize;
                }
            }
            for route in matrix_routes.get(&barcode) {
                writers[route.sample as usize]
                    .matrix
                    .append(route.column as usize, &records)?;
            }
        }
        Ok(())
    })?;
    drop(matrix_routes);
    drop(cell_routes);
    for writer in writers {
        writer.finish(psr, &all_umis, probe_set_name)?;
    }
    Ok(())
}

/// Maximum number of cell barcodes whose entries are read from the matrix at a time.
const CELLS_PER_READ: usize = 1 << 16;

/// Maximum number of matrix entries spanned by one read, which bounds its memory.
const ENTRIES_PER_READ: usize = 1 << 24;

/// Return the number of UMIs observed for each probe, summed over the barcodes
/// flagged as cells in the `filtered_barcodes` column of a probe barcode matrix
/// written by `write_probe_bc_matrix`. The result is indexed by probe index.
pub fn read_umis_per_probe_in_cells(h5_path: &H5File) -> Result<Vec<usize>> {
    read_umis_per_probe_in_cells_chunked(h5_path, CELLS_PER_READ, ENTRIES_PER_READ)
}

/// Return the number of UMIs observed for each probe in the cell barcodes.
/// Each read starts at a cell and spans at most `cells_per_read` cells and
/// `entries_per_read` entries, except that a single cell is always read whole.
fn read_umis_per_probe_in_cells_chunked(
    h5_path: &H5File,
    cells_per_read: usize,
    entries_per_read: usize,
) -> Result<Vec<usize>> {
    let f = File::open(h5_path).with_context(|| h5_path.display().to_string())?;
    let group = f.group(MATRIX_GROUP)?;

    let shape: Array1<i32> = group.dataset("shape")?.read_1d()?;
    let mut umis_per_probe = vec![0; usize::try_from(shape[0]).unwrap()];
    let is_cell: Array1<bool> = group.dataset("filtered_barcodes")?.read_1d()?;
    let indptr: Array1<u64> = group.dataset("indptr")?.read_1d()?;
    let indices = group.dataset("indices")?;
    let data = group.dataset("data")?;

    // Sum the UMIs of the given cells, which are in increasing order.
    let mut add_cells = |cells: &[usize]| -> Result<()> {
        let start = indptr[cells[0]] as usize;
        let end = indptr[cells[cells.len() - 1] + 1] as usize;
        let probe_indices: Array1<u64> = indices.read_slice_1d(start..end)?;
        let umi_counts: Array1<u32> = data.read_slice_1d(start..end)?;
        for &bc in cells {
            let lo = indptr[bc] as usize - start;
            let hi = indptr[bc + 1] as usize - start;
            for (&probe_idx, &umi_count) in zip_eq(
                probe_indices.slice(s![lo..hi]),
                umi_counts.slice(s![lo..hi]),
            ) {
                umis_per_probe[probe_idx as usize] += umi_count as usize;
            }
        }
        Ok(())
    };

    let mut chunk = Vec::new();
    for bc in (0..is_cell.len()).filter(|&bc| is_cell[bc]) {
        if let Some(&first) = chunk.first()
            && (chunk.len() == cells_per_read
                || (indptr[bc + 1] - indptr[first]) as usize > entries_per_read)
        {
            add_cells(&chunk)?;
            chunk.clear();
        }
        chunk.push(bc);
    }
    if !chunk.is_empty() {
        add_cells(&chunk)?;
    }
    Ok(umis_per_probe)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::gdna_utils::{get_filtered_per_probe_metrics_from_sums, sum_probe_umis};
    use hdf5::Dataset;
    use shardio::{Compressor, ShardWriter};
    use std::io::{BufWriter, Write};

    pub(crate) fn demux_test_probe_set(dir: &Path) -> Result<TargetSetPath> {
        let path = dir.join("demux_probes.csv");
        let mut w = BufWriter::new(std::fs::File::create(&path)?);
        writeln!(w, "#probe_set_file_format=3.0")?;
        writeln!(w, "#panel_name=test")?;
        writeln!(w, "#panel_type=predesigned")?;
        writeln!(w, "#reference_genome=GRCh38")?;
        writeln!(w, "#reference_version=2020-A")?;
        writeln!(w, "gene_id,probe_seq,probe_id,included,region,gene_name")?;
        let sequence = format!("{}{}", "A".repeat(25), "T".repeat(25));
        for gene in 0..12 {
            for (index, region) in ["spliced", "unspliced"].into_iter().enumerate() {
                writeln!(
                    w,
                    "G{gene:02},{sequence},G{gene:02}|Gene{gene}|p{index},TRUE,{region},Gene{gene}"
                )?;
            }
        }
        writeln!(w, "Z,{sequence},Z|Excluded|p,FALSE,spliced,Excluded")?;
        w.flush()?;
        Ok(path.into())
    }

    fn assert_matrix_groups_equal(a: &Group, b: &Group) -> Result<()> {
        assert_eq!(
            a.member_names()?.into_iter().sorted().collect::<Vec<_>>(),
            b.member_names()?.into_iter().sorted().collect::<Vec<_>>()
        );
        assert_eq!(a.attr_names()?, b.attr_names()?);
        for group in a.groups()? {
            assert_matrix_groups_equal(&group, &b.file()?.group(&group.name())?)?;
        }
        for data in a.datasets()? {
            let other = b.file()?.dataset(&data.name())?;
            assert_eq!(data.shape(), other.shape(), "{}", data.name());
            assert_eq!(data.dtype()?, other.dtype()?, "{}", data.name());
            match data.dtype()?.to_descriptor()? {
                hdf5::types::TypeDescriptor::Boolean => assert_eq!(
                    data.read_raw::<bool>()?,
                    other.read_raw::<bool>()?,
                    "{}",
                    data.name()
                ),
                hdf5::types::TypeDescriptor::FixedAscii(_) => assert_eq!(
                    data.read_raw::<FixedAscii<FA_LEN>>()?,
                    other.read_raw::<FixedAscii<FA_LEN>>()?,
                    "{}",
                    data.name()
                ),
                hdf5::types::TypeDescriptor::Integer(_)
                | hdf5::types::TypeDescriptor::Unsigned(_) => assert_eq!(
                    data.read_raw::<i64>()?,
                    other.read_raw::<i64>()?,
                    "{}",
                    data.name()
                ),
                other => panic!("unexpected matrix datatype {other}"),
            }
        }
        Ok(())
    }

    /// Write one sample's matrix by collating its gDNA-filtered per-probe metrics
    /// in one pass over the shards and writing the matrix in a second pass.
    fn write_two_pass_matrix(
        psr: &ProbeSetReference,
        shards: &[CountShardFile],
        h5_path: &Path,
        bc_index: &BarcodeIndex,
        cells: &TxHashSet<Barcode>,
    ) -> Result<Vec<ProbeCounts>> {
        let metrics =
            get_filtered_per_probe_metrics_from_sums(&sum_probe_umis(shards, cells)?, psr);
        let passed = metrics
            .iter()
            .filter(|x| x.pass_filter)
            .map(|x| x.probe_id.clone())
            .collect();
        with_barcode_counts(shards, |barcode_counts| {
            write_probe_bc_matrix(
                psr,
                h5_path,
                bc_index,
                &passed,
                &bc_index.into_indicator_vec(cells),
                "test",
                barcode_counts,
            )
        })?;
        Ok(metrics)
    }

    #[test]
    fn test_demux_probe_matrices_matches_sample_writers() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let probe_set = demux_test_probe_set(dir.path())?;
        let psr = ProbeSetReference::from_path(&probe_set, None, 1)?;
        let barcodes: Vec<Barcode> = [
            "AAAAAAAAAAAAAAAA-1",
            "AAAAAAAAAAAAAAAC-1",
            "AAAAAAAAAAAAAAAG-1",
            "AAAAAAAAAAAAAAAT-1",
            "AAAAAAAAAAAAAACA-1",
            "AAAAAAAAAAAAAACC-1",
            "AAAAAAAAAAAAAAAA-2",
            "AAAAAAAAAAAAAACT-1",
            "AAAAAAAAAAAAAAGA-1",
        ]
        .into_iter()
        .map(|x| x.parse().unwrap())
        .collect();
        let shards: Vec<CountShardFile> = (0..2)
            .map(|i| dir.path().join(format!("counts_{i}.csf")).into())
            .collect();
        for (shard, path) in shards.iter().enumerate() {
            let mut writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
                path,
                16,
                64,
                1024,
                Compressor::Lz4,
            )?;
            {
                let mut sender = writer.get_sender();
                for (bc, &barcode) in barcodes.iter().enumerate() {
                    if bc == 6 {
                        continue;
                    }
                    for probe_idx in 0..psr.number_of_probes() {
                        if probe_idx % 2 != shard {
                            continue;
                        }
                        let umi_count = match (bc, probe_idx % 2) {
                            (0, 1) => 10,
                            (0 | 1, _) => 1 << (probe_idx / 2).min(11),
                            _ => 1,
                        };
                        sender.send(ProbeBarcodeCount {
                            barcode,
                            probe_idx: probe_idx as u32,
                            umi_count,
                        })?;
                    }
                }
            }
            writer.finish()?;
        }
        let assignments = [
            (vec![6, 4, 2, 0], vec![0, 4, 8, 8]),
            (vec![4, 3, 1], vec![1]),
            (vec![5, 4], vec![4]),
            (vec![5], vec![]),
            (vec![], vec![]),
        ];
        let mut specs = Vec::new();
        let mut expected = Vec::new();
        for (sample, (raw, cells)) in assignments.iter().enumerate() {
            let raw: Vec<_> = raw.iter().map(|&i| barcodes[i]).collect();
            let cells: Vec<_> = cells.iter().map(|&i| barcodes[i]).collect();
            let index = BarcodeIndex::from_sorted(raw.iter().copied().sorted());
            let cell_set = cells.iter().copied().collect();
            let oracle = dir.path().join(format!("oracle_{sample}.h5"));
            let metrics = write_two_pass_matrix(&psr, &shards, &oracle, &index, &cell_set)?;
            let csv: CsvFile<ProbeCounts> = dir.path().join(format!("oracle_{sample}.csv")).into();
            csv.write(&metrics)?;
            expected.push((oracle, csv, metrics));
            specs.push(SampleProbeMatrix {
                barcodes: raw,
                cell_barcodes: cells,
                matrix: dir.path().join(format!("sample_{sample}.h5")).into(),
                metrics: dir.path().join(format!("sample_{sample}.csv")).into(),
            });
        }
        let filter =
            |metrics: &[ProbeCounts]| metrics.iter().map(|x| x.pass_filter).collect::<Vec<_>>();
        assert_ne!(
            filter(&expected[0].2),
            filter(&expected[1].2),
            "fixture must activate sample-specific gDNA filtering"
        );
        write_sample_probe_matrices(&psr, &shards, specs, "test", 7)?;
        for (sample, (oracle, csv, _)) in expected.iter().enumerate() {
            let actual = File::open(dir.path().join(format!("sample_{sample}.h5")))?;
            let oracle = File::open(oracle)?;
            assert_matrix_groups_equal(&oracle, &actual)?;
            assert_eq!(
                std::fs::read(csv)?,
                std::fs::read(dir.path().join(format!("sample_{sample}.csv")))?
            );
        }
        // Every barcode except the matrix-only barcode contributes to the library total.
        assert_eq!(expected[0].2[0].umis_in_all_barcodes, 8);
        assert_eq!(expected[0].2[0].umis_in_filtered_barcodes, 3);
        assert_eq!(expected[1].2[0].umis_in_filtered_barcodes, 1);
        let a = File::open(dir.path().join("sample_0.h5"))?;
        let indptr = read_dataset::<i64>(&a, "matrix/indptr");
        assert_eq!(indptr[3], indptr[4]);
        let empty = File::open(dir.path().join("sample_4.h5"))?;
        assert_eq!(read_dataset::<i64>(&empty, "matrix/indptr"), [0]);
        assert_eq!(read_dataset::<i32>(&empty, "matrix/shape"), [25, 0]);
        Ok(())
    }

    /// Write a probe barcode matrix with 3 probes and 4 barcodes.
    /// Barcode 0 has probe 0 x2 and probe 2 x1, barcode 1 has probe 1 x3,
    /// barcode 2 has probe 0 x4 and probe 1 x1, and barcode 3 has probe 2 x5.
    fn write_test_matrix(path: &Path, is_cell: &[bool]) -> Result<()> {
        let f = File::create(path)?;
        let group = f.create_group(MATRIX_GROUP)?;
        write_column_ds(&group, "data", &[2i32, 1, 3, 4, 1, 5])?;
        write_column_ds(&group, "indices", &[0i64, 2, 1, 0, 1, 2])?;
        write_column_ds(&group, "indptr", &[0i64, 2, 3, 5, 6])?;
        write_column_ds(&group, "shape", &[3i32, 4])?;
        write_column_ds(&group, "filtered_barcodes", is_cell)?;
        Ok(())
    }

    #[test]
    fn test_read_umis_per_probe_in_cells() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let h5 = H5File::from(dir.path().join("matrix.h5"));
        write_test_matrix(&h5, &[true, false, true, false])?;
        assert_eq!(read_umis_per_probe_in_cells(&h5)?, [6, 1, 1]);
        Ok(())
    }

    #[test]
    fn test_read_umis_per_probe_in_cells_adjacent_cells() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let h5 = H5File::from(dir.path().join("matrix.h5"));
        write_test_matrix(&h5, &[false, true, true, true])?;
        assert_eq!(read_umis_per_probe_in_cells(&h5)?, [4, 4, 5]);
        Ok(())
    }

    #[test]
    fn test_read_umis_per_probe_in_cells_small_reads() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let h5 = H5File::from(dir.path().join("matrix.h5"));
        write_test_matrix(&h5, &[true, false, true, true])?;
        for cells_per_read in 1..=4 {
            for entries_per_read in [1, 3, 100] {
                assert_eq!(
                    read_umis_per_probe_in_cells_chunked(&h5, cells_per_read, entries_per_read)?,
                    [6, 1, 6]
                );
            }
        }
        Ok(())
    }

    #[test]
    fn test_read_umis_per_probe_in_cells_no_cells() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let h5 = H5File::from(dir.path().join("matrix.h5"));
        write_test_matrix(&h5, &[false; 4])?;
        assert_eq!(read_umis_per_probe_in_cells(&h5)?, [0, 0, 0]);
        Ok(())
    }

    fn read_dataset<T: hdf5::H5Type>(f: &File, name: &str) -> Vec<T> {
        let ds: Dataset = f.dataset(name).unwrap();
        ds.read_raw().unwrap()
    }

    #[test]
    fn test_write_probe_bc_matrix() {
        let dir = tempfile::tempdir().unwrap();

        // Probe set with three probes: the last is excluded.
        let probe_seq = format!("{}{}", "A".repeat(25), "T".repeat(25));
        let probe_set_path = dir.path().join("probes.csv");
        {
            let mut w = BufWriter::new(std::fs::File::create(&probe_set_path).unwrap());
            writeln!(w, "#probe_set_file_format=3.0").unwrap();
            writeln!(w, "#panel_name=test").unwrap();
            writeln!(w, "#panel_type=predesigned").unwrap();
            writeln!(w, "#reference_genome=GRCh38").unwrap();
            writeln!(w, "#reference_version=2020-A").unwrap();
            writeln!(w, "gene_id,probe_seq,probe_id,included,region,gene_name").unwrap();
            writeln!(w, "G0,{probe_seq},G0|Gene0|p0,TRUE,spliced,Gene0").unwrap();
            writeln!(w, "G0,{probe_seq},G0|Gene0|p1,TRUE,unspliced,Gene0").unwrap();
            writeln!(w, "G1,{probe_seq},G1|Gene1|p2,FALSE,spliced,Gene1").unwrap();
        }
        let probe_set = TargetSetPath::from(probe_set_path.as_path());

        // Counts for five barcodes; the first four are in the sample, and the
        // fifth belongs to another sample. The second and third are cells.
        let barcodes: Vec<Barcode> = [
            "AAAAAAAAAAAAAAAA-1",
            "AAAAAAAAAAAAAAAC-1",
            "AAAAAAAAAAAAAAAG-1",
            "AAAAAAAAAAAAAAAT-1",
            "AAAAAAAAAAAAAACA-1",
        ]
        .iter()
        .map(|x| x.parse().unwrap())
        .collect();
        let shard_path: CountShardFile = dir.path().join("probe.csf").into();
        {
            let mut writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
                &shard_path,
                16,
                64,
                1024,
                Compressor::Lz4,
            )
            .unwrap();
            {
                let mut sender = writer.get_sender();
                for (i, barcode) in barcodes.iter().enumerate() {
                    for probe_idx in 0..=(i as u32 % 3) {
                        sender
                            .send(ProbeBarcodeCount {
                                barcode: *barcode,
                                probe_idx,
                                umi_count: 1 + i as u32 + probe_idx,
                            })
                            .unwrap();
                    }
                }
            }
            writer.finish().unwrap();
        }
        let shards = [shard_path];

        let bc_index = BarcodeIndex::from_sorted(barcodes[..4].iter().copied().sorted());
        let cells: TxHashSet<Barcode> = barcodes[1..3].iter().copied().collect();
        let two_pass_h5 = dir.path().join("two_pass.h5");
        let psr = ProbeSetReference::from_path(&probe_set, None, 1).unwrap();
        let two_pass_metrics =
            write_two_pass_matrix(&psr, &shards, &two_pass_h5, &bc_index, &cells).unwrap();

        // The barcode outside of the index is counted in all barcodes.
        assert_eq!(two_pass_metrics[0].umis_in_all_barcodes, 1 + 2 + 3 + 4 + 5);

        let b = File::open(&two_pass_h5).unwrap();
        assert_eq!(
            read_dataset::<bool>(&b, "matrix/features/filtered_probes"),
            [true, true, false]
        );

        // The matrix holds the four barcodes of the index. The fifth barcode
        // of the shard belongs to another sample.
        assert_eq!(
            read_dataset::<i32>(&b, "matrix/data"),
            [1, 2, 3, 3, 4, 5, 4]
        );
        assert_eq!(
            read_dataset::<i64>(&b, "matrix/indices"),
            [0, 0, 1, 0, 1, 2, 0]
        );
        assert_eq!(read_dataset::<i64>(&b, "matrix/indptr"), [0, 1, 3, 6, 7]);
        assert_eq!(read_dataset::<i32>(&b, "matrix/shape"), [3, 4]);
        assert_eq!(
            read_dataset::<bool>(&b, "matrix/filtered_barcodes"),
            [false, true, true, false]
        );
        let umis_in_filtered_barcodes: Vec<_> = two_pass_metrics
            .iter()
            .map(|x| x.umis_in_filtered_barcodes)
            .collect();
        assert_eq!(umis_in_filtered_barcodes, [2 + 3, 3 + 4, 5]);
        let umis_in_all_barcodes: Vec<_> = two_pass_metrics
            .iter()
            .map(|x| x.umis_in_all_barcodes)
            .collect();
        assert_eq!(umis_in_all_barcodes, [1 + 2 + 3 + 4 + 5, 3 + 4 + 6, 5]);

        // The string columns of the probes.
        let read_strings = |name: &str| -> Vec<String> {
            read_dataset::<FixedAscii<FA_LEN>>(&b, &format!("matrix/features/{name}"))
                .iter()
                .map(ToString::to_string)
                .collect()
        };
        assert_eq!(
            read_strings("id"),
            ["G0|Gene0|p0", "G0|Gene0|p1", "G1|Gene1|p2"]
        );
        assert_eq!(read_strings("name"), ["Gene0|p0", "Gene0|p1", "Gene1|p2"]);
        assert_eq!(read_strings("gene_id"), ["G0", "G0", "G1"]);
        assert_eq!(read_strings("gene_name"), ["Gene0", "Gene0", "Gene1"]);
        assert_eq!(read_strings("genome"), ["GRCh38", "GRCh38", "GRCh38"]);
        assert_eq!(
            read_strings("probe_region"),
            ["spliced", "unspliced", "spliced"]
        );
        assert_eq!(
            read_strings("feature_type"),
            [PROBE_SET_FEATURE_TYPE_NAME; 3]
        );
    }
}
