//! Martian stage MULTI_WRITE_PER_SAMPLE_MATRICES
//! Slice the raw and filtered matrices into per-sample matrices.

use crate::SampleMatrices;
use crate::types::AggregateBarcode;
use anyhow::{Context, Result};
use barcode::Barcode;
use cr_h5::{BarcodeWithGemGroup, CountMatrixFile, SubsetAttributes, write_matrix_subset};
use cr_types::{
    BarcodeMultiplexingType, CellLevel, CrMultiGraph, FilteredBarcodesCsv, SampleAssignment,
    SampleBarcodes, SampleBarcodesFile, SampleId,
};
use csv::{QuoteStyle, ReaderBuilder, Terminator, WriterBuilder};
use itertools::Itertools;
use martian::MartianFileType;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeRead;
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use metric::TxHashSet;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// The number of threads that each chunk reserves.
const NUM_THREADS: usize = 4;

/// The number of threads that compress the MEX files of each matrix. The raw and the filtered
/// matrix are written concurrently, so they share the threads of the reservation.
const MEX_THREADS_PER_MATRIX: usize = NUM_THREADS / 2;

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct MultiWritePerSampleMatricesStageInputs {
    pub matrix_h5: CountMatrixFile,
    pub raw_matrix_h5: CountMatrixFile,
    pub filtered_barcodes: FilteredBarcodesCsv,
    pub aggregate_barcodes: Option<CsvFile<AggregateBarcode>>,
    pub sample_barcodes: SampleBarcodesFile,
    pub sample_cell_barcodes: SampleBarcodesFile,
    pub multi_graph: JsonFile<CrMultiGraph>,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct MultiWritePerSampleMatricesStageOutputs {
    pub sample_matrices: Vec<SampleMatrices>,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct MultiWritePerSampleMatricesChunkInputs {
    pub sample: SampleId,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct MultiWritePerSampleMatricesChunkOutputs {
    pub matrices: SampleMatrices,
}

/// Martian stage MULTI_WRITE_PER_SAMPLE_MATRICES
pub struct MultiWritePerSampleMatrices;

#[make_mro(volatile = strict)]
impl MartianStage for MultiWritePerSampleMatrices {
    type StageInputs = MultiWritePerSampleMatricesStageInputs;
    type StageOutputs = MultiWritePerSampleMatricesStageOutputs;
    type ChunkInputs = MultiWritePerSampleMatricesChunkInputs;
    type ChunkOutputs = MultiWritePerSampleMatricesChunkOutputs;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        const GIB: f64 = 1024.0 * 1024.0 * 1024.0;
        // The matrices are streamed, so the memory is dominated by their barcodes and features,
        // and by the sets of the barcodes of a sample.
        let matrices_gib = args.raw_matrix_h5.estimate_mem_gib_without_counts()?
            + args.matrix_h5.estimate_mem_gib_without_counts()?;
        let subset_index_gib = (size_of::<Option<usize>>()
            * args.raw_matrix_h5.load_dimensions()?.num_barcodes)
            as f64
            / GIB;
        let sample_barcodes_lines = crate::io::count_lines(&args.sample_barcodes)?;
        let barcodes_gib = (2 * 120 * sample_barcodes_lines) as f64 / GIB;
        // Buffers of text awaiting compression, for each of the two matrices.
        let buffers_gib = 2.0;
        let mem_gib = (2.0 + 1.2 * (matrices_gib + subset_index_gib + barcodes_gib) + buffers_gib)
            .ceil() as isize;
        println!(
            "matrices_gib={matrices_gib:.2},subset_index_gib={subset_index_gib:.2},\
             barcodes_gib={barcodes_gib:.2},mem_gib={mem_gib}"
        );

        // Split into one sample per chunk.
        Ok(args
            .multi_graph
            .read()?
            .samples
            .into_iter()
            .map(|sample| {
                (
                    MultiWritePerSampleMatricesChunkInputs {
                        sample: sample.sample_id,
                    },
                    Resource::with_mem_gb(mem_gib).threads(NUM_THREADS as isize),
                )
            })
            .collect())
    }

    fn main(
        &self,
        args: Self::StageInputs,
        chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        let sample = chunk_args.sample;
        let assignment = SampleAssignment::from(sample.clone());
        let barcodes = read_sample_barcodes(&args.sample_barcodes, &assignment)?;
        let cell_barcodes = read_sample_barcodes(&args.sample_cell_barcodes, &assignment)?;

        let gem_groups: Vec<u16> = barcodes
            .iter()
            .map(|barcode| barcode.gem_group())
            .sorted()
            .dedup()
            .collect();
        let chemistry_description = args.matrix_h5.read_chemistry_description()?;
        let software_version = rover.pipelines_version();
        let attributes = SubsetAttributes {
            library_id: &sample,
            gem_groups: &gem_groups,
            chemistry_description: &chemistry_description,
            software_version: &software_version,
        };

        // The raw matrix has all barcodes of the sample. For RTL-type multiplexing, this includes
        // the barcodes that are not cells.
        let raw_matrix_h5: CountMatrixFile =
            rover.make_path(format!("{sample}_raw_feature_barcode_matrix"));
        let raw_matrix_mex: PathBuf =
            rover.make_path(format!("{sample}_raw_feature_barcode_matrix"));
        // The filtered matrix has the cells of the sample. It is already filtered for the target
        // panel in the case of targeted gene expression.
        let filtered_matrix_h5: CountMatrixFile =
            rover.make_path(format!("{sample}_filtered_feature_barcode_matrix"));
        let filtered_matrix_mex: PathBuf =
            rover.make_path(format!("{sample}_filtered_feature_barcode_matrix"));

        std::thread::scope(|scope| {
            let raw = scope.spawn(|| {
                write_matrix_subset(
                    &args.raw_matrix_h5,
                    |barcode| contains(&barcodes, barcode),
                    None,
                    &raw_matrix_h5,
                    &raw_matrix_mex,
                    &attributes,
                    MEX_THREADS_PER_MATRIX,
                )
            });
            let filtered = write_matrix_subset(
                &args.matrix_h5,
                |barcode| contains(&cell_barcodes, barcode),
                None,
                &filtered_matrix_h5,
                &filtered_matrix_mex,
                &attributes,
                MEX_THREADS_PER_MATRIX,
            );
            let raw = raw
                .join()
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            raw.and(filtered)
        })?;

        let cell_barcode_strings = barcode_strings(&cell_barcodes);
        let filtered_barcodes: FilteredBarcodesCsv =
            rover.make_path(format!("{sample}_filtered_barcodes"));
        filter_csv(
            &args.filtered_barcodes,
            &filtered_barcodes,
            &cell_barcode_strings,
            1,
            false,
        )?;

        let graph = args.multi_graph.read()?;
        let barcode_multiplexing_type = graph.barcode_multiplexing_type();
        let aggregate_barcodes = match &args.aggregate_barcodes {
            Some(aggregate_barcodes)
                if barcode_multiplexing_type
                    != Some(BarcodeMultiplexingType::CellLevel(CellLevel::CMO))
                    && barcode_multiplexing_type
                        != Some(BarcodeMultiplexingType::CellLevel(CellLevel::Hashtag)) =>
            {
                let sample_aggregate_barcodes: CsvFile<AggregateBarcode> =
                    rover.make_path(format!("{sample}_aggregate_barcodes"));
                filter_csv(
                    aggregate_barcodes,
                    &sample_aggregate_barcodes,
                    &barcode_strings(&barcodes),
                    0,
                    true,
                )?;
                Some(sample_aggregate_barcodes)
            }
            _ => None,
        };

        Ok(MultiWritePerSampleMatricesChunkOutputs {
            matrices: SampleMatrices {
                sample: assignment,
                filtered_matrix_h5,
                filtered_matrix_mex,
                raw_matrix_h5,
                raw_matrix_mex,
                filtered_barcodes,
                aggregate_barcodes,
            },
        })
    }

    fn join(
        &self,
        _args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        _rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        Ok(Self::StageOutputs {
            sample_matrices: chunk_outs.into_iter().map(|out| out.matrices).collect(),
        })
    }
}

/// Read the barcodes of one sample.
fn read_sample_barcodes(
    sample_barcodes: &SampleBarcodesFile,
    sample: &SampleAssignment,
) -> Result<TxHashSet<Barcode>> {
    Ok(SampleBarcodes::read_from_json(Some(sample_barcodes))?
        .into_barcodes(sample)
        .with_context(|| format!("{sample} not found in {}", sample_barcodes.display()))?
        .into_iter()
        .collect())
}

/// Return true if `barcode`, as it appears in a matrix, is in `barcodes`.
fn contains(barcodes: &TxHashSet<Barcode>, barcode: &BarcodeWithGemGroup) -> bool {
    barcodes.contains(&Barcode::from_bytes(barcode.as_bytes()).unwrap())
}

/// Return the barcodes in the form that they appear in a CSV file.
fn barcode_strings(barcodes: &TxHashSet<Barcode>) -> TxHashSet<String> {
    barcodes.iter().map(ToString::to_string).collect()
}

/// Write the rows of the CSV file `input` whose barcode is in `barcodes` to `output`.
/// `barcode_column`: the index of the column that has the barcode.
/// `has_header`: whether the first row is a header, which is written unconditionally.
fn filter_csv<F: MartianFileType>(
    input: &F,
    output: &F,
    barcodes: &TxHashSet<String>,
    barcode_column: usize,
    has_header: bool,
) -> Result<()> {
    let mut reader = ReaderBuilder::new()
        .has_headers(false)
        .flexible(true)
        .from_path(input)
        .with_context(|| input.as_ref().display().to_string())?;
    let mut writer = WriterBuilder::new()
        .terminator(Terminator::CRLF)
        .quote_style(QuoteStyle::Necessary)
        .flexible(true)
        .from_path(output)
        .with_context(|| output.as_ref().display().to_string())?;
    let mut records = reader.records();
    if has_header && let Some(header) = records.next() {
        writer.write_record(&header?)?;
    }
    for record in records {
        let record = record?;
        if barcodes.contains(&record[barcode_column]) {
            writer.write_record(&record)?;
        }
    }
    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use itertools::zip_eq;
    use std::collections::HashMap;
    use std::io::Read;
    use std::path::Path;

    const MATRIX: &str = "../cr_h5/test/h5/diff_test_fbm_a.h5";

    const MULTI_GRAPH: &str = r#"{
      "libraries": [
        {"physical_library_id": "GEX_LIB", "library_type": "Gene Expression"}
      ],
      "samples": [
        {"sample_id": "s1", "description": "", "fingerprints": ["Untagged"]},
        {"sample_id": "s2", "description": "", "fingerprints": ["Untagged"]}
      ]
    }"#;

    fn write_json(path: &Path, value: &impl Serialize) -> Result<()> {
        Ok(serde_json::to_writer(std::fs::File::create(path)?, value)?)
    }

    fn gunzip(path: &Path) -> Result<String> {
        let mut text = String::new();
        MultiGzDecoder::new(std::fs::File::open(path)?).read_to_string(&mut text)?;
        Ok(text)
    }

    fn barcodes_of(matrix: &CountMatrixFile) -> Result<Vec<String>> {
        Ok(matrix
            .read_barcodes()?
            .iter()
            .map(|barcode| barcode.as_str().to_string())
            .collect())
    }

    #[test]
    fn test_multi_write_per_sample_matrices() -> Result<()> {
        let matrix = CountMatrixFile::from_path(Path::new(MATRIX));
        let source = matrix.read()?;
        // The barcodes with counts, in the order that they are in the matrix.
        let all_barcodes: Vec<String> = source
            .counts()
            .map(|count| count.barcode.as_str().to_string())
            .dedup()
            .take(60)
            .collect();
        assert_eq!(all_barcodes.len(), 60);
        let s1: Vec<_> = all_barcodes.iter().step_by(2).cloned().collect();
        let s2: Vec<_> = all_barcodes.iter().skip(1).step_by(2).cloned().collect();
        // Half of the barcodes of each sample are cells.
        let s1_cells = s1[..s1.len() / 2].to_vec();
        let s2_cells = s2[..s2.len() / 2].to_vec();

        let dir = tempfile::tempdir()?;
        let path = |name: &str| dir.path().join(name);
        let sample_barcodes = path("sample_barcodes.json");
        write_json(&sample_barcodes, &HashMap::from([("s1", &s1), ("s2", &s2)]))?;
        let sample_cell_barcodes = path("sample_cell_barcodes.json");
        write_json(
            &sample_cell_barcodes,
            &HashMap::from([("s1", &s1_cells), ("s2", &s2_cells)]),
        )?;
        let multi_graph = path("multi_graph.json");
        std::fs::write(&multi_graph, MULTI_GRAPH)?;

        let cells: Vec<_> = s1_cells.iter().chain(&s2_cells).collect();
        let filtered_barcodes = path("filtered_barcodes.csv");
        let filtered_rows: String = cells
            .iter()
            .map(|barcode| format!("Gene Expression,{barcode}\n"))
            .collect();
        std::fs::write(&filtered_barcodes, filtered_rows)?;
        let aggregate_barcodes = path("aggregate_barcodes.csv");
        let aggregate_rows: String = std::iter::once("barcode,library_type\n".to_string())
            .chain(
                all_barcodes
                    .iter()
                    .map(|barcode| format!("{barcode},Gene Expression\n")),
            )
            .collect();
        std::fs::write(&aggregate_barcodes, aggregate_rows)?;

        let run_dir = path("run");
        std::fs::create_dir(&run_dir)?;
        let outs = MultiWritePerSampleMatrices.test_run(
            &run_dir,
            MultiWritePerSampleMatricesStageInputs {
                matrix_h5: matrix.clone(),
                raw_matrix_h5: matrix.clone(),
                filtered_barcodes: FilteredBarcodesCsv::from_path(&filtered_barcodes),
                aggregate_barcodes: Some(CsvFile::from_path(&aggregate_barcodes)),
                sample_barcodes: SampleBarcodesFile::from_path(&sample_barcodes),
                sample_cell_barcodes: SampleBarcodesFile::from_path(&sample_cell_barcodes),
                multi_graph: JsonFile::from_path(&multi_graph),
            },
        )?;

        // There is one set of matrices for each sample, in the order of the multi graph.
        let samples: Vec<_> = outs
            .sample_matrices
            .iter()
            .map(|m| m.sample.as_str())
            .collect();
        assert_eq!(samples, ["s1", "s2"]);

        for (matrices, (barcodes, cells)) in zip_eq(
            &outs.sample_matrices,
            zip_eq([&s1, &s2], [&s1_cells, &s2_cells]),
        ) {
            // Each matrix has the barcodes of the sample, in the order of the matrix.
            let in_order = |keep: &Vec<String>| -> Vec<String> {
                all_barcodes
                    .iter()
                    .filter(|bc| keep.contains(bc))
                    .cloned()
                    .collect()
            };
            assert_eq!(barcodes_of(&matrices.raw_matrix_h5)?, in_order(barcodes));
            assert_eq!(barcodes_of(&matrices.filtered_matrix_h5)?, in_order(cells));
            let filtered = matrices.filtered_matrix_h5.read()?;
            let expected_counts = source
                .counts()
                .filter(|count| cells.iter().any(|bc| bc == count.barcode.as_str()))
                .count();
            assert_eq!(filtered.counts().count(), expected_counts);
            assert!(expected_counts > 0);
            assert_eq!(
                matrices.filtered_matrix_h5.read_chemistry_description()?,
                matrix.read_chemistry_description()?
            );

            // The MEX directories have the same barcodes.
            let mex_barcodes = |dir: &Path| -> Result<Vec<String>> {
                Ok(gunzip(&dir.join("barcodes.tsv.gz"))?
                    .lines()
                    .map(str::to_string)
                    .collect())
            };
            assert_eq!(mex_barcodes(&matrices.raw_matrix_mex)?, in_order(barcodes));
            assert_eq!(
                mex_barcodes(&matrices.filtered_matrix_mex)?,
                in_order(cells)
            );
            assert_eq!(
                gunzip(&matrices.filtered_matrix_mex.join("matrix.mtx.gz"))?
                    .lines()
                    .count(),
                3 + expected_counts
            );

            // The CSV files have the rows of the sample.
            let expected_rows: String = cells
                .iter()
                .map(|bc| format!("Gene Expression,{bc}\r\n"))
                .collect();
            assert_eq!(
                std::fs::read_to_string(&matrices.filtered_barcodes)?,
                expected_rows
            );
            let aggregate = std::fs::read_to_string(matrices.aggregate_barcodes.as_ref().unwrap())?;
            let mut rows = aggregate.split("\r\n");
            assert_eq!(rows.next(), Some("barcode,library_type"));
            let aggregate_barcodes: Vec<String> = rows
                .filter(|row| !row.is_empty())
                .map(|row| row.split(',').next().unwrap().to_string())
                .collect();
            assert_eq!(aggregate_barcodes, in_order(barcodes));
        }
        Ok(())
    }

    #[test]
    fn test_filter_csv() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let input: CsvFile<()> = CsvFile::from_path(&dir.path().join("in.csv"));
        std::fs::write(&input, "barcode,name\nAAA-1,\"a, b\"\nCCC-1,c\nGGG-1,g\n")?;
        let output: CsvFile<()> = CsvFile::from_path(&dir.path().join("out.csv"));
        let barcodes: TxHashSet<String> =
            ["AAA-1", "GGG-1"].map(String::from).into_iter().collect();
        filter_csv(&input, &output, &barcodes, 0, true)?;
        assert_eq!(
            std::fs::read_to_string(&output)?,
            "barcode,name\r\nAAA-1,\"a, b\"\r\nGGG-1,g\r\n"
        );
        filter_csv(&input, &output, &barcodes, 0, false)?;
        assert_eq!(
            std::fs::read_to_string(&output)?,
            "AAA-1,\"a, b\"\r\nGGG-1,g\r\n"
        );
        Ok(())
    }
}
