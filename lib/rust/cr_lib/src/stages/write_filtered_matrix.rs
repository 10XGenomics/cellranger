//! Martian stage WRITE_FILTERED_MATRIX
//! Write the cell-associated barcodes of the raw matrix as the filtered matrix.
//!
//! For a spatial assay, the filtered matrix is normalized by the control features in
//! `FILTER_BARCODES`, so this stage passes that matrix through instead: it hard-links
//! `precomputed_matrix_h5` and `precomputed_matrix_mex` to its outputs and writes nothing.

use anyhow::{Result, ensure};
use barcode::Barcode;
use cr_h5::{BarcodeWithGemGroup, CountMatrixFile, SubsetAttributes, write_matrix_subset};
use cr_types::{FeatureReference, FeatureType, FilteredBarcodesCsv, read_filtered_barcodes_set};
use io::{hard_link_file, hard_link_recursive};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use metric::TxHashSet;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// The number of threads that the stage reserves.
const NUM_THREADS: usize = 8;

/// The number of threads that compress the MEX matrix. The other threads read the raw matrix and
/// write the HDF5 file.
const MEX_THREADS: usize = NUM_THREADS - 2;

/// GEM group recorded on the filtered matrix. The counter pipeline has one GEM group.
const GEM_GROUP: u16 = 1;

#[derive(Clone, Deserialize, MartianStruct)]
pub struct WriteFilteredMatrixStageInputs {
    /// The raw feature-barcode matrix.
    pub matrices_h5: CountMatrixFile,
    /// The cell-associated barcodes.
    pub filtered_barcodes: FilteredBarcodesCsv,
    /// The library ID that is recorded for each GEM group.
    pub sample_id: String,
    /// The filtered matrix of a spatial assay, which `FILTER_BARCODES` wrote after normalizing it.
    /// This stage passes it through to its output, and does not write a matrix, when it is given.
    pub precomputed_matrix_h5: Option<CountMatrixFile>,
    /// The MEX directory of the filtered matrix of a spatial assay, which this stage passes
    /// through to its output together with `precomputed_matrix_h5`.
    pub precomputed_matrix_mex: Option<PathBuf>,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct WriteFilteredMatrixStageOutputs {
    /// The filtered feature-barcode matrix.
    pub filtered_matrices_h5: CountMatrixFile,
    /// The filtered feature-barcode matrix in MEX format.
    pub filtered_matrices_mex: PathBuf,
}

/// Martian stage WRITE_FILTERED_MATRIX. Write the filtered matrix of a non-spatial assay by
/// streaming the raw matrix, and pass through the filtered matrix of a spatial assay.
pub struct WriteFilteredMatrix;

#[make_mro(volatile = strict)]
impl MartianStage for WriteFilteredMatrix {
    type StageInputs = WriteFilteredMatrixStageInputs;
    type StageOutputs = WriteFilteredMatrixStageOutputs;
    type ChunkInputs = MartianVoid;
    type ChunkOutputs = MartianVoid;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        const GIB: f64 = 1024.0 * 1024.0 * 1024.0;
        // The raw matrix is streamed, so the memory is dominated by its barcodes and features,
        // the index of each barcode in the filtered matrix, and the cell barcodes.
        let raw_gib = args.matrices_h5.estimate_mem_gib_without_counts()?;
        let subset_index_gib =
            (size_of::<Option<usize>>() * args.matrices_h5.load_dimensions()?.num_barcodes) as f64
                / GIB;
        let cell_lines = crate::io::count_lines(&args.filtered_barcodes)?;
        let cells_gib = (2 * 120 * cell_lines) as f64 / GIB;
        // Buffers of text awaiting compression.
        let buffers_gib = 2.0;
        let mem_gib =
            (2.0 + 1.2 * (raw_gib + subset_index_gib + cells_gib) + buffers_gib).ceil() as isize;
        println!(
            "raw_gib={raw_gib:.2},subset_index_gib={subset_index_gib:.2},\
             cells_gib={cells_gib:.2},mem_gib={mem_gib}"
        );
        Ok(StageDef::with_join_resource(
            Resource::with_mem_gb(mem_gib).threads(NUM_THREADS as isize),
        ))
    }

    fn main(
        &self,
        _args: Self::StageInputs,
        _chunk_args: Self::ChunkInputs,
        _rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        unreachable!("WRITE_FILTERED_MATRIX does all work in join")
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        _chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        let filtered_matrices_h5: CountMatrixFile = rover.make_path("filtered_feature_bc_matrix");
        let filtered_matrices_mex: PathBuf = rover.make_path("filtered_feature_bc_matrix");
        if let (Some(h5), Some(mex)) = (&args.precomputed_matrix_h5, &args.precomputed_matrix_mex) {
            hard_link_file(h5.as_ref(), filtered_matrices_h5.as_ref())?;
            hard_link_recursive(mex, filtered_matrices_mex.clone())?;
            return Ok(Self::StageOutputs {
                filtered_matrices_h5,
                filtered_matrices_mex,
            });
        }

        let cells = read_filtered_barcodes_set(&args.filtered_barcodes)?;
        let keep_feature = on_target_features(&args.matrices_h5.read_feature_reference()?)?;
        let chemistry_description = args.matrices_h5.read_chemistry_description()?;
        let software_version = rover.pipelines_version();

        write_matrix_subset(
            &args.matrices_h5,
            |barcode| contains(&cells, barcode),
            keep_feature.as_deref(),
            &filtered_matrices_h5,
            &filtered_matrices_mex,
            &SubsetAttributes {
                library_id: &args.sample_id,
                gem_groups: &[GEM_GROUP],
                chemistry_description: &chemistry_description,
                software_version: &software_version,
            },
            MEX_THREADS,
        )?;
        Ok(Self::StageOutputs {
            filtered_matrices_h5,
            filtered_matrices_mex,
        })
    }
}

/// Return whether `barcode`, as it appears in a matrix, is in `barcodes`.
fn contains(barcodes: &TxHashSet<Barcode>, barcode: &BarcodeWithGemGroup) -> bool {
    barcodes.contains(&Barcode::from_bytes(barcode.as_bytes()).unwrap())
}

/// Return the features to keep in the filtered matrix of a targeted assay: the on-target genes
/// and all of the features that are not genes. Return `None` when the assay is not targeted,
/// and all features are kept.
fn on_target_features(feature_ref: &FeatureReference) -> Result<Option<Vec<bool>>> {
    let Some(target_set) = &feature_ref.target_set else {
        return Ok(None);
    };
    let keep: Vec<bool> = feature_ref
        .feature_defs
        .iter()
        .enumerate()
        .map(|(i, feature_def)| {
            feature_def.feature_type != FeatureType::Gene
                || target_set.is_on_target(u32::try_from(i).unwrap())
        })
        .collect();
    // The filtered matrix lists the genes and then the other features, each in their original
    // order, which is the original order of the kept features only if the genes come first.
    let kept_are_not_genes = feature_ref
        .feature_defs
        .iter()
        .zip(&keep)
        .filter(|(_, keep)| **keep)
        .map(|(feature_def, _)| feature_def.feature_type != FeatureType::Gene);
    ensure!(
        kept_are_not_genes.is_sorted(),
        "The genes of the feature reference are not before the other features"
    );
    Ok(Some(keep))
}

#[cfg(test)]
mod tests {
    use super::*;
    use cr_h5::CountMatrix;
    use cr_types::{FeatureDef, TargetSet};
    use flate2::read::MultiGzDecoder;
    use itertools::Itertools;
    use martian::MartianFileType;
    use std::io::Read;
    use std::path::Path;

    const MATRIX: &str = "../cr_h5/test/h5/diff_test_fbm_a.h5";

    fn gunzip(path: &Path) -> Result<String> {
        let mut text = String::new();
        MultiGzDecoder::new(std::fs::File::open(path)?).read_to_string(&mut text)?;
        Ok(text)
    }

    fn feature_ref(types: &[FeatureType], target_genes: &[u32]) -> FeatureReference {
        FeatureReference {
            feature_defs: types
                .iter()
                .enumerate()
                .map(|(index, &feature_type)| FeatureDef {
                    index,
                    id: format!("f{index}"),
                    name: format!("f{index}"),
                    genome: "g".into(),
                    sequence: String::new(),
                    pattern: String::new(),
                    read: fastq_set::WhichRead::R1,
                    feature_type,
                    tags: std::collections::HashMap::default(),
                })
                .collect(),
            target_set: (!target_genes.is_empty()).then(|| {
                TargetSet::from_indices("targets", target_genes.iter().copied().collect())
            }),
            ..Default::default()
        }
    }

    #[test]
    fn test_on_target_features() -> Result<()> {
        use cr_types::FeatureBarcodeType::Antibody;
        let types = [
            FeatureType::Gene,
            FeatureType::Gene,
            FeatureType::Gene,
            FeatureType::Barcode(Antibody),
        ];
        // Without a target set every feature is kept.
        assert_eq!(on_target_features(&feature_ref(&types, &[]))?, None);
        // Genes that are not on target are dropped, and the other features are kept.
        assert_eq!(
            on_target_features(&feature_ref(&types, &[0, 2]))?,
            Some(vec![true, false, true, true])
        );
        // The genes must precede the other features.
        let misordered = [FeatureType::Barcode(Antibody), FeatureType::Gene];
        assert!(on_target_features(&feature_ref(&misordered, &[1])).is_err());
        Ok(())
    }

    #[test]
    fn test_write_filtered_matrix() -> Result<()> {
        let matrix = CountMatrixFile::from_path(Path::new(MATRIX));
        let source = matrix.read()?;
        // The barcodes with counts, in the order that they are in the matrix.
        let cells: Vec<String> = source
            .counts()
            .map(|count| count.barcode.as_str().to_string())
            .dedup()
            .step_by(3)
            .take(30)
            .collect();
        assert_eq!(cells.len(), 30);

        let dir = tempfile::tempdir()?;
        let filtered_barcodes = dir.path().join("filtered_barcodes.csv");
        let rows: String = cells
            .iter()
            .map(|barcode| format!("GRCh38,{barcode}\n"))
            .collect();
        std::fs::write(&filtered_barcodes, rows)?;
        let run_dir = dir.path().join("run");
        std::fs::create_dir(&run_dir)?;
        let outs = WriteFilteredMatrix.test_run(
            &run_dir,
            WriteFilteredMatrixStageInputs {
                matrices_h5: matrix.clone(),
                filtered_barcodes: FilteredBarcodesCsv::from_path(&filtered_barcodes),
                sample_id: "sample".to_string(),
                precomputed_matrix_h5: None,
                precomputed_matrix_mex: None,
            },
        )?;

        let filtered = outs.filtered_matrices_h5.read()?;
        let barcodes: Vec<_> = filtered
            .barcodes()
            .iter()
            .map(|barcode| barcode.as_str().to_string())
            .collect();
        assert_eq!(barcodes, cells);
        assert_eq!(filtered.num_features(), source.num_features());
        let expected_entries = source
            .counts()
            .filter(|count| cells.iter().any(|cell| cell == count.barcode.as_str()))
            .count();
        assert_eq!(filtered.counts().count(), expected_entries);
        assert_eq!(
            outs.filtered_matrices_h5.read_chemistry_description()?,
            matrix.read_chemistry_description()?
        );

        let mtx = gunzip(&outs.filtered_matrices_mex.join("matrix.mtx.gz"))?;
        assert_eq!(
            mtx.lines().nth(2).unwrap(),
            format!(
                "{} {} {expected_entries}",
                source.num_features(),
                cells.len()
            )
        );
        assert_eq!(
            gunzip(&outs.filtered_matrices_mex.join("barcodes.tsv.gz"))?
                .lines()
                .collect::<Vec<_>>(),
            cells
        );
        Ok(())
    }

    #[test]
    fn test_precomputed_matrix_is_linked() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let h5 = CountMatrixFile::from_path(Path::new(MATRIX));
        let filtered_barcodes = dir.path().join("filtered_barcodes.csv");
        std::fs::write(&filtered_barcodes, "")?;
        let mex = dir.path().join("mex");
        std::fs::create_dir(&mex)?;
        std::fs::write(mex.join("matrix.mtx.gz"), "matrix")?;
        let run_dir = dir.path().join("run");
        std::fs::create_dir(&run_dir)?;
        let outs = WriteFilteredMatrix.test_run(
            &run_dir,
            WriteFilteredMatrixStageInputs {
                matrices_h5: CountMatrixFile::from_path(Path::new(MATRIX)),
                // The barcodes are not read when the matrix is precomputed.
                filtered_barcodes: FilteredBarcodesCsv::from_path(&filtered_barcodes),
                sample_id: "sample".to_string(),
                precomputed_matrix_h5: Some(h5.clone()),
                precomputed_matrix_mex: Some(mex),
            },
        )?;
        assert_eq!(
            std::fs::read(&outs.filtered_matrices_h5)?,
            std::fs::read(&h5)?
        );
        assert_eq!(
            std::fs::read_to_string(outs.filtered_matrices_mex.join("matrix.mtx.gz"))?,
            "matrix"
        );
        Ok(())
    }
}
