//! Martian stage CALCULATE_MATRIX_METRICS
//! Calculate metrics of the on-target features from the filtered feature-barcode matrix.

use anyhow::Result;
use cr_h5::{BarcodeWithGemGroup, CountMatrix, CountMatrixFile, RawCount};
use cr_types::{
    FeatureReference, FeatureType, FilteredBarcodesCsv, FilteredBarcodesCsvRow, GenomeName,
    MetricsFile,
};
use itertools::{Itertools, zip_eq};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::LazyFileTypeIO;
use metric::{JsonReporter, TxHashMap, join_metric_name};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use stats::calculate_median_of_unsorted;
use std::iter::chain;

/// The Martian stage inputs.
#[derive(Clone, Deserialize, MartianStruct)]
pub struct CalculateMatrixMetricsStageInputs {
    /// Filtered feature-barcode matrix.
    pub filtered_matrix: CountMatrixFile,
    /// Filtered barcodes CSV, which lists the genomes of which each barcode is a cell.
    pub filtered_barcodes: FilteredBarcodesCsv,
}

/// The Martian stage outputs.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct CalculateMatrixMetricsStageOutputs {
    /// JSON summary of the on-target metrics.
    pub summary: MetricsFile,
}

/// Martian stage CALCULATE_MATRIX_METRICS
pub struct CalculateMatrixMetrics;

/// A bitmask of genomes, with one bit for each genome in sorted order.
type GenomeMask = u8;

/// A choice of features for which metrics are calculated, either all genomes or one genome.
#[derive(Debug)]
struct FeatureSelection {
    /// The genome to which the selection is restricted, or `None` for all genomes.
    genome: Option<GenomeName>,
    /// The bit of the genome in the cell genome masks, or `None` for all genomes.
    cell_bit: Option<GenomeMask>,
    /// Whether each feature is an on-target feature of this selection.
    on_target: Vec<bool>,
    /// Whether each feature is an on-target gene expression feature of this selection.
    on_target_gene: Vec<bool>,
}

impl FeatureSelection {
    /// Return whether the barcode is a cell of the genome of this selection.
    fn is_cell(&self, cell_genome_masks: &[GenomeMask], barcode_idx: usize) -> bool {
        self.cell_bit
            .is_none_or(|bit| cell_genome_masks[barcode_idx] & bit != 0)
    }
}

/// Counts accumulated for one feature selection.
struct SelectionCounts {
    /// The number of UMIs of the on-target features in each barcode.
    umis_per_barcode: Vec<u64>,
    /// The number of on-target features detected in each barcode.
    genes_per_barcode: Vec<u32>,
    /// Whether each on-target gene was detected in a cell of the genome of the selection.
    detected: Vec<bool>,
}

impl SelectionCounts {
    /// Add the count of one feature in one barcode to the selection.
    fn add(
        &mut self,
        selection: &FeatureSelection,
        cell_genome_masks: &[GenomeMask],
        raw_count: &RawCount,
    ) {
        let RawCount {
            count,
            barcode_idx,
            feature_idx,
        } = *raw_count;
        if selection.on_target[feature_idx] {
            self.umis_per_barcode[barcode_idx] += u64::try_from(count).unwrap();
            self.genes_per_barcode[barcode_idx] += 1;
        }
        if selection.on_target_gene[feature_idx]
            && selection.is_cell(cell_genome_masks, barcode_idx)
        {
            self.detected[feature_idx] = true;
        }
    }

    /// Return the metrics of the on-target features of one feature selection.
    fn to_metrics(
        &self,
        selection: &FeatureSelection,
    ) -> impl Iterator<Item = (String, Value)> + use<> {
        let prefix = selection.genome.as_deref();
        let num_genes_detected = self.detected.iter().filter(|&&x| x).count();
        chain(
            selection.genome.is_none().then(|| {
                (
                    "num_genes_on_target".to_string(),
                    Value::from(selection.on_target_gene.iter().filter(|&&x| x).count()),
                )
            }),
            [
                (
                    join_metric_name(prefix, "median_umis_per_cell_on_target"),
                    median(self.umis_per_barcode.iter().map(|&x| x as f64)),
                ),
                (
                    join_metric_name(prefix, "median_genes_per_cell_on_target"),
                    median(self.genes_per_barcode.iter().map(|&x| x as f64)),
                ),
                (
                    join_metric_name(prefix, "num_genes_detected_on_target"),
                    Value::from(num_genes_detected),
                ),
            ],
        )
    }
}

/// Return the distinct genomes of the features in sorted order.
fn get_genomes(feature_reference: &FeatureReference) -> Vec<&GenomeName> {
    feature_reference
        .feature_defs
        .iter()
        .map(|feature_def| &feature_def.genome)
        .filter(|genome| !genome.is_empty())
        .sorted()
        .dedup()
        .collect()
}

/// Return the feature selection of all genomes, followed by one for each genome when there are
/// at least two genomes.
fn make_selections(feature_reference: &FeatureReference) -> Vec<FeatureSelection> {
    let target_set = feature_reference.target_set.as_ref().unwrap();
    let genomes = get_genomes(feature_reference);
    assert!(
        genomes.len() <= GenomeMask::BITS as usize,
        "At most {} genomes are supported, found {}.",
        GenomeMask::BITS,
        genomes.len()
    );
    let genome_choices: Vec<Option<&GenomeName>> = if genomes.len() < 2 {
        vec![None]
    } else {
        [None]
            .into_iter()
            .chain(genomes.iter().copied().map(Some))
            .collect()
    };
    genome_choices
        .into_iter()
        .map(|genome| {
            let on_target: Vec<bool> = feature_reference
                .feature_defs
                .iter()
                .map(|feature_def| {
                    target_set.is_on_target(u32::try_from(feature_def.index).unwrap())
                        && genome.is_none_or(|genome| &feature_def.genome == genome)
                })
                .collect();
            let on_target_gene = zip_eq(&on_target, &feature_reference.feature_defs)
                .map(|(&on_target, feature_def)| {
                    on_target && feature_def.feature_type == FeatureType::Gene
                })
                .collect();
            FeatureSelection {
                genome: genome.cloned(),
                cell_bit: genome
                    .map(|genome| 1 << genomes.iter().position(|&g| g == genome).unwrap()),
                on_target,
                on_target_gene,
            }
        })
        .collect()
}

/// Return the genomes of which each barcode is a cell, as a bitmask in the order of the genomes.
/// `barcodes` are the barcodes of the matrix. A barcode may be a cell of more than one genome.
fn read_cell_genome_masks<'a>(
    filtered_barcodes: &FilteredBarcodesCsv,
    genomes: &[&GenomeName],
    barcodes: impl IntoIterator<Item = &'a str>,
) -> Result<Vec<GenomeMask>> {
    let masks: TxHashMap<String, GenomeMask> = filtered_barcodes.lazy_reader()?.fold_ok(
        TxHashMap::default(),
        |mut masks, FilteredBarcodesCsvRow { genome, barcode }| {
            let index = genomes.iter().position(|&x| x == &genome).unwrap();
            *masks.entry(barcode.to_string()).or_default() |= 1 << index;
            masks
        },
    )?;
    Ok(barcodes
        .into_iter()
        .map(|barcode| masks.get(barcode).copied().unwrap_or_default())
        .collect())
}

/// Return the median of the values as a JSON value, or "NaN" when there are no values.
/// JSON has no NaN number, and serializing an f64 NaN would produce null.
fn median(values: impl IntoIterator<Item = f64>) -> Value {
    calculate_median_of_unsorted(values).map_or_else(|| Value::from("NaN"), Value::from)
}

/// Calculate the metrics of the on-target features for each feature selection.
/// `cell_genome_masks` has a bitmask of genomes for each barcode when there is more than one
/// genome, and is otherwise unused.
fn calculate_metrics(
    selections: &[FeatureSelection],
    num_barcodes: usize,
    cell_genome_masks: &[GenomeMask],
    raw_counts: impl IntoIterator<Item = Result<RawCount>>,
) -> Result<JsonReporter> {
    let num_features = selections
        .iter()
        .map(|x| x.on_target.len())
        .all_equal_value()
        .unwrap();
    let selection_counts: Vec<_> = selections
        .iter()
        .map(|_| SelectionCounts {
            umis_per_barcode: vec![0; num_barcodes],
            genes_per_barcode: vec![0; num_barcodes],
            detected: vec![false; num_features],
        })
        .collect();
    let selection_counts =
        raw_counts
            .into_iter()
            .fold_ok(selection_counts, |mut selection_counts, raw_count| {
                for (selection, counts) in zip_eq(selections, &mut selection_counts) {
                    counts.add(selection, cell_genome_masks, &raw_count);
                }
                selection_counts
            })?;
    Ok(zip_eq(selections, selection_counts)
        .flat_map(|(selection, counts)| counts.to_metrics(selection))
        .collect())
}

#[make_mro(mem_gb = 2, volatile = strict)]
impl MartianMain for CalculateMatrixMetrics {
    type StageInputs = CalculateMatrixMetricsStageInputs;
    type StageOutputs = CalculateMatrixMetricsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let matrix = args.filtered_matrix.read_streaming_async()?;
        let selections = make_selections(matrix.feature_reference());
        let cell_genome_masks = if selections.len() >= 2 {
            read_cell_genome_masks(
                &args.filtered_barcodes,
                &get_genomes(matrix.feature_reference()),
                matrix.barcodes().iter().map(BarcodeWithGemGroup::as_str),
            )?
        } else {
            Vec::new()
        };
        let metrics = calculate_metrics(
            &selections,
            matrix.num_barcodes(),
            &cell_genome_masks,
            matrix.raw_counts()?,
        )?;
        Ok(CalculateMatrixMetricsStageOutputs {
            summary: MetricsFile::from_reporter(&rover, "summary", &metrics)?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use barcode::Barcode;
    use martian_filetypes::LazyWrite;
    use serde_json::json;

    fn selection(
        genome: Option<(&str, GenomeMask)>,
        on_target: &[bool],
        on_target_gene: &[bool],
    ) -> FeatureSelection {
        FeatureSelection {
            genome: genome.map(|(genome, _)| GenomeName::from(genome)),
            cell_bit: genome.map(|(_, bit)| bit),
            on_target: on_target.to_vec(),
            on_target_gene: on_target_gene.to_vec(),
        }
    }

    fn counts(entries: &[(usize, usize, i32)]) -> Vec<Result<RawCount>> {
        entries
            .iter()
            .map(|&(barcode_idx, feature_idx, count)| {
                Ok(RawCount {
                    count,
                    barcode_idx,
                    feature_idx,
                })
            })
            .collect()
    }

    #[test]
    fn test_calculate_metrics_single_genome() {
        // Feature 2 is off target. Barcode 2 has no counts.
        let selections = [selection(None, &[true, true, false], &[true, true, false])];
        let metrics = calculate_metrics(
            &selections,
            3,
            &[],
            counts(&[(0, 0, 2), (0, 1, 1), (0, 2, 5), (1, 0, 3)]),
        )
        .unwrap();
        assert_eq!(
            metrics.get("median_umis_per_cell_on_target"),
            Some(&json!(3.0))
        );
        assert_eq!(
            metrics.get("median_genes_per_cell_on_target"),
            Some(&json!(1.0))
        );
        assert_eq!(metrics.get("num_genes_detected_on_target"), Some(&json!(2)));
        assert_eq!(metrics.get("num_genes_on_target"), Some(&json!(2)));
    }

    #[test]
    fn test_calculate_metrics_counts_all_barcodes() {
        let selections = [selection(None, &[true], &[true])];
        let metrics = calculate_metrics(
            &selections,
            4,
            &[],
            counts(&[(0, 0, 1), (1, 0, 2), (2, 0, 3), (3, 0, 4)]),
        )
        .unwrap();
        assert_eq!(
            metrics.get("median_umis_per_cell_on_target"),
            Some(&json!(2.5))
        );
        assert_eq!(
            metrics.get("median_genes_per_cell_on_target"),
            Some(&json!(1.0))
        );
    }

    #[test]
    fn test_calculate_metrics_no_barcodes() {
        let selections = [selection(None, &[true], &[true])];
        let metrics = calculate_metrics(&selections, 0, &[], counts(&[])).unwrap();
        assert_eq!(
            metrics.get("median_umis_per_cell_on_target"),
            Some(&json!("NaN"))
        );
        assert_eq!(
            metrics.get("median_genes_per_cell_on_target"),
            Some(&json!("NaN"))
        );
        assert_eq!(metrics.get("num_genes_detected_on_target"), Some(&json!(0)));
        assert_eq!(metrics.get("num_genes_on_target"), Some(&json!(1)));
    }

    #[test]
    fn test_calculate_metrics_two_genomes() {
        // Features 0 and 1 are of genome A and features 2 and 3 are of genome B.
        let selections = [
            selection(None, &[true; 4], &[true; 4]),
            selection(
                Some(("A", 1)),
                &[true, true, false, false],
                &[true, true, false, false],
            ),
            selection(
                Some(("B", 2)),
                &[false, false, true, true],
                &[false, false, true, true],
            ),
        ];
        // Barcode 0 is a cell of A, barcode 1 of B, and barcode 2 of both.
        let masks = [1, 2, 3];
        let metrics = calculate_metrics(
            &selections,
            3,
            &masks,
            counts(&[
                (0, 0, 4),
                (0, 2, 1),
                (1, 1, 2),
                (1, 3, 7),
                (2, 0, 1),
                (2, 3, 1),
            ]),
        )
        .unwrap();
        // All genomes: every gene has a count in some cell.
        assert_eq!(metrics.get("num_genes_detected_on_target"), Some(&json!(4)));
        assert_eq!(metrics.get("num_genes_on_target"), Some(&json!(4)));
        // Genome A: gene 0 is detected in the cells 0 and 2; gene 1 only in the cell 1 of B.
        assert_eq!(
            metrics.get("A_num_genes_detected_on_target"),
            Some(&json!(1))
        );
        // Genome B: gene 3 is detected in the cells 1 and 2; gene 2 only in the cell 0 of A.
        assert_eq!(
            metrics.get("B_num_genes_detected_on_target"),
            Some(&json!(1))
        );
        // The medians are over all barcodes of the on-target features of the genome.
        assert_eq!(
            metrics.get("A_median_umis_per_cell_on_target"),
            Some(&json!(2.0))
        );
        assert_eq!(
            metrics.get("B_median_umis_per_cell_on_target"),
            Some(&json!(1.0))
        );
        assert_eq!(
            metrics.get("A_median_genes_per_cell_on_target"),
            Some(&json!(1.0))
        );
        assert_eq!(metrics.get("B_num_genes_on_target"), None);
    }

    #[test]
    fn test_read_cell_genome_masks() {
        let dir = tempfile::tempdir().unwrap();
        let csv: FilteredBarcodesCsv = dir.path().join("filtered_barcodes.csv").into();
        {
            let mut writer = csv.lazy_writer().unwrap();
            for (genome, barcode) in [
                ("A", "AAAC-1"),
                ("B", "AAAC-1"),
                ("B", "AAAG-1"),
                ("C", "AAAT-1"),
                ("A", "AACC-1"),
            ] {
                writer
                    .write_item(&FilteredBarcodesCsvRow {
                        genome: genome.into(),
                        barcode: Barcode::from(barcode),
                    })
                    .unwrap();
            }
        }
        let masks = read_cell_genome_masks(
            &csv,
            &[&"A".into(), &"B".into(), &"C".into()],
            ["AAAC-1", "AAAG-1", "AAAT-1", "AACC-1", "TTTT-1"],
        )
        .unwrap();
        assert_eq!(masks, [3, 2, 4, 1, 0]);
    }
}
