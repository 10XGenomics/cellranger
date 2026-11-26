//! Martian stage STRUCTIFY_PER_SAMPLE_MATRICES
//! Put the per-sample matrices needed by the secondary analysis in a map keyed by sample.

use crate::{AggregateBarcode, SampleMatrices};
use anyhow::Result;
use cr_h5::CountMatrixFile;
use cr_types::{CrMultiGraph, FilteredBarcodesCsv};
use io::hard_link_martianfile;
use itertools::{Either, Itertools, zip_eq};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeRead;
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use metric::TxHashMap;
use serde::{Deserialize, Serialize};

/// The Martian stage inputs.
#[derive(Deserialize, MartianStruct)]
pub struct StructifyPerSampleMatricesStageInputs {
    sample_matrices: Option<Vec<SampleMatrices>>,
    multi_graph: Option<JsonFile<CrMultiGraph>>,
}

/// The matrices of one sample that the secondary analysis reads.
struct SampleAnalysisMatrices {
    filtered_matrix_h5: CountMatrixFile,
    filtered_barcodes: FilteredBarcodesCsv,
    aggregate_barcodes: Option<CsvFile<AggregateBarcode>>,
}

/// The Martian stage outputs, each a map keyed by sample.
///
/// Each field of the matrices is a separate map, instead of one map of structs. With
/// `volatile = strict`, the files of a `map<struct>` output were already deleted when the map
/// calls that read them (`split STAGE.output.field`, a file field of the structs) were running.
#[derive(Serialize, Deserialize, MartianStruct)]
pub struct StructifyPerSampleMatricesStageOutputs {
    sample: Option<TxHashMap<String, Option<String>>>,
    filtered_matrix_h5: Option<TxHashMap<String, Option<CountMatrixFile>>>,
    filtered_barcodes: Option<TxHashMap<String, Option<FilteredBarcodesCsv>>>,
    aggregate_barcodes: Option<TxHashMap<String, Option<CsvFile<AggregateBarcode>>>>,
}

/// Martian stage STRUCTIFY_PER_SAMPLE_MATRICES
pub struct StructifyPerSampleMatrices;

#[make_mro(volatile = strict)]
impl MartianMain for StructifyPerSampleMatrices {
    type StageInputs = StructifyPerSampleMatricesStageInputs;
    type StageOutputs = StructifyPerSampleMatricesStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let Some(multi_graph) = args.multi_graph else {
            return Ok(StructifyPerSampleMatricesStageOutputs {
                sample: None,
                filtered_matrix_h5: None,
                filtered_barcodes: None,
                aggregate_barcodes: None,
            });
        };
        let sample_ids = multi_graph
            .read()?
            .samples
            .into_iter()
            .map(|sample| sample.sample_id)
            .collect();
        let analysis_matrices = map_by_sample(
            sample_ids,
            args.sample_matrices,
            |matrices| matrices.sample.as_str(),
            |matrices| SampleAnalysisMatrices::hardlink(matrices, &rover),
        )?;
        Ok(StructifyPerSampleMatricesStageOutputs::new(
            analysis_matrices,
        ))
    }
}

impl StructifyPerSampleMatricesStageOutputs {
    /// Split the matrices of each sample into one map per field.
    fn new(analysis_matrices: TxHashMap<String, Option<SampleAnalysisMatrices>>) -> Self {
        let (sample, filtered_matrix_h5, filtered_barcodes, aggregate_barcodes): (
            TxHashMap<_, _>,
            TxHashMap<_, _>,
            TxHashMap<_, _>,
            TxHashMap<_, _>,
        ) = analysis_matrices
            .into_iter()
            .map(|(id, matrices)| match matrices {
                Some(m) => (
                    (id.clone(), Some(id.clone())),
                    (id.clone(), Some(m.filtered_matrix_h5)),
                    (id.clone(), Some(m.filtered_barcodes)),
                    (id, m.aggregate_barcodes),
                ),
                None => (
                    (id.clone(), None),
                    (id.clone(), None),
                    (id.clone(), None),
                    (id, None),
                ),
            })
            .multiunzip();
        Self {
            sample: Some(sample),
            filtered_matrix_h5: Some(filtered_matrix_h5),
            filtered_barcodes: Some(filtered_barcodes),
            aggregate_barcodes: Some(aggregate_barcodes),
        }
    }
}

impl SampleAnalysisMatrices {
    /// Hard-link the matrices into the stage directory, so that Martian does not delete them.
    fn hardlink(matrices: SampleMatrices, rover: &MartianRover) -> Result<Self> {
        Ok(Self {
            filtered_matrix_h5: hard_link_martianfile(matrices.filtered_matrix_h5, rover)?,
            filtered_barcodes: hard_link_martianfile(matrices.filtered_barcodes, rover)?,
            aggregate_barcodes: matrices
                .aggregate_barcodes
                .map(|x| hard_link_martianfile(x, rover))
                .transpose()?,
        })
    }
}

/// Pair each sample ID with its converted item, in order. Every sample has a key, with a null
/// value when there are no items, so that a map call over the samples has the same keys either way.
fn map_by_sample<T, U>(
    sample_ids: Vec<String>,
    items: Option<Vec<T>>,
    sample_id: impl Fn(&T) -> &str,
    mut convert: impl FnMut(T) -> Result<U>,
) -> Result<TxHashMap<String, Option<U>>> {
    let num_samples = sample_ids.len();
    zip_eq(
        sample_ids,
        items.map_or_else(
            || Either::Left(std::iter::repeat_with(|| None).take(num_samples)),
            |xs| Either::Right(xs.into_iter().map(Some)),
        ),
    )
    .map(|(id, item)| {
        let item = item
            .map(|item| {
                assert_eq!(id, sample_id(&item));
                convert(item)
            })
            .transpose()?;
        Ok((id, item))
    })
    .try_collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ids(ids: &[&str]) -> Vec<String> {
        ids.iter().map(ToString::to_string).collect()
    }

    fn assert_keys<V>(map: Option<&TxHashMap<String, V>>) {
        let keys: Vec<_> = map.unwrap().keys().sorted().collect();
        assert_eq!(keys, ["a", "b"]);
    }

    #[test]
    fn test_map_by_sample() {
        let items = vec![("a".to_string(), 1), ("b".to_string(), 2)];
        let actual = map_by_sample(
            ids(&["a", "b"]),
            Some(items),
            |x| x.0.as_str(),
            |x| Ok(x.1 * 10),
        )
        .unwrap();
        let expected: TxHashMap<_, _> = [("a".to_string(), Some(10)), ("b".to_string(), Some(20))]
            .into_iter()
            .collect();
        assert_eq!(actual, expected);
    }

    #[test]
    fn test_outputs_have_one_map_per_field_with_the_same_keys() {
        let matrices = SampleAnalysisMatrices {
            filtered_matrix_h5: CountMatrixFile::from("a/filtered.h5"),
            filtered_barcodes: FilteredBarcodesCsv::from("a/barcodes.csv"),
            aggregate_barcodes: None,
        };
        let analysis_matrices: TxHashMap<_, _> =
            [("a".to_string(), Some(matrices)), ("b".to_string(), None)]
                .into_iter()
                .collect();
        let outs = StructifyPerSampleMatricesStageOutputs::new(analysis_matrices);
        let sample = outs.sample.unwrap();
        assert_eq!(sample["a"].as_deref(), Some("a"));
        assert_eq!(sample["b"], None);
        let filtered = outs.filtered_matrix_h5.unwrap();
        assert!(filtered["a"].is_some());
        assert!(filtered["b"].is_none());
        assert_keys(outs.filtered_barcodes.as_ref());
        assert_keys(outs.aggregate_barcodes.as_ref());
    }

    #[test]
    fn test_map_by_sample_without_items() {
        let items: Option<Vec<(String, i32)>> = None;
        let actual = map_by_sample(ids(&["a", "b"]), items, |x| x.0.as_str(), |x| Ok(x.1)).unwrap();
        let expected: TxHashMap<_, _> = [("a".to_string(), None), ("b".to_string(), None)]
            .into_iter()
            .collect();
        assert_eq!(actual, expected);
    }

    #[test]
    #[should_panic(expected = "assertion `left == right` failed")]
    fn test_map_by_sample_wrong_order() {
        let items = vec![("b".to_string(), 2), ("a".to_string(), 1)];
        let _ = map_by_sample(ids(&["a", "b"]), Some(items), |x| x.0.as_str(), |x| Ok(x.1));
    }
}
