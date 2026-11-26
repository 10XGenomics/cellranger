use anyhow::Result;
use barcode::BarcodeId;
use cr_h5::{BarcodeWithGemGroup, CountMatrix, CountMatrixStreaming};
use cr_types::FeatureType;
use itertools::{Itertools, process_results};
use metric::TxHashMap;
use std::borrow::Borrow;
use std::collections::HashMap;
use std::hash::Hash;
use std::ops::Range;

/// Extract the sample barcode from a full barcode sequence.
/// `barcode` may include a gem group, which is ignored.
/// Use the truncated prefix when the sample barcode is shorter than expected.
/// Occurs when two libraries use different sample barcode lengths for
/// untranslated non-cell barcodes of a sample barcode that is not specified in
/// the `[samples]` section of the multi config CSV, and so not translated to
/// its canonical counterpart.
pub(crate) fn extract_sample_barcode<'a>(
    barcode: &'a [u8],
    sample_barcode_range: &Range<usize>,
) -> &'a [u8] {
    let seq = barcode.split(|&x| x == b'-').next().unwrap();
    if let Some(sample_barcode) = seq.get(sample_barcode_range.clone()) {
        sample_barcode
    } else {
        &seq[sample_barcode_range.start..]
    }
}

/// Return the ID of this read-level multiplexing sequence.
pub fn map_multiplexing_seq_to_id<T: Borrow<[u8]> + Eq + Hash>(
    barcode: impl AsRef<[u8]>,
    seq_to_id_map: &TxHashMap<T, BarcodeId>,
    sample_barcode_range: &Range<usize>,
) -> BarcodeId {
    seq_to_id_map[extract_sample_barcode(barcode.as_ref(), sample_barcode_range)]
}

/// Return the valid barcodes for each read-level multiplexing identifier,
/// in matrix order.
///
/// The barcode strings are borrowed from the matrix and each per-identifier
/// list is allocated at its exact length, so the result costs one `&str` per
/// barcode. Matrices can hold over 10^8 barcodes, which makes an owned
/// `String` per barcode or geometric `Vec` growth slack a multi-GiB cost.
pub(crate) fn get_barcodes_per_multiplexing_identifier<'a, T: Borrow<[u8]> + Eq + Hash>(
    matrix: &'a CountMatrixStreaming,
    seq_to_id_map: &TxHashMap<T, BarcodeId>,
    sample_barcode_range: &Range<usize>,
) -> TxHashMap<BarcodeId, Vec<&'a str>> {
    let barcodes = matrix.barcodes();
    let multiplexing_id = |barcode: &BarcodeWithGemGroup| {
        map_multiplexing_seq_to_id(barcode, seq_to_id_map, sample_barcode_range)
    };

    // Count barcodes per identifier, recording identifiers in order of first
    // occurrence so the result's keys are inserted in that order.
    let mut first_seen_ids = Vec::new();
    let mut counts: TxHashMap<BarcodeId, usize> = TxHashMap::default();
    for barcode in barcodes {
        let count = counts
            .entry(multiplexing_id(barcode))
            .or_insert_with_key(|&id| {
                first_seen_ids.push(id);
                0
            });
        *count += 1;
    }

    let mut barcodes_per_id: TxHashMap<BarcodeId, Vec<&str>> = TxHashMap::default();
    for id in first_seen_ids {
        barcodes_per_id.insert(id, Vec::with_capacity(counts[&id]));
    }
    for barcode in barcodes {
        barcodes_per_id
            .get_mut(&multiplexing_id(barcode))
            .unwrap()
            .push(barcode.as_str());
    }
    barcodes_per_id
}

/// Return the number of UMIs for each read-level multiplexing identifier
/// for all feature types.
pub(crate) fn get_umi_per_multiplexing_identifier<T: Borrow<[u8]> + Eq + Hash>(
    matrix: &CountMatrixStreaming,
    seq_to_id_map: &TxHashMap<T, BarcodeId>,
    sample_barcode_range: &Range<usize>,
) -> Result<HashMap<FeatureType, TxHashMap<BarcodeId, i64>>> {
    process_results(matrix.counts()?, |counts| {
        counts
            .chunk_by(|x| (x.barcode, x.feature.feature_type))
            .into_iter()
            .map(|((barcode, feature_type), counts)| {
                (
                    (
                        feature_type,
                        map_multiplexing_seq_to_id(barcode, seq_to_id_map, sample_barcode_range),
                    ),
                    counts.map(|x| x.count as i64).sum(),
                )
            })
            .into_grouping_map()
            .sum()
            .into_iter()
            .map(|((feature_type, multiplexing_id), count)| {
                (feature_type, (multiplexing_id, count))
            })
            .into_grouping_map()
            .collect()
    })
}

/// Return the number of UMIs for each read-level multiplexing identifier
/// for the specified feature type.
pub(crate) fn get_umi_per_multiplexing_identifier_for_feature_type<T: Borrow<[u8]> + Eq + Hash>(
    matrix: &CountMatrixStreaming,
    seq_to_id_map: &TxHashMap<T, BarcodeId>,
    sample_barcode_range: &Range<usize>,
    feature_type: FeatureType,
) -> Result<TxHashMap<BarcodeId, i64>> {
    process_results(
        matrix.barcode_counts_for_feature_type(feature_type)?,
        |bc_counts| {
            bc_counts.fold(TxHashMap::default(), |mut acc, (barcode, count)| {
                let multiplexing_id =
                    map_multiplexing_seq_to_id(barcode, seq_to_id_map, sample_barcode_range);
                *acc.entry(multiplexing_id).or_default() += count;
                acc
            })
        },
    )
}
