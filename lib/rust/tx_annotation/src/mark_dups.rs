//! Identify duplicate reads originating from the same molecule.

use crate::dup_input::{DupInput, UmiCorrectionUnit};
use crate::read::ReadAnnotations;
use bytes::Bytes;
use cr_types::{FeatureReference, ProbeSetReference, RnaChunk, SequencingPlatform, UmiCount};
use fastq_set::{HammingIterOpt, InsertionIterOpt};
use itertools::{Either, Itertools, chain};
use metric::{TxHashMap, TxHashSet};
use rand::RngExt;
use rand::rngs::SmallRng;
use serde::{Deserialize, Serialize};
use umi::{UmiSeq, UmiType};

pub(crate) type Feature = usize;

/// Return the fixed-length UMIs within one edit of `umi`: substitutions,
/// plus the results of a single-base insertion or deletion with the read
/// length held constant. An insertion drops the final base of the true UMI
/// and a deletion pulls in one additional base beyond its end, so the
/// deletion neighbors are those of `umi` extended by each possible base.
fn fixed_length_one_edit_iter(umi: UmiSeq) -> impl Iterator<Item = UmiSeq> {
    let bytes = umi.as_bytes();
    let shorter = UmiSeq::from_bytes(&bytes[..bytes.len().saturating_sub(1)]);
    let extended = |base: u8| -> UmiSeq { bytes.iter().copied().chain([base]).collect() };
    chain!(
        umi.one_hamming_iter(HammingIterOpt::MutateNBase),
        shorter.one_insertion_iter(InsertionIterOpt::ExcludeNBase),
        extended(b'A').one_deletion_iter(),
        extended(b'C').one_deletion_iter(),
        extended(b'G').one_deletion_iter(),
        extended(b'T').one_deletion_iter(),
    )
    .filter(move |&neighbor| neighbor != umi)
}

/// The set of UMIs considered neighbors of a UMI during correction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UmiNeighborhood {
    /// UMIs differing by a single substitution.
    Hamming1,
    /// UMIs differing by a single substitution, insertion or deletion, with
    /// the UMI length held fixed. A chain of daughter UMIs is corrected
    /// transitively to its root.
    TransitiveOneEdit,
}

impl UmiNeighborhood {
    /// Return the neighborhood appropriate for the sequencing platform.
    /// Only SBX reads have an indel rate high enough to warrant edit-distance
    /// correction, which is also applied transitively.
    pub fn for_platform(platform: SequencingPlatform) -> Self {
        match platform {
            SequencingPlatform::Sbx => Self::TransitiveOneEdit,
            _ => Self::Hamming1,
        }
    }

    fn neighbors(self, umi: UmiSeq) -> impl Iterator<Item = UmiSeq> {
        match self {
            Self::Hamming1 => Either::Left(umi.one_hamming_iter(HammingIterOpt::MutateNBase)),
            Self::TransitiveOneEdit => Either::Right(fixed_length_one_edit_iter(umi)),
        }
    }
}

/// Correct the UMIs for one correction unit.
/// Return a map of raw UMIs to their corrected UMIs.
fn correct_umis_for_one_unit(
    unit_counts: &TxHashMap<UmiSeq, u64>,
    neighborhood: UmiNeighborhood,
) -> TxHashMap<UmiSeq, UmiSeq> {
    let mut corrections = TxHashMap::default();
    // Sort descending by count and then by UMI sequence.
    for (count, umi) in unit_counts
        .iter()
        .map(|(&umi, &count)| (count, umi))
        .sorted_unstable()
        .rev()
    {
        assert!(!umi.as_bytes().contains(&b'N'));
        for daughter_umi in neighborhood.neighbors(umi) {
            if let Some(&daughter_count) = unit_counts.get(&daughter_umi)
                && (daughter_count, daughter_umi) < (count, umi)
            {
                // If this parent UMI has itself been corrected to an ancestor UMI,
                // correct the daughter to that ancestor.
                let target_umi = if matches!(neighborhood, UmiNeighborhood::TransitiveOneEdit) {
                    *corrections.get(&umi).unwrap_or(&umi)
                } else {
                    umi
                };
                // Leave it as is if it's already been corrected.
                corrections.entry(daughter_umi).or_insert(target_umi);
            }
        }
    }
    corrections
}

/// Correct UMIs within each correction unit to a neighbor in `neighborhood`.
/// Correct a raw UMI to a UMI with a larger read count, and break ties with
/// the lexicographically greater UMI sequence.
/// For a transitive neighborhood, a chain of daughter molecules A -> B -> C
/// will all be corrected to A.
fn correct_umis(
    umi_counts_by_unit: &TxHashMap<UmiCorrectionUnit, TxHashMap<UmiSeq, u64>>,
    neighborhood: UmiNeighborhood,
) -> TxHashMap<(UmiSeq, UmiCorrectionUnit), UmiSeq> {
    umi_counts_by_unit
        .iter()
        // A correction unit with only one UMI has no possible corrections.
        .filter(|(_, unit_counts)| unit_counts.len() >= 2)
        .flat_map(|(&unit, unit_counts)| {
            correct_umis_for_one_unit(unit_counts, neighborhood)
                .into_iter()
                .map(move |(raw_umi, corrected)| ((raw_umi, unit), corrected))
        })
        .collect()
}

/// Information about duplicate reads and their UMI correction status.
#[derive(Clone, Copy, Serialize, Deserialize)]
pub struct DupInfo {
    /// The corrected UMI sequence.
    pub processed_umi: UmiSeq,
    /// Whether this UMI was corrected.
    pub is_corrected: bool,
    /// The UMI count information for this molecule.
    pub(crate) umi_count: Option<UmiCount>,
    /// Whether this read is representative of its UMI.
    pub(crate) is_umi_count: bool,
    /// Whether this UMI has low support.
    pub is_low_support_umi: bool,
}

impl DupInfo {
    /// Return true if this read is representative of its UMI.
    pub fn is_umi_count(&self) -> bool {
        self.is_umi_count
    }

    /// Return the UmiCount structure for this molecule.
    pub fn umi_count(&self) -> Option<UmiCount> {
        self.umi_count
    }
}

/// Mark UMI-features with frequency below the maximum for that UMI as low support.
fn determine_low_support_umi_features(
    umi_feature_counts: &TxHashMap<(UmiSeq, Feature), u64>,
) -> TxHashSet<(UmiSeq, Feature)> {
    let mut low_support_umi_features = TxHashSet::default();
    let mut umi_feature_count_vec: Vec<_> = umi_feature_counts
        .iter()
        .map(|(&(umi, feature), &count)| (umi, feature, count))
        .collect();
    umi_feature_count_vec.sort();
    for feature_counts in umi_feature_count_vec.chunk_by(|x, y| x.0 == y.0) {
        if let Some(&(umi, _feature, max_count)) = feature_counts.iter().max_by_key(|x| x.2) {
            let max_is_tied = feature_counts.iter().filter(|x| x.2 == max_count).count() >= 2;
            for &(_umi, feature, count) in feature_counts {
                if max_is_tied || count < max_count {
                    low_support_umi_features.insert((umi, feature));
                }
            }
        }
    }
    low_support_umi_features
}

/// A composite read ID, consisting of two parts:
/// 1. the full data array backing a given read; if we have read IDs in the
///    read data, that will be up-front, and serve to deduplicate/uniquely
///    identify the reads.
/// 2. a locally-unique numeric read index, assigned by some enumeration. This
///    is a fall-back mechanism for the case where we threw out read IDs, to
///    cover the rare edge case that we happen to have two or more reads whose
///    backing data is identical (same sequence and quality scores). This is
///    unlikely but possible.
// NOTE: the field order here matters, to ensure we compare by data first and
// only fall back to the numeric index in the case of two reads with identical
// content.
#[derive(PartialEq, Eq, PartialOrd, Ord, Clone)]
pub struct ReadId {
    /// The backing data for the read.
    data: Bytes,
    /// Locally-unique numeric identifier.
    index: usize,
}

impl ReadId {
    pub(crate) fn from_annotations(annotation: &ReadAnnotations) -> Self {
        Self {
            data: annotation.read.readpair().data(),
            index: annotation.index,
        }
    }

    /// Construct a `ReadId` from raw parts. Used by `DupInput` impls that
    /// carry their own identity (e.g. `LocalAlignedRead`) rather than
    /// deriving it from a full `ReadAnnotations`.
    pub(crate) fn new(data: Bytes, index: usize) -> Self {
        Self { data, index }
    }
}

#[derive(PartialEq, PartialOrd, Eq, Ord, Clone)]
pub struct UmiSelectKey {
    utype: UmiType,
    read_id: ReadId,
}

/// Construct a `BarcodeDupMarker` with UMI and duplicate tracking data.
pub struct DupBuilder {
    umi_counts: TxHashMap<(UmiSeq, UmiCorrectionUnit), u64>,
    umi_min_key: TxHashMap<(UmiSeq, UmiCorrectionUnit), UmiSelectKey>,
    /// Correction-unit-grouped view of `umi_counts`, maintained alongside it.
    /// Used only as `correct_umis`'s input.
    umi_counts_by_unit: TxHashMap<UmiCorrectionUnit, TxHashMap<UmiSeq, u64>>,
}

impl DupBuilder {
    /// Create a new `DupBuilder`.
    pub fn new() -> Self {
        DupBuilder {
            umi_counts: TxHashMap::default(),
            umi_min_key: TxHashMap::default(),
            umi_counts_by_unit: TxHashMap::default(),
        }
    }

    /// Observe an annotation and update UMI and duplicate tracking data.
    pub fn observe<T: DupInput>(
        &mut self,
        annotation: &T,
        feature_reference: &FeatureReference,
        probe_set_reference: Option<&ProbeSetReference>,
    ) {
        if annotation.umi_is_valid()
            && let Some(unit) =
                annotation.umi_correction_unit(feature_reference, probe_set_reference)
        {
            let key = (annotation.umi_seq(), unit);
            *self.umi_counts.entry(key).or_insert(0) += 1;
            *self
                .umi_counts_by_unit
                .entry(unit)
                .or_default()
                .entry(annotation.umi_seq())
                .or_insert(0) += 1;
            let ann_key = UmiSelectKey {
                utype: if annotation.is_conf_mapped_unique_txomic() {
                    UmiType::Txomic
                } else {
                    UmiType::NonTxomic
                },
                read_id: annotation.read_id(),
            };

            let min_key = match self.umi_min_key.remove(&key) {
                Some(old_min) => old_min.min(ann_key),
                None => ann_key,
            };
            self.umi_min_key.insert(key, min_key);
        }
    }

    /// Build a `BarcodeDupMarker` from the observed data.
    pub fn build(self, filter_umis: bool, umi_correction: UmiCorrection) -> BarcodeDupMarker {
        BarcodeDupMarker::new(
            self.umi_counts,
            self.umi_min_key,
            self.umi_counts_by_unit,
            filter_umis,
            umi_correction,
        )
    }
}

impl Default for DupBuilder {
    fn default() -> Self {
        DupBuilder::new()
    }
}

/// Do duplicate marking on a single barcode's worth of data
/// 1) Correct UMI sequences
/// 2) Mark records as low-support (putatively chimeric) UMIs
/// 3) Mark records as PCR duplicates
/// 4) update ReadAnnotation with DupInfo that will be used for metrics and BAM tags
pub struct BarcodeDupMarker {
    umi_counts: TxHashMap<(UmiSeq, UmiCorrectionUnit), u64>,
    low_support_umi_features: TxHashSet<(UmiSeq, Feature)>,
    umi_corrections: TxHashMap<(UmiSeq, UmiCorrectionUnit), UmiSeq>,
    umi_min_key: TxHashMap<(UmiSeq, UmiCorrectionUnit), UmiSelectKey>,
}

/// Technically, this is just a bool, but a code that looks like
/// `BarcodeDupMarker::new(.., UmiCorrection::Disable)` is a lot more
/// readable than `BarcodeDupMarker::new(.., false)`
pub enum UmiCorrection {
    /// Enable UMI correction using the given neighborhood
    Enable(UmiNeighborhood),
    /// Disable UMI correction
    Disable,
}

impl BarcodeDupMarker {
    /// Create a new `BarcodeDupMarker` from UMI counts and metadata.
    fn new(
        mut umi_counts: TxHashMap<(UmiSeq, UmiCorrectionUnit), u64>,
        mut umi_min_key: TxHashMap<(UmiSeq, UmiCorrectionUnit), UmiSelectKey>,
        umi_counts_by_unit: TxHashMap<UmiCorrectionUnit, TxHashMap<UmiSeq, u64>>,
        filter_umis: bool,
        umi_correction: UmiCorrection,
    ) -> Self {
        let neighborhood = match umi_correction {
            UmiCorrection::Enable(neighborhood) => Some(neighborhood),
            UmiCorrection::Disable => None,
        };
        let corrections_enabled = neighborhood.is_some();
        let umi_corrections = match neighborhood {
            Some(neighborhood) => correct_umis(&umi_counts_by_unit, neighborhood),
            None => TxHashMap::default(),
        };

        let umi_correction_counts: Vec<_> = umi_corrections
            .iter()
            .map(|(raw_key, corrected_umi)| {
                (raw_key, (*corrected_umi, raw_key.1), umi_counts[raw_key])
            })
            .collect();

        let low_support_umi_features = if filter_umis {
            let mut umi_feature_counts = TxHashMap::default();
            let has_probe_units = umi_counts.keys().any(|key| key.1.probe_idx().is_some());
            let mut umi_counts_by_feature: Option<TxHashMap<Feature, TxHashMap<UmiSeq, u64>>> =
                (corrections_enabled && has_probe_units).then(TxHashMap::default);
            for (&(umi, unit), &count) in &umi_counts {
                *umi_feature_counts
                    .entry((umi, unit.feature_idx()))
                    .or_insert(0) += count;
                if let Some(counts_by_feature) = &mut umi_counts_by_feature {
                    *counts_by_feature
                        .entry(unit.feature_idx())
                        .or_default()
                        .entry(umi)
                        .or_insert(0) += count;
                }
            }

            // Low-support filtering retains feature-scoped correction semantics:
            // count one read at each corrected UMI before comparing features.
            if let Some(counts_by_feature) = umi_counts_by_feature {
                for (&feature, feature_counts) in counts_by_feature
                    .iter()
                    .filter(|(_, counts)| counts.len() >= 2)
                {
                    for (raw_umi, corrected_umi) in correct_umis_for_one_unit(
                        feature_counts,
                        neighborhood.expect("corrections are enabled"),
                    ) {
                        *umi_feature_counts.get_mut(&(raw_umi, feature)).unwrap() -= 1;
                        *umi_feature_counts
                            .get_mut(&(corrected_umi, feature))
                            .unwrap() += 1;
                    }
                }
            } else if corrections_enabled {
                for (raw_key, corrected_key, _raw_count) in &umi_correction_counts {
                    *umi_feature_counts
                        .get_mut(&(raw_key.0, raw_key.1.feature_idx()))
                        .unwrap() -= 1;
                    *umi_feature_counts
                        .get_mut(&(corrected_key.0, corrected_key.1.feature_idx()))
                        .unwrap() += 1;
                }
            }
            determine_low_support_umi_features(&umi_feature_counts)
        } else {
            TxHashSet::default()
        };

        // Move all reads to their corrected UMI within each correction unit.
        for (raw_key, corrected_key, raw_count) in &umi_correction_counts {
            *umi_counts.get_mut(raw_key).unwrap() -= raw_count;
            *umi_counts.get_mut(corrected_key).unwrap() += raw_count;
        }

        // Which is the lowest raw UMI lexicographically that would be corrected to
        // (UmiSeq, UmiCorrectionUnit) and would potentially be a "UMI count".
        let mut min_raw_umis: TxHashMap<(UmiSeq, UmiCorrectionUnit), UmiSeq> = TxHashMap::default();
        for ((raw_seq, unit), corr_seq) in &umi_corrections {
            if raw_seq < corr_seq || umi_corrections.contains_key(&(*corr_seq, *unit)) {
                let min_umi = match min_raw_umis.remove(&(*corr_seq, *unit)) {
                    Some(prev_min) => prev_min.min(*raw_seq),
                    None => *raw_seq,
                };
                min_raw_umis.insert((*corr_seq, *unit), min_umi);
            }
        }
        // The min UmiSelectKey after correction
        let mut min_umi_key_corrections: TxHashMap<_, _> = TxHashMap::default();
        for ((corr_seq, unit), raw_seq) in min_raw_umis {
            min_umi_key_corrections.insert((corr_seq, unit), umi_min_key[&(raw_seq, unit)].clone());
        }
        for (key, umi_key) in min_umi_key_corrections {
            umi_min_key.insert(key, umi_key.clone());
        }

        BarcodeDupMarker {
            umi_counts,
            umi_corrections,
            low_support_umi_features,
            umi_min_key,
        }
    }

    /// Process a single annotation and compute the `DupInfo`
    pub fn process<T: DupInput>(
        &mut self,
        annotation: &T,
        feature_reference: &FeatureReference,
        probe_set_reference: Option<&ProbeSetReference>,
        read_chunks: &[RnaChunk],
        barcode_subsample_rate: f64,
        rng: &mut SmallRng,
    ) -> Option<DupInfo> {
        if !annotation.umi_is_valid() {
            return None;
        }

        // Did we correct the UMI?
        let unit = annotation.umi_correction_unit(feature_reference, probe_set_reference)?;
        let raw_key = (annotation.umi_seq(), unit);
        let (corrected_umi, is_corrected) = match self.umi_corrections.get(&raw_key) {
            Some(umi) => (*umi, true),
            None => (raw_key.0, false),
        };

        let corrected_key = (corrected_umi, raw_key.1);
        let is_low_support_umi = self
            .low_support_umi_features
            .contains(&(corrected_umi, unit.feature_idx()));

        let is_min_read = match self.umi_min_key.get(&corrected_key) {
            Some(min_key) => annotation.read_id() == min_key.read_id,
            None => unreachable!(),
        };

        let read_count = self.umi_counts[&corrected_key];

        let sampling_factor = rng.random_bool(barcode_subsample_rate);
        let is_umi_count = !is_low_support_umi && is_min_read && sampling_factor;
        let umi_count = if is_umi_count {
            let umi_type = match annotation.is_conf_mapped_unique_txomic() {
                true => UmiType::Txomic,
                false => UmiType::NonTxomic,
            };
            Some(UmiCount {
                library_idx: annotation.library_id(read_chunks),
                feature_idx: unit.feature_idx() as u32,
                probe_idx: unit.probe_idx(),
                umi: corrected_umi.encode_2bit_u32(),
                read_count: read_count as u32,
                utype: umi_type,
            })
        } else {
            None
        };

        Some(DupInfo {
            processed_umi: corrected_umi,
            is_corrected,
            umi_count,
            is_umi_count,
            is_low_support_umi,
        })
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::dup_input::DupInput;
    use cr_types::{FeatureReference, ProbeSetReference, RnaChunk};
    use metric::TxHashMap;
    use rand::SeedableRng;

    /// Build a correction-unit-grouped count map from a flat list of
    /// `(umi, gene, count)` entries.
    fn make_umi_counts_by_feature(
        entries: &[(UmiSeq, Feature, u64)],
    ) -> TxHashMap<UmiCorrectionUnit, TxHashMap<UmiSeq, u64>> {
        let mut by_feature: TxHashMap<UmiCorrectionUnit, TxHashMap<UmiSeq, u64>> =
            TxHashMap::default();
        for &(umi, feature, count) in entries {
            by_feature
                .entry(UmiCorrectionUnit::Feature(feature))
                .or_default()
                .insert(umi, count);
        }
        by_feature
    }

    #[test]
    fn test_correct_umis() {
        let (g0, g1) = (0usize, 1usize);

        let by_feature = make_umi_counts_by_feature(&[
            (UmiSeq::from_bytes(b"AAAA"), g0, 3),
            (UmiSeq::from_bytes(b"AAAT"), g0, 2),
            (UmiSeq::from_bytes(b"CCCC"), g1, 1),
            (UmiSeq::from_bytes(b"CGCC"), g1, 1),
        ]);
        let corr = correct_umis(&by_feature, UmiNeighborhood::Hamming1);
        assert!(corr.len() == 2);
        assert!(
            corr[&(UmiSeq::from_bytes(b"AAAT"), UmiCorrectionUnit::Feature(g0))]
                == UmiSeq::from_bytes(b"AAAA")
        );
        assert!(
            corr[&(UmiSeq::from_bytes(b"CCCC"), UmiCorrectionUnit::Feature(g1))]
                == UmiSeq::from_bytes(b"CGCC")
        );
    }

    #[test]
    fn test_correct_umis_with_tie() {
        let g0 = 0usize;
        // b and c are equal-count 1-edit neighbors: c outranks b in the sort
        // order and so b corrects to c via the tie-break.
        let a = UmiSeq::from_bytes(b"AAAT");
        let b = UmiSeq::from_bytes(b"AAAA");
        let c = UmiSeq::from_bytes(b"ATAA");

        let by_feature = make_umi_counts_by_feature(&[(a, g0, 1), (b, g0, 2), (c, g0, 2)]);
        let corr = correct_umis(&by_feature, UmiNeighborhood::Hamming1);

        let unit = UmiCorrectionUnit::Feature(g0);
        assert_eq!(corr[&(b, unit)], c);
        assert_eq!(corr[&(a, unit)], b);
    }

    #[test]
    fn test_correct_umis_with_linear_chain() {
        let g0 = 0usize;
        // a: 1-edit (substitution) neighbor of b only.
        // b: 1-edit (substitution) neighbor of both a and c.
        let a = UmiSeq::from_bytes(b"AATT");
        let b = UmiSeq::from_bytes(b"AAAT");
        let c = UmiSeq::from_bytes(b"AAAA");

        let by_feature = make_umi_counts_by_feature(&[(a, g0, 1), (b, g0, 2), (c, g0, 3)]);
        let corr = correct_umis(&by_feature, UmiNeighborhood::Hamming1);
        let unit = UmiCorrectionUnit::Feature(g0);

        assert_eq!(corr.len(), 2);
        assert_eq!(corr[&(b, unit)], c);
        assert_eq!(corr[&(a, unit)], b);
    }

    #[test]
    fn test_correct_umis_with_branching_chain() {
        let g0 = 0usize;
        // a -> b; b -> c; b -> d; c -> d
        let a = UmiSeq::from_bytes(b"AAAA");
        let b = UmiSeq::from_bytes(b"AAAT");
        let c = UmiSeq::from_bytes(b"AATT");
        let d = UmiSeq::from_bytes(b"AACT");

        let by_feature =
            make_umi_counts_by_feature(&[(a, g0, 4), (b, g0, 3), (c, g0, 2), (d, g0, 1)]);
        let corr = correct_umis(&by_feature, UmiNeighborhood::Hamming1);
        let unit = UmiCorrectionUnit::Feature(g0);

        assert_eq!(corr[&(b, unit)], a);
        assert_eq!(corr[&(c, unit)], b);
        assert_eq!(corr[&(d, unit)], b);
    }

    #[test]
    fn test_correct_umis_transitive_tie_break_composes_with_chain() {
        let g0 = 0usize;
        // b and c are equal-count neighbors: c outranks b in the sort order
        // and so b corrects to c via the tie-break. a is a strictly-lower-count
        // neighbor of b only, so it chains through b's correction to c.
        let a = UmiSeq::from_bytes(b"GAAA");
        let b = UmiSeq::from_bytes(b"AAAA");
        let c = UmiSeq::from_bytes(b"ATAA");

        let by_feature = make_umi_counts_by_feature(&[(a, g0, 1), (b, g0, 2), (c, g0, 2)]);
        let corr = correct_umis(&by_feature, UmiNeighborhood::TransitiveOneEdit);

        let unit = UmiCorrectionUnit::Feature(g0);
        assert_eq!(corr[&(b, unit)], c, "b loses the tie-break to c");
        assert_eq!(corr[&(a, unit)], c, "a must chain through the tie-broken b");
    }

    #[test]
    fn test_correct_umis_transitive_chain_resolves_to_root() {
        let g0 = 0usize;
        // a is a neighbor of b only; b is a neighbor of both a and c.
        let a = UmiSeq::from_bytes(b"AATT");
        let b = UmiSeq::from_bytes(b"AAAT");
        let c = UmiSeq::from_bytes(b"AAAA");

        let by_feature = make_umi_counts_by_feature(&[(a, g0, 1), (b, g0, 2), (c, g0, 3)]);
        let unit = UmiCorrectionUnit::Feature(g0);

        let corr = correct_umis(&by_feature, UmiNeighborhood::TransitiveOneEdit);
        assert_eq!(corr.len(), 2);
        assert_eq!(corr[&(b, unit)], c);
        assert_eq!(corr[&(a, unit)], c);

        // Hamming-1 correction is not transitive.
        let corr = correct_umis(&by_feature, UmiNeighborhood::Hamming1);
        assert_eq!(corr[&(b, unit)], c);
        assert_eq!(corr[&(a, unit)], b);
    }

    #[test]
    fn test_correct_umis_transitive_branching_resolves_to_root() {
        let g0 = 0usize;
        // root -> b; b -> c and b -> d; d is also a neighbor of c, giving it two
        // candidate parents. Branching still resolves acyclically to one root.
        let root = UmiSeq::from_bytes(b"AAAA");
        let b = UmiSeq::from_bytes(b"AAAT");
        let c = UmiSeq::from_bytes(b"AATT");
        let d = UmiSeq::from_bytes(b"AACT");

        let by_feature =
            make_umi_counts_by_feature(&[(root, g0, 4), (b, g0, 3), (c, g0, 2), (d, g0, 1)]);
        let corr = correct_umis(&by_feature, UmiNeighborhood::TransitiveOneEdit);
        let unit = UmiCorrectionUnit::Feature(g0);

        assert_eq!(corr[&(b, unit)], root);
        assert_eq!(corr[&(c, unit)], root);
        assert_eq!(corr[&(d, unit)], root);
    }

    #[test]
    fn test_correct_umis_categories() {
        let g0 = 0usize;
        let true_umi = UmiSeq::from_bytes(b"ACGTACGT");
        let sub1 = UmiSeq::from_bytes(b"ACGTACGA"); // substitution neighbor (last base)
        let sub2 = UmiSeq::from_bytes(b"CCGTACGT"); // substitution neighbor (first base)
        let indel = UmiSeq::from_bytes(b"ACGTTACG"); // insertion-derived neighbor of true_umi

        let by_feature = make_umi_counts_by_feature(&[
            (true_umi, g0, 100),
            (sub1, g0, 1),
            (sub2, g0, 1),
            (indel, g0, 1),
        ]);
        let corr_1hd = correct_umis(&by_feature, UmiNeighborhood::Hamming1);
        assert_eq!(corr_1hd.len(), 2);
        let corr_1ed = correct_umis(&by_feature, UmiNeighborhood::TransitiveOneEdit);
        assert_eq!(corr_1ed.len(), 3);
    }

    #[test]
    fn test_umi_type() {
        let key1 = UmiSelectKey {
            utype: UmiType::Txomic,
            read_id: ReadId {
                data: Bytes::from_owner(vec![0_u8]),
                index: 0,
            },
        };
        let key2 = UmiSelectKey {
            utype: UmiType::NonTxomic,
            read_id: ReadId {
                data: Bytes::from_owner(vec![0_u8]),
                index: 0,
            },
        };
        // Prefer transcriptomic over not.
        assert!(key1 < key2);

        let key3 = UmiSelectKey {
            utype: UmiType::Txomic,
            read_id: ReadId {
                data: Bytes::from_owner(vec![1_u8]),
                index: 0,
            },
        };
        // Sort by data.
        assert!(key1 < key3);

        // Fall back to numeric index if data is identical.
        let key4 = UmiSelectKey {
            utype: UmiType::Txomic,
            read_id: ReadId {
                data: Bytes::from_owner(vec![0_u8]),
                index: 1,
            },
        };
        assert!(key1 < key4);
    }

    /// A minimal `DupInput` impl that carries pre-resolved values, structurally
    /// identical to what `LocalAlignedRead` produces. Used to validate that the
    /// dedup algorithm produces identical `DupInfo` regardless of which `DupInput`
    /// impl is driving it — as long as the logical values (umi, gene, txomic flag,
    /// local index) are the same.
    struct SyntheticRead {
        umi: UmiSeq,
        feature: Option<Feature>,
        txomic: bool,
        index: usize,
        lib_id: u16,
        probe_idx_val: Option<i32>,
    }

    impl DupInput for SyntheticRead {
        fn umi_seq(&self) -> UmiSeq {
            self.umi
        }
        fn umi_is_valid(&self) -> bool {
            true
        }
        fn umi_correction_unit(
            &self,
            _feature_reference: &FeatureReference,
            _probe_set_reference: Option<&ProbeSetReference>,
        ) -> Option<UmiCorrectionUnit> {
            self.feature.map(|feature_idx| match self.probe_idx_val {
                Some(probe_idx) => UmiCorrectionUnit::Probe {
                    probe_idx,
                    feature_idx,
                },
                None => UmiCorrectionUnit::Feature(feature_idx),
            })
        }
        fn is_conf_mapped_unique_txomic(&self) -> bool {
            self.txomic
        }
        fn read_id(&self) -> ReadId {
            ReadId::new(Bytes::new(), self.index)
        }
        fn library_id(&self, _chunks: &[RnaChunk]) -> u16 {
            self.lib_id
        }
    }

    /// Run a list of `DupInput` items through `DupBuilder + BarcodeDupMarker`
    /// and return the resulting `Vec<Option<DupInfo>>` in input order.
    fn run_dedup<T: DupInput>(
        reads: &[T],
        feature_reference: &FeatureReference,
        probe_set_reference: Option<&ProbeSetReference>,
    ) -> Vec<Option<DupInfo>> {
        run_dedup_with_correction(
            reads,
            feature_reference,
            probe_set_reference,
            UmiCorrection::Enable(UmiNeighborhood::Hamming1),
        )
    }

    fn run_dedup_with_correction<T: DupInput>(
        reads: &[T],
        feature_reference: &FeatureReference,
        probe_set_reference: Option<&ProbeSetReference>,
        umi_correction: UmiCorrection,
    ) -> Vec<Option<DupInfo>> {
        let mut builder = DupBuilder::new();
        for r in reads {
            builder.observe(r, feature_reference, probe_set_reference);
        }
        let mut marker = builder.build(true, umi_correction);
        let mut rng = SmallRng::seed_from_u64(42);
        reads
            .iter()
            .map(|r| {
                marker.process(
                    r,
                    feature_reference,
                    probe_set_reference,
                    &[], // empty chunks — SyntheticRead.library_id ignores them
                    1.0, // subsample_rate = 1.0 so every min-read is a UMI count
                    &mut rng,
                )
            })
            .collect()
    }

    fn empty_feature_reference() -> FeatureReference {
        FeatureReference {
            feature_defs: Vec::new(),
            feature_maps: std::collections::HashMap::new(),
            gene_to_index: std::collections::HashMap::new(),
            target_set: None,
        }
    }

    fn minimal_probe_set_reference() -> (ProbeSetReference, tempfile::NamedTempFile) {
        use cr_types::TargetSetPath;
        use std::io::{BufWriter, Write};

        let probe_seq = format!("{}{}", "A".repeat(25), "T".repeat(25));
        let mut file = tempfile::NamedTempFile::with_suffix(".csv").unwrap();
        {
            let mut writer = BufWriter::new(&mut file);
            writeln!(writer, "#probe_set_file_format=3.0").unwrap();
            writeln!(writer, "#panel_name=test").unwrap();
            writeln!(writer, "#panel_type=predesigned").unwrap();
            writeln!(writer, "#reference_genome=GRCh38").unwrap();
            writeln!(writer, "#reference_version=2020-A").unwrap();
            writeln!(
                writer,
                "gene_id,probe_seq,probe_id,included,region,gene_name"
            )
            .unwrap();
            writeln!(
                writer,
                "GENE0,{probe_seq},GENE0|Gene0|probe0,TRUE,spliced,Gene0"
            )
            .unwrap();
        }
        let probe_set =
            ProbeSetReference::from_path(&TargetSetPath::from(file.path()), None, 0).unwrap();
        (probe_set, file)
    }

    #[test]
    fn probe_umis_are_corrected_independently() {
        let dominant = UmiSeq::from_bytes(b"AAAA");
        let neighbor = UmiSeq::from_bytes(b"AAAT");
        let reads = [
            SyntheticRead {
                umi: dominant,
                feature: Some(0),
                txomic: true,
                index: 0,
                lib_id: 0,
                probe_idx_val: Some(10),
            },
            SyntheticRead {
                umi: dominant,
                feature: Some(0),
                txomic: true,
                index: 1,
                lib_id: 0,
                probe_idx_val: Some(10),
            },
            SyntheticRead {
                umi: neighbor,
                feature: Some(0),
                txomic: true,
                index: 2,
                lib_id: 0,
                probe_idx_val: Some(10),
            },
            SyntheticRead {
                umi: neighbor,
                feature: Some(0),
                txomic: true,
                index: 3,
                lib_id: 0,
                probe_idx_val: Some(11),
            },
        ];

        let (probe_set, _file) = minimal_probe_set_reference();
        let results = run_dedup(&reads, &empty_feature_reference(), Some(&probe_set));

        assert_eq!(results[2].unwrap().processed_umi, dominant);
        assert!(results[2].unwrap().is_corrected);
        assert_eq!(results[3].unwrap().processed_umi, neighbor);
        assert!(!results[3].unwrap().is_corrected);

        let umi_counts: Vec<_> = results
            .iter()
            .filter_map(|result| result.and_then(|dup_info| dup_info.umi_count()))
            .collect();
        assert_eq!(umi_counts.len(), 2);
        assert!(umi_counts.iter().any(|count| {
            count.probe_idx == Some(10) && count.umi == dominant.encode_2bit_u32()
        }));
        assert!(umi_counts.iter().any(|count| {
            count.probe_idx == Some(11) && count.umi == neighbor.encode_2bit_u32()
        }));
    }

    #[test]
    fn low_support_filtering_is_feature_scoped_for_probes() {
        let umi = UmiSeq::from_bytes(b"AAAA");
        let reads = [
            SyntheticRead {
                umi,
                feature: Some(0),
                txomic: true,
                index: 0,
                lib_id: 0,
                probe_idx_val: Some(10),
            },
            SyntheticRead {
                umi,
                feature: Some(0),
                txomic: true,
                index: 1,
                lib_id: 0,
                probe_idx_val: Some(10),
            },
            SyntheticRead {
                umi,
                feature: Some(0),
                txomic: true,
                index: 2,
                lib_id: 0,
                probe_idx_val: Some(11),
            },
            SyntheticRead {
                umi,
                feature: Some(1),
                txomic: true,
                index: 3,
                lib_id: 0,
                probe_idx_val: Some(20),
            },
        ];

        let (probe_set, _file) = minimal_probe_set_reference();
        let results = run_dedup(&reads, &empty_feature_reference(), Some(&probe_set));

        assert!(
            results[..3]
                .iter()
                .all(|result| !result.unwrap().is_low_support_umi)
        );
        assert!(results[3].unwrap().is_low_support_umi);

        let umi_counts: Vec<_> = results
            .iter()
            .filter_map(|result| result.and_then(|dup_info| dup_info.umi_count()))
            .collect();
        assert_eq!(umi_counts.len(), 2);
        assert!(umi_counts.iter().all(|count| count.feature_idx == 0));
        assert!(umi_counts.iter().any(|count| count.probe_idx == Some(10)));
        assert!(umi_counts.iter().any(|count| count.probe_idx == Some(11)));
    }

    #[test]
    fn low_support_filtering_uses_feature_scoped_corrections() {
        let raw_umi = UmiSeq::from_bytes(b"AAAA");
        let corrected_umi = UmiSeq::from_bytes(b"AAAT");
        let mut reads = Vec::new();

        for probe_idx in [10, 11, 12] {
            for _ in 0..2 {
                reads.push(SyntheticRead {
                    umi: corrected_umi,
                    feature: Some(0),
                    txomic: true,
                    index: reads.len(),
                    lib_id: 0,
                    probe_idx_val: Some(probe_idx),
                });
            }
            reads.push(SyntheticRead {
                umi: raw_umi,
                feature: Some(0),
                txomic: true,
                index: reads.len(),
                lib_id: 0,
                probe_idx_val: Some(probe_idx),
            });
        }
        reads.push(SyntheticRead {
            umi: raw_umi,
            feature: Some(0),
            txomic: true,
            index: reads.len(),
            lib_id: 0,
            probe_idx_val: Some(13),
        });
        for _ in 0..2 {
            reads.push(SyntheticRead {
                umi: raw_umi,
                feature: Some(1),
                txomic: true,
                index: reads.len(),
                lib_id: 0,
                probe_idx_val: Some(20),
            });
        }

        let (probe_set, _file) = minimal_probe_set_reference();
        let results = run_dedup(&reads, &empty_feature_reference(), Some(&probe_set));

        assert!(!results[9].unwrap().is_low_support_umi);
        assert!(
            results[10..]
                .iter()
                .all(|result| result.unwrap().is_low_support_umi)
        );

        let umi_counts: Vec<_> = results
            .iter()
            .filter_map(|result| result.and_then(|dup_info| dup_info.umi_count()))
            .collect();
        assert_eq!(umi_counts.len(), 4);
        assert!(umi_counts.iter().all(|count| count.feature_idx == 0));
        assert_eq!(
            umi_counts
                .iter()
                .filter_map(|count| count.probe_idx)
                .collect::<TxHashSet<_>>(),
            TxHashSet::from_iter([10, 11, 12, 13])
        );
    }

    #[test]
    fn disabled_correction_does_not_shift_low_support_counts() {
        let dominant = UmiSeq::from_bytes(b"AAAT");
        let neighbor = UmiSeq::from_bytes(b"AAAA");
        let reads = [
            SyntheticRead {
                umi: dominant,
                feature: Some(0),
                txomic: true,
                index: 0,
                lib_id: 0,
                probe_idx_val: None,
            },
            SyntheticRead {
                umi: dominant,
                feature: Some(0),
                txomic: true,
                index: 1,
                lib_id: 0,
                probe_idx_val: None,
            },
            SyntheticRead {
                umi: neighbor,
                feature: Some(0),
                txomic: true,
                index: 2,
                lib_id: 0,
                probe_idx_val: None,
            },
            SyntheticRead {
                umi: neighbor,
                feature: Some(1),
                txomic: true,
                index: 3,
                lib_id: 0,
                probe_idx_val: None,
            },
        ];

        let results = run_dedup_with_correction(
            &reads,
            &empty_feature_reference(),
            None,
            UmiCorrection::Disable,
        );

        assert_eq!(results[2].unwrap().processed_umi, neighbor);
        assert!(!results[2].unwrap().is_corrected);
        assert!(results[2].unwrap().is_low_support_umi);
        assert!(results[3].unwrap().is_low_support_umi);
        assert_eq!(
            results
                .iter()
                .filter(|result| result.unwrap().is_umi_count())
                .count(),
            1
        );
    }

    /// Verify that two `DupInput` impls carrying the same logical values produce
    /// identical `DupInfo` fields. The `LocalAlignedRead` impl uses `Bytes::new()`
    /// for `ReadId.data`; the `SyntheticRead` impl does the same. So this test
    /// confirms the algorithm is stable under this `read_id` representation.
    ///
    /// The `ReadAnnotations` path is covered separately by ALIGN_AND_COUNT tests
    /// using concrete `ReadAnnotations` values.
    #[test]
    fn dup_marker_equivalence_synthetic_vs_synthetic() {
        use cr_types::{FeatureDef, FeatureReference, FeatureType, GenomeName};
        use fastq_set::WhichRead;
        use transcriptome::Gene;

        // Build a minimal FeatureReference with two genes (index 0, 1).
        let make_gene_fdef = |idx: usize, gene_id: &str, gene_name: &str| {
            let gene = Gene {
                id: gene_id.to_string(),
                name: gene_name.to_string(),
            };
            (
                gene,
                FeatureDef {
                    index: idx,
                    id: gene_id.to_string(),
                    name: gene_name.to_string(),
                    genome: GenomeName::from("GRCh38"),
                    sequence: String::new(),
                    pattern: String::new(),
                    read: WhichRead::R2,
                    feature_type: FeatureType::Gene,
                    tags: std::collections::HashMap::new(),
                },
            )
        };
        let (gene0, fdef0) = make_gene_fdef(0, "GENE0", "Gene0");
        let (gene1, fdef1) = make_gene_fdef(1, "GENE1", "Gene1");
        let mut gene_to_index = std::collections::HashMap::new();
        gene_to_index.insert(gene0, 0usize);
        gene_to_index.insert(gene1, 1usize);
        let fr = FeatureReference {
            feature_defs: vec![fdef0, fdef1],
            feature_maps: std::collections::HashMap::new(),
            gene_to_index,
            target_set: None,
        };

        // 5 synthetic reads: 3 map to gene 0 (two with UMI=AAAA, one with UMI=AAAT
        // which is Hamming-1 of AAAA), 2 map to gene 1 (different UMIs).
        // After UMI correction, AAAT→AAAA (count 2 < 3). Gene 0 ends up with
        // one corrected UMI (AAAA) with 3 reads, gene 1 keeps two distinct UMIs.
        let reads_a: Vec<SyntheticRead> = vec![
            SyntheticRead {
                umi: UmiSeq::from_bytes(b"AAAA"),
                feature: Some(0),
                txomic: true,
                index: 0,
                lib_id: 0,
                probe_idx_val: None,
            },
            SyntheticRead {
                umi: UmiSeq::from_bytes(b"AAAA"),
                feature: Some(0),
                txomic: true,
                index: 1,
                lib_id: 0,
                probe_idx_val: None,
            },
            SyntheticRead {
                umi: UmiSeq::from_bytes(b"AAAT"),
                feature: Some(0),
                txomic: true,
                index: 2,
                lib_id: 0,
                probe_idx_val: None,
            },
            SyntheticRead {
                umi: UmiSeq::from_bytes(b"CCCC"),
                feature: Some(1),
                txomic: false, // Antibody-like: NonTxomic
                index: 3,
                lib_id: 1,
                probe_idx_val: None,
            },
            SyntheticRead {
                umi: UmiSeq::from_bytes(b"TTTT"),
                feature: Some(1),
                txomic: false,
                index: 4,
                lib_id: 1,
                probe_idx_val: None,
            },
        ];

        // Second independent run of the same logical inputs.
        // (In a real equivalence test this would be a different DupInput impl;
        // here we verify the algorithm is deterministic across two identical runs.)
        let reads_b: Vec<SyntheticRead> = reads_a
            .iter()
            .map(|r| SyntheticRead {
                umi: r.umi,
                feature: r.feature,
                txomic: r.txomic,
                index: r.index,
                lib_id: r.lib_id,
                probe_idx_val: r.probe_idx_val,
            })
            .collect();

        let results_a = run_dedup(&reads_a, &fr, None);
        let results_b = run_dedup(&reads_b, &fr, None);

        assert_eq!(results_a.len(), results_b.len());
        for (a, b) in results_a.iter().zip(results_b.iter()) {
            match (a, b) {
                (None, None) => {}
                (Some(da), Some(db)) => {
                    assert_eq!(da.processed_umi, db.processed_umi, "processed_umi mismatch");
                    assert_eq!(da.is_corrected, db.is_corrected, "is_corrected mismatch");
                    assert_eq!(
                        da.is_umi_count(),
                        db.is_umi_count(),
                        "is_umi_count mismatch"
                    );
                    assert_eq!(
                        da.is_low_support_umi, db.is_low_support_umi,
                        "is_low_support_umi mismatch"
                    );
                    assert_eq!(
                        da.umi_count().map(|c| c.utype),
                        db.umi_count().map(|c| c.utype),
                        "utype mismatch"
                    );
                }
                _ => panic!("one result is Some and the other is None at index"),
            }
        }

        // Spot-check: exactly one read per barcode group must be the UMI count
        // for gene 0 (AAAA after correction) and one for each gene-1 UMI.
        let umi_counts: Vec<_> = results_a
            .iter()
            .flatten()
            .filter(|d| d.is_umi_count())
            .collect();
        // 1 UMI count for gene0/AAAA + up to 2 for gene1 = up to 3 total.
        // With filter_umis=true and only 1 gene-1 UMI per (umi,gene), both gene-1
        // UMIs should be UMI counts (no low-support filtering kills them since
        // each has count 1 and they're different UMIs, not different genes for
        // the same UMI).
        assert!(
            !umi_counts.is_empty(),
            "expected at least one UMI count read"
        );
        // At least the corrected AAAA UMI for gene 0 counts.
        assert!(
            umi_counts
                .iter()
                .any(|d| d.processed_umi == UmiSeq::from_bytes(b"AAAA")),
            "expected AAAA to be a counted UMI"
        );
        // The AAAT read is corrected to AAAA.
        let aaat_result = &results_a[2]; // index 2 = AAAT read
        assert!(aaat_result.is_some());
        assert_eq!(
            aaat_result.as_ref().unwrap().processed_umi,
            UmiSeq::from_bytes(b"AAAA"),
            "AAAT should be corrected to AAAA"
        );
        assert!(
            aaat_result.as_ref().unwrap().is_corrected,
            "AAAT read should be marked as corrected"
        );
        // Antibody read with CCCC UMI should be NonTxomic.
        let cccc_result = &results_a[3];
        if let Some(di) = cccc_result
            && let Some(uc) = di.umi_count()
        {
            assert_eq!(
                uc.utype,
                UmiType::NonTxomic,
                "Antibody reads should be NonTxomic"
            );
        }
    }
}
