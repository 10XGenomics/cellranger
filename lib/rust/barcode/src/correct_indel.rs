use crate::corrector::{BARCODE_CONFIDENCE_THRESHOLD, CorrectBarcode, UniqueCorrection};
use crate::{
    BarcodeSegment, BarcodeSegmentContent, BarcodeSegmentState, BcSegQual, BcSegSeq, Whitelist,
};
use fastq_set::{HammingIterOpt, InsertionIterOpt};
use itertools::chain;
use metric::{Histogram, SimpleHistogram};

/// Correct one edit in a barcode.
/// Set its state to `InvalidAmbiguous` if the correction is ambiguous.
struct CorrectOneEdit;

impl CorrectBarcode for CorrectOneEdit {
    fn correct_barcode(
        &self,
        whitelist: &Whitelist,
        bc_counts: &SimpleHistogram<BcSegSeq>,
        observed_segment: BarcodeSegment,
        qual: Option<BcSegQual>,
    ) -> Option<(BarcodeSegment, u16)> {
        Self::correct_barcode_with_edit_type(whitelist, bc_counts, observed_segment, qual)
            .map(|(segment, _edit_type)| (segment, 1))
    }
}

/// The kind of single-base edit relating an observed barcode to a whitelist
/// neighbour. Serializable so a candidate list can be carried on a read-free
/// shunt record and decided later.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum EditType {
    /// A single-base substitution.
    Substitution,
    /// A single-base insertion.
    Insertion,
    /// A single-base deletion.
    Deletion,
}

/// One whitelist candidate in the one-edit neighbourhood of an observed
/// barcode: the translated (canonical) whitelist sequence and the edit that
/// reaches it. The element type produced by [`enumerate_one_edit_candidates`]
/// and consumed by [`decide_one_edit`].
pub type OneEditCandidate = (BcSegSeq, EditType);

/// Enumerate the translation-aware whitelist candidates in the one-edit
/// neighbourhood of an observed barcode — the count-free half of the
/// `CorrectSubNotIndel` / `CorrectOneEdit` corrector, paired with the
/// count-based [`decide_one_edit`]. Splitting the corrector this way lets the
/// count prior be applied later on a serialized candidate list, without the read.
///
/// Order and deduplication are load-bearing: substitutions precede indels and
/// `unique_by` operates on raw neighbouring sequences before whitelist
/// translation. [`decide_one_edit`]'s tiebreak consumes the list in this order,
/// so enumerate and decide must run on the same ordering to agree.
pub fn enumerate_one_edit_candidates(
    whitelist: &Whitelist,
    observed: &BcSegSeq,
) -> Vec<OneEditCandidate> {
    CorrectOneEdit::enumerate_candidates(whitelist, observed)
}

/// Apply the count prior to a candidate list from
/// [`enumerate_one_edit_candidates`], reproducing
/// [`CorrectOneEdit::correct_barcode_with_edit_type`] exactly.
///
/// Returns `None` when the candidate list is empty (no whitelist neighbour).
/// Otherwise returns the corrected [`BarcodeSegment`] (`ValidAfterCorrection`
/// for a confident match, `InvalidAmbiguous` — carrying `observed_segment`'s
/// content — when the posterior falls below the threshold) and the winning
/// candidate's [`EditType`]. The list MUST be in enumeration order: the
/// `max_by_key((count, seq))` tiebreak and additive-smoothing sum are
/// order-sensitive.
pub fn decide_one_edit(
    observed_segment: BarcodeSegment,
    candidates: &[OneEditCandidate],
    bc_counts: &SimpleHistogram<BcSegSeq>,
) -> Option<(BarcodeSegment, EditType)> {
    CorrectOneEdit::decide(observed_segment, candidates, bc_counts)
}

impl CorrectOneEdit {
    /// The candidate kernel shared by count-based correction and align-first's
    /// count-free cardinality check. See [`enumerate_one_edit_candidates`] for
    /// the ordering contract.
    fn enumerate_candidates(
        whitelist: &Whitelist,
        observed: &BcSegSeq,
    ) -> Vec<(BcSegSeq, EditType)> {
        let shorter_seq = BcSegSeq::from_bytes(&observed.as_bytes()[..observed.len() - 1]);
        let longer_seq_a: BcSegSeq = observed.iter().chain(b"A").collect();
        let longer_seq_c: BcSegSeq = observed.iter().chain(b"C").collect();
        let longer_seq_g: BcSegSeq = observed.iter().chain(b"G").collect();
        let longer_seq_t: BcSegSeq = observed.iter().chain(b"T").collect();

        chain!(
            observed
                .one_hamming_iter(HammingIterOpt::MutateNBase)
                .map(|seq| (seq, EditType::Substitution)),
            shorter_seq
                .one_insertion_iter(InsertionIterOpt::ExcludeNBase)
                .map(|seq| (seq, EditType::Insertion)),
            longer_seq_a
                .one_deletion_iter()
                .map(|seq| (seq, EditType::Deletion)),
            longer_seq_c
                .one_deletion_iter()
                .map(|seq| (seq, EditType::Deletion)),
            longer_seq_g
                .one_deletion_iter()
                .map(|seq| (seq, EditType::Deletion)),
            longer_seq_t
                .one_deletion_iter()
                .map(|seq| (seq, EditType::Deletion)),
        )
        // A raw neighbour reachable by several edit descriptions is counted
        // once, retaining the first (substitution-first) description — the order
        // `decide_one_edit` relies on. Deduped with the fast `TxHasher`, pre-sized
        // to the ~10*L one-edit neighbourhood; this barcode-sequence hash is hot
        // enough that the stdlib default SipHash would dominate correction CPU.
        .filter({
            let mut seen = metric::TxHashSet::default();
            seen.reserve(12 * observed.len());
            move |(seq, _edit_type)| seen.insert(*seq)
        })
        .filter_map(|(seq, edit_type)| {
            whitelist
                .exact_match_with_translation(&seq)
                .map(|corrected_seq| (corrected_seq, edit_type))
        })
        .collect()
    }

    /// Attempt to correct a barcode.
    /// Return both the corrected sequence and the type of edit.
    fn correct_barcode_with_edit_type(
        whitelist: &Whitelist,
        bc_counts: &SimpleHistogram<BcSegSeq>,
        observed_segment: BarcodeSegment,
        _qual: Option<BcSegQual>,
    ) -> Option<(BarcodeSegment, EditType)> {
        assert!(!observed_segment.is_valid());
        let seq = observed_segment.sequence();
        assert!(!whitelist.contains(seq));

        Self::decide(
            observed_segment,
            &Self::enumerate_candidates(whitelist, seq),
            bc_counts,
        )
    }

    /// Apply the count prior to a pre-enumerated candidate list — the
    /// count-based tail of [`Self::correct_barcode_with_edit_type`], shared with
    /// the deferred path so both decide identically.
    fn decide(
        observed_segment: BarcodeSegment,
        candidates: &[(BcSegSeq, EditType)],
        bc_counts: &SimpleHistogram<BcSegSeq>,
    ) -> Option<(BarcodeSegment, EditType)> {
        let mut sum_count = 0;
        let (corrected_count, corrected_seq, edit_type) = candidates
            .iter()
            .map(|&(seq, edit_type)| {
                // Apply additive (Laplace) smoothing.
                let count = 1 + bc_counts.get(&seq);
                sum_count += count;
                (count, seq, edit_type)
            })
            .max_by_key(|(count, seq, _edit_type)| (*count, *seq))?;

        let segment = if corrected_count as f64 / sum_count as f64 >= BARCODE_CONFIDENCE_THRESHOLD {
            // Return the corrected barcode.
            BarcodeSegment {
                content: BarcodeSegmentContent::Sequence(corrected_seq),
                state: BarcodeSegmentState::ValidAfterCorrection,
            }
        } else {
            // The correction is ambiguous.
            BarcodeSegment {
                content: observed_segment.content,
                state: BarcodeSegmentState::InvalidAmbiguous,
            }
        };
        Some((segment, edit_type))
    }

    /// Count-free classification of the one-edit correction of an invalid
    /// segment by sharing [`Self::enumerate_candidates`] with the count-based
    /// corrector and stopping at candidate cardinality instead of consulting
    /// the count prior. With a single matching candidate the count-based
    /// corrector's ratio is `1.0` for any prior, so the outcome is
    /// count-independent.
    fn classify_one_edit(whitelist: &Whitelist, observed: &BcSegSeq) -> UniqueCorrection {
        // Mirrors `correct_barcode_with_edit_type`'s preconditions.
        debug_assert!(!whitelist.contains(observed));
        let mut matches = Self::enumerate_candidates(whitelist, observed).into_iter();

        let Some((corrected_seq, edit_type)) = matches.next() else {
            return UniqueCorrection::NoCandidate;
        };
        if matches.next().is_some() {
            // Two or more whitelist candidates ⇒ count-dependent tiebreak.
            return UniqueCorrection::CountDependent;
        }
        match edit_type {
            EditType::Substitution => UniqueCorrection::UniqueSubstitution(corrected_seq),
            EditType::Insertion | EditType::Deletion => {
                UniqueCorrection::UniqueIndel(corrected_seq)
            }
        }
    }
}

/// Correct one substitution in a barcode, and detect but do not correct an indel.
/// Set its sequence to the corrected sequence if the correction is a unique substitution.
/// Set its state to `InvalidAmbiguous` if the correction is ambiguous.
/// Set its state to `InvalidIndel` if the correction is an indel.
pub struct CorrectSubNotIndel;

impl CorrectBarcode for CorrectSubNotIndel {
    fn correct_barcode(
        &self,
        whitelist: &Whitelist,
        bc_counts: &SimpleHistogram<BcSegSeq>,
        observed_segment: BarcodeSegment,
        qual: Option<BcSegQual>,
    ) -> Option<(BarcodeSegment, u16)> {
        assert!(!observed_segment.is_valid());
        let _ = qual;
        Self::decide(
            observed_segment,
            &enumerate_one_edit_candidates(whitelist, observed_segment.sequence()),
            bc_counts,
        )
    }

    /// Count-free single-substitution classification for `CorrectSubNotIndel`.
    ///
    /// Delegates to [`CorrectOneEdit::classify_one_edit`] (identical candidate
    /// enumeration). A unique indel is reported as
    /// [`UniqueCorrection::UniqueIndel`] — this strategy drops indels rather than
    /// correcting them, which the align-first caller treats as a deferral (shunt).
    fn unique_correction(&self, whitelist: &Whitelist, observed: &BcSegSeq) -> UniqueCorrection {
        CorrectOneEdit::classify_one_edit(whitelist, observed)
    }
}

impl CorrectSubNotIndel {
    /// Apply the count prior to a candidate list from
    /// [`enumerate_one_edit_candidates`], reproducing
    /// `<Self as CorrectBarcode>::correct_barcode` exactly without re-enumerating
    /// from the whitelist. The count-based half of the corrector, shared by the
    /// inline and deferred paths.
    pub fn decide(
        observed_segment: BarcodeSegment,
        candidates: &[OneEditCandidate],
        bc_counts: &SimpleHistogram<BcSegSeq>,
    ) -> Option<(BarcodeSegment, u16)> {
        let (corrected_seq, edit_type) = decide_one_edit(observed_segment, candidates, bc_counts)?;

        if corrected_seq.state == BarcodeSegmentState::InvalidAmbiguous {
            // The correction is ambiguous.
            return Some((corrected_seq, 1));
        }
        assert_eq!(
            corrected_seq.state,
            BarcodeSegmentState::ValidAfterCorrection
        );

        Some((
            BarcodeSegment {
                content: corrected_seq.content,
                state: match edit_type {
                    EditType::Substitution => BarcodeSegmentState::ValidAfterCorrection,
                    EditType::Deletion | EditType::Insertion => BarcodeSegmentState::InvalidIndel,
                },
            },
            1,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::BcSegSeq;
    use metric::TxHashSet;

    fn plain_whitelist(seqs: &[&[u8]]) -> Whitelist {
        let mut wl = TxHashSet::default();
        for s in seqs {
            wl.insert(BcSegSeq::from_bytes(s));
        }
        Whitelist::Plain(wl)
    }

    #[test]
    fn unique_correction_single_substitution() {
        // Only one whitelist entry is one substitution away.
        let wl = plain_whitelist(&[b"AAAAA", b"ACGTT"]);
        let observed = BcSegSeq::from_bytes(b"AAAAT");
        assert_eq!(
            CorrectSubNotIndel.unique_correction(&wl, &observed),
            UniqueCorrection::UniqueSubstitution(BcSegSeq::from_bytes(b"AAAAA")),
        );
    }

    #[test]
    fn unique_correction_no_candidate() {
        // No whitelist entry within a single edit.
        let wl = plain_whitelist(&[b"AAAAA"]);
        let observed = BcSegSeq::from_bytes(b"TGTGT");
        assert_eq!(
            CorrectSubNotIndel.unique_correction(&wl, &observed),
            UniqueCorrection::NoCandidate,
        );
    }

    #[test]
    fn unique_correction_two_substitutions_is_count_dependent() {
        // Two whitelist entries are each one substitution away (at pos 0),
        // so the count-based corrector's tiebreak is count-dependent.
        let wl = plain_whitelist(&[b"AAAAA", b"TAAAA"]);
        let observed = BcSegSeq::from_bytes(b"CAAAA");
        assert_eq!(
            CorrectSubNotIndel.unique_correction(&wl, &observed),
            UniqueCorrection::CountDependent,
        );
    }
}
