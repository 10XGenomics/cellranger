//! Corrects sequencing errors in barcodes, allowing up to one mismatch.

use crate::whitelist::Whitelist;
use crate::{BarcodeSegment, BarcodeSegmentState, BcSegQual, BcSegSeq};
use metric::{Histogram, SimpleHistogram};
use serde::{Deserialize, Serialize};

const BC_MAX_QV: u8 = 66; // This is the illumina quality value
pub(super) const BASE_OPTS: [u8; 4] = *b"ACGT";
type Of64 = ordered_float::NotNan<f64>;

/// Implement the standard 10x barcode correction algorithm.
/// Requires the barcode whitelist (`whitelist`), and the observed counts
/// of each whitelist barcode, prior to correction (`bc_counts`).
pub struct BarcodeCorrector {
    whitelist: Whitelist,
    bc_counts: SimpleHistogram<BcSegSeq>,
    strategy: Box<dyn CorrectBarcode + Send + Sync>,
}

impl BarcodeCorrector {
    /// Load a barcode corrector from a whitelist path
    /// and a set of barcode count files.
    /// # Arguments
    /// * `whitelist` - Barcode whitelist
    /// * `bc_counts` - Prior counts of each barcode
    /// * `correction_strategy` - The barcode correction strategy to use
    pub fn new<S>(whitelist: Whitelist, bc_counts: SimpleHistogram<BcSegSeq>, strategy: S) -> Self
    where
        S: CorrectBarcode + Send + Sync + 'static,
    {
        Self {
            whitelist,
            bc_counts,
            strategy: Box::new(strategy),
        }
    }

    /// Return the barcode whitelist.
    pub fn whitelist(&self) -> &Whitelist {
        &self.whitelist
    }

    /// Return the pre-correction barcode count prior, so a deferred path can
    /// apply it to a serialized candidate list via
    /// [`crate::CorrectSubNotIndel::decide`].
    pub fn bc_counts(&self) -> &SimpleHistogram<BcSegSeq> {
        &self.bc_counts
    }

    /// Attempt to correct a non-whitelist barcode sequence onto the whitelist.
    ///
    /// For a description of the correction methods, see comments in BarcodeCorrectionMethod
    /// If there is no correction made, return None
    /// Otherwise return the distance to the corrected barcode
    pub fn correct_barcode(
        &self,
        observed_segment: &mut BarcodeSegment,
        qual: Option<BcSegQual>,
    ) -> Option<u16> {
        match self.correct_barcode_helper(*observed_segment, qual) {
            Some((segment, dist)) => {
                *observed_segment = segment;
                Some(dist)
            }
            None => None,
        }
    }

    /// Return the corrected barcode and distance.
    fn correct_barcode_helper(
        &self,
        observed_segment: BarcodeSegment,
        qual: Option<BcSegQual>,
    ) -> Option<(BarcodeSegment, u16)> {
        self.strategy
            .correct_barcode(&self.whitelist, &self.bc_counts, observed_segment, qual)
    }
}

/// Count-independent classification of a single invalid barcode segment's
/// one-edit correction, produced without consulting the barcode-count prior.
///
/// The count-free half of the corrector kernel: `ALIGN_FIRST_PROCESS_READS`
/// uses it to resolve the provably count-independent single-candidate case in
/// place, deferring only count-contested reads. It mirrors the enumeration of
/// the corresponding [`CorrectBarcode`] strategy, so the cardinality test
/// (`1` vs `≥ 2`) agrees with the count-based corrector's outcome.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum UniqueCorrection {
    /// No whitelist candidate in the one-edit neighbourhood. The count-based
    /// corrector would also return `None` (barcode stays invalid) regardless of
    /// counts.
    NoCandidate,
    /// Exactly one whitelist candidate, reachable by a **substitution**. The
    /// count-based corrector accepts it with likelihood ratio `1.0 ≥ threshold`
    /// for any count prior, so it can be corrected in place. Carries the
    /// canonical (translated) sequence.
    UniqueSubstitution(BcSegSeq),
    /// Exactly one whitelist candidate, reachable only by an **indel**. Under
    /// `CorrectSubNotIndel` this becomes `InvalidIndel` (barcode dropped)
    /// count-independently; callers that do not handle indels treat it as a
    /// deferral.
    UniqueIndel(BcSegSeq),
    /// Two or more whitelist candidates: the winner depends on the count prior,
    /// so the caller must defer to the count-based corrector.
    CountDependent,
}

/// Correct a barcode.
pub trait CorrectBarcode {
    /// Return the corrected barcode and distance.
    fn correct_barcode(
        &self,
        whitelist: &Whitelist,
        bc_counts: &SimpleHistogram<BcSegSeq>,
        observed_segment: BarcodeSegment,
        qual: Option<BcSegQual>,
    ) -> Option<(BarcodeSegment, u16)>;

    /// Classify the count-independent one-edit correction of an invalid segment
    /// without consulting the count prior. See [`UniqueCorrection`].
    ///
    /// The default is conservative (`CountDependent`), so any strategy that does
    /// not override it always defers to the count-based corrector — never
    /// resolving in place — which is always byte-identity-safe.
    fn unique_correction(&self, _whitelist: &Whitelist, _observed: &BcSegSeq) -> UniqueCorrection {
        UniqueCorrection::CountDependent
    }
}

/// The minimum likelihood threshold to accept a barcode correction.
pub(crate) const BARCODE_CONFIDENCE_THRESHOLD: f64 = 0.975;

/// Compute a posterior distribution over whitelist barcodes given:
/// # A prior distribution over whitelist bacodes
/// # The likelihood of P(orig_barcode | wl_bc; qual) of the `observed_barcode` sequence
///   given a hidden whitelist barcode wl_bc, and the sequencer reported quality values qual.
/// Use these components to compute a posterior distribution of wl_bc candidates, and correct
/// the barcode if there's a whitelist barcode with posterior probability greater than
/// bc_confidence_threshold. If no quality scores are supplied then each base has the same
/// probability of error.
pub struct Posterior {
    /// threshold for sum of probability of error on barcode QVs. Barcodes exceeding
    /// this threshold will be marked as not valid.
    max_expected_barcode_errors: f64,
    /// if the posterior probability of a correction
    /// exceeds this threshold, the barcode will be corrected.
    bc_confidence_threshold: f64,
}

impl Default for Posterior {
    fn default() -> Self {
        Self {
            max_expected_barcode_errors: f64::MAX,
            bc_confidence_threshold: BARCODE_CONFIDENCE_THRESHOLD,
        }
    }
}

/// One candidate for the quality-weighted [`Posterior`] corrector: a translated
/// (canonical) whitelist neighbour reached by a single substitution, paired with
/// the (capped) quality value at the substituted position — exactly what
/// [`Posterior::decide`] needs to recompute the per-candidate likelihood.
pub type PosteriorCandidate = (BcSegSeq, u8);

/// The count-free output of [`Posterior::enumerate`]: the per-candidate
/// `(canonical seq, qv)` list in enumeration order, plus the quality-only
/// `expected_errors` sum. [`Posterior::decide`] applies the count prior to this.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct PosteriorCandidates {
    /// Substitution candidates `(canonical whitelist seq, capped qv)`, in the
    /// per-position/per-base enumeration order [`Posterior::correct_barcode`] uses.
    pub candidates: Vec<PosteriorCandidate>,
    /// `Σ probability(qual[pos])` over all positions (quality-only). Gates the
    /// correction against `max_expected_barcode_errors`.
    pub expected_errors: f64,
}

impl CorrectBarcode for Posterior {
    fn correct_barcode(
        &self,
        whitelist: &Whitelist,
        bc_counts: &SimpleHistogram<BcSegSeq>,
        observed_segment: BarcodeSegment,
        qual: Option<BcSegQual>,
    ) -> Option<(BarcodeSegment, u16)> {
        self.decide(
            &Self::enumerate(whitelist, observed_segment, qual),
            bc_counts,
        )
    }
}

impl Posterior {
    /// Enumerate, count-free, the single-substitution whitelist candidates and
    /// their quality weights — the *enumerate* half of the corrector.
    ///
    /// Scans every position × alternative base (in that order), translating each
    /// whitelist hit to canonical form and pairing it with the (capped) quality at
    /// the substituted position. For a `Plain`/`Trans` whitelist,
    /// `exact_match_with_translation` yields exactly the canonical content
    /// `check_and_update` would set, so [`Self::decide`] reconstructs the identical
    /// `ValidAfterCorrection` segment.
    ///
    /// A `SpatialHd` whitelist is *not* content-equivalent — `check_and_update`
    /// sets `SpatialIndex` content there whereas this path reconstructs `Sequence`
    /// content — but `Posterior` only ever corrects gel-bead/probe segments, which
    /// carry `Plain`/`Trans` whitelists; `SpatialHd` segments route to the
    /// `CorrectionMap` corrector instead. The `debug_assert!` pins that invariant.
    pub fn enumerate(
        whitelist: &Whitelist,
        observed_segment: BarcodeSegment,
        qual: Option<BcSegQual>,
    ) -> PosteriorCandidates {
        assert!(observed_segment.state == BarcodeSegmentState::Invalid);
        debug_assert!(
            !matches!(whitelist, Whitelist::SpatialHd(_)),
            "Posterior correction requires a Plain/Trans whitelist; a SpatialHd segment \
             would need its SpatialIndex content, which this enumerate/decide path does \
             not reconstruct (SpatialHd routes to the CorrectionMap corrector)"
        );
        let mut a = observed_segment.sequence().seq().to_owned();
        let mut candidates = Vec::new();
        for pos in 0..a.len() {
            let qv = qual.map_or(BC_MAX_QV, |q| q[pos].min(BC_MAX_QV));
            let existing = a[pos];
            for val in BASE_OPTS {
                if val == existing {
                    continue;
                }
                a[pos] = val;
                if let Some(canonical) =
                    whitelist.exact_match_with_translation(&BcSegSeq::from_bytes(&a))
                {
                    candidates.push((canonical, qv));
                }
            }
            a[pos] = existing;
        }
        let expected_errors: f64 = qual.map_or(0.0, |q| q.iter().copied().map(probability).sum());
        PosteriorCandidates {
            candidates,
            expected_errors,
        }
    }

    /// Apply the count prior to a [`Self::enumerate`] output, selecting the
    /// maximum-likelihood whitelist barcode — the *decide* half of the corrector.
    ///
    /// Reproduces [`Self::correct_barcode`] exactly: `likelihood =
    /// probability(qv) × (1 + count)` per candidate, accept the best iff
    /// `expected_errors < max_expected_barcode_errors` and `best / Σ ≥ threshold`.
    pub fn decide(
        &self,
        candidates: &PosteriorCandidates,
        bc_counts: &SimpleHistogram<BcSegSeq>,
    ) -> Option<(BarcodeSegment, u16)> {
        let mut best_option: Option<(Of64, BarcodeSegment)> = None;
        let mut total_likelihood = Of64::try_from(0.0).unwrap();

        for &(canonical, qv) in &candidates.candidates {
            // Apply additive (Laplace) smoothing.
            let bc_count = 1 + bc_counts.get(&canonical);
            let prob_edit = Of64::try_from(probability(qv)).unwrap();
            let likelihood = prob_edit * Of64::try_from(bc_count as f64).unwrap();
            let trial_bc = BarcodeSegment::with_sequence(
                canonical.seq(),
                BarcodeSegmentState::ValidAfterCorrection,
            );
            match best_option {
                None => best_option = Some((likelihood, trial_bc)),
                Some(old_best) => best_option = Some(old_best.max((likelihood, trial_bc))),
            }
            total_likelihood += likelihood;
        }

        let thresh = Of64::try_from(self.bc_confidence_threshold).ok()?;

        if let Some((best_like, best_bc)) = best_option
            && candidates.expected_errors < self.max_expected_barcode_errors
            && best_like / total_likelihood >= thresh
        {
            return Some((best_bc, 1)); // 1-Hamming distance
        }
        None
    }
}

fn probability(qual: u8) -> f64 {
    //33 is the illumina qual offset
    let q = f64::from(qual);
    (10_f64).powf(-(q - 33.0) / 10.0)
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::BcSegSeq;
    use metric::{Histogram, SimpleHistogram, TxHashSet};
    use proptest::proptest;

    fn posterior(
        wl: Whitelist,
        bc_counts: SimpleHistogram<BcSegSeq>,
        max_expected_barcode_errors: f64,
        bc_confidence_threshold: f64,
    ) -> BarcodeCorrector {
        BarcodeCorrector::new(
            wl,
            bc_counts,
            Posterior {
                max_expected_barcode_errors,
                bc_confidence_threshold,
            },
        )
    }

    /// `enumerate` then `decide` reproduces `correct_barcode`: enumerating the
    /// single-substitution neighbours (with per-base quality) and applying the
    /// count prior yields the same correction as the one-shot path.
    #[test]
    fn posterior_enumerate_then_decide() {
        let mut wl = TxHashSet::default();
        let good = BcSegSeq::from_bytes(b"AAAAA");
        wl.insert(good);
        wl.insert(BcSegSeq::from_bytes(b"ACGTT"));
        let mut counts = SimpleHistogram::default();
        counts.insert(good, 50);
        let whitelist = Whitelist::Plain(wl);
        let strategy = Posterior::default();
        let qual = BcSegQual::from_bytes(&[40, 40, 40, 40, 40]);

        // "AAAAT" is one substitution (pos 4) from the whitelist entry "AAAAA".
        let observed = BarcodeSegment::with_sequence(b"AAAAT", BarcodeSegmentState::Invalid);
        let cands = Posterior::enumerate(&whitelist, observed, Some(qual));
        assert!(
            cands
                .candidates
                .iter()
                .any(|&(seq, qv)| seq == good && qv == 40),
            "the whitelist neighbour must be enumerated with its substituted-base qv",
        );
        assert!((cands.expected_errors - 5.0 * probability(40)).abs() < 1e-12);

        // decide corrects to the neighbour, and equals the direct correction.
        let (seg, dist) = strategy.decide(&cands, &counts).expect("a correction");
        assert_eq!(seg.sequence(), &good);
        assert_eq!(seg.state, BarcodeSegmentState::ValidAfterCorrection);
        assert_eq!(dist, 1);
        assert_eq!(
            strategy.correct_barcode(&whitelist, &counts, observed, Some(qual)),
            Some((seg, dist)),
        );

        // No single-substitution neighbour ⇒ empty enumeration ⇒ no correction.
        let none = BarcodeSegment::with_sequence(b"TTTTT", BarcodeSegmentState::Invalid);
        assert!(
            Posterior::enumerate(&whitelist, none, Some(qual))
                .candidates
                .is_empty()
        );
        assert_eq!(
            strategy.decide(&Posterior::enumerate(&whitelist, none, Some(qual)), &counts),
            None,
        );
    }

    #[test]
    pub fn test_barcode_correction() {
        let mut wl = TxHashSet::default();

        let b1 = BcSegSeq::from_bytes(b"AAAAA");
        let b2 = BcSegSeq::from_bytes(b"AAGAC");
        let b3 = BcSegSeq::from_bytes(b"ACGAA");
        let b4 = BcSegSeq::from_bytes(b"ACGTT");

        wl.insert(b1);
        wl.insert(b2);
        wl.insert(b3);
        wl.insert(b4);

        let mut bc_counts = SimpleHistogram::default();
        bc_counts.insert(b1, 100);
        bc_counts.insert(b2, 11);
        bc_counts.insert(b3, 2);

        let corrector = posterior(Whitelist::Plain(wl), bc_counts, 1.0, 0.95);

        // Easy
        let mut t1 = BarcodeSegment::with_sequence(b"AAAAA", BarcodeSegmentState::Invalid);
        // Low quality
        assert_eq!(
            corrector
                .correct_barcode_helper(t1, Some(BcSegQual::from_bytes(&[34, 34, 34, 66, 66]))),
            None
        );
        assert_eq!(
            corrector.correct_barcode(&mut t1, Some(BcSegQual::from_bytes(&[34, 34, 34, 66, 66]))),
            None
        );
        assert_eq!(
            t1,
            BarcodeSegment::with_sequence(b"AAAAA", BarcodeSegmentState::Invalid)
        );

        // Trivial correction
        let mut t2 = BarcodeSegment::with_sequence(b"AAAAT", BarcodeSegmentState::Invalid);
        assert_eq!(
            corrector
                .correct_barcode_helper(t2, Some(BcSegQual::from_bytes(&[66, 66, 66, 66, 40])))
                .unwrap()
                .0,
            BarcodeSegment::new(b1.into(), BarcodeSegmentState::ValidAfterCorrection)
        );
        assert!(
            corrector
                .correct_barcode(&mut t2, Some(BcSegQual::from_bytes(&[66, 66, 66, 66, 40])))
                .is_some()
        );
        assert_eq!(
            t2,
            BarcodeSegment::new(b1.into(), BarcodeSegmentState::ValidAfterCorrection)
        );

        // Pseudo-count kills you
        let t3 = BarcodeSegment::with_sequence(b"ACGAT", BarcodeSegmentState::Invalid);
        assert_eq!(
            corrector
                .correct_barcode_helper(t3, Some(BcSegQual::from_bytes(&[66, 66, 66, 66, 66]))),
            None
        );

        // Quality help you
        let t4 = BarcodeSegment::with_sequence(b"ACGAT", BarcodeSegmentState::Invalid);
        assert_eq!(
            corrector
                .correct_barcode_helper(t4, Some(BcSegQual::from_bytes(&[66, 66, 66, 66, 40])))
                .unwrap()
                .0,
            BarcodeSegment::new(b3.into(), BarcodeSegmentState::ValidAfterCorrection)
        );

        // Counts help you
        let t5 = BarcodeSegment::with_sequence(b"ACAAA", BarcodeSegmentState::Invalid);
        assert_eq!(
            corrector
                .correct_barcode_helper(t5, Some(BcSegQual::from_bytes(&[66, 66, 66, 66, 40])))
                .unwrap()
                .0,
            BarcodeSegment::new(b1.into(), BarcodeSegmentState::ValidAfterCorrection)
        );
    }

    #[test]
    pub fn test_barcode_correction_no_valid_counts() {
        let mut wl = TxHashSet::default();

        let b1 = BcSegSeq::from_bytes(b"AAAAA");
        let b2 = BcSegSeq::from_bytes(b"AAGAC");
        let b3 = BcSegSeq::from_bytes(b"ACGAA");
        let b4 = BcSegSeq::from_bytes(b"ACGTT");

        wl.insert(b1);
        wl.insert(b2);
        wl.insert(b3);
        wl.insert(b4);

        let bc_counts = SimpleHistogram::default();

        let val = posterior(Whitelist::Plain(wl), bc_counts, 1.0, 0.95);

        // Easy
        let t1 = BarcodeSegment::with_sequence(b"AAAAA", BarcodeSegmentState::Invalid);
        // Low quality
        assert_eq!(
            val.correct_barcode_helper(t1, Some(BcSegQual::from_bytes(&[34, 34, 34, 66, 66]))),
            None
        );

        // Trivial correction
        let t2 = BarcodeSegment::with_sequence(b"AAAAT", BarcodeSegmentState::Invalid);
        assert_eq!(
            val.correct_barcode_helper(t2, Some(BcSegQual::from_bytes(&[66, 66, 66, 66, 40])))
                .unwrap()
                .0,
            BarcodeSegment::with_sequence(b1.seq(), BarcodeSegmentState::ValidAfterCorrection)
        );
    }

    proptest! {
        #[test]
        fn prop_test_n_in_barcode(
            n_pos in (0..16usize)
        ) {
            let mut wl = TxHashSet::default();
            let bc = BcSegSeq::from_bytes(b"GCGATTGACCCAAAGG");
            wl.insert(bc);

            let corrector = posterior(Whitelist::Plain(wl), SimpleHistogram::default(), 1.0, 0.975);

            let mut bc_seq_with_n = bc.seq().to_vec();
            bc_seq_with_n[n_pos] = b'N';
            let mut qual = vec![53; bc_seq_with_n.len()];
            qual[n_pos] = 35;
            let bc_with_n = BarcodeSegment::with_sequence(&bc_seq_with_n, BarcodeSegmentState::Invalid);

            assert_eq!(
                corrector.correct_barcode_helper(bc_with_n, Some(BcSegQual::from_bytes(&qual))),
                Some((BarcodeSegment::with_sequence(
                    bc.seq(),
                    BarcodeSegmentState::ValidAfterCorrection
                ), 1))
            );

        }
    }
}
