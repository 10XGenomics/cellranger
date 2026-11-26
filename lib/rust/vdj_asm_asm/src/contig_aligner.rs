//!
//! ALign reads to a contig

use bio::alignment::pairwise::{self, MatchParams, banded};
use bio::alignment::sparse::{HashMapFx, find_kmer_matches_seq2_hashed, hash_kmers};
use bio::alignment::{Alignment, AlignmentMode, AlignmentOperation};
use vdj_asm_utils::{GAP_EXTEND, GAP_OPEN, MATCH_SCORE, MISMATCH_SCORE};
pub type Scoring = pairwise::Scoring<MatchParams>;

// `try_fast_align`'s safety proofs (see its doc comment) depend on two
// numeric facts about these constants, not just on the scoring model
// `ContigAligner` happens to be constructed with (that consistency is
// checked separately, at runtime, in `ContigAligner::new`). Check the facts
// themselves at compile time so a future change to these constants that
// invalidates one of the proofs fails the build instead of silently
// producing wrong alignments:
//
// - The exact-match fast path relies on a clip never being able to beat a
//   full match, which requires a strictly positive match score.
// - The single-mismatch cap relies on one mismatch costing strictly less
//   than the cheapest possible gap open (a length-1 gap, cost
//   `GAP_OPEN + 2*GAP_EXTEND` under this crate's affine-gap convention,
//   `GapScore(k) = gap_open + gap_extend*k`).
const _: () = assert!(
    MATCH_SCORE > 0,
    "try_fast_align requires a positive match score"
);
const _: () = assert!(
    MATCH_SCORE + MISMATCH_SCORE < GAP_OPEN + 2 * GAP_EXTEND,
    "try_fast_align's single-mismatch cap requires a mismatch to cost strictly less than \
     the cheapest possible gap open; if this constant change was intentional, \
     try_fast_align's safety margin needs to be re-derived, not just re-checked"
);

pub struct ContigAligner<'a> {
    contig: &'a [u8], // Ascii encoded
    kmers_hash: HashMapFx<&'a [u8], Vec<u32>>,
    scoring: Scoring,
    k: usize,
    w: usize,
}

impl<'a> ContigAligner<'a> {
    /// Creates a new ContigAligner instance given the contig sequence,
    /// the scoring parameters, and the banded align parameters (kmer length and window size)
    ///
    /// # Arguments
    ///
    /// * `contig` - Reference sequences (stored as a byte vector)
    /// * `scoring` - Scoring struct
    /// * `k` - kmer length for constructing the band (see bio::alignment::pairwise::banded)
    /// * `w` - window size for constructing the band (see bio::alignment::pairwise::banded)
    ///
    pub fn new(contig: &'a [u8], scoring: Scoring, k: usize, w: usize) -> Self {
        // Make sure that the scoring implies that the alignment is local in the reference y
        assert!(scoring.yclip_prefix == 0);
        assert!(scoring.yclip_suffix == 0);

        // `try_fast_align` doesn't score its alignments through `scoring` at
        // all -- it computes scores directly from `MATCH_SCORE`/
        // `MISMATCH_SCORE`, and its safety margin is derived from those
        // constants together with `GAP_OPEN`/`GAP_EXTEND` (checked at compile
        // time above). If `scoring` is ever constructed from different
        // values than these constants, the fast path would silently return
        // alignments scored on a different model than the one the caller
        // actually asked for. Catch that here rather than per-read.
        assert_eq!(
            scoring.match_scores,
            Some((MATCH_SCORE, -MISMATCH_SCORE)),
            "ContigAligner's scoring must be built from MATCH_SCORE/MISMATCH_SCORE: \
             try_fast_align scores its alignments directly from those constants"
        );
        assert_eq!(
            (scoring.gap_open, scoring.gap_extend),
            (-(GAP_OPEN + GAP_EXTEND), -GAP_EXTEND),
            "ContigAligner's scoring must be built from GAP_OPEN/GAP_EXTEND: \
             try_fast_align's single-mismatch cap is derived from those constants"
        );

        let kmers_hash = hash_kmers(contig, k);

        ContigAligner {
            contig,
            kmers_hash,
            scoring,
            k,
            w,
        }
    }

    /// Align the read with at least a minimum SW score. The read is aligned with the
    /// sequences in refs and the first acceptable alignment is returned. We use the
    /// banded aligner from rust-bio (see bio::alignment::pairwise::banded). The function
    /// returns Some(AlignmentPacket) if we could find a good enough alignment, otherwise None.
    /// First we find all the kmer matches between the read and all the refs using the
    /// precomputed 'kmers_hash'. We sort the matches based on the number of kmer
    /// matches per reference and then call the aligner.
    ///
    /// # Arguments
    ///
    /// * `read_seq` - Read sequence.
    /// * `min_align_score` - Minimum SW score for accepting an alignment
    ///
    pub fn align_read(&self, read_seq: &[u8], min_align_score: i32) -> Option<Alignment> {
        let kmer_matches = find_kmer_matches_seq2_hashed(read_seq, &self.kmers_hash, self.k);
        if kmer_matches.is_empty() {
            return None;
        }

        if let Some(alignment) = self.try_fast_align(read_seq, &kmer_matches) {
            return if alignment.score > min_align_score {
                Some(alignment)
            } else {
                None
            };
        }

        let mut aligner = banded::Aligner::with_scoring(self.scoring, self.k, self.w);
        let alignment = aligner.custom_with_expanded_matches(
            read_seq,
            self.contig,
            kmer_matches,
            Some(1),
            true,
        );

        if alignment.score > min_align_score {
            Some(alignment)
        } else {
            None
        }
    }

    /// Fast path for reads that match the contig over their full length with
    /// at most a single point mismatch and no indels. Under this struct's
    /// scoring (`yclip_prefix == yclip_suffix == 0`, and a flat per-side
    /// `xclip` penalty in `align_read`'s caller), this is exactly what the
    /// banded aligner would return, without running the DP or building a
    /// band — compared directly on score against the cheapest alternative
    /// explanation available anywhere in the scoring model, not just the
    /// alternatives the kmer-diagonal check happens to rule out:
    ///
    /// A single point mismatch scores `2L - 6` relative to the same read at
    /// full-length identity (`2L`): one lost match (`MATCH_SCORE`) plus one
    /// mismatch penalty (`MISMATCH_SCORE`), i.e. `-(MATCH_SCORE +
    /// MISMATCH_SCORE) = -6`. The cheapest possible non-substitution
    /// alternative anywhere in this scoring model is a single length-1 gap:
    /// `gap_open + gap_extend = -(GAP_OPEN + 2*GAP_EXTEND)`, i.e. -12 with
    /// this stage's constants. A single mismatch (-6) beats that (-12) with
    /// a comfortable margin, *regardless of where in the read it falls or
    /// what the contig looks like around it* — this doesn't rely on the
    /// single-diagonal check below to rule out a hidden indel, which matters
    /// because a real indel at a near-repeat boundary can in principle show
    /// up as scattered, individually-isolated mismatches rather than one
    /// contiguous divergent run or a competing kmer vote, if the repeat units
    /// are similar but not identical.
    ///
    /// That margin does not survive a second mismatch: two mismatches score
    /// `2L - 12`, an exact tie with the single-gap alternative "fixing" both
    /// of them (best case for that alternative), so this function refuses
    /// after the second mismatch rather than trust a tie to resolve in the
    /// same direction the real aligner's tie-break would. This is
    /// deliberately more conservative than merely rejecting *adjacent*
    /// mismatches: that only rules out the cheapest same-diagonal
    /// alternative (a compensating pair of gaps, cost 24), not this cheaper,
    /// permanent single-gap one.
    ///
    /// Returns `None` if the read isn't a single-diagonal match with at most
    /// one point mismatch, in which case the caller falls back to the real
    /// banded aligner unchanged.
    fn try_fast_align(&self, read_seq: &[u8], kmer_matches: &[(u32, u32)]) -> Option<Alignment> {
        let mut diags = kmer_matches.iter().map(|&(x, y)| y as i64 - x as i64);
        let diag = diags.next()?;
        if diags.any(|d| d != diag) || diag < 0 {
            return None;
        }

        let offset = diag as usize;
        let read_len = read_seq.len();
        let end = offset + read_len;
        if end > self.contig.len() {
            return None;
        }
        let window = &self.contig[offset..end];

        let mut operations = Vec::with_capacity(read_len);
        let mut n_mismatches = 0i32;
        for (&r, &c) in read_seq.iter().zip(window) {
            if r == c {
                operations.push(AlignmentOperation::Match);
            } else {
                if n_mismatches == 1 {
                    return None;
                }
                operations.push(AlignmentOperation::Subst);
                n_mismatches += 1;
            }
        }

        Some(Alignment {
            score: MATCH_SCORE * (read_len as i32 - n_mismatches) - MISMATCH_SCORE * n_mismatches,
            xstart: 0,
            xend: read_len,
            ystart: offset,
            yend: end,
            xlen: read_len,
            ylen: self.contig.len(),
            operations,
            mode: AlignmentMode::Custom,
        })
    }
}
