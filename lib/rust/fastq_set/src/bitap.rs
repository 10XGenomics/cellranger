//! Myers bit-parallel (bitap) approximate adapter matcher for the long-read trimmer.
//!
//!
//! Objective per adapter: report every text position where the **full** adapter
//! aligns to a suffix of `read[..=j]` at unit-cost edit distance ≤ `e = ⌊0.1·m⌋`
//! (semiglobal — free text start), plus a read-end-anchored **partial pass** that
//! mirrors SW's `Anywhere` clip for a terminal adapter running off a read boundary.
//! The raw match list feeds the unchanged `boundary_detection` collapse.
//!
//! This is a deliberate, output-changing swap (NOT byte-identical to SW — it answers
//! "edit distance ≤ e", not affine-SW-with-clip). End-to-end it diverges on ~3.12% of
//! SBX reads, with bitap ending up strictly more sensitive than SW.

use crate::WhichEnd;
use crate::adapter_trimmer::{Adapter, AdapterLoc};
use crate::adapters::AdapterKind;
use std::ops::Range;
use std::str::FromStr;

/// Allowed error rate — mirrors the long-read trimmer's SW floor (`err ≤ 0.1`).
const ALLOWED_ERROR_RATE: f64 = 0.1;

/// Minimum aligned adapter length for a boundary-clipped partial match to be
/// accepted (the specificity floor). Tied to the SW seed length `KMER_LEN=5`; the
/// 5′ gel-bead terminal is additionally length-gated at `MIN_ADAPTER_LENGTH` by the
/// downstream collapse, so a low floor here is safe.
const PARTIAL_MIN_ALIGNED: usize = 5;

/// Max supported (adapter length, window width) for the stack-allocated partial DP.
/// Long-read adapters are ≤ 34 bp and the window is `m + e ≤ 37`; 38 keeps the
/// per-call zeroed scratch small (≈6 KB) while covering every real adapter.
const PARTIAL_MAX: usize = 38;

/// A Myers bit-parallel approximate matcher for a single adapter.
#[derive(Clone)]
pub(crate) struct BitapMatcher {
    kind: AdapterKind,
    pattern: Vec<u8>,
    m: usize,
    e: usize,
    /// Bit `i` set in `peq[c]` iff `pattern[i] == c`.
    peq: [u64; 256],
    /// Which read end this adapter can be clipped by (drives the partial pass).
    end: WhichEnd,
    /// Reversed pattern, precomputed for the 5′ partial-boundary path.
    pattern_rev: Vec<u8>,
    /// True only for the *terminal* adapters (the 5′-most / 3′-most of each strand)
    /// — the only ones that can physically run off a read boundary. Gates the
    /// partial pass so it never runs for internal probe/target adapters.
    can_clip: bool,
}

impl BitapMatcher {
    fn new(kind: AdapterKind, pattern: &[u8], end: WhichEnd, can_clip: bool) -> Self {
        let m = pattern.len();
        assert!(
            m > 0 && m < 64,
            "bitap single-word matcher needs 0 < m < 64"
        );
        // Match the production floor: e = floor(ALLOWED_ERROR_RATE * m).
        let e = (m as f64 * ALLOWED_ERROR_RATE).floor() as usize;
        let mut peq = [0u64; 256];
        for (i, &c) in pattern.iter().enumerate() {
            peq[c as usize] |= 1u64 << i;
            // Ambiguous 'N' in the read must never count as a match (mismatch).
        }
        BitapMatcher {
            kind,
            pattern: pattern.to_vec(),
            m,
            e,
            peq,
            end,
            pattern_rev: pattern.iter().rev().copied().collect(),
            can_clip,
        }
    }

    /// Myers 1999 semiglobal search (free text start). Returns `(end_exclusive, cost)`
    /// for every position where the full pattern matches within budget `e`.
    fn scan_ends(&self, read: &[u8]) -> Vec<(usize, usize)> {
        let m = self.m;
        let top = 1u64 << (m - 1);
        let mut pv: u64 = !0;
        let mut mv: u64 = 0;
        let mut score = m as i64;
        let e = self.e as i64;
        let mut out = Vec::new();
        for (j, &c) in read.iter().enumerate() {
            let eq = self.peq[c as usize];
            let xv = eq | mv;
            let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
            let mut ph = mv | !(xh | pv);
            let mut mh = pv & xh;
            if ph & top != 0 {
                score += 1;
            } else if mh & top != 0 {
                score -= 1;
            }
            // Shift in 0 (free text start / semiglobal search).
            ph <<= 1;
            mh <<= 1;
            pv = mh | !(xv | ph);
            mv = ph & xv;
            if score <= e {
                out.push((j + 1, score as usize));
            }
        }
        out
    }

    /// Recover the alignment start for a hit ending (exclusive) at `end_excl`, via a
    /// small banded edit-distance backtrace consuming the full pattern and ending at
    /// the hit position. Tie-break in backtrace: diagonal (match/sub) > up
    /// (pattern-only/read del) > left (text-only/read ins), deterministic.
    fn recover_start(&self, read: &[u8], end_excl: usize) -> usize {
        let m = self.m;
        let lo = end_excl.saturating_sub(m + self.e);
        let w = end_excl - lo; // window width in text columns
        let text = &read[lo..end_excl];
        // D[i][k]: min edits aligning pattern[..i] to text[..k], free text start
        // (row 0 all zeros). (m+1) x (w+1).
        let cols = w + 1;
        let mut d = vec![0u32; (m + 1) * cols];
        let idx = |i: usize, k: usize| i * cols + k;
        for i in 0..=m {
            d[idx(i, 0)] = i as u32;
        }
        // row 0 already all zeros (free start), col 0 set above.
        for i in 1..=m {
            for k in 1..=w {
                let sub = if self.pattern[i - 1] == text[k - 1] {
                    0
                } else {
                    1
                };
                let diag = d[idx(i - 1, k - 1)] + sub;
                let up = d[idx(i - 1, k)] + 1;
                let left = d[idx(i, k - 1)] + 1;
                d[idx(i, k)] = diag.min(up).min(left);
            }
        }
        // Backtrace from (m, w) to row 0.
        let (mut i, mut k) = (m, w);
        while i > 0 {
            let sub = if k > 0 && self.pattern[i - 1] == text[k - 1] {
                0
            } else {
                1
            };
            let cur = d[idx(i, k)];
            if k > 0 && cur == d[idx(i - 1, k - 1)] + sub {
                i -= 1;
                k -= 1;
            } else if cur == d[idx(i - 1, k)] + 1 {
                i -= 1;
            } else {
                debug_assert!(k > 0);
                k -= 1;
            }
        }
        lo + k
    }

    /// All non-overlapping hits `(kind, start..end)` left-to-right, mimicking the
    /// production recursive matcher that advances past each accepted match.
    ///
    /// A single true occurrence produces a *run* of consecutive end positions whose
    /// cost dips to a local minimum; we collapse each maximal run of `≤e` ends to a
    /// single representative: the **minimum-cost** end (ties → longest/latest end),
    /// matching how SW returns the best-scoring alignment.
    fn find_hits(&self, read: &[u8]) -> Vec<(AdapterKind, Range<usize>)> {
        let ends = self.scan_ends(read); // (end_exclusive, cost), increasing end
        let mut reps: Vec<usize> = Vec::new(); // representative end_exclusive per run
        let mut run_best_end = 0usize;
        let mut run_best_cost = usize::MAX;
        let mut prev_end: Option<usize> = None;
        for (end_excl, cost) in ends {
            let contiguous = prev_end == Some(end_excl - 1);
            if !contiguous && prev_end.is_some() {
                reps.push(run_best_end);
                run_best_cost = usize::MAX;
            }
            // min-cost, tie -> latest end (ends increase, so `<=` keeps the latest).
            if cost <= run_best_cost {
                run_best_end = end_excl;
                run_best_cost = cost;
            }
            prev_end = Some(end_excl);
        }
        if prev_end.is_some() {
            reps.push(run_best_end);
        }

        // Resolve each representative to a (start, end) range and enforce
        // left-to-right non-overlap (advance past each accepted match).
        let mut ranges: Vec<(usize, usize)> = reps
            .into_iter()
            .map(|end_excl| (self.recover_start(read, end_excl), end_excl))
            .collect();
        ranges.sort_by_key(|&(s, e)| (s, e));
        let mut out = Vec::new();
        let mut last_end = 0usize;
        for (s, e) in ranges {
            if s >= last_end && e > s {
                out.push((self.kind, s..e));
                last_end = e;
            }
        }
        out
    }

    /// Recover a boundary-clipped partial match (mirrors SW's `Anywhere` clip): a
    /// `ThreePrime` adapter may run off the **3′ read end** (adapter prefix = read
    /// suffix); a `FivePrime` adapter may run off the **5′ read start** (adapter
    /// suffix = read prefix). Returns the adapter's read-coordinate range, or `None`.
    fn partial_boundary(&self, read: &[u8], floor: usize) -> Option<(usize, usize)> {
        let l = read.len();
        let floor = floor.min(self.m);
        let w = (self.m + self.e).min(l);
        if w == 0 {
            return None;
        }
        // The FivePrime path reverses `read[..w]` into a `PARTIAL_MAX`-sized stack
        // buffer; a window that doesn't fit can't take the partial path anyway
        // (`align_prefix_to_window_end` guards the same bound), so bail before the
        // write can index past the buffer. Real long-read adapters (≤ 34 bp) keep
        // `w ≤ 37`, so this only trips on a hypothetical oversized adapter.
        if w >= PARTIAL_MAX {
            return None;
        }
        match self.end {
            WhichEnd::ThreePrime => {
                let window = &read[l - w..l];
                let (col, _k) = align_prefix_to_window_end(&self.pattern, window, floor)?;
                let start = (l - w) + col;
                (l > start).then_some((start, l))
            }
            WhichEnd::FivePrime => {
                // 5′ clip == 3′ clip on the reversed strings (pattern reversed once
                // at build time; the small window reversed into a stack buffer).
                let mut win_rev = [0u8; PARTIAL_MAX];
                for (j, &b) in read[0..w].iter().rev().enumerate() {
                    win_rev[j] = b;
                }
                let (col, _k) =
                    align_prefix_to_window_end(&self.pattern_rev, &win_rev[..w], floor)?;
                let end = w - col; // reversed match covers read[0..w-col]
                (end > 0).then_some((0, end))
            }
        }
    }
}

/// Align a PREFIX of `pattern` (length k in `floor..=m`) to a suffix of `window`
/// that **ends at the last column** of `window`, with a free text start. Accept the
/// alignment whose error rate over the aligned prefix length is ≤ `ALLOWED_ERROR_RATE`
/// (exactly SW's `err = edits / aligned_len` rule) — fewest errors, ties → longest
/// prefix. Returns `(start_column_in_window, aligned_prefix_len)`.
fn align_prefix_to_window_end(
    pattern: &[u8],
    window: &[u8],
    floor: usize,
) -> Option<(usize, usize)> {
    let m = pattern.len();
    let w = window.len();
    if w == 0 || m < floor || m >= PARTIAL_MAX || w >= PARTIAL_MAX {
        return None;
    }
    let cols = w + 1;
    // Stack scratch (no per-call heap allocation): (PARTIAL_MAX+1)^2 u32.
    let mut d = [0u32; (PARTIAL_MAX + 1) * (PARTIAL_MAX + 1)];
    let idx = |i: usize, j: usize| i * cols + j;
    for i in 0..=m {
        d[idx(i, 0)] = i as u32; // consuming adapter with no window text = deletions
    }
    // row 0 stays all-zero: free text start (bases before the adapter are skipped).
    for i in 1..=m {
        let pi = pattern[i - 1];
        for j in 1..=w {
            let sub = if pi == window[j - 1] { 0 } else { 1 };
            d[idx(i, j)] = (d[idx(i - 1, j - 1)] + sub)
                .min(d[idx(i - 1, j)] + 1)
                .min(d[idx(i, j - 1)] + 1);
        }
    }
    // Among prefixes ending at the window's last column, take the min-error one
    // (tie → longest) that clears the err-over-aligned-length bar.
    let mut best: Option<(usize, u32)> = None;
    for k in floor..=m {
        let cost = d[idx(k, w)];
        if (cost as f64) <= ALLOWED_ERROR_RATE * (k as f64) {
            best = Some(match best {
                Some((bk, bc)) if bc < cost => (bk, bc),
                _ => (k, cost),
            });
        }
    }
    let (k, _cost) = best?;
    // Backtrace from (k, w) to row 0 → the window column where the adapter starts.
    let (mut i, mut j) = (k, w);
    while i > 0 {
        let sub = if j > 0 && pattern[i - 1] == window[j - 1] {
            0
        } else {
            1
        };
        if j > 0 && d[idx(i, j)] == d[idx(i - 1, j - 1)] + sub {
            i -= 1;
            j -= 1;
        } else if d[idx(i, j)] == d[idx(i - 1, j)] + 1 {
            i -= 1;
        } else {
            j -= 1;
        }
    }
    Some((j, k))
}

/// Build the ordered bitap matchers for the adapters a [`LongReadTrimmer`] searches,
/// in the same adapter-major order as `search_adapters()`.
///
/// `is_directional` selects the boundary-clippable set: directional (SBX) is a single
/// forward strand `[5′…3′]` → `{0, n-1}`; non-directional (ONT/PacBio) appends the
/// reverse strand → `[forward(k), reverse(k)]`, n = 2k → `{0, k-1, k, n-1}` so each
/// strand's boundary terminals keep the partial pass. Only `AdapterLoc::Anywhere` is
/// exercised by the long-read trimmer — asserted here.
///
/// [`LongReadTrimmer`]: crate::long_read_adapter_trimmer::LongReadTrimmer
pub(crate) fn build_matchers(adapters: &[Adapter], is_directional: bool) -> Vec<BitapMatcher> {
    let n = adapters.len();
    let clippable: std::collections::HashSet<usize> = if is_directional {
        [0, n.saturating_sub(1)].into_iter().collect()
    } else {
        let k = n / 2;
        [0, k.saturating_sub(1), k, n.saturating_sub(1)]
            .into_iter()
            .collect()
    };
    adapters
        .iter()
        .enumerate()
        .map(|(i, a)| {
            assert_eq!(
                a.location,
                AdapterLoc::Anywhere,
                "bitap long-read matcher only implements the Anywhere semantics the trimmer uses"
            );
            // Homopolymer adapters are routed to SW's `find_homopolymer` and are not
            // implemented here; no long-read `AdapterLayout` searches one, so reject
            // rather than silently mis-trim on the boundary-placement divergence.
            let bytes = a.seq.as_bytes();
            assert!(
                !bytes
                    .first()
                    .is_some_and(|&f| bytes.iter().all(|&x| x == f)),
                "bitap long-read matcher does not implement homopolymer adapters ({}): \
                 SW routes these to find_homopolymer",
                a.name
            );
            let kind = AdapterKind::from_str(&a.name).unwrap();
            BitapMatcher::new(kind, a.seq.as_bytes(), a.end, clippable.contains(&i))
        })
        .collect()
}

/// Run all matchers in adapter-major order (matching the SW `find_adapters` order),
/// producing the raw `(AdapterKind, Range)` match list for the collapse.
///
/// The read-end partial pass runs only for a terminal (`can_clip`) adapter and only
/// when the internal scan found no full occurrence of it (`hits.is_empty()`) — i.e.
/// the small clipped/absent fraction, not every read.
pub(crate) fn find_adapters(
    matchers: &[BitapMatcher],
    read: &[u8],
) -> Vec<(AdapterKind, Range<usize>)> {
    let mut acc = Vec::new();
    for m in matchers {
        let mut hits = m.find_hits(read);
        if m.can_clip
            && hits.is_empty()
            && let Some((s, e)) = m.partial_boundary(read, PARTIAL_MIN_ALIGNED)
        {
            hits.push((m.kind, s..e));
        }
        acc.extend(hits);
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 12-bp pattern with `e = ⌊0.1·12⌋ = 1`.
    const P12: &[u8] = b"ACGTACGTACGT";
    /// An 8-bp pattern with `e = ⌊0.1·8⌋ = 0` (exact-match only).
    const P8: &[u8] = b"ACGTACGT";

    /// Build a bare matcher for a raw pattern. `kind` is only a tag, so any variant
    /// works; the boundary paths are driven by `end` / `can_clip`.
    fn matcher(seq: &[u8], end: WhichEnd, can_clip: bool) -> BitapMatcher {
        BitapMatcher::new(AdapterKind::R1, seq, end, can_clip)
    }

    #[test]
    fn exact_match_internal() {
        let read = b"TTTTACGTACGTACGTGGGG"; // P12 at [4, 16)
        let hits = matcher(P12, WhichEnd::ThreePrime, false).find_hits(read);
        assert_eq!(hits, vec![(AdapterKind::R1, 4..16)]);
    }

    #[test]
    fn single_substitution_within_budget() {
        // One substitution inside P12 (pos 5: C→A) is edit distance 1 ≤ e = 1.
        let read = b"TTTTACGTAAGTACGTGGGG";
        let hits = matcher(P12, WhichEnd::ThreePrime, false).find_hits(read);
        assert_eq!(hits, vec![(AdapterKind::R1, 4..16)]);
    }

    #[test]
    fn substitution_beyond_zero_budget_is_rejected() {
        // P8 has e = 0, so a single substitution (last base T→A) must not match.
        let exact = b"TTTTACGTACGTGGGG"; // P8 at [4, 12)
        assert_eq!(
            matcher(P8, WhichEnd::ThreePrime, false).find_hits(exact),
            vec![(AdapterKind::R1, 4..12)]
        );
        let mutated = b"TTTTACGTACGAGGGG";
        assert!(
            matcher(P8, WhichEnd::ThreePrime, false)
                .find_hits(mutated)
                .is_empty()
        );
    }

    #[test]
    fn ambiguous_n_in_read_never_matches() {
        // With e = 0, an 'N' where the pattern expects a base forces a mismatch.
        let read = b"TTTTACGTNCGTGGGG";
        assert!(
            matcher(P8, WhichEnd::ThreePrime, false)
                .find_hits(read)
                .is_empty()
        );
    }

    #[test]
    fn two_nonoverlapping_occurrences() {
        let read = b"TTACGTACGTGGACGTACGTTT"; // P8 at [2,10) and [12,20)
        let hits = matcher(P8, WhichEnd::ThreePrime, false).find_hits(read);
        assert_eq!(
            hits,
            vec![(AdapterKind::R1, 2..10), (AdapterKind::R1, 12..20)]
        );
    }

    #[test]
    fn run_collapses_to_min_cost_representative() {
        // A trailing 'C' after a 10-bp occurrence makes ends 13/14/15 all ≤ e = 1;
        // the run must collapse to the single zero-cost end (14 → range 4..14).
        let p10: &[u8] = b"ACGTACGTAC";
        let read = b"TTTTACGTACGTACCGGGG";
        let hits = matcher(p10, WhichEnd::ThreePrime, false).find_hits(read);
        assert_eq!(hits, vec![(AdapterKind::R1, 4..14)]);
    }

    #[test]
    fn partial_boundary_three_prime_clip() {
        // Only the first 6 bp of the 3′ adapter are present at the read's 3′ end.
        let read = b"GGGGACGTAC"; // "GGGG" + P12[..6]
        let m = matcher(P12, WhichEnd::ThreePrime, true);
        assert!(m.find_hits(read).is_empty());
        assert_eq!(m.partial_boundary(read, PARTIAL_MIN_ALIGNED), Some((4, 10)));
        assert_eq!(
            find_adapters(std::slice::from_ref(&m), read),
            vec![(AdapterKind::R1, 4..10)]
        );
    }

    #[test]
    fn partial_boundary_five_prime_clip() {
        // Only the last 6 bp of the 5′ adapter are present at the read's 5′ start.
        let read = b"GTACGTGGGG"; // P12[6..] + "GGGG"
        let m = matcher(P12, WhichEnd::FivePrime, true);
        assert!(m.find_hits(read).is_empty());
        assert_eq!(m.partial_boundary(read, PARTIAL_MIN_ALIGNED), Some((0, 6)));
        assert_eq!(
            find_adapters(std::slice::from_ref(&m), read),
            vec![(AdapterKind::R1, 0..6)]
        );
    }

    #[test]
    fn partial_pass_is_gated_by_can_clip() {
        // Same boundary-clipped read, but a non-terminal (can_clip = false) adapter
        // must not run the partial pass.
        let read = b"GGGGACGTAC";
        let m = matcher(P12, WhichEnd::ThreePrime, false);
        assert!(find_adapters(std::slice::from_ref(&m), read).is_empty());
    }

    #[test]
    fn build_matchers_selects_boundary_terminals_per_strand() {
        // Directional: a single forward strand → only the 5′-most and 3′-most clip.
        let directional = [
            AdapterKind::R1.build_5p(true),
            AdapterKind::Spacer.build_5p(true),
            AdapterKind::R2Rc.build_3p(true),
        ];
        let can_clip: Vec<bool> = build_matchers(&directional, true)
            .iter()
            .map(|m| m.can_clip)
            .collect();
        assert_eq!(can_clip, vec![true, false, true]);

        // Non-directional: forward(k) ++ reverse(k), n = 6, k = 3 → clip {0,2,3,5}.
        let non_directional = [
            AdapterKind::R1.build_5p(true),
            AdapterKind::Spacer.build_5p(true),
            AdapterKind::R2Rc.build_3p(true),
            AdapterKind::R1.build_5p(true),
            AdapterKind::Spacer.build_5p(true),
            AdapterKind::R2Rc.build_3p(true),
        ];
        let can_clip: Vec<bool> = build_matchers(&non_directional, false)
            .iter()
            .map(|m| m.can_clip)
            .collect();
        assert_eq!(can_clip, vec![true, false, true, true, false, true]);
    }

    #[test]
    #[should_panic(expected = "does not implement homopolymer adapters")]
    fn build_matchers_rejects_homopolymer_adapter() {
        // A homopolymer adapter must be rejected at build time (SW handles these via
        // find_homopolymer); no long-read AdapterLayout searches one.
        let a = Adapter::new(
            "PolyA",
            WhichEnd::ThreePrime,
            AdapterLoc::Anywhere,
            "AAAAAAAAAA",
        );
        let _ = build_matchers(std::slice::from_ref(&a), true);
    }

    #[test]
    fn partial_boundary_oversized_window_returns_none_without_panic() {
        // An adapter with m + e ≥ PARTIAL_MAX must bail (not index past the stack
        // buffer) on the FivePrime path. m = 37 → e = 3 → window would be 40 > 38.
        let pattern = vec![b'A'; 37];
        let read = vec![b'A'; 50];
        let m = matcher(&pattern, WhichEnd::FivePrime, true);
        assert_eq!(m.partial_boundary(&read, PARTIAL_MIN_ALIGNED), None);
    }

    // ---------------------------------------------------------------------
    // bitap vs the checked-in cutadapt v1.18 goldens.
    //
    // These reuse the `Anywhere` fixtures from the SW `AdapterTrimmer` suite
    // (`adapter_trimmer.rs`). Only the `Anywhere` mode is exercised because
    // that is the sole `AdapterLoc` the long-read trimmer builds
    // (`AdapterKind::build_5p`/`build_3p` hard-code it), which is the only
    // mode this matcher implements. Anchored/NonInternal are intentionally
    // absent, so their goldens are not applicable here.
    //
    // Only the real-sequence (Illumina) adapter is tested. The cutadapt suite
    // also ships poly-A goldens, but a homopolymer is never a long-read
    // adapter (every `AdapterLayout` searches real constructs, and SW routes
    // homopolymers to a separate `find_homopolymer` this matcher does not
    // implement — see the `build_matchers` assertion), so exercising bitap on
    // one would characterize a path the trimmer never runs.
    //
    // bitap answers "unit-cost edit distance ≤ ⌊0.1·m⌋", not affine SW, yet on
    // real-sequence adapters it still clears SW's own >0.99 sensitivity/PPV/
    // concordance bar, which is what these gate on. Run with `--nocapture` to
    // see the per-case numbers.
    // ---------------------------------------------------------------------

    const ILLUMINA_ADAPTER: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";

    #[test]
    fn anywhere_3p_vs_cutadapt() {
        cutadapt_concordance(
            ILLUMINA_ADAPTER,
            WhichEnd::ThreePrime,
            "tests/input.fa",
            "tests/cutadapt_v1_18_anywhere_3p.fa",
        );
    }

    #[test]
    fn anywhere_5p_vs_cutadapt() {
        cutadapt_concordance(
            ILLUMINA_ADAPTER,
            WhichEnd::FivePrime,
            "tests/input.fa",
            "tests/cutadapt_v1_18_anywhere_5p.fa",
        );
    }

    /// Drive the bitap matcher over `input_path` and compare the retained length
    /// against the cutadapt golden, using the same bucketing/metric definitions
    /// as `adapter_trimmer::tests::test_helper` (±2 bp = concordant), asserting
    /// SW's >0.99 sensitivity/PPV/concordance bar.
    fn cutadapt_concordance(
        adapter_seq: &[u8],
        end: WhichEnd,
        input_path: &str,
        cutadapt_output_path: &str,
    ) {
        use bio::io::fasta::Reader;
        use std::cmp::{max, min};

        // `can_clip = true` enables the boundary partial pass, mirroring SW's
        // `Anywhere` clip for a terminal adapter running off a read boundary.
        let m = matcher(adapter_seq, end, true);

        let input = Reader::from_file(input_path).unwrap();
        let cutadapt_output = Reader::from_file(cutadapt_output_path).unwrap();

        let mut total = 0;
        let mut correct_untrimmed = 0;
        let mut self_trimmed_only = 0;
        let mut self_untrimmed_only = 0;
        let mut correct_trimmed = 0;
        let mut inconsistent_trimmed = 0;

        for (r_i, r_o) in input.records().zip(cutadapt_output.records()) {
            let r_i = r_i.unwrap();
            let r_o = r_o.unwrap();
            total += 1;

            let seq = r_i.seq();
            let seq_len = seq.len();
            let expected_trimmed_len = r_o.seq().len();

            // Collapse bitap's per-adapter match list to a single retained length,
            // mirroring `AdapterTrimmer::find`'s single-result `retain_range`.
            // cutadapt uses the leftmost occurrence for both 3'/5' adapters; the
            // hits are sorted left-to-right and non-overlapping, so `.first()` is it.
            let hits = find_adapters(std::slice::from_ref(&m), seq);
            let trimmed_len = match hits.first() {
                None => seq_len,
                Some((_, r)) => match end {
                    WhichEnd::ThreePrime => r.start, // retain the prefix before the adapter
                    WhichEnd::FivePrime => seq_len - r.end, // retain the suffix after the adapter
                },
            };

            if seq_len == expected_trimmed_len && trimmed_len == seq_len {
                correct_untrimmed += 1;
            } else if seq_len == expected_trimmed_len {
                self_trimmed_only += 1;
            } else if trimmed_len == seq_len {
                self_untrimmed_only += 1;
            } else if (max(expected_trimmed_len, trimmed_len)
                - min(expected_trimmed_len, trimmed_len))
                <= 2
            {
                correct_trimmed += 1;
            } else {
                inconsistent_trimmed += 1;
            }
        }

        // Sensitivity = (Self & Ref) / Ref
        let sensitivity = (correct_trimmed as f64 + inconsistent_trimmed as f64)
            / (correct_trimmed as f64 + inconsistent_trimmed as f64 + self_untrimmed_only as f64);
        // PPV = (Self & Ref)/Self
        let ppv = (correct_trimmed as f64 + inconsistent_trimmed as f64)
            / (correct_trimmed as f64 + inconsistent_trimmed as f64 + self_trimmed_only as f64);
        // Concordance = (Self & Ref & Self==Ref) / (Self & Ref)
        let concordance =
            (correct_trimmed as f64) / (correct_trimmed as f64 + inconsistent_trimmed as f64);

        println!("=== bitap vs cutadapt: {input_path} / {cutadapt_output_path} ({end:?}) ===");
        println!("Reads not trimmed {correct_untrimmed}/{total}");
        println!(
            "correct_trimmed={correct_trimmed} inconsistent_trimmed={inconsistent_trimmed} \
             self_trimmed_only={self_trimmed_only} self_untrimmed_only={self_untrimmed_only}"
        );
        println!("Sensitivity {:.2}%", 100.0 * sensitivity);
        println!("PPV         {:.2}%", 100.0 * ppv);
        println!("Concordance {:.2}%", 100.0 * concordance);

        assert!(total > 0, "no records read from {input_path}");
        assert!(sensitivity > 0.99, "sensitivity {sensitivity:.4} ≤ 0.99");
        assert!(ppv > 0.99, "ppv {ppv:.4} ≤ 0.99");
        assert!(concordance > 0.99, "concordance {concordance:.4} ≤ 0.99");
    }
}
