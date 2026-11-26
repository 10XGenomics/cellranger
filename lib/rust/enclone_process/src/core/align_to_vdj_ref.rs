// Copyright (c) 2021 10X Genomics, Inc. All rights reserved.

// Align a sequence to a concatenated V(D)J reference, encouraging insertions exactly at
// junction points and deletions that bridge junction points.
//
// ASSESSMENT
//
// enclone BI=1-4,9 BUILT_IN SUBSET_JSON=subset/outs/all_contig_annotations.json
//         MIN_EXACTS=2 MAX_EXACTS=10
//
// (slow)
//
// enclone BCR=subset GVARS=d_inconsistent_%,d_inconsistent_n
//
// (fast)
//
// inconsistency rate from this = 13.33%
// sample size = 53,373
//
// If you mess with this, you can test your changes with "cargo t test_enclone_d" and
// "merge_html BUILD" and then manually examine the D gene page.  Note carefully that we do not
// want to worsen the placement of indels.  Also run the above big test.

use crate::core::alignment::{Aligner, scoring_from_scores};
use bio::alignment::AlignmentOperation::{Del, Ins, Match, Subst};
use bio::alignment::{AlignmentMode, AlignmentOperation};

// Create zero-one vectors corresponding to indel-free aligned parts of the D gene; a zero denotes
// a mismatch.

pub(crate) fn zero_one(ops: &[AlignmentOperation], start: usize, stop: usize) -> Vec<Vec<u8>> {
    let mut zos = Vec::<Vec<u8>>::new();
    {
        let mut rpos = 0;
        let mut zo = Vec::<u8>::new();
        for &om in ops {
            match om {
                Match => {
                    if rpos >= start && rpos < stop {
                        zo.push(1);
                    }
                    rpos += 1;
                }
                Subst => {
                    if rpos >= start && rpos < stop {
                        zo.push(0);
                    }
                    rpos += 1;
                }
                Del => {
                    if !zo.is_empty() {
                        zos.push(zo.clone());
                        zo.clear();
                    }
                    rpos += 1;
                }
                Ins if !zo.is_empty() => {
                    zos.push(zo.clone());
                    zo.clear();
                }
                _ => {}
            };
        }
        if !zo.is_empty() {
            zos.push(zo.clone());
        }
    }
    zos
}

// Compute a match bit score.

pub(crate) fn match_bit_score(zos: &[Vec<u8>]) -> f64 {
    let mut bits = 0.0_f64;
    for zo in zos {
        for start in 0..zo.len() {
            for stop in start + 1..=zo.len() {
                let b = &zo[start..stop];
                let n = b.len();
                let mut k = 0; // number of mismatches
                for &bz in b {
                    if bz == 0 {
                        k += 1;
                    }
                }

                // Let p be the probability that a random DNA sequence of length n will match a
                // given DNA sequence with ≤ k mismatches = sum{l=0..=k} (n choose l) * 3^l / 4^n.

                let mut sum = 0.0;
                let mut choose = 1.0;
                for l in 0..=k {
                    sum += choose;
                    choose *= (n - l) as f64;
                    choose /= (l + 1) as f64;
                    choose *= 3.0;
                }
                let p = sum / 4.0_f64.powi(n as i32);

                // Update bits.

                bits = bits.max(-p.log2());
            }
        }
    }
    bits
}

pub(crate) fn align_to_vdj_ref(
    seq: &[u8],
    vref: &[u8],
    dref: &[u8],
    d2ref: &[u8],
    jref: &[u8],
    drefname: &str, // useful for debugging
    left: bool,
) -> (Vec<AlignmentOperation>, f64) {
    // Alignment scoring parameters
    const BITS_MULTIPLIER: f64 = 2.2;
    const DEL_GAP_OPEN_AT_BOUNDARY: i32 = -60;
    const DEL_GAP_EXTEND_AT_BOUNDARY: i32 = -20;
    const GAP_EXTEND_AT_BOUNDARY: i32 = -10;
    const GAP_EXTEND: i32 = -20;
    const GAP_OPEN_AT_BOUNDARY: i32 = -50;
    const GAP_OPEN: i32 = -140;
    const MATCH: i32 = 20;
    const MISMATCH: i32 = -20;

    const ALIGN_DIV: f64 = 10.0;
    const MIN_BITS_FOR_D2: f64 = 14.0;
    const D2_PENALTY: f64 = -15.0;

    // Define scoring function.  It does not appear that the aligner is scoring in exactly the
    // intended fashion in all cases.  This is likely more of an issue for alv and alj.  The
    // problem has to do with the interpretation of being at the boundary.  This is still somewhat
    // of a problem since although we're rescoring to "fix" the problem, the aligner might have
    // chosen a suboptimal placement in the first place.
    //
    // Note handling of deletions that bridge boundaries.
    let rescore_alignment = |ops: &[AlignmentOperation]| {
        // Maintain historical re-scoring behaviour. Typically `GAP_EXT_LEN_ADJ` would be 1.
        // Gap size 1: GAP_OPEN - 1 * GAP_EXTEND
        // Gap size 2: GAP_OPEN
        // Gap size 3: GAP_OPEN + 1 * GAP_EXTEND
        // Gap size n: GAP_OPEN + (n - 2) * GAP_EXTEND
        const GAP_EXT_LEN_ADJ: i32 = 2;

        let mut score = 0_i32;
        let mut i = 0;
        let mut rpos = 0;
        let b1 = vref.len();
        let b2 = vref.len() + dref.len();
        let b3 = vref.len() + dref.len() + d2ref.len();
        while i < ops.len() {
            if ops[i] == Match {
                rpos += 1;
                score += MATCH;
                i += 1;
            } else if ops[i] == Subst {
                rpos += 1;
                score += MISMATCH;
                i += 1;
            } else if ops[i] == Ins {
                let mut j = i + 1;
                while j < ops.len() && ops[j] == Ins {
                    j += 1;
                }
                let gap_ext_len = j as i32 - i as i32 - GAP_EXT_LEN_ADJ;
                score += if (rpos == vref.len() + dref.len() + d2ref.len())
                    || (rpos == vref.len() || rpos == vref.len() + dref.len())
                {
                    GAP_OPEN_AT_BOUNDARY + gap_ext_len * GAP_EXTEND_AT_BOUNDARY
                } else {
                    GAP_OPEN + gap_ext_len * GAP_EXTEND
                };
                i = j;
            } else if ops[i] == Del {
                let mut j = i + 1;
                while j < ops.len() && ops[j] == Del {
                    j += 1;
                }
                let gap_ext_len = j as i32 - i as i32 - GAP_EXT_LEN_ADJ;
                score += if (rpos <= b1 && rpos + j - i >= b1)
                    || (rpos <= b2 && rpos + j - i >= b2)
                    || (rpos <= b3 && rpos + j - i >= b3)
                {
                    DEL_GAP_OPEN_AT_BOUNDARY + gap_ext_len * DEL_GAP_EXTEND_AT_BOUNDARY
                } else {
                    GAP_OPEN + gap_ext_len * GAP_EXTEND
                };
                rpos += j - i;
                i = j;
            }
        }
        score as f64 / ALIGN_DIV
    };

    // Build concatenation.

    let mut concat = Vec::<u8>::with_capacity(vref.len() + dref.len() + d2ref.len() + jref.len());
    concat.extend(vref);
    concat.extend(dref);
    concat.extend(d2ref);
    concat.extend(jref);

    // Set alignment score parameters, and set yclip_suffix to zero.
    // The alignment of these two sequences illustrates why:
    // TTACTGTAAAGTCATGCTCTATGATAGTCGTGGTTCTGACTACTACTACGTTATGGACGTCTGGGGC
    // TTACTGTGCGAGACAGTATTACTATGATAGTAGTGGTTATTACTACATTACTACTACTACTACGGTATGGACGTCTGGGGC
    let mut aligner = Aligner::with_scoring(scoring_from_scores(MATCH, MISMATCH).yclip_suffix(0));
    let mut gap_open_fn = vec![0_i32; concat.len() + 1];
    for (j, gap) in gap_open_fn.iter_mut().enumerate().skip(1) {
        *gap = if j == vref.len()
            || j == vref.len() + dref.len()
            || j == vref.len() + dref.len() + d2ref.len()
        {
            GAP_OPEN_AT_BOUNDARY
        } else {
            GAP_OPEN
        };
    }
    let mut gap_extend_fn = vec![0_i32; concat.len() + 1];
    for (j, gap) in gap_extend_fn.iter_mut().enumerate().skip(1) {
        *gap = if j == vref.len()
            || j == vref.len() + dref.len()
            || j == vref.len() + dref.len() + d2ref.len()
        {
            GAP_EXTEND_AT_BOUNDARY
        } else {
            GAP_EXTEND
        };
    }
    let mut al = aligner.custom_with_gap_fns(seq, &concat, &gap_open_fn, &gap_extend_fn);
    al.mode = AlignmentMode::Semiglobal;
    let mut ops = al.operations;

    // Fix alignments.

    let mut edits: Vec<(usize, AlignmentOperation)> = Vec::new();
    let mut i = 0;
    let mut pos = 0;
    let mut rpos = 0;
    let b1 = vref.len();
    let b2 = vref.len() + dref.len();
    let b3 = vref.len() + dref.len() + d2ref.len();
    let mut edited = vec![false; ops.len()];
    while i < ops.len() {
        if ops[i] == Match || ops[i] == Subst {
            pos += 1;
            rpos += 1;
            i += 1;
        } else if ops[i] == Ins {
            let mut j = i + 1;
            while j < ops.len() && ops[j] == Ins {
                j += 1;
            }
            pos += j - i;
            i = j;
        } else if ops[i] == Del {
            let mut j = i + 1;
            while j < ops.len() && ops[j] == Del {
                j += 1;
            }
            let k = j - i;
            for bi in &[b1, b2, b3] {
                let bi = *bi;

                // Maybe can shift right one.

                if rpos < bi
                    && rpos + k >= bi
                    && j < ops.len()
                    && pos < seq.len()
                    && rpos < concat.len()
                    && ops[j] == Subst
                    && seq[pos] == concat[rpos]
                {
                    edits.push((i, Match));
                    edits.push((j, Del));
                    edited[i] = true;
                    edited[j] = true;
                    break;

                // Maybe can shift left one.
                } else if rpos + k > bi
                    && i > 0
                    && ops[i - 1] == Subst
                    && seq[pos - 1] == concat[rpos + k - 1]
                    && !edited[i - 1]
                {
                    edits.push((i - 1, Del));
                    edits.push((j - 1, Match));
                    edited[i - 1] = true;
                    edited[j - 1] = true;
                    break;
                }
            }
            rpos += j - i;
            i = j;
        }
    }
    for x in &edits {
        ops[x.0] = x.1;
    }

    // Create zero-one vectors corresponding to indel-free aligned parts of the D gene; a zero
    // denotes a mismatch.  Then compute a match bit score.

    let zos1 = zero_one(&ops, vref.len(), vref.len() + dref.len());
    let zos2 = zero_one(
        &ops,
        vref.len() + dref.len(),
        vref.len() + dref.len() + d2ref.len(),
    );
    let bits1 = match_bit_score(&zos1);
    let bits2 = match_bit_score(&zos2);
    let mut bits = bits1.max(bits2);
    if !d2ref.is_empty() && bits1.min(bits2) < MIN_BITS_FOR_D2 {
        bits = 0.0;
    }

    // Add a constant times bits to the alignment score (null case handled differently).
    //
    // Note that we do not allow the null case if there is an insertion in the alignment.  In an
    // an earlier version, we allowed many more null cases, and we believe that this was distorting
    // our inconsistency scoring.  This is because calling null makes it easier to be consistent.

    if left && dref.is_empty() {
        if !ops.contains(&Ins) {
            bits = 10.0;
        } else {
            bits = -1000.0;
        }
    }
    let mut full_score = rescore_alignment(&ops) + BITS_MULTIPLIER * bits;
    if drefname.contains(':') {
        full_score += D2_PENALTY;
    }

    // Return the alignment and score.

    (ops, full_score)
}
