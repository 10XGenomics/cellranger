//! Analyze transcripts.

use crate::annotate::{Annotation, get_cdr3_using_ann};
use crate::refx::RefData;
use amino::{have_start, have_stop};
use debruijn::dna_string::DnaString;
use debruijn::kmer::Kmer20;
use debruijn::{Mer, Vmer};
use hyperbase::Hyper;
use itertools::{Itertools, iproduct};
use kmer_lookup::make_kmer_lookup_20_single;
use serde::{Deserialize, Serialize};
use std::cmp::max;
use std::str::FromStr;
use vdj_types::{VDJ_CHAINS, VdjChain};
use vector_utils::{lower_bound1_3, unique_sort};

const MIN_DELTA: i32 = -25;
const MIN_DELTA_IGH: i32 = -55;
const MAX_DELTA: i32 = 35;

// ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓
// TEST FOR VALID VDJ SEQUENCE
// ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq, Default)]
/// Productivity and annotation checks recorded for a contig.
pub struct ContigStatus {
    /// Whether the contig spans the expected full length.
    pub full_length: Option<bool>,
    /// Whether a V-region start codon is present.
    pub has_v_start: Option<bool>,
    /// Whether the contig sequence is in frame.
    pub in_frame: Option<bool>,
    /// Whether the contig has no premature stop codon.
    pub no_premature_stop: Option<bool>,
    /// Whether a CDR3 region was identified.
    pub has_cdr3: Option<bool>,
    /// Whether the contig has the expected size.
    pub has_expected_size: Option<bool>,
    /// Whether annotations occur in the expected order.
    pub correct_ann_order: Option<bool>,
}

impl ContigStatus {
    /// Return true if the contig is productive.
    ///
    /// A productive contig has an in-frame CDR3 of the expected size with no premature
    /// stop codon and the annotations in the expected order. Unless `allow_partial_v`
    /// is set, it must also be full length and have the V start.
    fn is_productive(&self, allow_partial_v: bool) -> bool {
        let has_v_start = self.full_length == Some(true) && self.has_v_start == Some(true);
        (allow_partial_v || has_v_start)
            && matches!(
                (
                    self.in_frame,
                    self.no_premature_stop,
                    self.has_cdr3,
                    self.has_expected_size,
                    self.correct_ann_order,
                ),
                (Some(true), Some(true), Some(true), Some(true), Some(true))
            )
    }

    fn order_by(&self) -> u16 {
        match (
            self.full_length,
            self.has_v_start,
            self.in_frame,
            self.no_premature_stop,
            self.has_cdr3,
            self.has_expected_size,
            self.correct_ann_order,
        ) {
            (
                Some(true),
                Some(true),
                Some(true),
                Some(true),
                Some(true),
                Some(true),
                Some(true),
            ) => 0,
            (Some(_), Some(_), Some(_), Some(_), Some(_), Some(_), Some(_)) => 1,
            (Some(_), Some(_), Some(_), Some(_), Some(_), Some(_), _) => 2,
            (Some(_), Some(_), Some(_), Some(_), Some(_), _, _) => 3,
            (Some(_), Some(_), Some(_), Some(_), _, _, _) => 4,
            (Some(_), Some(_), Some(_), _, _, _, _) => 5,
            (Some(_), Some(_), _, _, _, _, _) => 6,
            (Some(_), _, _, _, _, _, _) => 7,
            _ => 8,
        }
    }
}

#[derive(Clone, Copy)]
pub struct Vstart {
    ref_id: usize,
    /// Position on the contig of the first base of the V reference.
    ///
    /// Negative when the V reference starts upstream of the contig.
    tig_start: i32,
    /// Position on the contig of the first codon of the V reference that lies within
    /// the V alignment.
    first_codon: usize,
}

#[derive(Clone, Copy)]
pub struct Jstop {
    ref_id: usize,
    tig_stop: usize,
}

fn find_inframe_vdj_pair(vstarts: Vec<Vstart>, jstops: Vec<Jstop>) -> Option<(Vstart, Jstop)> {
    let mut vj_combinations: Vec<(Vstart, Jstop, i32)> = iproduct!(vstarts, jstops)
        .map(|(v, j)| (v, j, j.tig_stop as i32 - v.tig_start))
        .filter(|(_, _, n)| n > &0)
        .filter(|(_, _, n)| n % 3 == 1)
        .collect();
    vj_combinations.sort_by_key(|x| x.2);
    vj_combinations.last().map(|(v, j, _)| (*v, *j))
}

/// Return the V starts implied by V alignments that do not begin at the start of the V reference.
///
/// The start of each V reference is extrapolated from its leftmost alignment,
/// so the start position may precede the contig. A V reference begins with a start codon,
/// so the extrapolated start gives the reading frame of the V region. References that
/// do not begin with a start codon are skipped, since their frame is unknown.
fn extrapolate_vstarts(ann: &[Annotation], reference: &RefData, valid_v_type: &str) -> Vec<Vstart> {
    ann.iter()
        .filter(|a| {
            let ref_id = a.ref_id as usize;
            reference.is_v(ref_id)
                && reference.rheaders[ref_id].contains(valid_v_type)
                && have_start(&reference.refs[ref_id], 0)
        })
        .into_grouping_map_by(|a| a.ref_id)
        .min_by_key(|_, a| a.ref_start)
        .into_values()
        .sorted_by_key(|a| a.ref_id)
        .map(|a| {
            let tig_start = a.tig_start - a.ref_start;
            Vstart {
                ref_id: a.ref_id as usize,
                tig_start,
                first_codon: (tig_start + 3 * ((a.ref_start + 2) / 3)) as usize,
            }
        })
        .collect()
}

/// Evaluate the productivity criteria of a contig for one chain type.
///
/// When `allow_partial_v` is set and no V alignment begins at the start of its
/// reference, the V start is extrapolated from the leftmost V alignment. The
/// resulting status records `full_length` and `has_v_start` as false.
fn evaluate_contig_status(
    vdj_chain: VdjChain,
    ann: &[Annotation],
    reference: &RefData,
    contig: &DnaString,
    allow_partial_v: bool,
) -> Option<ContigStatus> {
    let valid_v_type = format!("{vdj_chain}V");
    let valid_j_type = format!("{vdj_chain}J");
    let rheaders = &reference.rheaders;
    let refs = &reference.refs;
    let mut vstarts: Vec<Vstart> = ann
        .iter()
        .filter(|a| reference.is_v(a.ref_id as usize))
        .filter(|a| rheaders[a.ref_id as usize].contains(&valid_v_type))
        .filter(|a| a.ref_start == 0)
        .map(|a| Vstart {
            ref_id: a.ref_id as usize,
            tig_start: a.tig_start,
            first_codon: a.tig_start as usize,
        })
        .collect();
    let v_start_observed = !vstarts.is_empty() || !allow_partial_v;
    if !v_start_observed {
        vstarts = extrapolate_vstarts(ann, reference, &valid_v_type);
    }
    let mut jstops: Vec<Jstop> = ann
        .iter()
        .filter(|a| reference.is_j(a.ref_id as usize))
        .filter(|a| rheaders[a.ref_id as usize].contains(&valid_j_type))
        .filter(|a| a.ref_start + a.match_len == refs[a.ref_id as usize].len() as i32)
        .map(|a| Jstop {
            ref_id: a.ref_id as usize,
            tig_stop: a.tig_start as usize + a.match_len as usize,
        })
        .collect();

    if !v_start_observed {
        // A productive contig must have room for a junction sequence before the end of J.
        jstops.retain(|j| j.tig_stop >= JUNCTION_LEN as usize);
    }

    if vstarts.is_empty() && jstops.is_empty() {
        return None;
    }

    let mut contig_status = ContigStatus {
        full_length: Some(v_start_observed && !vstarts.is_empty() && !jstops.is_empty()),
        ..Default::default()
    };

    // filter vstarts to require START codon
    if v_start_observed {
        vstarts.retain(|v| have_start(contig, v.tig_start as usize));
    }
    contig_status.has_v_start = match (contig_status.full_length, vstarts.is_empty()) {
        (Some(true), false) => Some(true),
        (_, _) => Some(false),
    };

    let vj_pair = find_inframe_vdj_pair(vstarts, jstops);
    contig_status.in_frame = Some(vj_pair.is_some());
    if let Some((vstart, jstop)) = vj_pair {
        contig_status.no_premature_stop = Some(
            !(vstart.first_codon..jstop.tig_stop - 3)
                .step_by(3)
                .any(|j| have_stop(contig, j)),
        );
    }

    let found_cdr3s = get_cdr3_using_ann(contig, reference, ann);
    contig_status.has_cdr3 = Some(!found_cdr3s.is_empty());

    if let (Some((vstart, jstop)), Some(cdr3)) = (vj_pair, found_cdr3s.first()) {
        let expected_len = (refs[vstart.ref_id].len() + refs[jstop.ref_id].len()) as i32
            + (3 * cdr3.aa_seq.len() as i32)
            - 20;
        let observed_len = jstop.tig_stop as i32 - vstart.tig_start;
        let delta = expected_len - observed_len;
        let min_delta = if vdj_chain == VdjChain::IGH {
            MIN_DELTA_IGH
        } else {
            MIN_DELTA
        };
        contig_status.has_expected_size = if delta < min_delta || delta > MAX_DELTA {
            Some(false)
        } else {
            Some(true)
        }
    };

    let observed_order: Vec<i32> = ann
        .iter()
        .map(|a| reference.segtype[a.ref_id as usize])
        .map(|s| match s {
            b'U' => 0,
            b'V' => 1,
            b'D' => 2,
            b'J' => 3,
            b'C' => 4,
            _ => panic!("Invalid segtype"),
        })
        .collect();
    let mut expected_order = observed_order.clone();
    expected_order.sort();
    contig_status.correct_ann_order = Some(observed_order == expected_order);

    Some(contig_status)
}

/// Determines whether a contig is productive and returns its status.
///
/// A productive contig has the V start, an open reading frame from the V start to the end of J, a
/// CDR3, and the expected V-J size and annotation order.
///
/// When `allow_partial_v` is set, a contig whose V alignment does not begin at the start of the V
/// reference is also productive when the V start extrapolated from the leftmost V alignment is in
/// frame with the end of J, no codon in that frame between the V alignment start and the end of J
/// is a stop codon, the CDR3 is found, and the extrapolated V start gives the expected V-J size.
/// The returned status records such a contig as not full length and without a V start.
/// Contigs that include the V start are evaluated as they are when the V start is required.
pub fn is_productive_contig(
    b: &DnaString,
    refdata: &RefData,
    ann: &[Annotation],
    allow_partial_v: bool,
) -> (bool, ContigStatus) {
    let statuses = VDJ_CHAINS
        .iter()
        .map(|chain| VdjChain::from_str(chain).unwrap())
        .filter_map(|chain| evaluate_contig_status(chain, ann, refdata, b, allow_partial_v));
    match best_contig_status(statuses, allow_partial_v) {
        Some(cs) => (cs.is_productive(allow_partial_v), cs),
        None => (false, ContigStatus::default()),
    }
}

/// Return the status that best describes a contig: a productive one if any chain is
/// productive, otherwise the one that passes the most criteria.
fn best_contig_status(
    statuses: impl Iterator<Item = ContigStatus>,
    allow_partial_v: bool,
) -> Option<ContigStatus> {
    statuses.min_by_key(|cs| (!cs.is_productive(allow_partial_v), cs.order_by()))
}

// ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓
// JUNCTION REGION CODE
// ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓

/// Length of the junction sequence, which ends where the right end of a J region aligns to the contig.
pub const JUNCTION_LEN: i32 = 100;

/// Given a valid contig, find the junction sequence, which we define to be the 100
/// bases ending where the right end of a J region aligns to the contig.
pub fn junction_seq(tig: &DnaString, refdata: &RefData, ann: &[Annotation], jseq: &mut DnaString) {
    let refs = &refdata.refs;
    let segtype = &refdata.segtype;
    let jstop = ann
        .iter()
        .filter_map(|a| {
            if segtype[a.ref_id as usize] == b'J'
                && (a.ref_start + a.match_len) as usize == refs[a.ref_id as usize].len()
                && a.tig_start + a.match_len >= JUNCTION_LEN
            {
                Some(a.tig_start + a.match_len)
            } else {
                None
            }
        })
        .min()
        .unwrap_or_else(|| panic!("Could not find jstop for a valid contig!"));
    let jstart = jstop - JUNCTION_LEN;
    *jseq = tig.slice(jstart as usize, jstop as usize).to_owned();
}

/// Given a valid contig, find the read support for the junction sequence.  Return a
/// pair (UMIs, nreads), consisting of the number of UMIs that cover the junction
/// sequence, and the total number of reads on those UMIs that cover the junction
/// sequence.
///
/// This is a very restrictive definition of junction support!
///
/// Note that it is possible to find zero UMIs, because each UMI individually may
/// not cover the junction.
#[derive(Default, Clone)]
pub struct JunctionSupportCore {
    /// Total number of reads on supporting UMIs.
    pub reads: i32,
    /// Number of UMIs that cover the junction sequence.
    pub umis: i32,
    /// Identifiers of UMIs that cover the junction sequence.
    pub umi_ids: Vec<i32>,
}

/// Computes read and UMI support for a junction sequence in a valid contig.
pub fn junction_supp_core(
    reads: &[DnaString],
    x: &Hyper,
    umi_id: &[i32],
    jseq: &DnaString,
) -> JunctionSupportCore {
    let mut ids = Vec::<i32>::new();
    // ◼ What we're doing here is converting a Vec<u32> into a Vec<i32>.
    // ◼ There should be a function to do that.
    for e in 0..x.h.g.edge_count() {
        for id in &x.ids[e] {
            ids.push(*id as i32);
        }
    }
    unique_sort(&mut ids);
    let tigs = vec![jseq.clone()];
    let mut kmers_plus = Vec::<(Kmer20, i32, i32)>::new();
    make_kmer_lookup_20_single(&tigs, &mut kmers_plus);
    let mut idi = 0;
    let k = x.h.k as usize;
    let mut jsupp = JunctionSupportCore::default();
    while idi < ids.len() {
        let mut idj = idi + 1;
        while idj < ids.len() && umi_id[ids[idj] as usize] == umi_id[ids[idi] as usize] {
            idj += 1;
        }
        let mut mm = Vec::<(i32, i32)>::new();
        for ida in &ids[idi..idj] {
            let b = &reads[*ida as usize];
            if b.len() < k {
                continue;
            }
            for j in 0..b.len() - k + 1 {
                let z: Kmer20 = b.get_kmer(j);
                let low = lower_bound1_3(&kmers_plus, &z) as usize;
                for kmer in &kmers_plus[low..] {
                    if kmer.0 != z {
                        break;
                    }
                    let p = kmer.2 as usize;
                    if j > 0 && p > 0 && b.get(j - 1) == jseq.get(p - 1) {
                        continue;
                    }
                    let mut len = k;
                    loop {
                        if j + len == b.len() || p + len == jseq.len() {
                            break;
                        }
                        if b.get(j + len) != jseq.get(p + len) {
                            break;
                        }
                        len += 1;
                    }
                    mm.push((p as i32, (p + len) as i32));
                }
            }
        }
        mm.sort_unstable();
        let mut cov = true;
        if mm.is_empty() || mm[0].0 > 0 {
            cov = false;
        }
        let mut reach = 0;
        for m in &mm {
            if m.0 <= reach {
                reach = max(reach, m.1);
            }
        }
        if reach < jseq.len() as i32 {
            cov = false;
        }
        if cov {
            jsupp.umis += 1;
            jsupp.reads += mm.len() as i32;
            jsupp.umi_ids.push(umi_id[ids[idi] as usize]);
        }
        idi = idj;
    }
    jsupp
}

#[cfg(test)]
mod tests {
    use super::*;

    fn status(full_length: bool, has_v_start: bool, has_cdr3: bool) -> ContigStatus {
        ContigStatus {
            full_length: Some(full_length),
            has_v_start: Some(has_v_start),
            in_frame: Some(true),
            no_premature_stop: Some(true),
            has_cdr3: Some(has_cdr3),
            has_expected_size: Some(true),
            correct_ann_order: Some(true),
        }
    }

    #[test]
    fn best_contig_status_prefers_a_productive_partial_v_chain() {
        let failed = status(true, true, false);
        let partial = status(false, false, true);
        let statuses = || [failed.clone(), partial.clone()].into_iter();
        assert_eq!(best_contig_status(statuses(), true), Some(partial.clone()));
        assert_eq!(best_contig_status(statuses(), false), Some(failed.clone()));
    }

    #[test]
    fn best_contig_status_prefers_a_full_length_productive_chain() {
        let full = status(true, true, true);
        let partial = status(false, false, true);
        let statuses = [partial, full.clone()].into_iter();
        assert_eq!(best_contig_status(statuses, true), Some(full));
    }
}
