//! Feature barcode extraction from reads.

use super::feature_reference::FeatureType;
use crate::reference::feature_reference::{
    FeatureDef, FeatureReference, feature_ref_error, normalize_pattern_markers,
};
use crate::rna_read::RnaRead;
use anyhow::Result;
use fastq_set::{ILLUMINA_QUAL_OFFSET, WhichRead};
use itertools::Itertools;
use regex::{Regex, RegexSet};
use serde::{Deserialize, Serialize};
use std::cmp::{self, Reverse};
use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::hash::Hash;
use std::str;
use std::string::String;
use std::sync::{Arc, LazyLock};

/// Nucleotide bases.
pub const NUCLEOTIDES: &[u8] = b"ACGT";

/// Matches the `(BC)` barcode placeholder of a feature pattern.
static BC_REGEX: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"\(BC\)").unwrap());

/// Matches a feature pattern with its `(BC)` placeholder removed.
static VALID_PATTERN_REGEX: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^\^?[ACGTN]*\$?$").unwrap());

const FEATURE_CONF_THRESHOLD: f64 = 0.975;
const FEATURE_MAX_QV: u8 = 33; // cap observed QVs at this value

const REGEX_TOO_BIG_ERR: &str = "Patterns in the Feature Reference file cannot be compiled as they exceed the \
memory limit used for constructing the regular expression.  Please check your feature reference \
 file and contact support@10xgenomics.com for help.";

/// One whitelist feature reachable from a captured sub-sequence at Hamming
/// distance ≤ 1, yielded by [`for_each_feature_hit`]. `edit_pos` is `None` for an
/// exact hit, else the substituted position (which selects the quality weight);
/// `corrected` is the canonical whitelist sequence the edit reaches.
struct FeatureHit<'a, 'c> {
    observed_seq: &'a [u8],
    observed_qual: &'a [u8],
    edit_pos: Option<usize>,
    corrected: &'c [u8],
    feature_idx: FeatureIndex,
}

/// Walk `bcs`, invoking `on_hit` for every whitelist feature within Hamming
/// distance 1 of a capture: the exact hit first, then each single-substitution
/// neighbour in position × base order. The single discovery loop shared by the
/// count-based [`correct_feature_barcode`] and the count-free
/// [`enumerate_feature_edits`]; both replay this order.
fn for_each_feature_hit<'a>(
    bcs: &[(&'a [u8], &'a [u8])],
    feat_pat: &FeaturePattern,
    mut on_hit: impl FnMut(FeatureHit<'a, '_>),
) {
    for &(seq, qual) in bcs {
        // Exact hit: this edit is "100%".
        if let Some(feature_idx) = feat_pat.get_feature_index(seq) {
            on_hit(FeatureHit {
                observed_seq: seq,
                observed_qual: qual,
                edit_pos: None,
                corrected: seq,
                feature_idx,
            });
            continue;
        }
        let mut test_seq: Vec<u8> = seq.to_owned();
        for i in 0..test_seq.len() {
            let orig_base = test_seq[i];
            for base in NUCLEOTIDES {
                if *base != orig_base {
                    test_seq[i] = *base;
                    if let Some(feature_idx) = feat_pat.get_feature_index(&test_seq) {
                        on_hit(FeatureHit {
                            observed_seq: seq,
                            observed_qual: qual,
                            edit_pos: Some(i),
                            corrected: &test_seq,
                            feature_idx,
                        });
                    }
                }
            }
            test_seq[i] = orig_base;
        }
    }
}

/// The per-base edit probability weighting a Hamming-1 feature-barcode
/// candidate; `1.0` for an exact (no-edit) hit.
fn edit_probability(qual: &[u8], edit_pos: Option<usize>) -> f64 {
    match edit_pos {
        None => 1.0,
        Some(i) => {
            let qv = cmp::min(qual[i] - ILLUMINA_QUAL_OFFSET, FEATURE_MAX_QV) as f64;
            10.0_f64.powf(-qv / 10.0)
        }
    }
}

/// Reduce weighted feature-barcode candidates to the maximum-likelihood key,
/// keeping per key the single highest-likelihood entry (and its payload), and
/// return it only when its share of the total likelihood is at least
/// [`FEATURE_CONF_THRESHOLD`].
///
/// The count-based selection shared by [`correct_feature_barcode`] (keyed by the
/// corrected whitelist sequence) and [`decide_feature_edits`] (keyed by feature
/// index). The maximum is taken in `HashMap` order, so exactly-tied likelihoods
/// resolve arbitrarily.
fn max_likelihood_feature<K: Eq + Hash, P>(
    candidates: impl IntoIterator<Item = (K, f64, P)>,
) -> Option<(K, P)> {
    let mut best_per_key: HashMap<K, (f64, P)> = HashMap::new();
    let mut likelihood_sum = 0.0;
    for (key, likelihood, payload) in candidates {
        match best_per_key.entry(key) {
            Entry::Occupied(mut entry) => {
                if likelihood > entry.get().0 {
                    let (old_likelihood, _) = entry.insert((likelihood, payload));
                    likelihood_sum += likelihood - old_likelihood;
                }
            }
            Entry::Vacant(entry) => {
                entry.insert((likelihood, payload));
                likelihood_sum += likelihood;
            }
        }
    }

    let mut max_likelihood = -1.0;
    let mut best = None;
    for (key, (likelihood, payload)) in best_per_key {
        if likelihood > max_likelihood {
            max_likelihood = likelihood;
            best = Some((key, payload));
        }
    }
    best.filter(|_| (max_likelihood / likelihood_sum) >= FEATURE_CONF_THRESHOLD)
}

/// Correct a feature barcode against a feature reference.
/// * `bcs` - captured `(sequence, quality)` sub-sequences from a matched pattern
/// * `feat_pat` - the pattern whose whitelist the captures are corrected against
/// * `feat_dist` - feature barcode distribution as proportions (within-feature-type)
///
/// Returns the winning capture's `(observed sequence, observed quality, corrected
/// whitelist sequence)`.
pub fn correct_feature_barcode<'a>(
    bcs: &[(&'a [u8], &'a [u8])],
    feat_pat: &FeaturePattern,
    feat_dist: &[f64],
) -> Option<(&'a [u8], &'a [u8], Vec<u8>)> {
    let mut candidates = Vec::new();
    for_each_feature_hit(bcs, feat_pat, |hit| {
        let likelihood =
            feat_dist[hit.feature_idx] * edit_probability(hit.observed_qual, hit.edit_pos);
        candidates.push((
            hit.corrected.to_owned(),
            likelihood,
            (hit.observed_seq, hit.observed_qual),
        ));
    });
    max_likelihood_feature(candidates).map(|(corrected, (seq, qual))| (seq, qual, corrected))
}

/// The count-free half of [`correct_feature_barcode`]: the per-candidate
/// `(feature index, edit probability)` from the shared [`for_each_feature_hit`]
/// discovery, without the `feature_dist` prior. [`decide_feature_edits`] applies
/// the prior to reach the same decision.
fn enumerate_feature_edits(
    bcs: &[(&[u8], &[u8])],
    feat_pat: &FeaturePattern,
) -> Vec<FeatureEditCandidate> {
    let mut edits = Vec::new();
    for_each_feature_hit(bcs, feat_pat, |hit| {
        edits.push(FeatureEditCandidate {
            feature_idx: hit.feature_idx as u32,
            p_edit: edit_probability(hit.observed_qual, hit.edit_pos),
        });
    });
    edits
}

/// The count-based half of [`correct_feature_barcode`], applied to an
/// [`enumerate_feature_edits`] candidate list: weight each candidate by the
/// `feature_dist` prior and select via the shared [`max_likelihood_feature`],
/// returning the winning feature index. Keyed by feature index rather than by
/// corrected sequence; the two are equivalent because
/// [`FeaturePattern::has_injective_feature_indices`] holds (enforced at extractor
/// construction), so a distinct sequence within a pattern implies a distinct index.
fn decide_feature_edits(edits: &[FeatureEditCandidate], feat_dist: &[f64]) -> Option<u32> {
    max_likelihood_feature(edits.iter().map(|e| {
        (
            e.feature_idx,
            feat_dist[e.feature_idx as usize] * e.p_edit,
            (),
        )
    }))
    .map(|(feature_idx, ())| feature_idx)
}

#[derive(Eq, Copy, Clone, PartialEq)]
enum PatternType {
    Tethered,
    Untethered,
}

/// The index of a feature in the feature reference, [`FeatureDef::index`].
type FeatureIndex = usize;

/// A feature pattern for matching against reads.
pub struct FeaturePattern {
    read: WhichRead,
    regex_str: String,
    regex: Regex,
    /// Whitelist barcode sequence to feature index.
    features: HashMap<Vec<u8>, FeatureIndex>,
    /// The least feature index in `features`.
    least_feature_index: FeatureIndex,
    pattern_type: PatternType,
}

impl FeaturePattern {
    fn least_feature_index(&self) -> FeatureIndex {
        self.least_feature_index
    }

    /// True iff distinct whitelist sequences map to distinct feature indices —
    /// the sequence↔index bijection the count-free feature dedup relies on.
    ///
    /// `insert` already rejects a repeated sequence (so a sequence maps to one
    /// index); this pins the other direction (no two sequences share an index).
    /// Together they make keying the max-likelihood dedup by corrected sequence
    /// ([`correct_feature_barcode`]) or by feature index ([`decide_feature_edits`])
    /// partition candidates identically.
    fn has_injective_feature_indices(&self) -> bool {
        let mut seen = HashMap::with_capacity(self.features.len());
        self.features
            .values()
            .all(|&index| seen.insert(index, ()).is_none())
    }

    fn get_feature_index(&self, seq: &[u8]) -> Option<FeatureIndex> {
        self.features.get(seq).copied()
    }

    fn is_tethered(&self) -> bool {
        self.pattern_type == PatternType::Tethered
    }
}

impl FeaturePattern {
    fn insert(&mut self, bc_seq: Vec<u8>, feature: &FeatureDef) -> Result<()> {
        if self.features.contains_key(&bc_seq) {
            return Err(feature_ref_error(format!(
                "Found two feature definitions with the same read ('{:?}'), pattern ('{}') and \
             barcode sequence ('{}'). This combination of values must be unique for each row \
             in the feature definition file.",
                self.read,
                feature.pattern,
                String::from_utf8_lossy(&bc_seq)
            )));
        }

        self.features.insert(bc_seq, feature.index);
        self.least_feature_index = self.least_feature_index.min(feature.index);
        Ok(())
    }
}

/// Extract features from reads.
pub struct FeatureExtractor {
    reference: Arc<FeatureReference>,
    patterns: HashMap<(FeatureType, WhichRead), (RegexSet, Vec<FeaturePattern>)>,
    feature_dist: Option<Vec<f64>>,
}

/// Data extracted from a feature barcode read.
#[derive(Debug, Serialize, Deserialize)]
pub struct FeatureData {
    /// The barcode sequence as observed.
    #[serde(with = "serde_bytes")]
    pub barcode: Vec<u8>,
    /// The corrected barcode sequence if correction was applied.
    #[serde(with = "serde_bytes")]
    pub corrected_barcode: Option<Vec<u8>>,
    /// Quality scores for the barcode.
    #[serde(with = "serde_bytes")]
    pub qual: Vec<u8>,
    /// Feature IDs matched: (index, string ID).
    pub ids: Vec<(usize, String)>,
}

/// The feature-barcode sub-sequences captured from one matched pattern, borrowed
/// from the read. Produced by the count-free [`FeatureExtractor::enumerate`] and
/// consumed by the count-based [`FeatureExtractor::decide`]; the pair composes to
/// [`FeatureExtractor::match_read`].
pub struct CaptureGroup<'a> {
    feature_type: FeatureType,
    which_read: WhichRead,
    pattern_index: usize,
    /// `(sub-sequence, quality)` captures in pattern-capture order.
    bcs: Vec<(&'a [u8], &'a [u8])>,
}

/// One count-free feature-barcode correction candidate for a capture group: a
/// whitelist feature reachable from a captured sub-sequence at Hamming distance
/// ≤ 1, tagged with the per-base edit probability the count-based decision
/// weights it by. `p_edit == 1.0` marks an exact (uncorrected) whitelist hit.
///
/// Produced by [`enumerate_feature_edits`] in [`for_each_feature_hit`] discovery
/// order and decided by [`decide_feature_edits`].
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct FeatureEditCandidate {
    /// The feature index in the reference.
    pub feature_idx: u32,
    /// The probability of this edit being correct.
    pub p_edit: f64,
}

/// The count-free whitelist-hit outcome for one matched capture group.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub enum GroupCandidates {
    /// A lone captured sub-sequence that is an exact whitelist hit — resolves to
    /// this feature index count-free (mirrors `find_closest`'s length-1 fast
    /// path, which returns the hit without consulting the `feature_dist` prior).
    ExactHit(u32),
    /// The ordered Hamming-≤1 whitelist candidates. The count-based decision
    /// applies the `feature_dist` prior (mirrors [`correct_feature_barcode`]); an
    /// empty list means the group matched no whitelist feature.
    Corrected(Vec<FeatureEditCandidate>),
}

/// Read-free serialized feature-extraction state: the count-free whitelist-hit
/// candidates for each matched capture group. Carried on a shunt record in place
/// of the feature-bearing read; RESCUE_SHUNTED_READS applies the `feature_dist`
/// prior via [`FeatureExtractor::decide_candidates_feature`], reproducing the
/// align-first feature assignment (`match_read` filtered to a single confident
/// whitelist hit) exactly.
///
/// The raw non-whitelist pattern captures are dropped: the align-first path
/// resolves a feature only when exactly one group yields a whitelist hit, so
/// `decide`'s raw `pattern_matches` fallback (which carries no whitelist index)
/// can never produce a mapped feature and need not be carried.
#[derive(Serialize, Deserialize, Clone, Debug, Default, PartialEq)]
pub struct FeatureCandidates {
    groups: Vec<GroupCandidates>,
}

impl FeatureExtractor {
    /// Construct a feature extractor from a feature reference.
    pub fn new(
        feature_ref: Arc<FeatureReference>,
        feature_dist: Option<Vec<f64>>,
    ) -> Result<FeatureExtractor> {
        // Patterns grouped by (feature type, read), then keyed by regex.
        let mut patterns: HashMap<(FeatureType, WhichRead), HashMap<String, FeaturePattern>> =
            HashMap::new();

        // Compiled tethered patterns keyed by (pattern, barcode length), which
        // many features typically share.
        let mut compiled_patterns: HashMap<(&str, usize), (Regex, String)> = HashMap::new();
        let mut bare_patterns = HashMap::new();
        for fd in &feature_ref.feature_defs {
            if fd.feature_type == FeatureType::Gene {
                continue;
            }

            FeatureExtractor::validate_sequence(fd.sequence.as_bytes())?;

            // we prefer longer patterns, but bundle all bare barcodes of the
            //   same length together
            if fd.pattern == "(BC)" {
                bare_patterns
                    .entry((fd.feature_type, fd.read, fd.sequence.len()))
                    .or_insert_with(Vec::new)
                    .push(fd);
                continue;
            }

            let (regex, regex_str) = match compiled_patterns.entry((&fd.pattern, fd.sequence.len()))
            {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => {
                    let (regex, regex_str, _) =
                        FeatureExtractor::compile_pattern(&fd.pattern, fd.sequence.len())?;
                    entry.insert((regex, regex_str))
                }
            };
            FeatureExtractor::insert(
                &mut patterns,
                fd.feature_type,
                fd.read,
                regex_str,
                regex,
                fd.sequence.as_bytes().to_owned(),
                fd,
                PatternType::Tethered,
            )?;
        }

        for ((feature_type, read, _), fds) in bare_patterns {
            let (regex, regex_str, _) = FeatureExtractor::compile_bare_patterns(fds.as_slice())?;
            for &fd in &fds {
                FeatureExtractor::insert(
                    &mut patterns,
                    feature_type,
                    read,
                    &regex_str,
                    &regex,
                    fd.sequence.as_bytes().to_owned(),
                    fd,
                    PatternType::Untethered,
                )?;
            }
        }

        let patterns: HashMap<(FeatureType, WhichRead), (RegexSet, Vec<FeaturePattern>)> = patterns
            .into_iter()
            .map(|(r, pats)| {
                let mut pats: Vec<_> = pats.into_values().collect();
                // Sort the per-group patterns deterministically so a pattern's
                // index within the group is stable: `enumerate` indexes this
                // `Vec` by position, and `HashMap` iteration yields a
                // nondeterministic order. `match_read`'s result is order-
                // independent regardless (the cross-pattern tie-break is unique
                // via `Reverse(feat_idx)`), so this only makes the intermediate
                // ordering reproducible.
                pats.sort_by(|a, b| {
                    a.regex_str
                        .cmp(&b.regex_str)
                        .then_with(|| a.least_feature_index().cmp(&b.least_feature_index()))
                });
                let regex_set: Result<RegexSet> = RegexSet::new(pats.iter().map(|x| &x.regex_str))
                    .map_err(|e| match e {
                        regex::Error::CompiledTooBig(_) => feature_ref_error(REGEX_TOO_BIG_ERR),
                        _ => anyhow::Error::from(e),
                    });
                anyhow::Ok((r, (regex_set?, pats)))
            })
            .try_collect()?;

        debug_assert!(
            patterns.values().all(|(_, pats)| pats
                .iter()
                .all(FeaturePattern::has_injective_feature_indices)),
            "a feature pattern maps one feature index to multiple whitelist sequences; the \
             sequence-keyed and index-keyed feature dedup would then diverge on likelihood ties"
        );

        Ok(FeatureExtractor {
            reference: feature_ref,
            patterns,
            feature_dist,
        })
    }

    /// The feature reference this extractor matches against.
    pub fn reference(&self) -> &FeatureReference {
        &self.reference
    }

    #[expect(clippy::too_many_arguments)]
    fn insert(
        pats: &mut HashMap<(FeatureType, WhichRead), HashMap<String, FeaturePattern>>,
        feature_type: FeatureType,
        read: WhichRead,
        regex_str: &str,
        regex: &Regex,
        bc_seq: Vec<u8>,
        feature: &FeatureDef,
        pattern_type: PatternType,
    ) -> Result<()> {
        let group = pats.entry((feature_type, read)).or_default();
        if let Some(pat) = group.get_mut(regex_str) {
            return pat.insert(bc_seq, feature);
        }
        let mut pat = FeaturePattern {
            read,
            regex_str: regex_str.to_string(),
            regex: regex.clone(),
            features: HashMap::new(),
            least_feature_index: FeatureIndex::MAX,
            pattern_type,
        };
        pat.insert(bc_seq, feature)?;
        group.insert(regex_str.to_string(), pat);
        Ok(())
    }

    fn compile_bare_patterns(pats: &[&FeatureDef]) -> Result<(Regex, String, String)> {
        // here we support bare "(BC)" definitions, using a group that matches N versions of the
        // barcode, one each for each position to allow for hamming-1 errors
        let parts: Vec<_> = pats
            .iter()
            .flat_map(|&fd| {
                let length = fd.sequence.len();
                (0..length)
                    .map(move |i| format!("{}.{}", &fd.sequence[0..i], &fd.sequence[(i + 1)..]))
            })
            .collect();
        let pat = format!("({})", parts.join("|"));
        Ok((Regex::new(&pat)?, pat, "(BC)".to_string()))
    }

    fn compile_pattern(orig_pat: &str, length: usize) -> Result<(Regex, String, String)> {
        // bare patterns are handled elsewhere
        assert_ne!(orig_pat, "(BC)");

        // We previously only supported the regex ^/$ markers for start and end,
        // but in order to be more human-friendly, we now also support 5p and 3p too
        // replace them here to make a valid regex
        let pat = normalize_pattern_markers(orig_pat);
        let check_pattern = BC_REGEX.replace(&pat, "");

        if !(VALID_PATTERN_REGEX.is_match(&check_pattern) && orig_pat.matches("(BC)").count() == 1)
        {
            return Err(feature_ref_error(format!(
                "Invalid pattern: '{check_pattern}'. The pattern must optionally start with '5P', \
             optionally end with '3P', contain exactly one instance of the string '(BC)' and \
             otherwise contain only the characters A, C, G, T, and N."
            )));
        }

        // TODO: should be [ACGTN]?
        let pat = pat.replace('N', ".");

        let bc_match = format!("(.{{{length},{length}}})");

        let pat = BC_REGEX.replace::<&str>(&pat, &bc_match).to_string();

        Ok((Regex::new(&pat)?, pat, orig_pat.to_string()))
    }

    fn validate_sequence(seq: &[u8]) -> Result<()> {
        if !seq.is_empty() && seq.iter().all(|b| b"ACGTN".contains(b)) {
            Ok(())
        } else {
            Err(feature_ref_error(format!(
                "Invalid sequence: '{}'. The only allowed characters are A, C, G, T, and N.",
                str::from_utf8(seq)?
            )))
        }
    }

    /// Extract the feature bc sequence from the read.
    ///
    /// Composed of the count-free capture pass ([`Self::enumerate`]) and the
    /// count-based decision ([`Self::decide`]); splitting them lets one caller
    /// serialize the capture output and apply the `feature_dist` prior later via
    /// the same [`Self::decide`].
    pub fn match_read(&self, read: &RnaRead) -> Option<FeatureData> {
        self.decide(&self.enumerate(read))
    }

    /// Count-free pass: run the feature pattern(s) over the read and collect the
    /// captured feature-barcode sub-sequences per matched pattern. Does not touch
    /// the whitelist or the `feature_dist` prior.
    pub fn enumerate<'a>(&self, read: &'a RnaRead) -> Vec<CaptureGroup<'a>> {
        let mut groups = vec![];
        for (&(feature_type, which_read), (regset, patterns)) in &self.patterns {
            if read.library_type != feature_type.into() {
                continue;
            }

            let seq = read.seq(which_read).unwrap();
            let qual = read.qual(which_read).unwrap();

            let s = str::from_utf8(seq).unwrap();

            // these are guaranteed to always be in ascending order of index
            for pattern_index in &regset.matches(s) {
                let pat = &patterns[pattern_index];
                let mut bcs = vec![];
                let mut offset = 0;
                // captures_iter is non-overlapping, so do this instead
                while let Some(cap) = pat.regex.captures(&s[offset..]) {
                    let mat = cap.get(1).unwrap();
                    let bc = mat.as_str().as_bytes();
                    let start = mat.start() + offset;
                    let end = mat.end() + offset;
                    let q = &qual[start..end];
                    bcs.push((bc, q));
                    // pushing the next iteration to start just after this match
                    //   gets us around the non-overlapping limitation
                    offset += mat.start() + 1;
                    // tethered features get only the first chance
                    if pat.is_tethered() {
                        break;
                    }
                }
                groups.push(CaptureGroup {
                    feature_type,
                    which_read,
                    pattern_index,
                    bcs,
                });
            }
        }
        groups
    }

    /// Count-free feature capture for the shunt path: for each matched pattern,
    /// resolve its whitelist-hit candidates without the `feature_dist` prior.
    ///
    /// A lone captured sub-sequence that is an exact whitelist hit resolves
    /// count-free ([`GroupCandidates::ExactHit`], mirroring `find_closest`'s
    /// length-1 fast path); every other group carries its ordered Hamming-≤1
    /// whitelist candidate list ([`GroupCandidates::Corrected`]) for the deferred
    /// count-based decision in RESCUE_SHUNTED_READS.
    pub fn enumerate_candidates(&self, read: &RnaRead) -> FeatureCandidates {
        FeatureCandidates {
            groups: self
                .enumerate(read)
                .into_iter()
                .map(|g| {
                    let (_, patterns) = &self.patterns[&(g.feature_type, g.which_read)];
                    let pat = &patterns[g.pattern_index];
                    // `find_closest` returns a length-1 exact hit without the
                    // prior; represent it count-free so rescue resolves it even
                    // when the feature's abundance is zero.
                    if g.bcs.len() == 1
                        && let Some(feature_idx) = pat.get_feature_index(g.bcs[0].0)
                    {
                        GroupCandidates::ExactHit(feature_idx as u32)
                    } else {
                        GroupCandidates::Corrected(enumerate_feature_edits(&g.bcs, pat))
                    }
                })
                .collect(),
        }
    }

    /// Resolve the align-first feature index from the count-free
    /// [`FeatureCandidates`] and the `feature_dist` prior held by `self`.
    ///
    /// Equivalent to `match_read(read)` filtered to exactly one confident
    /// whitelist hit: each group's whitelist decision mirrors `find_closest`
    /// (an [`GroupCandidates::ExactHit`] resolves count-free; a
    /// [`GroupCandidates::Corrected`] list is decided by [`decide_feature_edits`]
    /// under the prior), and the read maps iff exactly one group yields a hit —
    /// to that hit's feature index. This reproduces `decide`'s `whitelist_matches`
    /// path (`ids.len() == 1`) without the read; the raw `pattern_matches`
    /// fallback contributes no whitelist index and so never maps here.
    pub fn decide_candidates_feature(&self, candidates: &FeatureCandidates) -> Option<u32> {
        let feat_dist = self.feature_dist.as_ref();
        let mut hit = None;
        for group in &candidates.groups {
            let group_hit = match group {
                GroupCandidates::ExactHit(idx) => Some(*idx),
                GroupCandidates::Corrected(edits) => {
                    feat_dist.and_then(|fd| decide_feature_edits(edits, fd))
                }
            };
            if group_hit.is_some() {
                if hit.is_some() {
                    // Two whitelist-hit groups → `ids.len() >= 2` → no confident map.
                    return None;
                }
                hit = group_hit;
            }
        }
        hit
    }

    /// Count-based decision: apply the `feature_dist`-weighted correction to the
    /// captured sub-sequences and select the feature assignment.
    ///
    /// This is the intricate, count-dependent selection shared by the inline
    /// (`match_read`) and deferred (RESCUE) paths: take the longest whitelist
    /// hits if any, else the longest raw pattern hit, else nothing.
    pub fn decide(&self, groups: &[CaptureGroup<'_>]) -> Option<FeatureData> {
        // this corresponds to the
        // lib/python/cellranger/rna/feature_ref.py:FeatureExtractor._extract_from_seq method
        // the behavior there is to take the longest whitelist hits, if any
        // or just the longest hit
        // or nothing
        // This is less than ideal, but how it was done.

        let mut pattern_matches = vec![];
        let mut whitelist_matches = vec![];

        for group in groups {
            let (_, patterns) = &self.patterns[&(group.feature_type, group.which_read)];
            let pat = &patterns[group.pattern_index];
            if let Some((bc, q, corrected_bc, feat_idx)) = self.find_closest(pat, &group.bcs) {
                whitelist_matches.push((bc, q, corrected_bc, feat_idx));
            } else {
                for &(bc, q) in &group.bcs {
                    pattern_matches.push((bc, q, pat.least_feature_index()));
                }
            }
        }

        if !whitelist_matches.is_empty() {
            let (barcode, qual, corrected_barcode, _feat_idx): (&[u8], &[u8], _, _) =
                whitelist_matches
                    .iter()
                    .max_by_key(|x| (x.2.len(), Reverse(x.3)))
                    .unwrap()
                    .clone();
            let ids = whitelist_matches
                .into_iter()
                .map(|x| (x.3, self.reference.feature_defs[x.3].id.clone()))
                .collect();
            return Some(FeatureData {
                barcode: barcode.to_owned(),
                qual: qual.to_owned(),
                corrected_barcode: Some(corrected_barcode),
                ids,
            });
        }

        if !pattern_matches.is_empty() {
            let (barcode, qual, _feat_idx): (&[u8], &[u8], _) = pattern_matches
                .into_iter()
                .max_by_key(|x| (x.0.len(), Reverse(x.2)))
                .unwrap();
            return Some(FeatureData {
                barcode: barcode.to_owned(),
                qual: qual.to_owned(),
                corrected_barcode: None,
                ids: vec![],
            });
        }

        None
    }

    #[expect(clippy::type_complexity)]
    fn find_closest<'a>(
        &self,
        pat: &FeaturePattern,
        bcs: &[(&'a [u8], &'a [u8])],
    ) -> Option<(&'a [u8], &'a [u8], Vec<u8>, FeatureIndex)> {
        if bcs.is_empty() {
            return None;
        }
        // if we have but 1 potential hit, fast-path check if it's in the list
        if bcs.len() == 1 {
            let (bc, q) = bcs[0];
            if let Some(feature_idx) = pat.get_feature_index(bc) {
                return Some((bc, q, Vec::from(bc), feature_idx));
            }
        }
        if let Some(feat_dist) = self.feature_dist.as_ref()
            && let Some((bc, q, hit)) = correct_feature_barcode(bcs, pat, feat_dist)
        {
            let feature_idx = pat.features[&hit];
            return Some((bc, q, hit, feature_idx));
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::feature_checker::compute_feature_dist;
    use crate::types::{FeatureBarcodeType, GenomeName, LibraryType};
    use arrayvec::ArrayVec;
    use barcode::BarcodeConstruct::GelBeadOnly;
    use barcode::BarcodeSegmentState::NotChecked;
    use barcode::SegmentedBarcode;
    use fastq::Record;
    use fastq_set::{ReadHeader, ReadPair, RpRange, WhichRead};
    use std::fs::File;
    use std::io::{BufReader, Cursor, Write};
    use umi::Umi;

    // helper function to build a single-record RnaRead for feature extraction tests
    fn build_feature_read(seq: &[u8], qual: &[u8], ftype: FeatureType) -> RnaRead {
        // implement a private type to hold the data for ReadPair
        struct Rec<'a> {
            seq: &'a [u8],
            qual: &'a [u8],
        }
        impl Record for Rec<'_> {
            fn seq(&self) -> &[u8] {
                self.seq
            }
            fn head(&self) -> &[u8] {
                &b"h"[..]
            }
            fn qual(&self) -> &[u8] {
                self.qual
            }
            fn write<W: Write>(&self, _: &mut W) -> std::io::Result<usize> {
                unimplemented!()
            }
        }
        RnaRead {
            read: ReadPair::new(
                [Some(Rec { seq, qual }), Some(Rec { seq, qual }), None, None],
                ReadHeader::KeepId,
            ),
            segmented_barcode: SegmentedBarcode::gel_bead_only(0, b"A", NotChecked),
            umi: Umi::new(b"A"),
            bc_range: GelBeadOnly(RpRange::new(WhichRead::R1, 0, None)),
            umi_parts: ArrayVec::new(),
            r1_range: RpRange::new(WhichRead::R1, 0, Some(seq.len())),
            r2_range: Some(RpRange::new(WhichRead::R2, 0, Some(seq.len()))),
            library_type: LibraryType::from(ftype),
            chunk_id: 0,
        }
    }

    // helper function for checking corrections
    fn correct_feature_barcode(
        fext: &FeatureExtractor,
        seq: &[u8],
        qual: &[u8],
        ftype: FeatureType,
    ) -> Option<Vec<u8>> {
        let read = build_feature_read(seq, qual, ftype);
        fext.match_read(&read).and_then(|x| x.corrected_barcode)
    }

    #[test]
    fn test_load_feature_ref() {
        let fdf_path = "test/feature/citeseq.csv";
        let rdr = BufReader::new(File::open(fdf_path).unwrap());
        let fref = FeatureReference::new(&[], None, Some(rdr), None, None, None, None).unwrap();
        let _fextr = FeatureExtractor::new(Arc::new(fref), None).unwrap();
    }

    #[test]
    fn test_bad_feature_ref() -> Result<()> {
        let fdf_path = "test/feature/CRISPR_lib.v5.500.csv";
        let rdr = BufReader::new(File::open(fdf_path)?);
        let fref = FeatureReference::new(&[], None, Some(rdr), None, None, None, None)?;
        let fextr = FeatureExtractor::new(Arc::new(fref), None);
        match fextr {
            Err(e) => assert!(e.to_string().contains(REGEX_TOO_BIG_ERR)),
            Ok(_) => panic!("Expected Error not observed"),
        }
        Ok(())
    }

    #[test]
    fn test_compile_pattern() {
        let fd = FeatureDef {
            index: 0,
            id: "ID1".to_string(),
            name: "Name1".to_string(),
            genome: GenomeName::default(),
            sequence: "ACGT".to_string(),
            pattern: "(BC)".to_string(),
            read: WhichRead::R1,
            feature_type: FeatureType::Barcode(FeatureBarcodeType::Antibody),
            tags: HashMap::new(),
        };
        let r = FeatureExtractor::compile_bare_patterns(&[&fd]).unwrap();
        assert_eq!("(.CGT|A.GT|AC.T|ACG.)", r.1);

        let r = FeatureExtractor::compile_pattern("AGTCN(BC)TTT", 5).unwrap();
        assert_eq!("AGTC.(.{5,5})TTT", r.1);

        let r = FeatureExtractor::compile_pattern("5PAGTCN(BC)TTT", 5).unwrap();
        assert_eq!("^AGTC.(.{5,5})TTT", r.1);

        let r = FeatureExtractor::compile_pattern("5PAGTCN(BC)TTT-3p", 5).unwrap();
        assert_eq!("^AGTC.(.{5,5})TTT$", r.1);

        let r = FeatureExtractor::compile_pattern("5P-AGTCN(BC)TTT3p", 5).unwrap();
        assert_eq!("^AGTC.(.{5,5})TTT$", r.1);

        let r = FeatureExtractor::compile_pattern("^AGTCN(BC)TTT$", 5).unwrap();
        assert_eq!("^AGTC.(.{5,5})TTT$", r.1);

        let r = FeatureExtractor::compile_pattern("^AGTCN(BC)TTT3$", 5);
        assert!(r.is_err());

        let r = FeatureExtractor::compile_pattern("5PAGTCN(BCTTT", 5);
        assert!(r.is_err());

        let r = FeatureExtractor::compile_pattern("5PAGTCNTTT", 5);
        assert!(r.is_err());

        let r = FeatureExtractor::compile_pattern("5PAGT(BC)CNTQTT", 5);
        assert!(r.is_err());

        let r = FeatureExtractor::compile_pattern("3PAGT(BC)CNTATT", 5);
        assert!(r.is_err());

        let r = FeatureExtractor::compile_pattern("AGT(BC)CNTATT5P", 5);
        assert!(r.is_err());

        let r = FeatureExtractor::compile_pattern("AGT(BC)CNTATT^", 5);
        assert!(r.is_err());
    }

    #[test]
    fn test_correct_bare_feature() {
        let fdf_csv = r"
id,name,read,pattern,sequence,feature_type
ID1,Name1,R1,(BC),ACGT,Antibody Capture
ID2,Name2,R1,(BC),ACCT,Antibody Capture
ID3,Name3,R1,(BC),TTTT,Antibody Capture
";
        let fref = FeatureReference::new(
            &[],
            None,
            Some(Cursor::new(fdf_csv.as_bytes())),
            None,
            None,
            None,
            None,
        )
        .unwrap();
        let fdist = compute_feature_dist(vec![1i64, 10, 10], &fref).unwrap();
        let fext = FeatureExtractor::new(Arc::new(fref), Some(fdist)).unwrap();
        let correct_feature_barcode =
            |seq, qual, ftype| correct_feature_barcode(&fext, seq, qual, ftype);

        // matches two patterns, but cannot choose b/c of 97.5% threshold
        let r = correct_feature_barcode(
            b"ACTT",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        assert_eq!(r, None);

        // also _perfectly_ matches two patterns, but still no dice
        let r = correct_feature_barcode(
            b"ACCTTTT",
            b"IIIIIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        assert_eq!(r, None);

        let r = correct_feature_barcode(
            b"ACGT",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        assert_eq!(r, Some(b"ACGT".to_vec()));

        let r = correct_feature_barcode(
            b"ACCT",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        assert_eq!(r, Some(b"ACCT".to_vec()));

        let r = correct_feature_barcode(
            b"TTTT",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        assert_eq!(r, Some(b"TTTT".to_vec()));

        let r = correct_feature_barcode(
            b"TTTA",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        assert_eq!(r, Some(b"TTTT".to_vec()));
    }

    #[test]
    fn test_load_feature_dist() {
        let fdf_csv = r"
id,name,read,pattern,sequence,feature_type
ID1,Name1,R1,^(BC),AA,Antibody Capture
ID2,Name1,R1,^(BC),AT,Antibody Capture
ID3,Name1,R1,^(BC),TA,CRISPR Guide Capture
ID4,Name1,R1,^(BC),TT,Custom
ID5,Name1,R1,^(BC),TT,Custom
ID6,Name1,R1,^(BC),TT,Custom
";
        let fref = FeatureReference::new(
            &[],
            None,
            Some(Cursor::new(fdf_csv.as_bytes())),
            None,
            None,
            None,
            None,
        )
        .unwrap();

        let x = compute_feature_dist(vec![1i64, 1, 0, 9, 1, 0], &fref).unwrap();

        assert_eq!(x, vec![0.5, 0.5, 0.0, 9.0 / 10.0, 1.0 / 10.0, 0.0]);
    }

    #[test]
    fn test_correct_feature() {
        let gi_path = "test/feature/gene_index.tab";
        let _gi_file = File::open(gi_path).unwrap();

        let fdf_csv = r"
id,name,read,pattern,sequence,feature_type
ID1,N,R1,^(BC),AAAA,Antibody Capture
ID2,N,R1,^(BC),CCCC,Antibody Capture
ID3,N,R1,^(BC),GGGG,Antibody Capture
ID4,N,R1,^(BC),TTTT,CRISPR Guide Capture
ID5,N,R1,^(BC),TTTA,CRISPR Guide Capture
ID6,N,R1,^(BC),AAAT,Custom
ID7,N,R1,^(BC),AATA,Custom
ID8,N,R1,^(BC),ATAA,Custom
ID9,N,R1,^(BC),TAAA,Custom
";

        let fref = FeatureReference::new(
            &[],
            None,
            Some(Cursor::new(fdf_csv.as_bytes())),
            None,
            None,
            None,
            None,
        )
        .unwrap();
        let fdist = compute_feature_dist(vec![0i64, 10, 1, 10, 10, 10, 10, 10, 10], &fref).unwrap();
        let fext = FeatureExtractor::new(Arc::new(fref), Some(fdist)).unwrap();
        let correct_feature_barcode =
            |seq, qual, ftype| correct_feature_barcode(&fext, seq, qual, ftype);

        let (seq, qual, ftype) = (
            b"AAAT",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        let r = correct_feature_barcode(seq, qual, ftype);
        assert_eq!(r, None);

        let (seq, qual, ftype) = (
            b"CGCC",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        let r = correct_feature_barcode(seq, qual, ftype);
        assert_eq!(r, Some(b"CCCC".to_vec()));

        let (seq, qual, ftype) = (
            b"TTTA",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Antibody),
        );
        let r = correct_feature_barcode(seq, qual, ftype);
        assert_eq!(r, None);

        let (seq, qual, ftype) = (
            b"TTTC",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Crispr),
        );
        let r = correct_feature_barcode(seq, qual, ftype);
        assert_eq!(r, None);

        let (seq, qual, ftype) = (
            b"AAAA",
            b"III!",
            FeatureType::Barcode(FeatureBarcodeType::Custom),
        );
        let r = correct_feature_barcode(seq, qual, ftype);
        assert_eq!(r, Some(b"AAAT".to_vec()));

        let (seq, qual, ftype) = (
            b"AAAA",
            b"I!II",
            FeatureType::Barcode(FeatureBarcodeType::Custom),
        );
        let r = correct_feature_barcode(seq, qual, ftype);
        assert_eq!(r, Some(b"ATAA".to_vec()));

        let (seq, qual, ftype) = (
            b"AAAA",
            b"IIII",
            FeatureType::Barcode(FeatureBarcodeType::Custom),
        );
        let r = correct_feature_barcode(seq, qual, ftype);
        assert_eq!(r, None);
    }

    /// The align-first feature index that `match_read` yields: a confident map
    /// requires exactly one whitelist hit (`ids.len() == 1`), whose feature index
    /// is `ids[0].0`.
    fn match_read_feature_idx(fext: &FeatureExtractor, read: &RnaRead) -> Option<u32> {
        fext.match_read(read)
            .filter(|data| data.ids.len() == 1)
            .map(|data| data.ids[0].0 as u32)
    }

    /// The count-free `enumerate_candidates` + count-based `decide_candidates_feature`
    /// split (run inline by ALIGN_FIRST_PROCESS_READS and RESCUE respectively) must
    /// reproduce the align-first feature index `match_read` yields — across exact
    /// hits, quality-weighted single-edit corrections, a zero-abundance exact hit
    /// (feature index 0 has count 0, exercising the count-free `ExactHit` path), and
    /// multi-candidate ambiguity that resolves to no confident map. A bincode
    /// roundtrip of the candidates must preserve the decision.
    #[test]
    fn candidate_decision_matches_match_read_feature_idx() {
        let fdf_csv = r"
id,name,read,pattern,sequence,feature_type
ID1,N,R1,^(BC),AAAA,Antibody Capture
ID2,N,R1,^(BC),CCCC,Antibody Capture
ID3,N,R1,^(BC),GGGG,Antibody Capture
ID4,N,R1,^(BC),TTTT,CRISPR Guide Capture
ID5,N,R1,^(BC),TTTA,CRISPR Guide Capture
ID6,N,R1,^(BC),AAAT,Custom
ID7,N,R1,^(BC),AATA,Custom
ID8,N,R1,^(BC),ATAA,Custom
ID9,N,R1,^(BC),TAAA,Custom
";
        let fref = FeatureReference::new(
            &[],
            None,
            Some(Cursor::new(fdf_csv.as_bytes())),
            None,
            None,
            None,
            None,
        )
        .unwrap();
        let fdist = compute_feature_dist(vec![0i64, 10, 1, 10, 10, 10, 10, 10, 10], &fref).unwrap();
        let fext = FeatureExtractor::new(Arc::new(fref), Some(fdist)).unwrap();

        let cases: &[(&[u8], &[u8], FeatureType)] = &[
            // Zero-abundance exact hit (ID1, feat_dist == 0): the count-free
            // `ExactHit` path must still resolve it.
            (
                b"AAAA",
                b"IIII",
                FeatureType::Barcode(FeatureBarcodeType::Antibody),
            ),
            // Exact hit with non-zero abundance.
            (
                b"AAAT",
                b"IIII",
                FeatureType::Barcode(FeatureBarcodeType::Antibody),
            ),
            // Single-edit corrections at various qualities.
            (
                b"CGCC",
                b"IIII",
                FeatureType::Barcode(FeatureBarcodeType::Antibody),
            ),
            (
                b"TTTA",
                b"IIII",
                FeatureType::Barcode(FeatureBarcodeType::Antibody),
            ),
            (
                b"TTTC",
                b"IIII",
                FeatureType::Barcode(FeatureBarcodeType::Crispr),
            ),
            // "AAAA" as a Custom read is one edit from all four Custom features
            // (AAAT/AATA/ATAA/TAAA) — multi-candidate ambiguity.
            (
                b"AAAA",
                b"III!",
                FeatureType::Barcode(FeatureBarcodeType::Custom),
            ),
            (
                b"AAAA",
                b"I!II",
                FeatureType::Barcode(FeatureBarcodeType::Custom),
            ),
            (
                b"AAAA",
                b"IIII",
                FeatureType::Barcode(FeatureBarcodeType::Custom),
            ),
        ];

        for &(seq, qual, ftype) in cases {
            let read = build_feature_read(seq, qual, ftype);
            let expected = match_read_feature_idx(&fext, &read);

            let candidates = fext.enumerate_candidates(&read);
            let decided = fext.decide_candidates_feature(&candidates);
            assert_eq!(
                decided,
                expected,
                "candidate decision diverged from match_read on {:?}",
                str::from_utf8(seq),
            );

            // The serialized candidates must reproduce the same decision.
            let roundtrip: FeatureCandidates =
                bincode::deserialize(&bincode::serialize(&candidates).unwrap()).unwrap();
            assert_eq!(
                fext.decide_candidates_feature(&roundtrip),
                expected,
                "bincode roundtrip changed the decision on {:?}",
                str::from_utf8(seq),
            );
        }
    }

    /// A read that matches a pattern but hits no whitelist feature falls into
    /// `decide`'s raw `pattern_matches` arm — `match_read` returns `Some` with
    /// `ids == []`, which is not a confident feature map. The align-first
    /// candidate path drops the raw captures entirely, so it must resolve to `None`.
    #[test]
    fn candidate_path_drops_raw_pattern_only_match() {
        // A tethered pattern whose lone feature "AAAA" is >1 edit from the read's
        // capture, so the whitelist arm misses and only `pattern_matches` fires.
        let fdf_csv = r"
id,name,read,pattern,sequence,feature_type
ID1,N,R1,AGTC(BC),AAAA,Custom
";
        let fref = FeatureReference::new(
            &[],
            None,
            Some(Cursor::new(fdf_csv.as_bytes())),
            None,
            None,
            None,
            None,
        )
        .unwrap();
        let fdist = compute_feature_dist(vec![1i64], &fref).unwrap();
        let fext = FeatureExtractor::new(Arc::new(fref), Some(fdist)).unwrap();

        let read = build_feature_read(
            b"AGTCCGCG",
            b"IIIIIIII",
            FeatureType::Barcode(FeatureBarcodeType::Custom),
        );

        // `match_read` matches the pattern but assigns no whitelist feature.
        let data = fext.match_read(&read).expect("pattern matched");
        assert!(data.corrected_barcode.is_none(), "must be the raw arm");
        assert!(data.ids.is_empty(), "raw arm carries no whitelist index");

        // Align-first therefore does not map the feature — the candidate path agrees.
        assert_eq!(match_read_feature_idx(&fext, &read), None);
        let candidates = fext.enumerate_candidates(&read);
        assert_eq!(fext.decide_candidates_feature(&candidates), None);
    }

    /// The count-free feature dedup keys by corrected sequence in
    /// `correct_feature_barcode` and by feature index in `decide_feature_edits`;
    /// those partition candidates identically only if, within a pattern, distinct
    /// whitelist sequences carry distinct feature indices. Every built pattern —
    /// tethered and bare, across feature types — must satisfy that bijection.
    #[test]
    fn feature_patterns_have_injective_feature_indices() {
        let fdf_csv = r"
id,name,read,pattern,sequence,feature_type
ID1,N,R1,^(BC),AAAA,Antibody Capture
ID2,N,R1,^(BC),CCCC,Antibody Capture
ID3,N,R1,AGTC(BC),GGGG,Antibody Capture
ID4,N,R1,^(BC),TTTT,CRISPR Guide Capture
ID5,N,R1,^(BC),TTTA,Custom
";
        let fref = FeatureReference::new(
            &[],
            None,
            Some(Cursor::new(fdf_csv.as_bytes())),
            None,
            None,
            None,
            None,
        )
        .unwrap();
        let fdist = compute_feature_dist(vec![1i64; 5], &fref).unwrap();
        let fext = FeatureExtractor::new(Arc::new(fref), Some(fdist)).unwrap();

        let mut n_patterns = 0;
        for (_, pats) in fext.patterns.values() {
            for pat in pats {
                assert!(
                    pat.has_injective_feature_indices(),
                    "pattern {} maps one feature index to multiple whitelist sequences",
                    pat.regex_str,
                );
                n_patterns += 1;
            }
        }
        assert!(n_patterns > 0, "no feature patterns were built");
    }
}
