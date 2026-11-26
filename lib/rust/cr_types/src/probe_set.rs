//! Probe aligner

use crate::reference::probe_set_reference::{
    PROBE_SET_FILE_FORMAT, PROBE_SET_HEADER, ProbeSetError, TargetSetPath,
};
use crate::reference::reference_info::{MULTI_GENOME_SEPARATOR, ReferenceGenomes, ReferenceInfo};
use crate::types::{AlignerParam, GenomeName};
use anyhow::{Result, anyhow, bail, ensure};
use bio::alignment::distance::simd::{bounded_levenshtein, levenshtein};
use bio::alignment::pairwise::banded::Aligner as BandedAligner;
use bio::alignment::pairwise::{Aligner, MatchParams, Scoring};
use bio::alignment::{Alignment, AlignmentOperation};
use indexmap::IndexMap;
use io::open_maybe_compressed;
use itertools::{Either, Itertools, chain, zip_eq};
use lazy_static::lazy_static;
use metric::{TxHashMap, TxHasher};
use serde::{Deserialize, Serialize};
use std::cmp::{Ord, Ordering, PartialOrd, Reverse, min};
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::io::{BufRead, Write};
use std::ops::Deref;
use std::path::Path;
use std::str::FromStr;
use std::{fmt, iter};
use strum::{AsRefStr, Display, EnumString};
use tempfile::NamedTempFile;
use transcriptome::{Gene, Transcriptome};

/// One read half maps to a probe and the other half does not.
pub const MAPQ_HALF_MAPPED: u8 = 1;

/// Each read half maps to a different probe.
pub const MAPQ_SPLIT_MAPPED: u8 = 3;

/// Both LHS and RHS map, but the gap sequence is not within the max error of expected gap
pub const MAPQ_GAP_MAPPED_NOT_WITHIN_MAX_ERR: u8 = 5;

/// Maximum rate of error in the gap sequence. The value is chosen
/// based on the expectations that the errors in gap should be really small.
/// Will revisit this once we have more data.
pub const MAX_GAP_ERROR_RATE: f64 = 0.25;
/// Minmum number of basepairs difference allowed for gap to still be aligned
/// to the expected gap and alignment metrics to be reported.
pub const MIN_ALLOWED_GAP_ERROR: u32 = 2;

/// Return the intersection of two sorted iterators.
fn intersect_sorted_lists<I, T>(xs: I, ys: I) -> impl Iterator<Item = T>
where
    I: IntoIterator<Item = T>,
    T: Ord,
{
    let mut xs = xs.into_iter();
    let mut ys = ys.into_iter();
    iter::from_fn(move || {
        let mut opt_x = xs.next();
        let mut opt_y = ys.next();
        while let (Some(x), Some(y)) = (opt_x, opt_y) {
            match x.cmp(&y) {
                Ordering::Less => {
                    opt_x = xs.next();
                    opt_y = Some(y);
                    assert!(
                        opt_x.is_none() || &x < opt_x.as_ref().unwrap(),
                        "xs is not sorted"
                    );
                }
                Ordering::Greater => {
                    opt_x = Some(x);
                    opt_y = ys.next();
                    assert!(
                        opt_y.is_none() || &y < opt_y.as_ref().unwrap(),
                        "ys is not sorted"
                    );
                }
                Ordering::Equal => {
                    return Some(x);
                }
            }
        }
        None
    })
}

/// Deprecated probes are excluded from the filtered_feature_bc_matrix.h5.
const DEPRECATED_PROBE_ID_PREFIX: &str = "DEPRECATED_";

/// Return true if this probe ID is excluded based on its probe ID.
pub fn is_deprecated_probe(probe_id: &str) -> bool {
    probe_id.starts_with(DEPRECATED_PROBE_ID_PREFIX)
}

/// Strip deprecated prefix from the probe or gene ID.
pub(super) fn strip_deprecated_prefix(id: &str) -> &str {
    id.strip_prefix(DEPRECATED_PROBE_ID_PREFIX).unwrap_or(id)
}

// This was added in to help look for gDNA
/// Region of the gene that a probe targets.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize)]
pub enum ProbeRegion {
    /// Overlaps a splice site on the gene, likely to only be available in processed mRNA.
    Spliced,
    /// Does not overlap splice sites, presumed to be available in genome/pre+post mRNA.
    Unspliced,
    /// Undefined.
    Other,
}

impl ProbeRegion {
    /// Create a new ProbeRegion from a string.
    pub fn new(kind: &str) -> ProbeRegion {
        match kind {
            "unspliced" => ProbeRegion::Unspliced,
            "spliced" => ProbeRegion::Spliced,
            _ => ProbeRegion::Other,
        }
    }

    /// Return the string representation.
    pub fn as_str(&self) -> &'static str {
        match self {
            ProbeRegion::Unspliced => "unspliced",
            ProbeRegion::Spliced => "spliced",
            ProbeRegion::Other => "other",
        }
    }
}

impl fmt::Display for ProbeRegion {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

// do we even need the probe type?? discard it before merge if it ends up unnecessary
/// Type of probe.
#[derive(
    AsRefStr,
    Clone,
    Copy,
    Debug,
    Default,
    Deserialize,
    Display,
    EnumString,
    Eq,
    PartialEq,
    Serialize,
)]
pub enum ProbeType {
    /// RTL probe.
    #[default]
    RTL,
    /// Paired gap-align probe.
    PairedGapAlign,
    /// Unpaired gap-align probe.
    UnpairedGapAlign,
}

impl ProbeType {
    /// Classify a probe by the hyphens in its sequence.
    /// A leading or trailing hyphen marks an unpaired gap-align probe, which must have exactly
    /// one hyphen. Otherwise zero or one hyphen marks an RTL probe and two hyphens
    /// (`LHS-GAP-RHS`) mark a paired gap-align probe. More than two hyphens is an error.
    pub fn from_probe_seq(probe_id: &str, probe_seq: &str) -> Result<Self> {
        let num_hyphens = probe_seq.bytes().filter(|&b| b == b'-').count();
        if probe_seq.starts_with('-') || probe_seq.ends_with('-') {
            ensure!(
                num_hyphens == 1,
                ProbeSetError::UnpairedProbeWrongHyphens {
                    probe_id: probe_id.to_string(),
                    probe_seq: probe_seq.to_string(),
                }
            );
            return Ok(ProbeType::UnpairedGapAlign);
        }
        Ok(match num_hyphens {
            0 | 1 => ProbeType::RTL,
            2 => ProbeType::PairedGapAlign,
            3.. => bail!(ProbeSetError::TooManyHyphens {
                probe_id: probe_id.to_string(),
                probe_seq: probe_seq.to_string(),
            }),
        })
    }
}

/// A probe index and its gene.
#[derive(Clone, Debug, Eq, Deserialize, Serialize)]
pub struct Probe {
    /// The probe ID.
    pub probe_id: String,

    /// The probe sequence.
    pub probe_seq: String,

    /// The probe gene ID and name.
    pub gene: Gene,

    /// An optional boolean to indicate if the probe is included
    pub included: bool,

    /// The region of the probe
    pub region: Option<ProbeRegion>,

    /// The type of the probe.
    pub probe_type: ProbeType,

    /// Reference sequence (chromosome) name where probe is expected to map.
    pub ref_sequence_name: String,

    /// Reference sequence (chromosome) position where probe is expected to map.
    pub ref_sequence_pos: Option<usize>,

    /// CIGAR string describing expected alignment.
    pub cigar_string: String,

    /// Reference genome name.
    pub genome: GenomeName,
}

impl Probe {
    /// Return whether this probe ID is excluded based on its probe ID or `included` is false.
    pub fn is_excluded_probe(&self) -> bool {
        !self.included || is_deprecated_probe(&self.probe_id)
    }

    /// Return a record for csv.Writer::write_record.
    pub fn as_record(&self) -> [&str; 6] {
        [
            &self.gene.id,
            &self.probe_seq,
            &self.probe_id,
            if self.included { "TRUE" } else { "FALSE" },
            self.region.as_ref().map_or("", ProbeRegion::as_str),
            &self.gene.name,
        ]
    }

    /// Return the probe nucleotides, including the gap sequence, and excluding hyphens.
    pub(crate) fn nucleotides(&self) -> impl Iterator<Item = u8> {
        self.probe_seq.bytes().filter(|&b| b != b'-')
    }

    /// Return the number of probe nucleotides, including the gap sequence, and excluding hyphens.
    pub fn nucleotides_len(&self) -> usize {
        self.nucleotides().count()
    }

    /// Return the lengths of the LHS and RHS half-probe sequences, excluding any gap.
    /// One of the two lengths is zero for an unpaired gap-align probe.
    pub fn half_lengths(&self) -> Result<(usize, usize)> {
        let probe_seq = ProbeSequence::from_str(&self.probe_seq)?;
        Ok((probe_seq.lhs.len(), probe_seq.rhs.len()))
    }
}

impl PartialEq for Probe {
    /// Compare two probe IDs for equality.
    fn eq(&self, other: &Self) -> bool {
        self.probe_id == other.probe_id
    }
}

impl PartialOrd for Probe {
    /// Compare two probe IDs.
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Probe {
    /// Compare two probe IDs.
    fn cmp(&self, other: &Self) -> Ordering {
        self.probe_id.cmp(&other.probe_id)
    }
}

impl Hash for Probe {
    /// Return the hash value of this probe.
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.probe_id.hash(state);
    }
}

impl fmt::Display for Probe {
    // Output the probe ID.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.probe_id)
    }
}

/// A pair of left and right half-probe sequences.
pub struct ProbeSequence {
    /// LHS half-probe sequence.
    pub lhs: Vec<u8>,

    /// RHS half-probe sequence.
    pub rhs: Vec<u8>,

    /// Expected sequence of the optional gap.
    gap: Vec<u8>,
}

impl FromStr for ProbeSequence {
    type Err = anyhow::Error;

    fn from_str(probe_seq_str: &str) -> Result<Self> {
        let probe_seq = probe_seq_str.as_bytes();
        Ok(match probe_seq.iter().filter(|&&x| x == b'-').count() {
            0 => {
                // Skip the middle base if the sequence has odd length.
                let lhs_end = probe_seq.len() / 2;
                let rhs_start = probe_seq.len().div_ceil(2);
                ProbeSequence {
                    lhs: probe_seq[..lhs_end].to_vec(),
                    rhs: probe_seq[rhs_start..].to_vec(),
                    gap: Vec::new(),
                }
            }
            1 => {
                let (lhs, rhs) = probe_seq.split(|&x| x == b'-').collect_tuple().unwrap();
                ProbeSequence {
                    lhs: lhs.to_vec(),
                    rhs: rhs.to_vec(),
                    gap: Vec::new(),
                }
            }
            2 => {
                let (lhs, gap, rhs) = probe_seq.split(|&x| x == b'-').collect_tuple().unwrap();
                ProbeSequence {
                    lhs: lhs.to_vec(),
                    rhs: rhs.to_vec(),
                    gap: gap.to_vec(),
                }
            }
            3.. => bail!("Too many hyphens in probe sequence: {probe_seq_str}"),
        })
    }
}

/// A map of probes to probe sequences, kept in sorted-by-probe-ID order.
type ProbeToSeqMap = IndexMap<Probe, ProbeSequence>;

/// A probe index.
type ProbeIndex = usize;

/// A map of probe IDs to integer probe indices.
type ProbeIDToIndex = TxHashMap<String, ProbeIndex>;

/// A map of half-probe sequences to a set of probes.
type SeqToProbeMap = TxHashMap<Vec<u8>, Vec<Probe>>;

/// k-mer length used for candidate seeding in the indel fallback aligner.
const SEED_KMER_LEN: usize = 12;

/// Maximum number of candidate probes to consider in the Smith-Waterman fallback.
const MAX_CANDIDATES: usize = 10;

/// Absolute gap in k-mer hit count below the leading candidate within which a trailing
/// candidate is retained for Smith-Waterman fallback scoring.
///
/// Set to 8 based on empirical data to optimize the accuracy-efficiency trade-off.
/// This threshold preserves >99% of true non-leader winners (observed p99 k-mer gap <= 5 for SBX
/// and <= 3 for ILMN) while aggressively pruning trailing candidates when the leader
/// wins (median k-mer gap 26; covers 96% of SBX and 76% of ILMN reads).
const MAX_KMER_COUNT_DIFFERENCE: usize = 8;

/// A seed k-mer.
type SeedKmer = [u8; SEED_KMER_LEN];

/// The metadata associated with a probe set reference.
pub struct ProbeSetReferenceMetadata(HashMap<String, String>);

impl Deref for ProbeSetReferenceMetadata {
    type Target = HashMap<String, String>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl ProbeSetReferenceMetadata {
    /// Read probe set reference metadata from a file, which may be local or
    /// remote.
    pub fn load_from(path: &TargetSetPath) -> Result<Self> {
        Ok(Self(read_csv_comment_metadata_from_reader(
            path.open_maybe_compressed()?,
        )?))
    }

    /// Return true if the this metadata contains probe_set_file_format.
    pub fn is_probe_set_metadata(&self) -> bool {
        self.0.contains_key("probe_set_file_format")
    }

    /// Return the reference_genome as seen in the metadata.
    pub fn reference_genome(&self) -> &str {
        &self["reference_genome"]
    }

    /// Return the reference_genome split by MULTI_GENOME_SEPARATOR collected into a Vec.
    pub fn reference_genomes(&self) -> Vec<GenomeName> {
        self["reference_genome"]
            .split(MULTI_GENOME_SEPARATOR)
            .map(GenomeName::from)
            .collect()
    }

    /// Return the reference_version as seen in the metadata.
    pub fn reference_version(&self) -> &str {
        &self["reference_version"]
    }

    /// Return the panel_name as seen in the metadata.
    pub fn panel_name(&self) -> &str {
        &self["panel_name"]
    }

    /// Return the panel_type as seen in the metadata.
    pub fn panel_type(&self) -> &str {
        &self["panel_type"]
    }

    fn write_to<W: Write>(&self, mut writer: W) -> Result<()> {
        for (key, value) in self.0.iter().sorted_by(|(a, _), (b, _)| a.cmp(b)) {
            writeln!(writer, "#{key}={value}")?;
        }
        Ok(())
    }
}

/// A probe set reference.
/// The CSV comments contain metadata.
/// ```csv
/// #probe_set_file_format=1.0
/// #panel_name=Visium Human Transcriptome Probe Set
/// #panel_type=predesigned
/// #reference_genome=GRCh38
/// #reference_version=2020-A
/// ```
pub struct ProbeSetReference {
    /// key=value metadata headers
    pub metadata: ProbeSetReferenceMetadata,

    /// The minimum alignment score threshold.
    transcriptome_min_score: usize,

    /// The reference genome names
    pub genomes: Vec<GenomeName>,

    /// The length of a probe's left-hand side half.
    /// All LHS probe half sequences must have the same length.
    lhs_length: usize,

    /// The length of a probe's right-hand side half.
    /// All RHS probe half sequences must have the same length.
    rhs_length: usize,

    /// The maximum length of a gap sequence in a gap aligned probe set.
    /// Defaults to 0 for non-gap-aligned probe sets.
    max_gap_length: usize,

    /// The map of probes to probe sequences.
    probe_to_seq: ProbeToSeqMap,

    /// The map of probes to integer indices, sorted by probe ID.
    probe_id_to_index: ProbeIDToIndex,

    /// The map of left probe sequences to probes.
    lhs_seq_to_probe: SeqToProbeMap,

    /// The map of right probe sequences to probes.
    rhs_seq_to_probe: SeqToProbeMap,

    /// k-mer index mapping 12-mers of the full 50 bp probe sequence to probe indices.
    kmer_to_probe_idx: TxHashMap<SeedKmer, Vec<ProbeIndex>>,

    /// True if this probe set contains one or more gap aligned probes.
    pub has_gap_probes: bool,

    /// True if the probe set contains one or more unpaired gap probes.
    pub has_unpaired_gap_probes: bool,

    /// True if the probe set does not have any paired gap probes
    pub has_no_paired_gap_probes: bool,
}

pub const LHS_START: usize = 0;

/// Scoring parameters shared by the SW fallback aligner and the kmer-based
/// alignment path, ensuring both paths report scores on the same numeric scale.
pub(crate) const PROBE_ALIGNMENT_MATCH_SCORE: i32 = 1;
pub(crate) const PROBE_ALIGNMENT_MISMATCH_SCORE: i32 = -1;
pub(crate) const PROBE_ALIGNMENT_GAP_OPEN_SCORE: i32 = -2;
pub(crate) const PROBE_ALIGNMENT_GAP_EXTEND_SCORE: i32 = -1;

/// K-mer length for seeding the banded SW fallback aligner's backbone.
pub(crate) const PROBE_ALIGNMENT_BAND_K: usize = SEED_KMER_LEN;
/// Half-width of the band searched around the k-mer backbone.
pub(crate) const PROBE_ALIGNMENT_BAND_W: usize = 6;

/// Build the SW scoring for a probe alignment, applying free 3′ clipping only
/// where the read/probe lengths differ:
/// - read shorter → free probe-3′ clip (`yclip_suffix`)
/// - read longer  → free read-3′ clip  (`xclip_suffix`)
/// - equal lengths → no free clipping
pub(crate) fn probe_alignment_scoring(read_len: usize, probe_len: usize) -> Scoring<MatchParams> {
    let base = Scoring::from_scores(
        PROBE_ALIGNMENT_GAP_OPEN_SCORE,
        PROBE_ALIGNMENT_GAP_EXTEND_SCORE,
        PROBE_ALIGNMENT_MATCH_SCORE,
        PROBE_ALIGNMENT_MISMATCH_SCORE,
    );
    match read_len.cmp(&probe_len) {
        Ordering::Less => base.yclip_suffix(0),
        Ordering::Greater => base.xclip_suffix(0),
        Ordering::Equal => base,
    }
}

/// Anchor scores and read-coordinate boundaries extracted from a fallback SW
/// alignment of a read against a probe's full sequence.
struct FallbackAnchors {
    /// Score over the LHS only.
    lhs_score: i32,
    /// Score over the RHS only.
    rhs_score: i32,
    /// Edit distance (substitutions, insertions and deletions) over the LHS only.
    lhs_edit_distance: u32,
    /// Edit distance (substitutions, insertions and deletions) over the RHS only.
    rhs_edit_distance: u32,
    /// Read position where the LHS ends (start of the gap).
    lhs_end: usize,
    /// Read position where the RHS begins (end of the gap).
    rhs_start: usize,
    /// Read position where the RHS ends (start of any 3' read overhang).
    rhs_end: usize,
}

impl FallbackAnchors {
    /// Validates the LHS/RHS scores against the required thresholds.
    fn valid_total_score(&self, min_score: i32) -> Option<i32> {
        let total = self.lhs_score + self.rhs_score;

        if self.lhs_score > 0 && self.rhs_score > 0 && total >= min_score {
            Some(total)
        } else {
            None
        }
    }
}

/// Walk a semi-global fallback alignment, scoring only the LHS and RHS anchor
/// regions and recording the read-coordinate boundaries of each half.
///
/// Uses affine gap scoring matching the SW aligner: the first base of a gap
/// pays `GAP_OPEN` (-2) and each additional base pays `GAP_EXTEND` (-1).
fn fallback_alignment_anchors(
    ops: &[AlignmentOperation],
    lhs_len: usize,
    gap_len: usize,
    rhs_len: usize,
) -> FallbackAnchors {
    let gap_end = lhs_len + gap_len;
    let probe_len = lhs_len + gap_len + rhs_len;

    let mut read_pos = 0usize;
    let mut probe_pos = 0usize;
    let mut lhs_score = 0i32;
    let mut rhs_score = 0i32;
    let mut lhs_edit_distance = 0u32;
    let mut rhs_edit_distance = 0u32;

    let mut lhs_end = None;
    let mut rhs_start = None;
    let mut rhs_end = None;
    let mut prev_op: Option<&AlignmentOperation> = None;

    for op in ops {
        let is_edit = matches!(
            op,
            AlignmentOperation::Subst | AlignmentOperation::Ins | AlignmentOperation::Del
        );
        let (delta, read_adv, probe_adv) = match op {
            AlignmentOperation::Match => (PROBE_ALIGNMENT_MATCH_SCORE, 1usize, 1usize),
            AlignmentOperation::Subst => (PROBE_ALIGNMENT_MISMATCH_SCORE, 1, 1),
            // Gap ops: first base of a new gap pays GAP_OPEN; continuation pays GAP_EXTEND.
            AlignmentOperation::Ins => {
                let d = if matches!(prev_op, Some(AlignmentOperation::Ins)) {
                    PROBE_ALIGNMENT_GAP_EXTEND_SCORE
                } else {
                    PROBE_ALIGNMENT_GAP_OPEN_SCORE
                };
                (d, 1, 0)
            }
            AlignmentOperation::Del => {
                let d = if matches!(prev_op, Some(AlignmentOperation::Del)) {
                    PROBE_ALIGNMENT_GAP_EXTEND_SCORE
                } else {
                    PROBE_ALIGNMENT_GAP_OPEN_SCORE
                };
                (d, 0, 1)
            }
            &AlignmentOperation::Xclip(n) => (0, n, 0), // clipped read (3' overhang)
            &AlignmentOperation::Yclip(n) => (0, 0, n), // free probe clip
        };

        // Attribute the op to an anchor by the current probe position; skip the gap.
        if probe_pos < lhs_len {
            lhs_score += delta;
            lhs_edit_distance += u32::from(is_edit);
        } else if probe_pos >= gap_end {
            rhs_score += delta;
            // Read bases past the 3' end of the probe are a soft clip, not edits.
            rhs_edit_distance += u32::from(is_edit && probe_pos < probe_len);
        }

        probe_pos += probe_adv;
        read_pos += read_adv;
        prev_op = Some(op);

        // Capture the read position the first time probe_pos crosses each boundary.
        if lhs_end.is_none() && probe_pos >= lhs_len {
            lhs_end = Some(read_pos);
        }
        if rhs_start.is_none() && probe_pos >= gap_end {
            rhs_start = Some(read_pos);
        }
        if rhs_end.is_none() && probe_pos >= probe_len {
            rhs_end = Some(read_pos);
        }
    }

    FallbackAnchors {
        lhs_score,
        rhs_score,
        lhs_edit_distance,
        rhs_edit_distance,
        lhs_end: lhs_end.unwrap_or(0),
        rhs_start: rhs_start.unwrap_or(0),
        rhs_end: rhs_end.unwrap_or(0),
    }
}

/// Estimated resident bytes per probe of a loaded [`ProbeSetReference`], including a
/// [`FeatureReference`](crate::reference::feature_reference::FeatureReference) when each
/// probe is its own gene. Calibrated on 50 bp RTL probes; longer probes carry
/// proportionally more seed k-mers.
const PROBE_SET_REFERENCE_BYTES_PER_PROBE: usize = 3900;

impl ProbeSetReference {
    /// Return the estimated resident memory in bytes of the probe set reference
    /// constructed from `target_set`, without constructing it.
    pub fn estimate_mem_bytes(target_set: &TargetSetPath) -> Result<usize> {
        Ok(Self::estimate_mem_bytes_for_probes(
            target_set.count_probes()?,
        ))
    }

    /// Return the estimated resident memory in bytes of a probe set reference with `probes` probes.
    pub fn estimate_mem_bytes_for_probes(probes: usize) -> usize {
        probes * PROBE_SET_REFERENCE_BYTES_PER_PROBE
    }

    /// Align a half read to the probe set reference, allowing up to one mismatch.
    /// Return no match if there is more than one possible match.
    fn align_half_read<'a>(
        &self,
        seq_to_probe: &'a SeqToProbeMap,
        seq: &[u8],
    ) -> Option<(&'a [Probe], i32, u32)> {
        const BASES: [u8; 4] = *b"ACGT";

        if seq.len() < min(self.lhs_length, self.rhs_length) {
            // Half read sequence is shorter than half probe sequence.
            return None;
        }

        if let Some(probes) = seq_to_probe.get(seq) {
            // Return the perfect match.
            return Some((probes, seq.len() as i32, 0));
        }

        let mut first_match = None;
        let mut mutant_seq = seq.to_vec();
        for (pos, &orig_nt) in seq.iter().enumerate() {
            for mutant_nt in BASES {
                if mutant_nt != orig_nt {
                    mutant_seq[pos] = mutant_nt;
                    match (first_match, seq_to_probe.get(&mutant_seq)) {
                        (_, None) => (),
                        (None, Some(probes)) => first_match = Some(probes.as_slice()),
                        (Some(_), Some(_)) => return None, // Multiple matches, so return none.
                    }
                }
            }
            mutant_seq[pos] = orig_nt;
        }
        if let Some(probes) = first_match {
            let mismatches = 1u32;
            let matches = seq.len() as i32 - mismatches as i32;
            let score = PROBE_ALIGNMENT_MATCH_SCORE * matches
                + PROBE_ALIGNMENT_MISMATCH_SCORE * mismatches as i32;
            Some((probes, score, mismatches))
        } else {
            None
        }
    }

    /// Align a read to the probe set reference. Half-mapped or unmapped reads are
    /// recovered via a Smith-Waterman fallback against a candidate probe set.
    pub fn align_probe_read(&self, seq: &[u8]) -> MappedProbe {
        if seq.len() < min(self.lhs_length, self.rhs_length) {
            // Read sequence is shorter than half the probe sequence.
            return MappedProbe::new(None, None);
        }
        let kmer = self.find_probe_kmer(seq);
        let mut mapped_probe = {
            let mut candidates = self.sw_fallback_candidates(seq, &kmer, true).peekable();
            if candidates.peek().is_none() {
                drop(candidates);
                kmer.into_mapped_probe(self.lhs_length, self.rhs_length)
            } else {
                self.align_probe_read_fallback(seq, candidates)
                    .unwrap_or_else(|| kmer.into_mapped_probe(self.lhs_length, self.rhs_length))
            }
        };

        self.finalize_gap(seq, &mut mapped_probe);
        mapped_probe
    }

    /// Populate `mapped.gap` when both halves resolved to the same paired-gap probe.
    fn finalize_gap(&self, seq: &[u8], mapped_probe: &mut MappedProbe) {
        if mapped_probe.is_paired_gap_align() {
            let probe = mapped_probe.lhs_probe().unwrap();
            let expected_gap_seq = &self.probe_to_seq[probe].gap;
            assert!(!expected_gap_seq.is_empty());

            let gap_seq = mapped_probe.gap_info().unwrap().gap_seq(seq);

            mapped_probe.gap = Some(MappedGap {
                gap_seq: std::str::from_utf8(gap_seq).unwrap().to_string(),
                expected_gap_seq: std::str::from_utf8(expected_gap_seq).unwrap().to_string(),
            });
        }
    }

    fn find_probe_kmer<'a>(&'a self, seq: &[u8]) -> ProbeKmerMatch<'a> {
        let lhs_seq = &seq[LHS_START..self.lhs_length];
        let (lhs_probes, lhs_score, lhs_edit_distance) = self
            .align_half_read(&self.lhs_seq_to_probe, lhs_seq)
            .unwrap_or_default();

        let (rhs_probes, rhs_score, rhs_edit_distance, rhs_start_pos) = {
            let mut read_kmers = get_rhs_read_kmers(
                self.has_gap_probes,
                self.lhs_length,
                lhs_probes,
                self.rhs_length,
                seq,
            );
            read_kmers
                .find_map(|(read_pos, rhs_seq)| {
                    self.align_half_read(&self.rhs_seq_to_probe, rhs_seq).map(
                        |(probes, score, edit_distance)| (probes, score, edit_distance, read_pos),
                    )
                })
                .unwrap_or((&[], 0, 0, self.lhs_length))
        };

        ProbeKmerMatch {
            lhs: HalfProbeKmerMatch {
                probes: lhs_probes,
                score: lhs_score,
                edit_distance: lhs_edit_distance,
                start_pos: LHS_START,
            },
            rhs: HalfProbeKmerMatch {
                probes: rhs_probes,
                score: rhs_score,
                edit_distance: rhs_edit_distance,
                start_pos: rhs_start_pos,
            },
        }
    }

    /// Pick candidate probes for the Smith-Waterman fallback.
    /// If the kmer match is already populated, use the kmer-hit list otherwise
    /// cast a wider net via `probes_by_kmers`.
    fn sw_fallback_candidates<'a>(
        &'a self,
        seq: &[u8],
        kmer: &'a ProbeKmerMatch<'a>,
        use_kmer_gap: bool,
    ) -> impl Iterator<Item = ProbeIndex> + 'a {
        match (kmer.lhs.probes, kmer.rhs.probes) {
            ([], []) => Either::Left(Either::Left(self.probes_by_kmers(seq, use_kmer_gap))),
            (probes, []) | ([], probes) => Either::Left(Either::Right(
                probes.iter().map(|x| self.probe_id_to_index(&x.probe_id)),
            )),
            ([..], [..]) => Either::Right(iter::empty()),
        }
    }

    /// SW alignment fallback for RTL probe reads that failed the fast hash path.
    pub(crate) fn align_probe_read_fallback(
        &self,
        seq: &[u8],
        candidate_indices: impl Iterator<Item = ProbeIndex>,
    ) -> Option<MappedProbe> {
        let min_score = self.transcriptome_min_score as i32;

        // Pre-allocate the aligner once using the maximum possible probe length.
        // Scoring is determined by seq.len() vs max_probe_len so that the 3′ end
        // of whichever sequence is shorter clips freely; the 5′ ends are never clipped.
        let max_probe_len = self.lhs_length + self.max_gap_length + self.rhs_length;
        let mut sw = BandedAligner::with_capacity_and_scoring(
            seq.len(),
            max_probe_len,
            probe_alignment_scoring(seq.len(), max_probe_len),
            PROBE_ALIGNMENT_BAND_K,
            PROBE_ALIGNMENT_BAND_W,
        );

        let best_match = candidate_indices
            .filter_map(|index| {
                let (probe, probe_seq_def) = self.probe_to_seq.get_index(index).unwrap();
                let gap_len = probe_seq_def.gap.len();
                let probe_seq: Vec<u8> = probe.nucleotides().collect();
                let aln = sw.custom(seq, &probe_seq);
                let anchors = fallback_alignment_anchors(
                    &aln.operations,
                    self.lhs_length,
                    gap_len,
                    self.rhs_length,
                );
                anchors
                    .valid_total_score(min_score)
                    .map(|total| (total, index, anchors))
            })
            .max_by_key(|&(total, index, _)| (total, Reverse(index)));

        let (_, index, anchors) = best_match?;
        let probe = self.probe_by_index(index);

        Some(MappedProbe {
            is_fallback_rescue: true,
            ..MappedProbe::new(
                Some(MappedProbeHalf::new(
                    probe.clone(),
                    anchors.lhs_score,
                    anchors.lhs_edit_distance,
                    LHS_START,
                    anchors.lhs_end,
                )),
                Some(MappedProbeHalf::new(
                    probe.clone(),
                    anchors.rhs_score,
                    anchors.rhs_edit_distance,
                    anchors.rhs_start,
                    anchors.rhs_end,
                )),
            )
        })
    }

    /// Construct a probe set refrence from a probe set CSV file.
    /// CSV header must include #probe_set_file_format.
    /// CSV header row must be gene_id,probe_seq,probe_id,included,region.
    pub fn from_path(
        target_set: &TargetSetPath,
        transcriptome_reference_path: Option<&Path>,
        transcriptome_min_score: usize,
    ) -> Result<Self> {
        Self::build(
            target_set,
            transcriptome_reference_path,
            transcriptome_min_score,
            None,
        )
    }

    /// Construct a probe set reference, resolving gene names against a caller-supplied map.
    ///
    /// Equivalent to [`ProbeSetReference::from_path`] but skips parsing the
    /// transcriptome GTF. See [`TargetSetPath::read_with_gene_names`] for the
    /// requirements the map must satisfy.
    pub fn from_path_with_gene_names(
        target_set: &TargetSetPath,
        transcriptome_reference_path: Option<&Path>,
        transcriptome_min_score: usize,
        gene_id_to_name: &TxHashMap<String, String>,
    ) -> Result<Self> {
        Self::build(
            target_set,
            transcriptome_reference_path,
            transcriptome_min_score,
            Some(gene_id_to_name),
        )
    }

    /// Construct a probe set reference, deriving gene names from the transcriptome GTF
    /// when `gene_id_to_name` is `None`.
    fn build(
        target_set: &TargetSetPath,
        transcriptome_reference_path: Option<&Path>,
        transcriptome_min_score: usize,
        gene_id_to_name: Option<&TxHashMap<String, String>>,
    ) -> Result<Self> {
        let metadata = ProbeSetReferenceMetadata::load_from(target_set)?;
        assert!(metadata.is_probe_set_metadata());

        let genomes = if let Some(transcriptome_reference_path) = transcriptome_reference_path {
            ReferenceInfo::from_reference_path(transcriptome_reference_path)?.genomes
        } else {
            ReferenceInfo::from_probe_set_csv(target_set)?.genomes
        };

        // Read the probe set CSV file.
        let mut reader = csv::ReaderBuilder::new()
            .comment(Some(b'#'))
            .from_reader(target_set.open_maybe_compressed()?);

        // Parse the probe set CSV file.
        let mut has_gap_probes: bool = false;
        let mut has_unpaired_gap_probes: bool = false;
        let mut has_no_paired_gap_probes: bool = true;
        let mut lhs_length = None;
        let mut rhs_length = None;
        let probes = match gene_id_to_name {
            Some(gene_id_to_name) => {
                TargetSetPath::read_with_gene_names(target_set, &genomes, gene_id_to_name)?
            }
            None => TargetSetPath::read(target_set, transcriptome_reference_path)?,
        };
        let probe_to_seq: ProbeToSeqMap = zip_eq(probes, reader.records())
            .map(|(probe, records)| {
                has_gap_probes |= match probe.probe_type {
                    ProbeType::UnpairedGapAlign => true,
                    ProbeType::RTL => false,
                    ProbeType::PairedGapAlign => true,
                };
                has_unpaired_gap_probes |= probe.probe_type == ProbeType::UnpairedGapAlign;
                has_no_paired_gap_probes &= probe.probe_type != ProbeType::PairedGapAlign;

                // Ensure that the length of the LHS and RHS sequences is fixed.
                let probe_seq = ProbeSequence::from_str(&records?[1])?;
                if !probe_seq.lhs.is_empty() {
                    if let Some(lhs_length) = lhs_length {
                        assert_eq!(probe_seq.lhs.len(), lhs_length);
                    } else {
                        lhs_length = Some(probe_seq.lhs.len());
                    }
                }
                if !probe_seq.rhs.is_empty() {
                    if let Some(rhs_length) = rhs_length {
                        assert_eq!(probe_seq.rhs.len(), rhs_length);
                    } else {
                        rhs_length = Some(probe_seq.rhs.len());
                    }
                }
                anyhow::Ok((probe, probe_seq))
            })
            .process_results(|iter| iter.sorted_by(|(a, _), (b, _)| a.cmp(b)))?
            .collect();

        let Some(lhs_length) = lhs_length else {
            bail!("probe_set CSV has no LHS records: {target_set}")
        };
        let Some(rhs_length) = rhs_length else {
            bail!("probe_set CSV has no RHS records: {target_set}")
        };

        let probe_id_to_index: TxHashMap<_, _> = probe_to_seq
            .keys()
            .enumerate()
            .map(|(i, probe)| (probe.probe_id.clone(), i))
            .collect();

        // Construct a map of probe sequences to probes.
        let mut lhs_seq_to_probe: SeqToProbeMap = probe_to_seq
            .iter()
            .filter(|(_, probe_sequence)| !probe_sequence.lhs.is_empty())
            .fold(HashMap::default(), |mut map, (probe, seq)| {
                map.entry(seq.lhs.clone()).or_default().push(probe.clone());
                map
            });
        let mut rhs_seq_to_probe: SeqToProbeMap = probe_to_seq
            .iter()
            .filter(|(_, probe_sequence)| !probe_sequence.rhs.is_empty())
            .fold(HashMap::default(), |mut map, (probe, seq)| {
                map.entry(seq.rhs.clone()).or_default().push(probe.clone());
                map
            });

        // Sort probes by probe ID.
        for probes in lhs_seq_to_probe.values_mut() {
            probes.sort();
        }
        for probes in rhs_seq_to_probe.values_mut() {
            probes.sort();
        }

        // Build k-mer index: 12-mers of each probe's full sequence to probe indices.
        let kmer_to_probe_idx: TxHashMap<SeedKmer, Vec<ProbeIndex>> = {
            let mut kmer_to_probe_idx = probe_to_seq
                .keys()
                .enumerate()
                .flat_map(|(index, probe)| {
                    probe
                        .nucleotides()
                        .array_windows::<SEED_KMER_LEN>()
                        .map(move |kmer| (kmer, index))
                })
                .into_group_map_with_hasher(TxHasher);
            for idxs in kmer_to_probe_idx.values_mut() {
                idxs.sort_unstable();
                idxs.dedup();
            }
            kmer_to_probe_idx
        };

        let max_gap_length = probe_to_seq
            .values()
            .map(|seq| seq.gap.len())
            .max()
            .unwrap_or(0);

        Ok(Self {
            metadata,
            transcriptome_min_score,
            genomes,
            lhs_length,
            rhs_length,
            max_gap_length,
            probe_to_seq,
            probe_id_to_index,
            kmer_to_probe_idx,
            lhs_seq_to_probe,
            rhs_seq_to_probe,
            has_gap_probes,
            has_unpaired_gap_probes,
            has_no_paired_gap_probes,
        })
    }

    /// Return an iterator over the probes in an arbitrary order.
    pub fn unsorted_probes(&self) -> impl Iterator<Item = &Probe> {
        self.probe_to_seq.keys()
    }

    /// Return a vector of the probes sorted by probe ID.
    pub fn sorted_probes(&self) -> Vec<&Probe> {
        self.probe_to_seq.keys().collect()
    }

    /// Return the number of probes.
    pub fn number_of_probes(&self) -> usize {
        self.probe_to_seq.len()
    }

    /// Return the integer index of this probe in the probe set sorted by probe ID.
    pub fn probe_id_to_index(&self, probe_id: &str) -> ProbeIndex {
        self.probe_id_to_index[probe_id]
    }

    /// Return the probe sequence for the given probe ID.
    pub fn probe_sequence_from_id(&self, probe_id: &str) -> &ProbeSequence {
        &self.probe_to_seq[self.probe_id_to_index(probe_id)]
    }

    /// Return the probe at the given sorted index.
    pub(crate) fn probe_by_index(&self, index: ProbeIndex) -> &Probe {
        self.probe_to_seq.get_index(index).unwrap().0
    }

    /// Generates an iterator over probe indices and their k-mer hit counts against `seq`,
    /// ranked descending by hit count (ties broken by index), truncated to `MAX_CANDIDATES`.
    fn ranked_kmer_candidates(&self, seq: &[u8]) -> impl Iterator<Item = (ProbeIndex, usize)> + '_ {
        seq.array_windows()
            .filter_map(|kmer| self.kmer_to_probe_idx.get(kmer))
            .flatten()
            .copied()
            .counts()
            .into_iter()
            .sorted_by_key(|&(index, count)| (Reverse(count), index))
            .take(MAX_CANDIDATES)
    }

    /// Filter a ranked k-mer candidate iterator to keep only the leader and subsequent
    /// candidates whose hit count trails the leader by at most `MAX_KMER_COUNT_DIFFERENCE`.
    fn filter_by_kmer_gap<I>(ranked: I) -> impl Iterator<Item = ProbeIndex>
    where
        I: IntoIterator<Item = (ProbeIndex, usize)>,
    {
        let mut iter = ranked.into_iter().peekable();
        let leader_count = iter.peek().map_or(0, |&(_, count)| count);
        iter.take_while(move |&(_, count)| {
            leader_count.checked_sub(count).unwrap() <= MAX_KMER_COUNT_DIFFERENCE
        })
        .map(|(index, _count)| index)
    }

    /// Return up to `MAX_CANDIDATES` probe indices ranked by k-mer hit count against `seq`.
    ///
    /// If `use_kmer_gap` is true, the result is restricted to the leader and any candidate
    /// within `MAX_KMER_COUNT_DIFFERENCE` k-mer hits of it. This excludes trailing candidates
    /// that are unlikely to out-score the leader in downstream Smith-Waterman alignment.
    pub(crate) fn probes_by_kmers(
        &self,
        seq: &[u8],
        use_kmer_gap: bool,
    ) -> impl Iterator<Item = ProbeIndex> + '_ {
        let ranked = self.ranked_kmer_candidates(seq);
        if use_kmer_gap {
            Either::Left(Self::filter_by_kmer_gap(ranked))
        } else {
            Either::Right(ranked.map(|(index, _count)| index))
        }
    }
}

// Helper function returning an iterator over read kmers to try match to the RHS probe halves in the probe set reference
fn get_rhs_read_kmers<'a>(
    has_gap_probes: bool,
    lhs_length: usize,
    lhs_probes: &'a [Probe],
    rhs_length: usize,
    seq: &'a [u8],
) -> impl Iterator<Item = (usize, &'a [u8])> {
    if lhs_length > seq.len() - rhs_length {
        // Return an empty iterator if the read is too short.
        return Either::Left(iter::empty::<(usize, &[u8])>());
    }

    Either::Right(if has_gap_probes {
        // To do gap alignment scan full read in reverse direction to return the LAST
        // match, i.e. longest gap (maybe change this to return best match later?)
        Either::Left(
            seq.windows(rhs_length)
                .enumerate()
                .skip(if lhs_probes.is_empty() { 0 } else { lhs_length })
                .rev(),
        )
    } else {
        // For non gapped alignment only check pos adjacent to LHS.
        Either::Right(iter::once((
            lhs_length,
            &seq[lhs_length..(lhs_length + rhs_length)],
        )))
    })
}

/// Read key/value metadata from the comment header lines of a CSV string.
/// Each line should be of the form #key=value
/// Ignore white space surrounding the `#` and `=` and trailing commas and whitespace.
fn read_csv_comment_metadata_from_reader(reader: impl BufRead) -> Result<HashMap<String, String>> {
    reader
        .lines()
        .take_while(|line| {
            if let Ok(line) = line {
                line.trim_start().starts_with('#')
            } else {
                true
            }
        })
        .map(|line| {
            let line = line?;
            let (key, value) = line
                .trim_start()
                .strip_prefix("#")
                .unwrap()
                .trim_end_matches(|c: char| c == ',' || c.is_whitespace())
                .split_once('=')
                .ok_or_else(|| anyhow!("CSV comment metadata line missing value: \"{line}\""))?;
            Ok((key.trim().to_string(), value.trim().to_string()))
        })
        .try_collect()
}

/// Read key/value metadata from the comment header lines of a CSV file.
/// Each line should be of the form #key=value
/// Ignore white space surrounding the `#` and `=` and trailing commas and whitespace.
pub fn read_csv_comment_metadata(path: &Path) -> Result<HashMap<String, String>> {
    read_csv_comment_metadata_from_reader(open_maybe_compressed(path)?)
}

/// The result of finding probe k-mer matches for one half.
struct HalfProbeKmerMatch<'a> {
    /// The matched probes.
    probes: &'a [Probe],

    /// The alignment score.
    score: i32,

    /// The edit distance between the half read and the matched probes.
    edit_distance: u32,

    /// The start position of the match in the read.
    start_pos: usize,
}

/// The result of finding probe k-mer matches for both LHS and RHS halves.
struct ProbeKmerMatch<'a> {
    /// The matched probes for the LHS half.
    lhs: HalfProbeKmerMatch<'a>,

    /// The matched probes for the RHS half.
    rhs: HalfProbeKmerMatch<'a>,
}

impl<'a> ProbeKmerMatch<'a> {
    /// Collapse the kmer match into a `MappedProbe`. When a half has multiple candidate
    /// probes, picks the lexicographically minimal probe ID (or the intersection of the
    /// two halves when both are populated).
    fn into_mapped_probe(self, lhs_length: usize, rhs_length: usize) -> MappedProbe {
        let ProbeKmerMatch { lhs, rhs } = self;
        match (lhs.probes, rhs.probes) {
            ([], []) => MappedProbe::new(None, None),
            ([..], []) => MappedProbe::new(
                Some(MappedProbeHalf::new(
                    lhs.probes[0].clone(),
                    lhs.score,
                    lhs.edit_distance,
                    lhs.start_pos,
                    lhs.start_pos + lhs_length,
                )),
                None,
            ),
            ([], [..]) => MappedProbe::new(
                None,
                Some(MappedProbeHalf::new(
                    rhs.probes[0].clone(),
                    rhs.score,
                    rhs.edit_distance,
                    rhs.start_pos,
                    rhs.start_pos + rhs_length,
                )),
            ),
            ([lhs_probe], [rhs_probe]) => MappedProbe::new(
                Some(MappedProbeHalf::new(
                    lhs_probe.clone(),
                    lhs.score,
                    lhs.edit_distance,
                    lhs.start_pos,
                    lhs.start_pos + lhs_length,
                )),
                Some(MappedProbeHalf::new(
                    rhs_probe.clone(),
                    rhs.score,
                    rhs.edit_distance,
                    rhs.start_pos,
                    rhs.start_pos + rhs_length,
                )),
            ),
            ([..], [..]) => {
                // Confident matches are the intersection of LHS and RHS probes.
                // Multiple matches are caused by multiple probes with identical sequence,
                // in which case use the lexicographically minimal probe ID.
                if let Some(probe) = intersect_sorted_lists(lhs.probes, rhs.probes).next() {
                    MappedProbe::new(
                        Some(MappedProbeHalf::new(
                            probe.clone(),
                            lhs.score,
                            lhs.edit_distance,
                            lhs.start_pos,
                            lhs.start_pos + lhs_length,
                        )),
                        Some(MappedProbeHalf::new(
                            probe.clone(),
                            rhs.score,
                            rhs.edit_distance,
                            rhs.start_pos,
                            rhs.start_pos + rhs_length,
                        )),
                    )
                } else {
                    MappedProbe::new(
                        Some(MappedProbeHalf::new(
                            lhs.probes[0].clone(),
                            lhs.score,
                            lhs.edit_distance,
                            lhs.start_pos,
                            lhs.start_pos + lhs_length,
                        )),
                        Some(MappedProbeHalf::new(
                            rhs.probes[0].clone(),
                            rhs.score,
                            rhs.edit_distance,
                            rhs.start_pos,
                            rhs.start_pos + rhs_length,
                        )),
                    )
                }
            }
        }
    }
}

/// The result of mapping one half of a read to a probe set reference.
#[derive(Debug, Deserialize, Serialize)]
pub struct MappedProbeHalf {
    /// The mapped probe.
    pub probe: Probe,

    /// The alignment score.
    pub score: i32,

    /// The edit distance (substitutions, insertions and deletions) between the
    /// half read and the probe.
    pub edit_distance: u32,

    /// The alignment start position.
    pub start_pos: usize,

    /// The alignment end position.
    pub end_pos: usize,
}

impl MappedProbeHalf {
    /// Return a new MappedProbeHalf.
    pub fn new(
        probe: Probe,
        score: i32,
        edit_distance: u32,
        start_pos: usize,
        end_pos: usize,
    ) -> Self {
        assert!(score > 0);
        MappedProbeHalf {
            probe,
            score,
            edit_distance,
            start_pos,
            end_pos,
        }
    }
}

const MAPPED_GAP_ALIGNMENT_MATCH_SCORE: i32 = 1;
const MAPPED_GAP_ALIGNMENT_MISMATCH_SCORE: i32 = -1;
const MAPPED_GAP_ALIGNMENT_GAP_OPEN_SCORE: i32 = -2;
const MAPPED_GAP_ALIGNMENT_GAP_EXTEND_SCORE: i32 = -1;
const MAPPED_GAP_ALIGNMENT_CLIP_SCORE: i32 = -3;

/// The gap part of the probe mapping result
/// Mapped gap is only created for reads that LHS and RHS map to the same probe
#[derive(Debug, Deserialize, Serialize)]
pub struct MappedGap {
    /// Gap sequence extracted from the read
    pub gap_seq: String,

    /// Expected gap sequence from probe set
    pub expected_gap_seq: String,
}

impl MappedGap {
    /// Return the expected gap sequence.
    pub fn get_expected_gap_seq(&self) -> String {
        self.expected_gap_seq.clone()
    }

    /// Return the alignment of the gap sequence.
    pub fn get_alignment(&self) -> Alignment {
        // custom scoring to enable clipping in mapped and expected gap sequence
        let scoring = Scoring::from_scores(
            MAPPED_GAP_ALIGNMENT_GAP_OPEN_SCORE,
            MAPPED_GAP_ALIGNMENT_GAP_EXTEND_SCORE,
            MAPPED_GAP_ALIGNMENT_MATCH_SCORE,
            MAPPED_GAP_ALIGNMENT_MISMATCH_SCORE,
        )
        .xclip(MAPPED_GAP_ALIGNMENT_CLIP_SCORE)
        .yclip(MAPPED_GAP_ALIGNMENT_CLIP_SCORE);

        let mut aligner = Aligner::with_capacity_and_scoring(
            self.gap_seq.len(),
            self.expected_gap_seq.len(),
            scoring,
        );
        aligner.custom(self.gap_seq.as_bytes(), self.expected_gap_seq.as_bytes())
    }

    /// Return the maximum allowed error in the gap sequence.
    pub fn get_max_gap_error(&self) -> u32 {
        std::cmp::max(
            MIN_ALLOWED_GAP_ERROR,
            (self.expected_gap_seq.len() as f64 * MAX_GAP_ERROR_RATE).ceil() as u32,
        )
    }

    /// Return true if the gap sequence is within the maximum allowed error.
    pub fn gap_within_max_error(&self) -> bool {
        bounded_levenshtein(
            self.expected_gap_seq.as_bytes(),
            self.gap_seq.as_bytes(),
            self.get_max_gap_error(),
        )
        .is_some()
    }

    /// Return the Levenshtein distance between the gap and expected gap.
    pub fn get_gap_levenshtein_distance(&self) -> u32 {
        levenshtein(self.expected_gap_seq.as_bytes(), self.gap_seq.as_bytes())
    }
}

/// Information about the alignment of a mapped gap.
pub struct MappedGapAlignmentInfo {
    /// The gap sequence.
    pub gap_seq: String,
    /// The expected gap sequence.
    pub expected_gap_seq: String,
    /// The alignment operations.
    pub alignment_operations: Vec<AlignmentOperation>,
}

impl MappedGapAlignmentInfo {
    /// Return true if the gap sequence exactly matches the expected gap.
    pub fn gap_exactly_matches_expected(&self) -> bool {
        self.gap_seq == self.expected_gap_seq
    }

    /// Return the number of matches in the alignment.
    pub fn get_num_matches(&self) -> usize {
        self.alignment_operations
            .iter()
            .filter(|&&a| a == AlignmentOperation::Match)
            .count()
    }

    /// Return the number of mismatches in the alignment.
    pub fn get_num_mismatches(&self) -> usize {
        self.alignment_operations
            .iter()
            .filter(|&&a| a == AlignmentOperation::Subst)
            .count()
    }

    /// Return true if the alignment ends with an insertion.
    pub fn ends_with_insertion(&self) -> bool {
        matches!(
            self.alignment_operations.last(),
            Some(&AlignmentOperation::Xclip(_) | &AlignmentOperation::Ins)
        )
    }

    /// Return true if the alignment starts with an insertion.
    pub fn starts_with_insertion(&self) -> bool {
        matches!(
            self.alignment_operations.first(),
            Some(&AlignmentOperation::Xclip(_) | &AlignmentOperation::Ins)
        )
    }

    /// Return true if the alignment ends with a deletion.
    pub fn ends_with_deletion(&self) -> bool {
        matches!(
            self.alignment_operations.last(),
            Some(&AlignmentOperation::Yclip(_) | &AlignmentOperation::Del)
        )
    }

    /// Return true if the alignment starts with a deletion.
    pub fn starts_with_deletion(&self) -> bool {
        matches!(
            self.alignment_operations.first(),
            Some(&AlignmentOperation::Yclip(_) | &AlignmentOperation::Del)
        )
    }

    /// Number of insertions in gap compared to expected gap (including soft clips before or after)
    pub fn get_num_insertions(&self) -> usize {
        self.alignment_operations
            .iter()
            .map(|op| match op {
                &AlignmentOperation::Xclip(n) => n,
                AlignmentOperation::Ins => 1,
                _ => 0,
            })
            .sum()
    }

    /// Number of deletions in gap compared to expected gap (including soft clips before or after)
    pub fn get_num_deletions(&self) -> usize {
        self.alignment_operations
            .iter()
            .map(|op| match op {
                &AlignmentOperation::Yclip(n) => n,
                AlignmentOperation::Del => 1,
                _ => 0,
            })
            .sum()
    }
}

/// The alignment score and edit distance of a mapped probe alignment,
/// written to the BAM tags `AS:i` and `NM:i`.
#[derive(Serialize, Deserialize, Copy, Clone, Eq, PartialEq, Debug)]
pub struct AlignmentScore {
    /// The alignment score, excluding the gap.
    pub alignment_score: i32,

    /// The Levenshtein edit distance, excluding the gap.
    pub edit_distance: u32,
}

/// The result of mapping a read to a probe set reference.
#[derive(Debug, Deserialize, Serialize)]
pub struct MappedProbe {
    /// The result of mapping the left sequence.
    lhs: Option<MappedProbeHalf>,

    /// The result of mapping the right sequence.
    rhs: Option<MappedProbeHalf>,

    /// The read maps confidently to a probe but multimapped with STAR.
    is_rescued: bool,

    /// Both halves were rescued by the Smith-Waterman alignment fallback path.
    is_fallback_rescue: bool,

    /// The result of mapping the gap sequence.
    /// Only populated when the LHS/RHS sequences are mapped to the same probe
    /// and the probe is a gap align probe.
    gap: Option<MappedGap>,
}

impl MappedProbe {
    /// Create a new mapping result.
    pub fn new(lhs: Option<MappedProbeHalf>, rhs: Option<MappedProbeHalf>) -> Self {
        MappedProbe {
            lhs,
            rhs,
            is_rescued: false,
            is_fallback_rescue: false,
            gap: None,
        }
    }

    /// Return whether this mapping was rescued by the Smith-Waterman fallback.
    pub fn is_fallback_rescue(&self) -> bool {
        self.is_fallback_rescue
    }

    /// Return the result of mapping the left probe sequence.
    pub fn lhs_probe(&self) -> Option<&Probe> {
        self.lhs.as_ref().map(|x| &x.probe)
    }

    /// Return the result of mapping the right probe sequence.
    pub fn rhs_probe(&self) -> Option<&Probe> {
        self.rhs.as_ref().map(|x| &x.probe)
    }

    /// Return the alignment score of the left half.
    pub fn lhs_score(&self) -> i32 {
        self.lhs.as_ref().map_or(0, |x| x.score)
    }

    /// Return the alignment score of the right half.
    pub fn rhs_score(&self) -> i32 {
        self.rhs.as_ref().map_or(0, |x| x.score)
    }

    /// Return the alignment score, excluding the gap.
    pub fn score(&self) -> i32 {
        self.lhs_score() + self.rhs_score()
    }

    /// Return the edit distance, excluding the gap.
    pub fn edit_distance(&self) -> u32 {
        self.lhs.as_ref().map_or(0, |x| x.edit_distance)
            + self.rhs.as_ref().map_or(0, |x| x.edit_distance)
    }

    /// Return the alignment score and edit distance, excluding the gap, or `None` when unmapped.
    pub fn alignment_score(&self) -> Option<AlignmentScore> {
        self.is_mapped().then(|| AlignmentScore {
            alignment_score: self.score(),
            edit_distance: self.edit_distance(),
        })
    }

    /// Return gap
    pub fn gap(&self) -> Option<&MappedGap> {
        self.gap.as_ref()
    }

    /// Return an iterator over the genomes.
    /// Return one genome when both probes map to the same genome.
    /// Return two genomes when the two probes map to different genomes.
    /// Return one genome when one probe maps and the other does not.
    /// Return no genomes when no probes map.
    pub fn genomes(&self) -> impl Iterator<Item = &GenomeName> {
        let lhs = self.lhs_probe().map(|x| &x.genome);
        let rhs = self.rhs_probe().map(|x| &x.genome);
        chain(lhs, if lhs == rhs { None } else { rhs })
    }

    /// Return whether either left or right sequences mapped to a probe.
    pub fn is_mapped(&self) -> bool {
        self.lhs.is_some() || self.rhs.is_some()
    }

    /// Return true if both left and right probes are mapped to the same probe.
    pub fn is_lhs_rhs_mapped_to_same_probe(&self) -> bool {
        match (self.lhs_probe(), self.rhs_probe()) {
            (Some(lhs), Some(rhs)) => lhs == rhs,
            _ => false,
        }
    }

    /// Return whether both left and right sequences mapped to the same probe.
    pub fn is_conf_mapped(&self) -> bool {
        self.is_lhs_rhs_mapped_to_same_probe()
            && self
                .gap
                .as_ref()
                .is_none_or(MappedGap::gap_within_max_error)
    }

    /// Return the confidently mapped gene.
    pub fn conf_gene(&self) -> Option<&Gene> {
        if self.is_conf_mapped() {
            Some(&self.lhs_probe().unwrap().gene)
        } else {
            None
        }
    }

    /// Return an iterator over the mapped genes.
    /// Return one gene when both probes map to the same gene.
    /// Return two genes when the two probes map to different genes.
    /// Return one gene when one probe maps and the other does not.
    /// Return no genes when no probes map.
    pub fn genes(&self) -> impl Iterator<Item = &Gene> {
        let lhs = self.lhs_probe().map(|x| &x.gene);
        let rhs = self.rhs_probe().map(|x| &x.gene);
        chain(lhs, if lhs == rhs { None } else { rhs })
    }

    /// Return an iterator over the mapped (genome, gene)'s.
    /// Return one (genome, gene) when both probes map to the same (genome, gene).
    /// Return two (genome, gene)'s when the two probes map to different (genome, gene)'s.
    /// Return one (genome, gene) when one probe maps and the other does not.
    /// Return no (genome, gene)'s when no probes map.
    pub fn mapped_genes(&self) -> impl Iterator<Item = (&GenomeName, &Gene)> {
        let lhs = self.lhs_probe().map(|x| (&x.genome, &x.gene));
        let rhs = self.rhs_probe().map(|x| (&x.genome, &x.gene));
        chain(lhs, if lhs == rhs { None } else { rhs })
    }

    /// Return an iterator over the mapped probes.
    /// Return one probe when both halves of the read map to the same probe.
    /// Return two probes when the two halves of the read map to different probes or either probe does not map.
    /// Return no probes when neither half of the read maps.
    /// A string of "NA" indicates that half of the read does not map.
    pub fn probes(&self) -> impl Iterator<Item = &Probe> {
        lazy_static! {
            /// A static reference to an unmapped probe.
            static ref PROBE_NA: Probe = Probe {
                probe_id: "NA".to_string(),
                probe_seq: String::new(),
                gene: Gene {
                    id: String::new(),
                    name: String::new(),
                },
                included: true,
                region: None,
                probe_type: ProbeType::default(),
                ref_sequence_name: String::new(),
                ref_sequence_pos: None,
                cigar_string: String::new(),
                genome: GenomeName::default(),
            };
        }

        match (self.lhs_probe(), self.rhs_probe()) {
            (None, None) => chain(None, None),
            (lhs, rhs) if lhs == rhs => chain(lhs, None),
            (lhs, rhs) => chain(lhs.or(Some(&PROBE_NA)), rhs.or(Some(&PROBE_NA))),
        }
    }

    /// Return the mapping quality of this alignment.
    /// 255 when both halves map to the same probe (via the fast hash path or the SW fallback).
    /// 5 when both halves map to the same gap-align probe but the gap sequence is out of spec.
    /// 3 when the two halves map to different probes.
    /// 1 when one half maps to a probe and the other half does not.
    /// 0 when neither half maps to a probe.
    pub fn mapq(&self) -> u8 {
        match (&self.lhs, &self.rhs) {
            (Some(_), Some(_)) => {
                if self.is_conf_mapped() {
                    AlignerParam::Hurtle.high_conf_mapq()
                } else if self.is_lhs_rhs_mapped_to_same_probe() {
                    assert!(self.gap.is_some());
                    MAPQ_GAP_MAPPED_NOT_WITHIN_MAX_ERR
                } else {
                    MAPQ_SPLIT_MAPPED
                }
            }
            (Some(_), None) | (None, Some(_)) => MAPQ_HALF_MAPPED,
            (None, None) => 0,
        }
    }

    /// The read maps confidently to a probe but multimapped with STAR.
    pub fn is_rescued(&self) -> bool {
        self.is_rescued
    }

    /// Set the flag returned by is_rescued.
    pub fn set_rescued(&mut self, is_rescued: bool) {
        self.is_rescued = is_rescued;
    }

    /// Whether both halves are LHS and RHS of a PairedGapAlign probes
    pub fn is_paired_gap_align(&self) -> bool {
        match (self.lhs_probe(), self.rhs_probe()) {
            (Some(lhs), Some(rhs)) => lhs == rhs && rhs.probe_type == ProbeType::PairedGapAlign,
            _ => false,
        }
    }

    /// Return true if this is an unpaired gap align.
    pub fn is_unpaired_gap_align(&self) -> bool {
        match (self.lhs_probe(), self.rhs_probe()) {
            (Some(lhs), Some(rhs)) => {
                lhs.probe_type == ProbeType::UnpairedGapAlign
                    && rhs.probe_type == ProbeType::UnpairedGapAlign
            }
            _ => false,
        }
    }

    /// Return true if this is a gap align (paired or unpaired).
    pub fn is_gap_align(&self) -> bool {
        self.is_unpaired_gap_align() || self.is_paired_gap_align()
    }

    /// Return the gap information if available
    /// Option tuple of (lhs end position, rhs start position)
    /// if probe type gapped and both probes aligned else None
    pub fn gap_info(&self) -> Option<GapInfo> {
        if !self.is_gap_align() {
            return None;
        }
        match (&self.lhs, &self.rhs) {
            (Some(lhs), Some(rhs)) => Some(GapInfo {
                probe_type: lhs.probe.probe_type, // == rhs.probe.probe_type
                lhs_end: lhs.end_pos,
                rhs_start: rhs.start_pos,
            }),
            _ => unreachable!(), // is_gap_align() would return false
        }
    }
}

/// Information about a gap between the left and right probes.
pub struct GapInfo {
    /// The probe type.
    pub probe_type: ProbeType,
    /// The end position of the left probe.
    pub lhs_end: usize,
    /// The start position of the right probe.
    pub rhs_start: usize,
}

impl GapInfo {
    /// Return the gap sequence from the read.
    pub fn gap_seq<'a>(&self, read: &'a [u8]) -> &'a [u8] {
        let start = self.lhs_end;
        let end = self.rhs_start.max(start);
        &read[start..end]
    }
}

/// Merge probe set CSVs, and return its combined probe set name.
///
/// Remove duplicate probes from the resulting merged set, allowing the input
/// probe sets to contain some overlapping probes.
pub fn merge_probe_set_csvs<W: Write>(
    probe_sets: &[TargetSetPath],
    mut writer: W,
    reference: Option<(&Transcriptome, &ReferenceGenomes)>,
) -> Result<String> {
    assert!(probe_sets.len() >= 2);
    let metadatas: Vec<_> = probe_sets
        .iter()
        .map(ProbeSetReferenceMetadata::load_from)
        .try_collect()?;

    let panel_name = metadatas
        .iter()
        .map(ProbeSetReferenceMetadata::panel_name)
        .join("|");
    let panel_type = metadatas
        .iter()
        .map(ProbeSetReferenceMetadata::panel_type)
        .unique()
        .join("|");

    for (genome, versions) in &metadatas
        .iter()
        .map(|x| (x.reference_genome(), x.reference_version()))
        .into_group_map()
    {
        ensure!(
            versions.iter().unique().count() == 1,
            "All reference_version of reference_genome {genome} must be identical: {}",
            versions.join(", ")
        );
    }

    #[expect(unstable_name_collisions)]
    let (reference_genome, reference_version): (String, String) = metadatas
        .iter()
        .map(|x| (x.reference_genome(), x.reference_version()))
        .unique()
        .intersperse((MULTI_GENOME_SEPARATOR, MULTI_GENOME_SEPARATOR))
        .collect();

    let combined_metadata = ProbeSetReferenceMetadata(HashMap::from([
        (
            "probe_set_file_format".to_string(),
            PROBE_SET_FILE_FORMAT.to_string(),
        ),
        ("reference_genome".to_string(), reference_genome),
        ("reference_version".to_string(), reference_version),
        ("panel_name".to_string(), panel_name),
        ("panel_type".to_string(), panel_type),
    ]));

    let unique_genome_count = metadatas
        .iter()
        .map(ProbeSetReferenceMetadata::reference_genome)
        .unique()
        .count();
    let max_genome_len = metadatas
        .iter()
        .map(|x| x.reference_genome().len())
        .max()
        .unwrap();

    fn infix_genome_to_gene_id_or_gene_name(s: &str, padded_genome: &str) -> String {
        if let Some(depr_gid) = s.strip_prefix(DEPRECATED_PROBE_ID_PREFIX) {
            format!("{DEPRECATED_PROBE_ID_PREFIX}{padded_genome}_{depr_gid}")
        } else {
            format!("{padded_genome}_{s}")
        }
    }

    // Write the combined probe set CSV to a temp file first without the reference.
    // The temp file will have the genome prefixed gene_id, gene_name, and probe_id.
    // Now that the temp file has the correct gene_id, we parse it with the reference,
    // which allows us to extract the gene_name from the transcriptome for the probes.

    let mut tmp_file = NamedTempFile::with_suffix(".csv")?;
    let tmp_file_path = tmp_file.path().to_owned();
    combined_metadata.write_to(&mut tmp_file)?;
    let mut tmp_csv_writer = csv::WriterBuilder::new().from_writer(tmp_file);
    tmp_csv_writer.write_record(PROBE_SET_HEADER)?;

    for (probe_set, metadata) in zip_eq(probe_sets, metadatas) {
        let reference_genome = metadata.reference_genome();
        let padded_genome = format!("{reference_genome:_<max_genome_len$}");
        for probe in probe_set.read(None)? {
            // Add the genome name to the gene_id, gene_name, and probe_id.
            tmp_csv_writer.write_record(
                if unique_genome_count >= 2 {
                    Probe {
                        gene: Gene {
                            id: infix_genome_to_gene_id_or_gene_name(
                                &probe.gene.id,
                                &padded_genome,
                            ),
                            name: infix_genome_to_gene_id_or_gene_name(
                                &probe.gene.name,
                                &padded_genome,
                            ),
                        },
                        probe_id: infix_genome_to_gene_id_or_gene_name(
                            &probe.probe_id,
                            &padded_genome,
                        ),
                        ..probe
                    }
                } else {
                    probe
                }
                .as_record(),
            )?;
        }
    }
    tmp_csv_writer.flush()?;

    // Write the combined probe set CSV to the final file.
    combined_metadata.write_to(&mut writer)?;
    let mut csv_writer = csv::Writer::from_writer(writer);
    csv_writer.write_record(PROBE_SET_HEADER)?;
    let temp_probe_set_file = TargetSetPath::from(tmp_file_path);

    // Filter out duplicate probes in case our inputs had some of the same probes.
    let probes = match reference {
        Some((transcriptome, genomes)) => {
            let gene_id_to_name: TxHashMap<_, _> = transcriptome
                .genes
                .iter()
                .map(|gene| (gene.id.clone(), gene.name.clone()))
                .collect();
            temp_probe_set_file.read_with_gene_names(&genomes.genomes, &gene_id_to_name)?
        }
        None => temp_probe_set_file.read(None)?,
    };
    for probe in probes.into_iter().unique() {
        csv_writer.write_record(probe.as_record())?;
    }
    csv_writer.flush()?;
    Ok(combined_metadata.panel_name().to_string())
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn test_probe_type_from_probe_seq() {
        for (probe_seq, probe_type) in [
            ("ACGTACGT", ProbeType::RTL),
            ("ACGT-ACGT", ProbeType::RTL),
            ("ACGT-AC-ACGT", ProbeType::PairedGapAlign),
            ("ACGT--ACGT", ProbeType::PairedGapAlign),
            ("ACGT-", ProbeType::UnpairedGapAlign),
            ("-ACGT", ProbeType::UnpairedGapAlign),
        ] {
            assert_eq!(
                ProbeType::from_probe_seq("probe", probe_seq).unwrap(),
                probe_type,
                "{probe_seq}"
            );
        }
        for (probe_seq, err) in [
            (
                "A-C-G-T",
                ProbeSetError::TooManyHyphens {
                    probe_id: "probe".to_string(),
                    probe_seq: "A-C-G-T".to_string(),
                },
            ),
            (
                "-AC-GT",
                ProbeSetError::UnpairedProbeWrongHyphens {
                    probe_id: "probe".to_string(),
                    probe_seq: "-AC-GT".to_string(),
                },
            ),
            (
                "-ACGT-",
                ProbeSetError::UnpairedProbeWrongHyphens {
                    probe_id: "probe".to_string(),
                    probe_seq: "-ACGT-".to_string(),
                },
            ),
        ] {
            let act_err = ProbeType::from_probe_seq("probe", probe_seq)
                .unwrap_err()
                .downcast::<ProbeSetError>()
                .unwrap();
            assert_eq!(act_err, err);
        }
    }

    #[test]
    fn test_intersect_sorted_lists() {
        assert!(
            intersect_sorted_lists(&[0, 2, 4, 6, 8], &[1, 3, 5, 7, 9])
                .next()
                .is_none()
        );
        assert_eq!(
            intersect_sorted_lists(&[1, 2, 3, 4, 5], &[1, 3, 5, 7, 9]).collect::<Vec<_>>(),
            [&1, &3, &5]
        );
        assert_eq!(
            intersect_sorted_lists([1, 2, 3, 4, 5].iter(), [5].iter()).collect::<Vec<_>>(),
            [&5]
        );
        assert_eq!(
            intersect_sorted_lists(
                [1, 5, 10, 12, 13, 14, 15, 16, 18, 19].iter().by_ref(),
                [1, 2, 4, 5, 7, 8, 11, 14, 17, 20].iter().by_ref()
            )
            .collect::<Vec<_>>(),
            [&1, &5, &14]
        );
    }

    #[test]
    fn test_read_csv_comment_metadata_from_str() -> Result<()> {
        let csv = "\
            #probe_set_file_format=3.0,,,
            #panel_name=Name,,,
            #panel_type=Type,,,
            #reference_genome=Genome,,,
            #reference_version=Version,,,
            gene_id,probe_seq_id,probe_id
            ";
        let metadata = read_csv_comment_metadata_from_reader(csv.as_bytes())?;
        assert_eq!(metadata["probe_set_file_format"], "3.0");
        assert_eq!(metadata["panel_name"], "Name");
        assert_eq!(metadata["panel_type"], "Type");
        assert_eq!(metadata["reference_genome"], "Genome");
        assert_eq!(metadata["reference_version"], "Version");
        Ok(())
    }

    #[test]
    fn test_load_metadata() -> Result<()> {
        assert!(
            !ProbeSetReferenceMetadata::load_from(&TargetSetPath::from(
                "../cr_lib/test/target_panels/Immunology_targeting_hybrid.csv"
            ))?
            .is_probe_set_metadata()
        );
        assert!(
            ProbeSetReferenceMetadata::load_from(&TargetSetPath::from(
                "../cr_lib/test/target_panels/Immunology_targeting_templated_ligation.csv"
            ))?
            .is_probe_set_metadata()
        );
        Ok(())
    }

    /// A `file://` URL is classified as remote by `UniversalPath` and read
    /// through `object_store`'s local-filesystem backend rather than
    /// `std::fs` directly, exercising the same code path an `s3://` probe set
    /// would take.
    #[test]
    fn test_load_metadata_over_object_store() -> Result<()> {
        let path = "../cr_lib/test/target_panels/Immunology_targeting_templated_ligation.csv";
        let remote =
            TargetSetPath::from(format!("file://{}", std::fs::canonicalize(path)?.display()));
        assert!(ProbeSetReferenceMetadata::load_from(&remote)?.is_probe_set_metadata());
        Ok(())
    }

    #[test]
    fn test_from_path() -> Result<()> {
        ProbeSetReference::from_path(
            &TargetSetPath::from(
                "../cr_lib/test/target_panels/Immunology_targeting_templated_ligation.csv",
            ),
            None,
            0,
        )?;
        Ok(())
    }

    #[test]
    fn test_file_format_3() -> Result<()> {
        let probe_set = ProbeSetReference::from_path(
            &TargetSetPath::from("../cr_lib/test/target_panels/mock_probe_set_file_format_3.csv"),
            None,
            0,
        )?;

        let probes = probe_set.sorted_probes();
        assert_eq!(probes.len(), 87);

        let first_probe = probes.first().unwrap();
        assert_eq!(first_probe.region, Some(ProbeRegion::Spliced));
        assert_eq!(first_probe.probe_type, ProbeType::RTL);
        assert_eq!(first_probe.ref_sequence_name, "not_a_real_ref_2");
        assert_eq!(first_probe.ref_sequence_pos, Some(5));
        assert_eq!(first_probe.cigar_string, "50M");
        let mapped_probe = probe_set.align_probe_read(b"TCATACTCCTGCTTGCTGATCCACATCTGCTGGAAGGTGGACAGCGAGGCGTCAGCGACTACGTACGTACGTAGCTGGGCATGCGATCG");
        assert_eq!(mapped_probe.lhs_probe(), mapped_probe.rhs_probe());
        assert_eq!(&mapped_probe.probes().next().unwrap(), first_probe);

        let last_probe = probes.last().unwrap();
        assert_eq!(last_probe.region, Some(ProbeRegion::Unspliced));
        assert_eq!(last_probe.probe_type, ProbeType::PairedGapAlign);
        assert_eq!(last_probe.ref_sequence_name, "not_a_real_ref");
        assert_eq!(last_probe.ref_sequence_pos, Some(77));
        assert_eq!(last_probe.cigar_string, "200M");
        let mapped_probe = probe_set.align_probe_read(b"TGGCCATCGGGCAGCTCGTAGCTCTNNNNNNNTCTCCAGAGAAGAGGAGGATNNNNNAGTCGGTCAGGTCCCGGCCAGCCAGNNNNNNNGCGGCGGTGGCCATCTCCTGCTCGAAGTCCANNNNNAGGATCTTCATGAGGT");
        assert_eq!(mapped_probe.lhs_probe(), mapped_probe.rhs_probe());
        assert_eq!(&mapped_probe.probes().next().unwrap(), last_probe);
        assert_eq!(mapped_probe.gap().unwrap().expected_gap_seq.clone(), "TCTCCAGAGAAGAGGAGGATGCGGCGGTGGCCATCTCCTGCTCGAAGTCCAGGGCGACGTAGCACAGCTTCTCCTTGATGTCGCGCACGATTTCCCGCTCGGCCGTGGTGGTGAAGCTGTAGCCTCGCTCAGTGAGGATCTTCATGAGGT".to_string());
        assert_eq!(
            mapped_probe.gap().unwrap().gap_seq.clone(),
            "NNNNNNNTCTCCAGAGAAGAGGAGGATNNNNN".to_string()
        );
        assert!(!mapped_probe.gap().unwrap().gap_within_max_error());
        Ok(())
    }

    #[test]
    fn test_mapped_gap_alignment_info() {
        // Alignment:
        // gap:    TGGCTTACACTTTCAACTTG
        //         |||||\|||||\||||||
        // exp: AACTGGCTAACACTCTCAACT
        // Alignment Ops:
        // [Yclip(3), Match, Match, Match, Match, Match, Subst, Match, Match,
        //   Match, Match, Match, Subst, Match, Match, Match, Match, Match, Match, Xclip(2)]
        //
        let expected_gap_seq = "AACTGGCTAACACTCTCAACT".to_string();
        let gap_seq = "TGGCTTACACTTTCAACTGT".to_string();
        let mg = MappedGap {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
        };
        println!(
            "Alignment: \n{}",
            mg.get_alignment()
                .pretty(b"TGGCTTACACTTTCAACTGT", b"AACTGGCTAACACTCTCAACT", 80),
        );
        println!("Alignment ops: \n{:?}", mg.get_alignment().operations);

        assert_eq!(mg.get_max_gap_error(), 6);
        assert!(!mg.gap_within_max_error());
        assert_eq!(mg.get_gap_levenshtein_distance(), 7);
        let mgi = MappedGapAlignmentInfo {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
            alignment_operations: mg.get_alignment().operations.clone(),
        };
        assert_eq!(mgi.get_num_matches(), 16);
        assert_eq!(mgi.get_num_mismatches(), 2);
        assert_eq!(mgi.get_num_insertions(), 2);
        assert_eq!(mgi.get_num_deletions(), 3);
        assert!(!mgi.ends_with_deletion());
        assert!(mgi.ends_with_insertion());
        assert!(mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // Alignment:
        // gap: CATTTTCTT---CCG
        //      |||||||||xxx|||
        // exp: CATTTTCTTCCACCG

        // Alignment ops:
        // [Match, Match, Match, Match, Match, Match, Match, Match, Match, Del, Del, Del, Match, Match, Match]
        let expected_gap_seq = "CATTTTCTTCCACCG".to_string();
        let gap_seq = "CATTTTCTTCCG".to_string();
        let mg = MappedGap {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
        };
        println!(
            "Alignment: \n{}",
            mg.get_alignment()
                .pretty(b"CATTTTCTTCCG", b"CATTTTCTTCCACCG", 80),
        );
        println!("Alignment ops: \n{:?}", mg.get_alignment().operations);

        assert_eq!(mg.get_max_gap_error(), 4);
        assert!(mg.gap_within_max_error());
        assert_eq!(mg.get_gap_levenshtein_distance(), 3);
        let mgi = MappedGapAlignmentInfo {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
            alignment_operations: mg.get_alignment().operations.clone(),
        };
        assert_eq!(mgi.get_num_matches(), 12);
        assert_eq!(mgi.get_num_mismatches(), 0);
        assert_eq!(mgi.get_num_insertions(), 0);
        assert_eq!(mgi.get_num_deletions(), 3);
        assert!(!mgi.ends_with_deletion());
        assert!(!mgi.ends_with_insertion());
        assert!(!mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // Alignment:
        // gap: TAGTTTCCCCTTCA-
        //      ||||||||\|||||x
        // exp: TAGTTTCCACTTCAT

        // Alignment ops:
        // [Match, Match, Match, Match, Match, Match, Match, Match, Subst, Match, Match, Match, Match, Match, Del]
        let expected_gap_seq = "TAGTTTCCACTTCAT".to_string();
        let gap_seq = "TAGTTTCCCCTTCA".to_string();
        let mg = MappedGap {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
        };
        println!(
            "Alignment: \n{}",
            mg.get_alignment()
                .pretty(b"TAGTTTCCCCTTCA", b"TAGTTTCCACTTCAT", 80),
        );
        println!("Alignment ops: \n{:?}", mg.get_alignment().operations);

        let mgi = MappedGapAlignmentInfo {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
            alignment_operations: mg.get_alignment().operations.clone(),
        };
        assert_eq!(mgi.get_num_matches(), 13);
        assert_eq!(mgi.get_num_mismatches(), 1);
        assert_eq!(mgi.get_num_insertions(), 0);
        assert_eq!(mgi.get_num_deletions(), 1);
        assert!(mgi.ends_with_deletion());
        assert!(!mgi.ends_with_insertion());
        assert!(!mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // Alignment:
        // gap: CTTCCTTC-CTT
        //      ||||||||x|||
        // exp: CTTCCTTCGCTTCTT

        // Alignment ops:
        // [Match, Match, Match, Match, Match, Match, Match, Match, Del, Match,
        //    Match, Match, Yclip(3)]
        let expected_gap_seq = "CTTCCTTCGCTTTTT".to_string();
        let gap_seq = "CTTCCTTCCTT".to_string();
        let mg = MappedGap {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
        };
        println!(
            "Alignment: \n{}",
            mg.get_alignment()
                .pretty(b"CTTCCTTCCTT", b"CTTCCTTCGCTTTTT", 80),
        );
        println!("Alignment ops: \n{:?}", mg.get_alignment().operations);

        let mgi = MappedGapAlignmentInfo {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
            alignment_operations: mg.get_alignment().operations.clone(),
        };
        assert_eq!(mgi.get_num_matches(), 11);
        assert_eq!(mgi.get_num_mismatches(), 0);
        assert_eq!(mgi.get_num_insertions(), 0);
        assert_eq!(mgi.get_num_deletions(), 4);
        assert!(mgi.ends_with_deletion());
        assert!(!mgi.ends_with_insertion());
        assert!(!mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // Alignment:
        // gap: ACTGCTCAG---TCA
        //      |||||||||xxx\||
        // exp: ACTGCTCAGACCACA

        // Alignment ops:
        // [Match, Match, Match, Match, Match, Match, Match, Match, Match, Del,
        //    Del, Del, Subst, Match, Match]
        let expected_gap_seq = "ACTGCTCAGACCACA".to_string();
        let gap_seq = "ACTGCTCAGTCA".to_string();
        let mg = MappedGap {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
        };
        println!(
            "Alignment: \n{}",
            mg.get_alignment()
                .pretty(b"ACTGCTCAGTCA", b"ACTGCTCAGACCACA", 80),
        );
        println!("Alignment ops: \n{:?}", mg.get_alignment().operations);

        let mgi = MappedGapAlignmentInfo {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
            alignment_operations: mg.get_alignment().operations.clone(),
        };
        assert_eq!(mgi.get_num_matches(), 11);
        assert_eq!(mgi.get_num_mismatches(), 1);
        assert_eq!(mgi.get_num_insertions(), 0);
        assert_eq!(mgi.get_num_deletions(), 3);
        assert!(!mgi.ends_with_deletion());
        assert!(!mgi.ends_with_insertion());
        assert!(!mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // Alignment:
        // gap: TCATATCTGCCTCAAA
        //      ||\||\||||\|+|||
        // exp: TCTTAGCTGCAT-AAA

        // Alignment ops:
        // [Match, Match, Subst, Match, Match, Subst, Match, Match, Match, Match,
        //   Subst, Match, Ins, Match, Match, Match]
        let expected_gap_seq = "TCTTAGCTGCATAAA".to_string();
        let gap_seq = "TCATATCTGCCTCAAA".to_string();
        let mg = MappedGap {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
        };
        println!(
            "Alignment: \n{}",
            mg.get_alignment()
                .pretty(b"TCATATCTGCCTCAAA", b"TCTTAGCTGCATAAA", 80),
        );
        println!("Alignment ops: \n{:?}", mg.get_alignment().operations);

        let mgi = MappedGapAlignmentInfo {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
            alignment_operations: mg.get_alignment().operations.clone(),
        };
        assert_eq!(mgi.get_num_matches(), 12);
        assert_eq!(mgi.get_num_mismatches(), 3);
        assert_eq!(mgi.get_num_insertions(), 1);
        assert_eq!(mgi.get_num_deletions(), 0);
        assert!(!mgi.ends_with_deletion());
        assert!(!mgi.ends_with_insertion());
        assert!(!mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // Alignment:
        // gap: ATTCTCTTGAGACGTT
        //      \||||||||\|\||+|
        // exp: CTTCTCTTGGGCCG-T

        // Alignment ops:
        // [Subst, Match, Match, Match, Match, Match, Match, Match, Match, Subst,
        //   Match, Subst, Match, Match, Ins, Match]
        let expected_gap_seq = "CTTCTCTTGGGCCGT".to_string();
        let gap_seq = "ATTCTCTTGAGACGTT".to_string();
        let mg = MappedGap {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
        };
        println!(
            "Alignment: \n{}",
            mg.get_alignment()
                .pretty(b"ATTCTCTTGAGACGTT", b"CTTCTCTTGGGCCGT", 80),
        );
        println!("Alignment ops: \n{:?}", mg.get_alignment().operations);

        let mgi = MappedGapAlignmentInfo {
            gap_seq: gap_seq.clone(),
            expected_gap_seq: expected_gap_seq.clone(),
            alignment_operations: mg.get_alignment().operations.clone(),
        };
        assert_eq!(mgi.get_num_matches(), 12);
        assert_eq!(mgi.get_num_mismatches(), 3);
        assert_eq!(mgi.get_num_insertions(), 1);
        assert_eq!(mgi.get_num_deletions(), 0);
        assert!(!mgi.ends_with_deletion());
        assert!(!mgi.ends_with_insertion());
        assert!(!mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // assert!(false);
    }

    #[test]
    fn test_gap_alignment() -> Result<()> {
        let probe_set = ProbeSetReference::from_path(
            &TargetSetPath::from("../cr_lib/test/target_panels/mock_probe_set_file_format_3.csv"),
            None,
            0,
        )?;

        let probes = probe_set.sorted_probes();
        assert_eq!(probes.len(), 87);

        let gapfill_probe = probes[85];
        let lhs_seq = "CTTCTCCAGGGAGGAGCTGGAAGCA";
        let rhs_seq = "TCTCTTGCTCGAAGTCCAGGGCGAC";
        let expected_gap_seq = "GCCGTGGCCA";
        assert_eq!(gapfill_probe.region, Some(ProbeRegion::Unspliced));
        assert_eq!(gapfill_probe.probe_type, ProbeType::PairedGapAlign);
        assert_eq!(gapfill_probe.ref_sequence_name, "not_a_real_ref");
        assert_eq!(gapfill_probe.ref_sequence_pos, Some(13));
        assert_eq!(gapfill_probe.cigar_string, "60M");
        let gapfill_probe_seq = probe_set.probe_to_seq.get(gapfill_probe).unwrap();
        assert_eq!(
            std::str::from_utf8(gapfill_probe_seq.lhs.as_ref()).unwrap(),
            lhs_seq
        );
        assert_eq!(
            std::str::from_utf8(gapfill_probe_seq.rhs.as_ref()).unwrap(),
            rhs_seq
        );
        assert_eq!(
            std::str::from_utf8(gapfill_probe_seq.gap.as_ref()).unwrap(),
            expected_gap_seq
        );

        let perfect_read = lhs_seq.to_string() + expected_gap_seq + rhs_seq + "AAACTGGCTGACTGAC";
        let mapped_probe = probe_set.align_probe_read(perfect_read.as_bytes());
        assert_eq!(mapped_probe.lhs_probe(), mapped_probe.rhs_probe());
        assert_eq!(mapped_probe.probes().next().unwrap(), gapfill_probe);
        assert_eq!(
            mapped_probe.gap().unwrap().expected_gap_seq.clone(),
            expected_gap_seq.to_string()
        );
        assert_eq!(
            mapped_probe.gap().unwrap().gap_seq.clone(),
            expected_gap_seq.to_string()
        );
        assert!(mapped_probe.gap().unwrap().gap_within_max_error());

        // gap: GCCGTGGCC-
        //      |||||||||x
        // exp: GCCGTGGCCG
        // Alignment ops:
        //  [Match, Match, Match, Match, Match, Match, Match, Match, Match, Del]
        let read_with_del_end_of_gap = lhs_seq.to_string()
            + &expected_gap_seq[0..expected_gap_seq.len() - 1]
            + rhs_seq
            + "AAACTGGCTGACTGAC";
        let mapped_probe = probe_set.align_probe_read(read_with_del_end_of_gap.as_bytes());
        assert_eq!(mapped_probe.lhs_probe(), mapped_probe.rhs_probe());
        assert_eq!(mapped_probe.probes().next().unwrap(), gapfill_probe);
        assert_eq!(
            mapped_probe.gap().unwrap().expected_gap_seq.clone(),
            expected_gap_seq.to_string()
        );
        assert_eq!(
            mapped_probe.gap().unwrap().gap_seq.clone(),
            expected_gap_seq[0..expected_gap_seq.len() - 1].to_string()
        );
        assert!(mapped_probe.gap().unwrap().gap_within_max_error()); // 1 base del is within 90% so it has expected gap
        println!(
            "Alignment: \n{}",
            mapped_probe
                .gap()
                .unwrap()
                .get_alignment()
                .pretty(b"GCCGTGGCC", b"GCCGTGGCCG", 80),
        );
        println!(
            "Alignment ops: \n{:?}",
            mapped_probe.gap().unwrap().get_alignment().operations
        );
        let mgi = MappedGapAlignmentInfo {
            gap_seq: mapped_probe.gap().unwrap().gap_seq.clone(),
            expected_gap_seq: mapped_probe.gap().unwrap().expected_gap_seq.clone(),
            alignment_operations: mapped_probe.gap().unwrap().get_alignment().operations,
        };
        assert_eq!(mgi.get_num_matches(), 9);
        assert_eq!(mgi.get_num_mismatches(), 0);
        assert_eq!(mgi.get_num_insertions(), 0);
        assert_eq!(mgi.get_num_deletions(), 1);
        assert!(mgi.ends_with_deletion());
        assert!(!mgi.ends_with_insertion());
        assert!(!mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // gap:     TTGACCATT
        //          \||\|||
        // exp:  GCCGTGGCCA
        // Alignment ops:
        //  [Yclip(3), Subst, Match, Match, Subst, Match, Match, Match, Xclip(2)]
        let read_with_complex_alignment =
            lhs_seq.to_string() + "TTGACCAAC" + rhs_seq + "AAACTGGCTGACTGAC";
        let mapped_probe = probe_set.align_probe_read(read_with_complex_alignment.as_bytes());
        assert_eq!(mapped_probe.lhs_probe(), mapped_probe.rhs_probe());
        assert_eq!(mapped_probe.probes().next().unwrap(), gapfill_probe);
        assert_eq!(
            mapped_probe.gap().unwrap().expected_gap_seq.clone(),
            expected_gap_seq.to_string()
        );
        assert_eq!(
            mapped_probe.gap().unwrap().gap_seq.clone(),
            "TTGACCAAC".to_string()
        );
        assert!(!mapped_probe.gap().unwrap().gap_within_max_error());
        println!(
            "Alignment: \n{}",
            mapped_probe
                .gap()
                .unwrap()
                .get_alignment()
                .pretty(b"TTGACCAAC", b"GCCGTGGCCA", 80),
        );
        println!(
            "Alignment ops: \n{:?}",
            mapped_probe.gap().unwrap().get_alignment().operations
        );

        let mgi = MappedGapAlignmentInfo {
            gap_seq: mapped_probe.gap().unwrap().gap_seq.clone(),
            expected_gap_seq: mapped_probe.gap().unwrap().expected_gap_seq.clone(),
            alignment_operations: mapped_probe.gap().unwrap().get_alignment().operations,
        };

        assert_eq!(mgi.get_num_matches(), 5);
        assert_eq!(mgi.get_num_mismatches(), 2);
        assert_eq!(mgi.get_num_insertions(), 2);
        assert_eq!(mgi.get_num_deletions(), 3);
        assert!(!mgi.ends_with_deletion());
        assert!(mgi.ends_with_insertion());
        assert!(mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        // gap: GCCGTGG-CA
        //      |||||||x||
        // exp: GCCGTGGCCA
        // Alignment ops:
        //  [Match, Match, Match, Match, Match, Match, Match, Del, Match, Match]
        let read_with_complex_alignment =
            lhs_seq.to_string() + "GCCGTGGCA" + rhs_seq + "AAACTGGCTGACTGAC";
        let mapped_probe = probe_set.align_probe_read(read_with_complex_alignment.as_bytes());
        assert_eq!(mapped_probe.lhs_probe(), mapped_probe.rhs_probe());
        assert_eq!(mapped_probe.probes().next().unwrap(), gapfill_probe);
        assert_eq!(
            mapped_probe.gap().unwrap().expected_gap_seq.clone(),
            expected_gap_seq.to_string()
        );
        assert_eq!(
            mapped_probe.gap().unwrap().gap_seq.clone(),
            "GCCGTGGCA".to_string()
        );
        assert!(mapped_probe.gap().unwrap().gap_within_max_error());
        println!(
            "Alignment: \n{}",
            mapped_probe
                .gap()
                .unwrap()
                .get_alignment()
                .pretty(b"GCCGTGGCA", b"GCCGTGGCCA", 80),
        );
        println!(
            "Alignment ops: \n{:?}",
            mapped_probe.gap().unwrap().get_alignment().operations
        );

        let mgi = MappedGapAlignmentInfo {
            gap_seq: mapped_probe.gap().unwrap().gap_seq.clone(),
            expected_gap_seq: mapped_probe.gap().unwrap().expected_gap_seq.clone(),
            alignment_operations: mapped_probe.gap().unwrap().get_alignment().operations,
        };

        assert_eq!(mgi.get_num_matches(), 9);
        assert_eq!(mgi.get_num_mismatches(), 0);
        assert_eq!(mgi.get_num_insertions(), 0);
        assert_eq!(mgi.get_num_deletions(), 1);
        assert!(!mgi.ends_with_deletion());
        assert!(!mgi.ends_with_insertion());
        assert!(!mgi.starts_with_deletion());
        assert!(!mgi.starts_with_insertion());

        Ok(())
    }

    #[test]
    fn test_alignment_score() -> Result<()> {
        let probe_set = ProbeSetReference::from_path(
            &TargetSetPath::from("../cr_lib/test/target_panels/mock_probe_set_file_format_3.csv"),
            None,
            0,
        )?;
        let gapfill_probe = probe_set.sorted_probes()[85];
        let lhs_seq = "CTTCTCCAGGGAGGAGCTGGAAGCA";
        let rhs_seq = "TCTCTTGCTCGAAGTCCAGGGCGAC";
        let gap_seq = "GCCGTGGCCA";
        let suffix = "AAACTGGCTGACTGAC";
        let align = |lhs: &str, gap: &str, rhs: &str, suffix: &str| {
            let mapped_probe =
                probe_set.align_probe_read(format!("{lhs}{gap}{rhs}{suffix}").as_bytes());
            assert_eq!(mapped_probe.lhs_probe(), Some(gapfill_probe));
            assert_eq!(mapped_probe.rhs_probe(), Some(gapfill_probe));
            mapped_probe
        };
        let alignment_score = |alignment_score, edit_distance| {
            Some(AlignmentScore {
                alignment_score,
                edit_distance,
            })
        };

        // Exact match.
        let mapped_probe = align(lhs_seq, gap_seq, rhs_seq, suffix);
        assert!(!mapped_probe.is_fallback_rescue());
        assert_eq!(mapped_probe.alignment_score(), alignment_score(50, 0));

        // One mismatch in the LHS.
        let lhs_mismatch = "CTTATCCAGGGAGGAGCTGGAAGCA";
        let mapped_probe = align(lhs_mismatch, gap_seq, rhs_seq, suffix);
        assert!(!mapped_probe.is_fallback_rescue());
        assert_eq!(mapped_probe.alignment_score(), alignment_score(48, 1));

        // One mismatch in the gap, which is excluded from the edit distance.
        let mapped_probe = align(lhs_seq, "GCCGTGGCCT", rhs_seq, suffix);
        assert_eq!(mapped_probe.alignment_score(), alignment_score(50, 0));

        // One deleted base in the RHS, rescued by the Smith-Waterman fallback.
        let rhs_deletion = "TCTCTTGCTCGAGTCCAGGGCGAC";
        let mapped_probe = align(lhs_seq, gap_seq, rhs_deletion, "");
        assert!(mapped_probe.is_fallback_rescue());
        assert_eq!(mapped_probe.edit_distance(), 1);

        // Unmapped.
        let mapped_probe = probe_set.align_probe_read(&[b'N'; 60]);
        assert_eq!(mapped_probe.alignment_score(), None);

        Ok(())
    }

    /// A transcriptome reference loaded for merging probe sets.
    struct TestReference(Transcriptome, ReferenceGenomes);

    impl TestReference {
        fn load(path: &str) -> Self {
            Self(
                Transcriptome::from_reference_path(Path::new(path)).unwrap(),
                ReferenceGenomes::from_reference_path(&path.into()).unwrap(),
            )
        }

        fn get(&self) -> (&Transcriptome, &ReferenceGenomes) {
            (&self.0, &self.1)
        }
    }

    #[test]
    fn test_probe_set_merge_one_genome() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_a.csv"),
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_b.csv"),
            ],
            &mut writer,
            Some(TestReference::load("test/reference/GRCh38_ref_tiny").get()),
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_preserve_genome_input_order() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/mm10-fmt3-refv20_a.csv"),
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_a.csv"),
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_b.csv"),
                TargetSetPath::from("test/probe_set_merge/mm10-fmt3-refv20_b.csv"),
            ],
            &mut writer,
            Some(TestReference::load("test/reference/GRCh38-and-mm10_ref_tiny").get()),
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_merge_two_genomes_same_version() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv20_a.csv"),
                TargetSetPath::from("test/probe_set_merge/mm10-fmt3-refv20_a.csv"),
            ],
            &mut writer,
            Some(TestReference::load("test/reference/GRCh38-and-mm10_ref_tiny").get()),
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_preserve_record_input_order() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_a.csv"),
                TargetSetPath::from("test/probe_set_merge/mm10-fmt3-refv20_a.csv"),
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_b.csv"),
            ],
            &mut writer,
            Some(TestReference::load("test/reference/GRCh38-and-mm10_ref_tiny").get()),
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_merge_two_genomes_same_version_format2() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt2-refv20_a.csv"),
                TargetSetPath::from("test/probe_set_merge/mm10-fmt2-refv20_a.csv"),
            ],
            &mut writer,
            Some(TestReference::load("test/reference/GRCh38-and-mm10_ref_tiny").get()),
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_merge_two_genomes_different_version() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_a.csv"),
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_b.csv"),
                TargetSetPath::from("test/probe_set_merge/mm10-fmt3-refv20_a.csv"),
            ],
            &mut writer,
            Some(TestReference::load("test/reference/GRCh38-and-mm10_ref_tiny").get()),
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_merge_diff_format() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt2-refv20_a.csv"),
                TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv20_a.csv"),
            ],
            &mut writer,
            Some(TestReference::load("test/reference/GRCh38_ref_tiny").get()),
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_merge() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/set1.csv"),
                TargetSetPath::from("test/probe_set_merge/set2.csv"),
            ],
            &mut writer,
            None,
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_merge_different_headers() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/set1.csv"),
                TargetSetPath::from("test/probe_set_merge/additional_column.csv"),
            ],
            &mut writer,
            Some(TestReference::load("test/reference/GRCh38_ref_tiny").get()),
        )?;
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }

    #[test]
    fn test_probe_set_merge_error_same_genome_different_version() {
        let mut writer = Vec::new();
        assert!(
            merge_probe_set_csvs(
                &[
                    TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv20_a.csv"),
                    TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_a.csv"),
                    TargetSetPath::from("test/probe_set_merge/GRCh38-fmt3-refv24_b.csv"),
                ],
                &mut writer,
                None,
            )
            .is_err()
        );
    }

    #[test]
    fn test_probe_set_merge_deduplicate() -> Result<()> {
        let mut writer = Vec::new();
        merge_probe_set_csvs(
            &[
                TargetSetPath::from("test/probe_set_merge/set1.csv"),
                TargetSetPath::from("test/probe_set_merge/set1.csv"),
            ],
            &mut writer,
            None,
        )?;
        // Merging the same file with itself should result in the original file
        // due to probe deduplication, assuming that the original file was valid
        // and contained no duplicate probes itself.
        insta::assert_snapshot!(String::from_utf8(writer)?);
        Ok(())
    }
}
