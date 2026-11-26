//! Compact shardio record types and helpers for read alignment and counting.

use crate::probe_set::{AlignmentScore, MappedProbe, Probe, ProbeSetReference};
use crate::reference::feature_extraction::{FeatureCandidates, FeatureData};
use crate::reference::feature_reference::FeatureReference;
use crate::rna_read::RnaRead;
use crate::types::LibraryType;
use anyhow::{Result, bail, ensure};
use barcode::{
    BarcodeSegment, BcSegSeq, BcSeq, OneEditCandidate, PosteriorCandidates, SquareBinIndex,
    Whitelist, WhitelistSource,
};
pub use canonical_idx::{CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx};
use fastq_set::RpRange;
use metric::TxHashMap;
use serde::{Deserialize, Serialize};
use shardio::SortKey;
use std::borrow::Cow;
use umi::UmiSeq;

/// Home of [`CanonicalPrimaryBcIdx`], nested so its inner `u32` is private even
/// to the rest of this module. Every read of the index therefore goes through
/// an accessor, which is what lets the top bit be repurposed as a correction
/// flag without any caller accidentally folding it into a sort key or hash.
mod canonical_idx {
    use serde::{Deserialize, Serialize};
    use std::cmp::Ordering;
    use std::hash::{Hash, Hasher};

    /// Canonical index into a barcode's primary-segment whitelist.
    ///
    /// Two raw variants that translate to the same canonical share an idx.
    /// Obtainable only via [`super::CanonicalBarcodeSpacePair::lookup_primary`]
    /// or [`super::CanonicalBarcodeSpace::lookup`], so idx values cannot be
    /// synthesized from raw enumerate positions by mistake.
    ///
    /// The `u32` is laid out as `[corrected:1 | canonical_index:31]`: bit 31 is
    /// a count-correction flag, bits 0–30 the whitelist index. `Eq`/`Ord`/`Hash`
    /// key only on [`Self::canonical_index`], so the flag never participates in
    /// sorting, grouping, or dedup. The 31-bit ceiling is enforced at whitelist
    /// construction (`CanonicalBarcodeSpace::from_sources_union`) and by [`Self::valid`].
    #[derive(Serialize, Deserialize, Copy, Clone, Debug, Default)]
    #[repr(transparent)]
    pub struct CanonicalPrimaryBcIdx(u32);

    const CORRECTED_BIT: u32 = 1 << 31;
    const INDEX_MASK: u32 = CORRECTED_BIT - 1;

    impl CanonicalPrimaryBcIdx {
        /// Construct from an index and its per-segment correction provenance.
        pub fn new(canonical_index: u32, corrected: bool) -> Self {
            assert!(
                canonical_index & CORRECTED_BIT == 0,
                "canonical primary index overflows 31 bits"
            );
            Self(canonical_index | if corrected { CORRECTED_BIT } else { 0 })
        }

        /// Wrap a valid whitelist index. The index must fit in 31 bits — the
        /// ceiling guaranteed upstream by `CanonicalBarcodeSpace::from_sources_union` —
        /// so a value that collides with the correction bit is a programming
        /// error.
        pub fn valid(canonical_index: u32) -> Self {
            Self::new(canonical_index, false)
        }

        /// The whitelist index (bits 0–30), correction flag masked off.
        pub fn canonical_index(self) -> u32 {
            self.0 & INDEX_MASK
        }

        /// Whether the correction flag (bit 31) is set.
        pub fn is_corrected(self) -> bool {
            self.0 & CORRECTED_BIT != 0
        }

        /// A copy with the correction flag set.
        pub fn with_corrected(self) -> Self {
            Self(self.0 | CORRECTED_BIT)
        }
    }

    impl PartialEq for CanonicalPrimaryBcIdx {
        fn eq(&self, other: &Self) -> bool {
            self.canonical_index() == other.canonical_index()
        }
    }
    impl Eq for CanonicalPrimaryBcIdx {}

    impl PartialOrd for CanonicalPrimaryBcIdx {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }
    impl Ord for CanonicalPrimaryBcIdx {
        fn cmp(&self, other: &Self) -> Ordering {
            self.canonical_index().cmp(&other.canonical_index())
        }
    }

    impl Hash for CanonicalPrimaryBcIdx {
        fn hash<H: Hasher>(&self, state: &mut H) {
            self.canonical_index().hash(state);
        }
    }

    /// Canonical index into a barcode's secondary-segment whitelist.
    ///
    /// The `u16` is laid out as `[corrected:1 | canonical_index:15]`.
    /// `Eq`/`Ord`/`Hash` key only on [`Self::canonical_index`].
    #[derive(Serialize, Deserialize, Copy, Clone, Debug, Default)]
    #[repr(transparent)]
    pub struct CanonicalSecondaryBcIdx(u16);

    const SECONDARY_CORRECTED_BIT: u16 = 1 << 15;
    const SECONDARY_INDEX_MASK: u16 = SECONDARY_CORRECTED_BIT - 1;

    impl CanonicalSecondaryBcIdx {
        /// Construct from an index and its per-segment correction provenance.
        pub fn new(canonical_index: u16, corrected: bool) -> Self {
            assert!(
                canonical_index & SECONDARY_CORRECTED_BIT == 0,
                "canonical secondary index overflows 15 bits"
            );
            Self(
                canonical_index
                    | if corrected {
                        SECONDARY_CORRECTED_BIT
                    } else {
                        0
                    },
            )
        }

        /// Wrap an uncorrected valid whitelist index.
        pub fn valid(canonical_index: u16) -> Self {
            Self::new(canonical_index, false)
        }

        /// The whitelist index with the correction flag masked off.
        pub fn canonical_index(self) -> u16 {
            self.0 & SECONDARY_INDEX_MASK
        }

        /// Whether this barcode segment was corrected.
        pub fn is_corrected(self) -> bool {
            self.0 & SECONDARY_CORRECTED_BIT != 0
        }

        /// A copy with the correction flag set.
        pub fn with_corrected(self) -> Self {
            Self(self.0 | SECONDARY_CORRECTED_BIT)
        }
    }

    impl PartialEq for CanonicalSecondaryBcIdx {
        fn eq(&self, other: &Self) -> bool {
            self.canonical_index() == other.canonical_index()
        }
    }
    impl Eq for CanonicalSecondaryBcIdx {}

    impl PartialOrd for CanonicalSecondaryBcIdx {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }
    impl Ord for CanonicalSecondaryBcIdx {
        fn cmp(&self, other: &Self) -> Ordering {
            self.canonical_index().cmp(&other.canonical_index())
        }
    }

    impl Hash for CanonicalSecondaryBcIdx {
        fn hash<H: Hasher>(&self, state: &mut H) {
            self.canonical_index().hash(state);
        }
    }
}

/// Home of [`PackedFeatureOrProbeIdx`], nested so its inner `u32` is private even to the
/// rest of this module — the same encapsulation [`CanonicalPrimaryBcIdx`] uses, and
/// for the same reason: bit 31 carries a flag, so a raw field read would return a
/// corrupted index.
mod packed_feature_or_probe_idx {
    use serde::{Deserialize, Serialize};
    use std::cmp::Ordering;
    use std::hash::{Hash, Hasher};

    /// A probe index (GEX) or feature index (feature barcode) with a path-specific
    /// provenance flag packed into its top bit.
    ///
    /// The flag means fallback rescue for GEX and feature correction for
    /// feature-barcode libraries. `Eq`/`Ord`/`Hash` key only on [`Self::index`],
    /// so provenance never participates in sorting, grouping, or deduplication.
    #[derive(Serialize, Deserialize, Copy, Clone, Debug, Default)]
    #[repr(transparent)]
    pub struct PackedFeatureOrProbeIdx(u32);

    const FALLBACK_BIT: u32 = 1 << 31;
    const INDEX_MASK: u32 = FALLBACK_BIT - 1;

    impl PackedFeatureOrProbeIdx {
        /// Wrap a probe or feature index. Nothing upstream bounds probe indices
        /// (`ProbeSetReference` enumerates a map) or feature indices
        /// (`FeatureReference::feature_defs.len()`) below 2^31, so the ceiling is
        /// asserted here rather than assumed.
        pub fn new(index: u32) -> Self {
            assert!(
                index & FALLBACK_BIT == 0,
                "probe/feature index {index} overflows 31 bits"
            );
            Self(index)
        }

        /// The probe or feature index (bits 0-30), flag masked off.
        pub fn index(self) -> u32 {
            self.0 & INDEX_MASK
        }

        /// Whether both GEX probe halves were rescued by the Smith-Waterman
        /// fallback aligner.
        pub fn is_fallback_rescue(self) -> bool {
            self.0 & FALLBACK_BIT != 0
        }

        /// A copy with the fallback-rescue flag set.
        pub fn with_fallback_rescue(self) -> Self {
            Self(self.0 | FALLBACK_BIT)
        }

        /// Whether a feature-barcode index was selected by feature correction.
        pub fn is_feature_corrected(self) -> bool {
            self.0 & FALLBACK_BIT != 0
        }

        /// A copy with the feature-correction provenance flag set.
        pub fn with_feature_corrected(self) -> Self {
            Self(self.0 | FALLBACK_BIT)
        }
    }

    impl PartialEq for PackedFeatureOrProbeIdx {
        fn eq(&self, other: &Self) -> bool {
            self.index() == other.index()
        }
    }
    impl Eq for PackedFeatureOrProbeIdx {}

    impl PartialOrd for PackedFeatureOrProbeIdx {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }
    impl Ord for PackedFeatureOrProbeIdx {
        fn cmp(&self, other: &Self) -> Ordering {
            self.index().cmp(&other.index())
        }
    }

    impl Hash for PackedFeatureOrProbeIdx {
        fn hash<H: Hasher>(&self, state: &mut H) {
            self.index().hash(state);
        }
    }
}

pub use packed_feature_or_probe_idx::PackedFeatureOrProbeIdx;

// ─── AlignedRead ────────────────────────────────────────────────────────────

/// Compact aligned-read record. 16 bytes in memory and under bincode.
#[derive(Serialize, Deserialize, Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Hash, Debug)]
pub struct AlignedRead {
    /// Canonical whitelist idx of the barcode's primary segment. 4B entries
    /// of headroom. "Canonical" means translation-collapsed for
    /// `Whitelist::Trans` whitelists — see [`CanonicalBarcodeSpace`].
    pub primary_bc_idx: CanonicalPrimaryBcIdx,

    /// Canonical whitelist idx of the barcode's secondary segment, when the
    /// construct has one. RTL has ≤96 canonical secondary barcodes today;
    /// the width is future-proofing.
    pub secondary_bc_idx: CanonicalSecondaryBcIdx,

    /// Verbatim copy of `RnaChunk::library_id` at ingestion time.
    /// Propagates unchanged into `UmiCount::library_idx`; callers must
    /// not invent a new numbering.
    pub library_id: u16,

    /// For GEX libraries, the zero-based probe index in `ProbeSetReference`;
    /// for non-GEX libraries, the feature index. The top bit carries
    /// path-specific provenance; read the index through
    /// [`PackedFeatureOrProbeIdx::index`].
    pub feature_or_probe_idx: PackedFeatureOrProbeIdx,

    /// 2-bit packed UMI sequence (≤16 bases). See `decode_umi_2bit` for
    /// the length-aware reverse operation.
    pub umi_packed: u32,
}

impl AlignedRead {
    /// Whether either barcode segment was corrected.
    pub fn barcode_was_corrected(self) -> bool {
        self.primary_bc_idx.is_corrected() || self.secondary_bc_idx.is_corrected()
    }
}

// ─── BarcodeSortKey ─────────────────────────────────────────────────────────

/// Sort key for `AlignedRead` shards: first by canonical primary-segment
/// idx, then by canonical secondary-segment idx. `library_id` intentionally
/// does not participate — reads from multiple libraries for a given
/// barcode cluster together so downstream UMI dedup can process them in
/// one pass.
pub struct BarcodeSortKey;

impl SortKey<AlignedRead> for BarcodeSortKey {
    type Key = (u32, u16);

    fn sort_key(r: &AlignedRead) -> Cow<'_, (u32, u16)> {
        Cow::Owned((
            r.primary_bc_idx.canonical_index(),
            r.secondary_bc_idx.canonical_index(),
        ))
    }
}

// ─── ShuntedRead ────────────────────────────────────────────────────────────

/// Count-free per-offset probe-barcode candidates produced by the variable
/// multiplexing-barcode (VMB) search. For each shifted offset in the probe window
/// whose sub-range is readable, this carries the observed segment and its one-edit
/// whitelist candidate list — the *enumerate* half of the VMB probe correction.
/// The count prior is applied by `decide_offsets`, so this is a complete,
/// read-free description of the per-offset correction state.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq, Eq)]
pub struct OffsetCandidates {
    /// The probe sub-range this offset examines.
    pub range: RpRange,
    /// The observed (invalid) probe segment at `range`.
    pub observed: BarcodeSegment,
    /// One-edit whitelist candidates for `observed`, in enumeration order.
    pub candidates: Vec<OneEditCandidate>,
}

/// The count-free `Pending` payload for a variable-offset probe (VMB) barcode:
/// the per-offset candidate sets across the bounded search window, plus the
/// structural-unusuality bit. Rescue replays the identical `decide_offsets`
/// (coalesce + at-most-one), applying the unusual short-circuit first, exactly
/// reproducing the inline VMB correction without the read.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq, Eq)]
pub struct ProbeOffsetCandidates {
    /// The probe segment as extracted at the default range (raw, invalid). The
    /// unusual-structure short-circuit flags this segment `InvalidStructure`
    /// without an offset search, and a window with no correcting offset leaves the
    /// probe as this observed segment.
    pub observed: BarcodeSegment,
    /// Per-offset one-edit candidates across the VMB search window, in ascending
    /// offset order.
    pub offsets: Vec<OffsetCandidates>,
    /// Whether the molecule is structurally unusual (`is_unusual_flex_molecule`),
    /// computed count-free from the full R1 before shunt trimming. When true,
    /// rescue flags the probe `InvalidStructure` without deciding offsets.
    pub unusual: bool,
}

/// Deferred probe resolution for a `GelBeadAndProbe` (VMB) barcode.
///
/// - `Resolved(seg)` — the probe was already whitelist-valid on entry (the VMB
///   search short-circuits), carried verbatim.
/// - `Pending(ProbeOffsetCandidates)` — the probe needs the variable-offset
///   search; rescue replays it read-free (unusual short-circuit, else
///   `decide_offsets`).
pub type ProbeResolution = Resolution<BarcodeSegment, ProbeOffsetCandidates>;

/// Deferred probe-segment resolution for a `GelBeadAndProbe` barcode, shaped by the
/// chemistry's probe-extraction strategy.
///
/// - `FixedOffset` — the probe sits at a fixed range and is corrected by the same
///   per-segment corrector as the gel bead (`Posterior`), so it carries a plain
///   [`SegmentResolution`] decided by the segment `decide` kernel.
/// - `VariableOffset` — the probe range is searched over a bounded offset window
///   (VMB), so it carries the per-offset candidate sets decided by `decide_offsets`.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub enum ProbeShunt {
    /// Fixed-offset probe: a per-segment (`Posterior`) correction at the default range.
    FixedOffset(SegmentResolution),
    /// Variable-offset (VMB) probe: a bounded offset search.
    VariableOffset(ProbeResolution),
}

/// One candidate in the spatial (Visium HD) `JointBc1Bc2` offset search: the read
/// sub-range examined and the observed (invalid) bytes there. `RESCUE_SHUNTED_READS`
/// FST-corrects `observed` against the count-built `CorrectionMap` — the same lookup
/// the inline `try_correct` makes on the read — so the search is replayed read-free.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq, Eq)]
pub struct SpatialCandidate {
    /// The read sub-range this candidate examines.
    pub range: RpRange,
    /// The observed (invalid) segment bytes at `range`.
    pub observed: BcSegSeq,
}

/// The per-case candidate search for a shunted two-segment spatial (Visium HD)
/// barcode, keyed on which segments were whitelist-valid on entry — the same
/// dispatch the inline `JointBc1Bc2` correction arm makes on `(valid1, valid2)`.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub enum SpatialSearch {
    /// segment1 (col) valid, segment2 (row) invalid: search segment2 downstream of
    /// segment1's end.
    Segment2 {
        /// Observed segment2 candidates, in ascending-length search order.
        candidates: Vec<SpatialCandidate>,
    },
    /// segment2 (row) valid, segment1 (col) invalid: search segment1 ending right
    /// before segment2's start.
    Segment1 {
        /// Observed segment1 candidates, in ascending-offset search order.
        candidates: Vec<SpatialCandidate>,
    },
    /// both segments invalid: joint offset×length search. Each candidate is a
    /// `(segment1, segment2)` observed pair scored by summed edit distance.
    Both {
        /// Joint candidates in flat-map (offset, len1, len2) enumeration order.
        candidates: Vec<(SpatialCandidate, SpatialCandidate)>,
    },
}

/// The count-free `Pending` payload for a two-segment spatial (Visium HD) barcode.
///
/// The `JointBc1Bc2` count-based correction re-searches read offsets against the
/// count-built `CorrectionMap`. This carries the extracted (default) segment ranges
/// and segments plus the enumerated candidate sub-ranges/observed bytes, so
/// `RESCUE_SHUNTED_READS` replays the identical min-edit-distance search read-free
/// via `decide_joint_bc1_bc2`.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct SpatialShunt {
    /// Extracted (pre-correction) segment ranges (`bc_range`): segment1 = col,
    /// segment2 = row.
    pub default_ranges: [RpRange; 2],
    /// Extracted (pre-correction) segments; the valid one is carried verbatim and the
    /// invalid one is the fallback when no candidate corrects.
    pub default_segments: [BarcodeSegment; 2],
    /// Per-case candidate search.
    pub search: SpatialSearch,
}

/// Per-segment deferred barcode-correction state for a [`ShuntedRead`], shaped by
/// the chemistry's barcode construct. Rescue decides the gel-bead segment first,
/// then the probe (matching the inline control flow), so the two axes are explicit
/// rather than a uniform `BarcodeConstruct`.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub enum ShuntedBarcode {
    /// Singleplex: a single gel-bead segment.
    GelBeadOnly(SegmentResolution),
    /// Multiplex: a gel-bead segment plus a probe segment.
    GelBeadAndProbe {
        /// Gel-bead segment resolution (`CorrectSubNotIndel` or `Posterior`).
        gel_bead: SegmentResolution,
        /// Probe segment resolution (fixed-offset `Posterior` or variable-offset search).
        probe: ProbeShunt,
    },
    /// Two-segment spatial (Visium HD): the count-based `JointBc1Bc2` offset search,
    /// deferred read-free as enumerated candidates.
    SpatialSegmented(SpatialShunt),
}

/// The count-free outcome of resolving one read component (a barcode segment or
/// the feature barcode) on the shunt path, deferred to `RESCUE_SHUNTED_READS`.
///
/// Every deferred component is scanned count-free in `ALIGN_FIRST_PROCESS_READS`
/// (the `enumerate` half of its corrector) and classified into one of two states;
/// rescue then makes the final decision with the count prior (the `decide` half),
/// calling the *same* kernel both halves share.
///
/// - `Resolved(R)` — resolved count-free; carries the component-specific resolved
///   payload `R` (a whitelist-valid [`BarcodeSegment`], or a feature index).
/// - `Pending(C)` — the choice needs the count prior; carries the count-free
///   candidate set `C` the prior will decide (a [`PendingSegment`],
///   [`ProbeOffsetCandidates`], or [`FeatureCandidates`]).
///
/// A component with no whitelist neighbour / no match is not represented here: it
/// is dropped inline in `ALIGN_FIRST_PROCESS_READS` rather than shunted, so the
/// shunt path never carries such a state.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq, Eq)]
pub enum Resolution<R, C> {
    /// Resolved count-free; carries the component-specific resolved payload.
    Resolved(R),
    /// Needs the count prior; carries the count-free candidate set to decide.
    Pending(C),
}

/// The count-free candidate set for one invalid barcode segment, tagged by the
/// corrector strategy the chemistry uses so `RESCUE_SHUNTED_READS` applies the
/// matching count-based `decide`.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub enum SegmentCandidates {
    /// `CorrectSubNotIndel`: the one-edit whitelist candidate list (in enumeration
    /// order), decided against the count prior via
    /// [`CorrectSubNotIndel::decide`](barcode::CorrectSubNotIndel::decide). Used by
    /// the flex-v2 gel-bead (and the VMB gel-bead).
    SubNotIndel(Vec<OneEditCandidate>),
    /// `Posterior`: the quality-weighted substitution candidates, decided against
    /// the count prior via [`Posterior::decide`](barcode::corrector::Posterior::decide).
    /// Used by every non-flex-v2 gel-bead (e.g. Flex v1, 3'/5' GEX).
    Posterior(PosteriorCandidates),
}

/// The count-free `Pending` payload for one invalid barcode segment: the observed
/// (invalid) segment plus its strategy-tagged candidate set. Rescue applies the
/// count prior via the matching corrector `decide`, reproducing the inline
/// correction exactly without the read.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct PendingSegment {
    /// The observed (invalid) segment.
    pub observed: BarcodeSegment,
    /// Count-free candidate set, tagged by corrector strategy.
    pub candidates: SegmentCandidates,
}

/// Deferred barcode-segment resolution in a [`ShuntedRead`].
///
/// - `Resolved(seg)` — the segment was already whitelist-valid; carried verbatim
///   so rescue recomputes the canonical index and the barcode-correction metrics
///   without re-deriving it.
/// - `Pending(PendingSegment)` — the segment was invalid; rescue decides it from
///   the carried one-edit candidate list + count prior.
pub type SegmentResolution = Resolution<BarcodeSegment, PendingSegment>;

/// Deferred feature resolution in a read-free [`ShuntedRead`].
///
/// The feature-axis analogue of [`SegmentResolution`]: rather than retain the
/// feature-bearing read so rescue can re-run the abundance-weighted correction,
/// carry the count-free whitelist-hit candidates ([`FeatureCandidates`]) and let
/// rescue apply the `feature_dist` prior via
/// [`FeatureExtractor::decide_candidates_feature`].
///
/// - `Resolved(Some(idx))` — feature resolved count-free; emits an `AlignedRead`
///   once the barcode is valid and the UMI passes.
/// - `Resolved(None)` — barcode-universe entry only (e.g. GEX unmapped); no
///   `AlignedRead`.
/// - `Pending(FeatureCandidates)` — non-exact feature barcode; rescue applies the
///   `feature_dist` prior via `decide_candidates_feature`, reproducing the
///   align-first feature assignment `match_read` yields without the read.
///
/// [`FeatureExtractor::decide_candidates_feature`]:
///     crate::reference::feature_extraction::FeatureExtractor::decide_candidates_feature
pub type FeatureResolution = Resolution<Option<u32>, FeatureCandidates>;

/// Shunt record written by ALIGN_FIRST_PROCESS_READS and consumed by
/// RESCUE_SHUNTED_READS. The barcode correction is deferred as per-segment
/// candidate lists (or a probe offset window), and the feature is either resolved
/// count-free or carried as count-free captures. Rescue rebuilds the corrected
/// [`SegmentedBarcode`] from the candidates + count prior and emits an
/// `AlignedRead` without touching the read sequence for the correction itself.
///
/// When BAM output is enabled, the read is *also* carried verbatim (see
/// [`Self::rna_read`]) purely so rescue can build a `pos_sorted` BAM record that
/// reflects the corrected barcode; that carriage is independent of, and does not
/// change, the count-free correction described above.
///
/// Every record in one stream shares a library and a GEM group, so that metadata
/// lives on the stream rather than on each record. Rescue reads it from there.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct ShuntedRead {
    /// 2-bit packed UMI sequence, precomputed in AFPR.
    pub umi_2bit: u32,
    /// UMI validity, precomputed in AFPR (rescue gates emission on it).
    pub umi_valid: bool,
    /// Deferred feature resolution — resolved index or count-free feature
    /// captures for the `feature_dist` correction.
    pub feature: FeatureResolution,
    /// The full-fidelity mapping status decided when this record was built
    /// (`ALIGN_FIRST_PROCESS_READS::resolve_feature_shunt` aligns the probe /
    /// matches the feature barcode before shunting). Carried so that when rescue
    /// sheds this read at the UMI or feature gate it can emit a full-population
    /// [`DiscardedRead`] without re-aligning — the mapping is correction- and
    /// count-independent, so the value decided at shunt-build time is exactly the
    /// one rescue would recompute. Read-free, matching the rest of this record.
    pub decided_mapping: DecidedMapping,
    /// Per-segment deferred barcode-correction state.
    pub barcode: ShuntedBarcode,
    /// When `Some`, the barcode was already valid and **counted** in AFPR (the
    /// read is shunted only to resolve a `Pending` feature); it carries
    /// the canonical indices so rescue emits without re-correcting, re-counting,
    /// or re-recording barcode-correction metrics. When `None`, the barcode is
    /// unresolved and rescue count-corrects, counts, and metrics it from
    /// `barcode`, exactly as sort-first's `BARCODE_CORRECTION` does.
    pub resolved_barcode: Option<(CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx)>,
    /// The full read, boxed to avoid growing every `ShuntedRead` by
    /// `size_of::<RnaRead>()`, and `None` when BAM output is disabled (`no_bam`).
    /// Present so `RESCUE_SHUNTED_READS` can build a `pos_sorted` BAM record after
    /// correcting the barcode.
    pub rna_read: Option<Box<RnaRead>>,
    /// The probe alignment score and edit distance of a mapped GEX read, carried
    /// for its `AS:i` and `NM:i` BAM tags. `None` when unmapped, for a
    /// feature-barcode read, or when BAM output is disabled (`no_bam`).
    pub alignment_score: Option<AlignmentScore>,
}

// ─── DiscardedRead ────────────────────────────────────────────────────────────

/// The probe each half of a read mapped to, as indices into
/// `ProbeSetReference::sorted_probes()`, with [`ProbePair::UNMAPPED`] as the niche
/// for a half that did not map.
#[derive(Serialize, Deserialize, Copy, Clone, Eq, PartialEq, Debug)]
pub struct ProbePair {
    lhs: u32,
    rhs: u32,
}

impl ProbePair {
    /// The niche value for a half that did not map to any probe.
    pub const UNMAPPED: u32 = u32::MAX;

    /// Build a pair from two optional probe indices. At least one must be `Some` —
    /// a pair with neither half mapped is [`MapClass::Unmapped`], not a `Mapped`
    /// with an empty pair.
    ///
    /// Indices must stay below the [`Self::UNMAPPED`] niche; nothing upstream bounds
    /// them (`ProbeSetReference` enumerates a map), so it is asserted here.
    pub fn new(lhs: Option<u32>, rhs: Option<u32>) -> Self {
        assert!(
            lhs.is_some() || rhs.is_some(),
            "a ProbePair must have at least one mapped half"
        );
        let encode = |x: Option<u32>| {
            let v = x.unwrap_or(Self::UNMAPPED);
            assert!(
                v != Self::UNMAPPED || x.is_none(),
                "probe index collides with the unmapped niche"
            );
            v
        };
        Self {
            lhs: encode(lhs),
            rhs: encode(rhs),
        }
    }

    /// The probe index of the left half, or `None` when it did not map.
    pub fn lhs(self) -> Option<u32> {
        (self.lhs != Self::UNMAPPED).then_some(self.lhs)
    }

    /// The probe index of the right half, or `None` when it did not map.
    pub fn rhs(self) -> Option<u32> {
        (self.rhs != Self::UNMAPPED).then_some(self.rhs)
    }

    /// The distinct probe indices the read mapped to, deduplicated on value so that
    /// both halves landing on one probe yield a single entry — matching
    /// `MappedProbe::genomes` / `mapped_genes`, which deduplicate the same way.
    pub fn distinct(self) -> impl Iterator<Item = u32> {
        let lhs = self.lhs();
        let rhs = self.rhs();
        lhs.into_iter().chain(if lhs == rhs { None } else { rhs })
    }
}

/// Compact GEX/probe mapping status sufficient to reconstruct mapping metrics
/// without retaining a full [`MappedProbe`].
#[derive(Serialize, Deserialize, Copy, Clone, Eq, PartialEq, Debug)]
pub enum MapClass {
    /// Neither probe half mapped (`!MappedProbe::is_mapped()`).
    Unmapped,
    /// At least one half mapped.
    Mapped {
        /// The probe each half mapped to.
        probes: ProbePair,
        /// `MappedProbe::mapq()` — 255 conf, 3 split, 1 half, 5 gap-not-within-error.
        /// A read is confidently mapped exactly when this is 255.
        mapq: u8,
        /// `MappedProbe::is_fallback_rescue()` — both halves rescued by the SW
        /// fallback aligner.
        fallback: bool,
    },
}

impl MapClass {
    /// Reduce a probe alignment to probe indices and metric-relevant flags.
    pub fn from_mapped_probe(
        mapping: &MappedProbe,
        probe_set_reference: &ProbeSetReference,
    ) -> Self {
        if !mapping.is_mapped() {
            return Self::Unmapped;
        }
        let probe_index =
            |probe: &Probe| probe_set_reference.probe_id_to_index(&probe.probe_id) as u32;
        Self::Mapped {
            probes: ProbePair::new(
                mapping.lhs_probe().map(probe_index),
                mapping.rhs_probe().map(probe_index),
            ),
            mapq: mapping.mapq(),
            fallback: mapping.is_fallback_rescue(),
        }
    }
}

/// The MAPQ `MappedProbe::mapq` assigns to a confidently-mapped read. `mapq == 255`
/// is equivalent to `MappedProbe::is_conf_mapped()`, so it is the sole conf-mapped
/// signal a [`MapClass`] needs to carry.
pub const MAPQ_CONF_MAPPED: u8 = 255;

/// The compact feature-barcode outcome a [`DiscardedRead`] carries.
///
/// `extracted` (a feature-barcode subsequence was captured from the read) and
/// `invalid` (captured but not a whitelist hit) are distinguished so the
/// full-population visitor can bump those counters separately, rather than
/// collapsing everything non-conf into one bucket.
#[derive(Serialize, Deserialize, Copy, Clone, Eq, PartialEq, Debug)]
pub enum FbOutcome {
    /// `match_read` returned `None`: no feature-barcode pattern matched.
    NotExtracted,
    /// A feature barcode was captured but hit no whitelist entry.
    ExtractedInvalid,
    /// A feature barcode hit more than one whitelist entry.
    Ambiguous,
    /// A feature barcode hit exactly one whitelist entry (the read is shed for
    /// another reason — e.g. an invalid UMI).
    ConfMapped {
        /// Feature index of the single whitelist hit.
        feature_idx: u32,
    },
    /// A non-exact feature barcode corrected to one whitelist feature.
    Corrected {
        /// Corrected feature index.
        feature_idx: u32,
    },
}

impl PackedFeatureOrProbeIdx {
    /// Reconstruct the feature assignment and its correction provenance.
    pub fn feature_barcode_outcome(self) -> FbOutcome {
        if self.is_feature_corrected() {
            FbOutcome::Corrected {
                feature_idx: self.index(),
            }
        } else {
            FbOutcome::ConfMapped {
                feature_idx: self.index(),
            }
        }
    }
}

/// The decided mapping half of a shed read's status, tagged by library path. It is
/// the field a [`ShuntedRead`] carries so that rescue can combine it with the
/// record's `umi_valid` to build a [`DiscardedStatus`] at a gate drop.
#[derive(Serialize, Deserialize, Copy, Clone, Eq, PartialEq, Debug)]
pub enum DecidedMapping {
    /// GEX / probe path.
    Gex(MapClass),
    /// Feature-barcode path.
    Fb(FbOutcome),
}

impl DecidedMapping {
    /// Apply a resolved feature assignment to a feature-barcode mapping decision.
    ///
    /// A pending feature that resolves uniquely is corrected. A captured feature
    /// that remains unresolved is invalid, while an unmatched extraction remains
    /// not extracted.
    pub fn finalize_feature(
        self,
        feature: &FeatureResolution,
        resolved_feature: Option<u32>,
    ) -> Self {
        let DecidedMapping::Fb(outcome) = self else {
            return self;
        };
        match feature {
            Resolution::Resolved(Some(feature_idx)) => DecidedMapping::Fb(FbOutcome::ConfMapped {
                feature_idx: *feature_idx,
            }),
            Resolution::Resolved(None) => DecidedMapping::Fb(outcome),
            Resolution::Pending(_) => match resolved_feature {
                Some(feature_idx) => DecidedMapping::Fb(FbOutcome::Corrected { feature_idx }),
                None if outcome == FbOutcome::NotExtracted => {
                    DecidedMapping::Fb(FbOutcome::NotExtracted)
                }
                None => DecidedMapping::Fb(FbOutcome::ExtractedInvalid),
            },
        }
    }
}

/// The compact status a [`DiscardedRead`] carries: the mapping decision plus the
/// UMI-validity bit (a valid-barcode read may be shed for an invalid UMI *before*
/// its mapping matters, so `umi_valid` is explicit rather than implied).
#[derive(Serialize, Deserialize, Copy, Clone, Eq, PartialEq, Debug)]
pub enum DiscardedStatus {
    /// GEX / probe path.
    Gex {
        /// Whether the read's UMI was valid.
        umi_valid: bool,
        /// The probe mapping decision.
        mapped: MapClass,
    },
    /// Feature-barcode path.
    Fb {
        /// Whether the read's UMI was valid.
        umi_valid: bool,
        /// The feature-barcode decision.
        outcome: FbOutcome,
    },
}

impl DiscardedStatus {
    /// Combine a read's `umi_valid` bit with the mapping decision carried on a
    /// [`ShuntedRead`] (rescue's two gate-drop sites).
    pub fn from_decided(umi_valid: bool, mapping: DecidedMapping) -> Self {
        match mapping {
            DecidedMapping::Gex(mapped) => DiscardedStatus::Gex { umi_valid, mapped },
            DecidedMapping::Fb(outcome) => DiscardedStatus::Fb { umi_valid, outcome },
        }
    }
}

/// Compact record for a valid-barcode read excluded from molecule counting.
///
/// It is sorted by the same [`BarcodeSortKey`] as [`AlignedRead`], carries no UMI
/// count, and retains only the fields needed for full-population metrics.
#[derive(Serialize, Deserialize, Copy, Clone, Eq, PartialEq, Debug)]
pub struct DiscardedRead {
    /// Canonical whitelist idx of the gel-bead segment (carries the count-correction
    /// flag in its top bit).
    pub primary_bc_idx: CanonicalPrimaryBcIdx,
    /// Canonical whitelist idx of the sample segment.
    pub secondary_bc_idx: CanonicalSecondaryBcIdx,
    /// Verbatim copy of `RnaChunk::library_id`, as on [`AlignedRead`].
    pub library_id: u16,
    /// The compact mapping / feature status driving the full-population metrics.
    pub status: DiscardedStatus,
}

impl DiscardedRead {
    /// Whether either barcode segment was corrected.
    pub fn barcode_was_corrected(self) -> bool {
        self.primary_bc_idx.is_corrected() || self.secondary_bc_idx.is_corrected()
    }
}

impl SortKey<DiscardedRead> for BarcodeSortKey {
    type Key = (u32, u16);

    fn sort_key(r: &DiscardedRead) -> Cow<'_, (u32, u16)> {
        Cow::Owned((
            r.primary_bc_idx.canonical_index(),
            r.secondary_bc_idx.canonical_index(),
        ))
    }
}

/// Classify a feature-barcode `match_read` result into the compact [`FbOutcome`].
///
/// A `Some` with zero whitelist hits is `ExtractedInvalid` (a barcode was captured
/// but matched nothing); `None` is `NotExtracted`. If `match_read` never yields a
/// zero-hit `Some`, `ExtractedInvalid` is simply never produced here — the variant
/// exists for the visitor's separate extracted/invalid counters.
pub fn fb_outcome_from(matched: Option<&FeatureData>) -> FbOutcome {
    match matched {
        None => FbOutcome::NotExtracted,
        Some(data) => match data.ids.len() {
            0 => FbOutcome::ExtractedInvalid,
            1 => FbOutcome::ConfMapped {
                feature_idx: data.ids[0].0 as u32,
            },
            _ => FbOutcome::Ambiguous,
        },
    }
}

// ─── LocalAlignedRead ───────────────────────────────────────────────────────

/// In-memory wrapper over `&AlignedRead` used at the `DupInput` call
/// sites in COUNT_UMIS_BY_BARCODE. Carries a few fields that are
/// derivable from the record + stage-scoped context, resolved once at
/// wrap-construction time so hot-path trait methods are field reads
/// rather than lookups.
pub struct LocalAlignedRead<'a> {
    /// Reference to the compact shardio record.
    pub record: &'a AlignedRead,

    /// Enumerate index within the current barcode group. Resets at each
    /// new barcode. Used as the tiebreaker inside mark_dups'
    /// `UmiSelectKey`; uniqueness is only required within a single
    /// `BarcodeDupMarker` invocation.
    pub local_idx: u32,

    /// Pre-resolved from `record.library_id` via the stage's
    /// `lib_types: Vec<LibraryType>` lookup.
    pub library_type: LibraryType,

    /// Pre-decoded from `record.umi_packed` + stage's `umi_len`. Decoded
    /// once per read rather than on every `DupInput::umi_seq` call.
    pub umi_seq: UmiSeq,

    /// Pre-resolved feature index in `FeatureReference`. For GEX
    /// libraries this is `probe_idx → Probe → Gene → gene_index`; for
    /// non-GEX libraries it is `record.feature_or_probe_idx`. `None` if
    /// the resolution fails (should not happen in practice — align-first
    /// filters unmapped reads upstream — but we preserve the Option
    /// shape the trait expects).
    ///
    /// Pre-resolving here keeps duplicate-marking feature lookup as a field
    /// read; `LocalAlignedRead` does not need the feature reference again.
    pub gene: Option<usize>,
}

impl<'a> LocalAlignedRead<'a> {
    /// Construct a wrapper by resolving the stage-scoped derived fields.
    ///
    /// - `lib_types` is indexed by `record.library_id`.
    /// - `umi_len` is the chemistry UMI length (typically 12 for RTL/Flex).
    /// - `sorted_probes` is the **pre-computed** probe slice
    ///   (`ProbeSetReference::sorted_probes()` called ONCE at stage
    ///   startup and stashed). Indexed by `feature_or_probe_idx` for GEX reads.
    ///   Passing the slice rather than the `&ProbeSetReference` avoids
    ///   calling `sorted_probes()` in the hot path — that method
    ///   allocates a `Vec<&Probe>` + sorts on every call.
    /// - `fr` is used for the gene-name → gene-index step for all reads.
    pub fn wrap(
        record: &'a AlignedRead,
        local_idx: u32,
        lib_types: &[LibraryType],
        umi_len: u8,
        sorted_probes: &[&Probe],
        fr: &FeatureReference,
    ) -> Self {
        let library_type = lib_types[record.library_id as usize];
        Self {
            record,
            local_idx,
            library_type,
            umi_seq: decode_umi_2bit(record.umi_packed, umi_len),
            gene: resolve_gene(
                record.feature_or_probe_idx.index(),
                library_type,
                sorted_probes,
                fr,
            ),
        }
    }
}

// ─── 2-bit UMI codec ────────────────────────────────────────────────────────

/// 2-bit pack a UMI into a u32. Thin wrapper over
/// `SSeqGen::encode_2bit_u32` for naming clarity; consumes the UmiSeq.
///
/// Panics if the UMI contains any non-ACGT base. Align-first emits only
/// UMIs for which `UmiInfo::new(seq, qual).is_valid` is true, so Ns are
/// filtered upstream.
#[inline]
pub fn encode_umi_2bit(umi: UmiSeq) -> u32 {
    umi.encode_2bit_u32()
}

/// Reverse of `encode_umi_2bit`. Requires the original length because
/// 2-bit encoding is length-ambiguous (leading zeros could be real 'A'
/// bases or absence).
///
/// Panics if `len > 16`.
pub fn decode_umi_2bit(packed: u32, len: u8) -> UmiSeq {
    let len = len as usize;
    assert!(len <= 16, "UMI length {len} exceeds 16 bp cap");
    const BASES: [u8; 4] = *b"ACGT";
    let mut bytes = [0u8; 16];
    for (str_pos, byte) in bytes[..len].iter_mut().enumerate() {
        let bit_pos = (len - 1) - str_pos; // matches encoder
        let code = ((packed >> (bit_pos * 2)) & 0b11) as usize;
        *byte = BASES[code];
    }
    // SAFETY: we've only written ACGT bytes.
    UmiSeq::from_bytes_unchecked(&bytes[..len])
}

// ─── resolve_gene ───────────────────────────────────────────────────────────

/// Resolve `AlignedRead::feature_or_probe_idx` to a `Gene` index (usize) in
/// `FeatureReference`'s index space.
///
/// - For `LibraryType::GeneExpression`: `feature_or_probe_idx` is a `probe_idx`.
///   Index into `sorted_probes` to get the probe, read its gene, then
///   resolve via `FeatureReference::gene_to_index`.
/// - For all other library types: `feature_or_probe_idx` is already a feature
///   index into `FeatureReference`, so cast directly.
///
/// `sorted_probes` **must** be the output of
/// `ProbeSetReference::sorted_probes()`. That sort order matches
/// `probe_set.rs:778-783`'s `probe_id_to_index` population, so indexing
/// `sorted_probes[probe_idx]` is semantically equivalent to
/// `probe_sequence_from_id(...)` at `probe_set.rs:845-853`, just
/// without per-call allocation.
pub fn resolve_gene(
    feature_or_probe_idx: u32,
    library_type: LibraryType,
    sorted_probes: &[&Probe],
    fr: &FeatureReference,
) -> Option<usize> {
    match library_type {
        LibraryType::GeneExpression => {
            let probe = sorted_probes.get(feature_or_probe_idx as usize)?;
            fr.gene_to_index.get(&probe.gene).copied()
        }
        _ => Some(feature_or_probe_idx as usize),
    }
}

// ─── CanonicalBarcodeSpace ──────────────────────────────────────────────────

/// Single-segment barcode lookup space with translation-collapsed
/// indexing.
///
/// All raw variants that share a translation resolve to the same
/// canonical idx; for Plain whitelists this is the enumerate-order
/// bijection.
pub struct CanonicalBarcodeSpace {
    /// Canonical bytes → canonical_idx. Keyed on the *canonical* form
    /// (translated, for `Trans`; identity, for `Plain`) since that's
    /// what `check_and_update` / `exact_match_with_translation`
    /// produce.
    canonical_to_idx: TxHashMap<BcSegSeq, u32>,
    /// Canonical_idx → canonical bytes. Length equals the number of
    /// unique canonicals.
    idx_to_canonical: Vec<BcSegSeq>,
}

impl CanonicalBarcodeSpace {
    /// Build the canonical space as the union of every source's canonical
    /// entries, walked in caller-supplied order: the first source defines
    /// indices `0..N-1` in its own file order, and each subsequent source
    /// contributes a new index only for a canonical byte not already seen.
    /// Deterministic given the same inputs in the same order. A single
    /// source is the degenerate case — pass a one-element iterator.
    pub fn from_sources_union<'a>(
        sources: impl IntoIterator<Item = &'a WhitelistSource>,
    ) -> Result<Self> {
        let mut canonical_to_idx: TxHashMap<BcSegSeq, u32> = TxHashMap::default();
        let mut idx_to_canonical: Vec<BcSegSeq> = Vec::new();
        let mut canonical_len: Option<usize> = None;
        for source in sources {
            for entry in source.iter()? {
                let (raw, translated, _id) = entry?;
                let canonical = translated.unwrap_or(raw);
                match canonical_len {
                    None => canonical_len = Some(canonical.len()),
                    Some(len) => ensure!(
                        canonical.len() == len,
                        "whitelist barcode lengths disagree across the union: {len} vs {} \
                         ({source:?})",
                        canonical.len()
                    ),
                }
                canonical_to_idx.entry(canonical).or_insert_with(|| {
                    let idx = u32::try_from(idx_to_canonical.len())
                        .expect("canonical whitelist exceeds u32 entries");
                    idx_to_canonical.push(canonical);
                    idx
                });
            }
        }
        assert!(
            idx_to_canonical.len() < (1usize << 31),
            "canonical whitelist has {} entries; the primary index reserves bit 31 for correction provenance",
            idx_to_canonical.len()
        );
        Ok(Self {
            canonical_to_idx,
            idx_to_canonical,
        })
    }

    /// Build a spatial (Visium HD) canonical space from a slide `WhitelistSource`.
    ///
    /// The canonical idx of a segment IS its `SquareBinRowOrColumnIndex.index` — the
    /// slide-file ordinal along that axis — so `lookup` returns the axis position that
    /// [`reconstruct_barcode`] assembles into the structured [`SquareBinIndex`], rather
    /// than an enumerate-order idx into a concatenated sequence. Returns the space plus
    /// the shared `size_um` (spot pitch, constant across the whitelist).
    pub fn from_spatial_source(source: &WhitelistSource) -> Result<(Self, u32)> {
        let Whitelist::SpatialHd(seqs) = &source.as_whitelist()? else {
            bail!("align-first spatial barcode segment has a non-SpatialHd whitelist");
        };
        // Axis indices are the dense enumerate ordinals `0..n`; order by index so the
        // idx→bytes vector is positional.
        let mut pairs: Vec<(usize, u32, BcSegSeq)> = seqs
            .iter()
            .map(|(seq, idx)| {
                (
                    idx.index,
                    u32::try_from(idx.index).expect("spatial axis index exceeds u32"),
                    *seq,
                )
            })
            .collect();
        pairs.sort_unstable_by_key(|(i, _, _)| *i);
        let size_um = seqs
            .values()
            .map(|idx| idx.size_um)
            .next()
            .unwrap_or_default();
        debug_assert!(
            seqs.values().all(|idx| idx.size_um == size_um),
            "spatial whitelist has mixed size_um"
        );
        let mut canonical_to_idx: TxHashMap<BcSegSeq, u32> = TxHashMap::default();
        let mut idx_to_canonical: Vec<BcSegSeq> = Vec::with_capacity(pairs.len());
        for (pos, (index, idx_u32, seq)) in pairs.into_iter().enumerate() {
            debug_assert_eq!(pos, index, "spatial axis indices are not dense 0..n");
            canonical_to_idx.insert(seq, idx_u32);
            idx_to_canonical.push(seq);
        }
        Ok((
            Self {
                canonical_to_idx,
                idx_to_canonical,
            },
            size_um,
        ))
    }

    /// Returns the canonical_idx if `seq` is a canonical whitelist
    /// value. Typically called after `whitelist().check_and_update()`
    /// has translated an observed segment into canonical form.
    pub fn lookup(&self, seq: &BcSegSeq) -> Option<u32> {
        self.canonical_to_idx.get(seq).copied()
    }

    /// Canonical bytes for the given canonical idx.
    pub fn canonical_bytes(&self, idx: u32) -> &BcSegSeq {
        &self.idx_to_canonical[idx as usize]
    }

    /// Number of unique canonical barcodes.
    pub fn len(&self) -> usize {
        self.idx_to_canonical.len()
    }

    /// True iff there are no canonical entries.
    pub fn is_empty(&self) -> bool {
        self.idx_to_canonical.is_empty()
    }
}

// ─── CanonicalBarcodeSpacePair ──────────────────────────────────────────────

/// Canonical barcode spaces for a barcode's primary segment and its optional
/// secondary segment. Typed accessors make it impossible to pass a primary
/// idx where a secondary idx is expected (and vice versa).
///
/// The primary/secondary names are generic because this pair backs more than
/// one chemistry family: for a single-cell construct, primary is the
/// gel-bead space and secondary is the sample (probe) space; for a spatial
/// (Visium HD) construct, primary/secondary are the slide's column/row axis
/// spaces instead.
pub struct CanonicalBarcodeSpacePair {
    /// Canonical space for the barcode's primary segment.
    pub primary: CanonicalBarcodeSpace,
    /// Canonical space for the barcode's secondary segment, when present.
    pub secondary: Option<CanonicalBarcodeSpace>,
    /// `Some(size_um)` for a Visium HD spatial construct. When set, `primary` /
    /// `secondary` are the col (first segment) / row (second segment) axis spaces and the two
    /// typed indices are `SquareBinRowOrColumnIndex.index` values, so
    /// [`reconstruct_barcode`] assembles a structured [`SquareBinIndex`] instead of
    /// concatenating sequences.
    pub spatial_size_um: Option<u32>,
}

impl CanonicalBarcodeSpacePair {
    /// True when the construct includes a secondary barcode segment.
    pub fn has_secondary_barcode(&self) -> bool {
        self.secondary.is_some()
    }

    /// Look up a primary segment sequence (in canonical form) and
    /// return its typed canonical idx if present.
    pub fn lookup_primary(&self, seq: &BcSegSeq) -> Option<CanonicalPrimaryBcIdx> {
        self.primary.lookup(seq).map(CanonicalPrimaryBcIdx::valid)
    }

    /// Look up a secondary segment sequence (in canonical form) and
    /// return its typed canonical idx if present.
    pub fn lookup_secondary(&self, seq: &BcSegSeq) -> Option<CanonicalSecondaryBcIdx> {
        self.secondary
            .as_ref()?
            .lookup(seq)
            .and_then(|i| u16::try_from(i).ok())
            .map(CanonicalSecondaryBcIdx::valid)
    }

    /// Canonical bytes for a typed primary idx.
    pub fn canonical_primary_bytes(&self, idx: CanonicalPrimaryBcIdx) -> &BcSegSeq {
        self.primary.canonical_bytes(idx.canonical_index())
    }

    /// Canonical bytes for a typed secondary idx, if this construct has a
    /// secondary segment.
    pub fn canonical_secondary_bytes(&self, idx: CanonicalSecondaryBcIdx) -> Option<&BcSegSeq> {
        self.secondary
            .as_ref()
            .map(|space| space.canonical_bytes(u32::from(idx.canonical_index())))
    }
}

// ─── reconstruct_barcode ────────────────────────────────────────────────────

/// Reconstruct the canonical `Barcode` for the given typed canonical
/// indices. Mirrors the pattern in `From<SegmentedBarcode> for Barcode`
/// (`barcode/src/lib.rs:1135-1145`): concatenate segments into a single
/// `BcSeq`, then `Barcode::with_seq`.
pub fn reconstruct_barcode(
    primary_bc_idx: CanonicalPrimaryBcIdx,
    secondary_bc_idx: CanonicalSecondaryBcIdx,
    spaces: &CanonicalBarcodeSpacePair,
) -> barcode::Barcode {
    // Spatial (Visium HD): the two canonical indices are the col (gel-bead slot =
    // first segment) and row (sample slot = second segment) axis positions. Assemble
    // the structured `SquareBinIndex` — the identical `Barcode` the sort-first
    // `From<SegmentedBarcode>` produces for a valid two-segment spatial barcode.
    if let Some(size_um) = spaces.spatial_size_um {
        return barcode::Barcode::with_square_bin_index(
            /* gem_group = */ 1,
            SquareBinIndex {
                row: u32::from(secondary_bc_idx.canonical_index()) as usize,
                col: primary_bc_idx.canonical_index() as usize,
                size_um,
            },
        );
    }
    let primary_seq = spaces.canonical_primary_bytes(primary_bc_idx);
    let mut sequence = BcSeq::new();
    sequence.push_unchecked(primary_seq.seq());
    if let Some(secondary_seq) = spaces.canonical_secondary_bytes(secondary_bc_idx) {
        sequence.push_unchecked(secondary_seq.seq());
    } else {
        debug_assert_eq!(secondary_bc_idx, CanonicalSecondaryBcIdx::valid(0));
    }
    barcode::Barcode::with_seq(/* gem_group = */ 1, sequence, /* valid = */ true)
}

// ─── Tests ───────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::probe_set::ProbeSetReference;
    use crate::reference::feature_reference::{FeatureDef, FeatureReference, FeatureType};
    use crate::reference::probe_set_reference::TargetSetPath;
    use crate::types::{FeatureBarcodeType, GenomeName};
    use barcode::{ReqStrand, WhitelistSource};
    use fastq_set::WhichRead;
    use std::collections::HashMap;
    use std::io::{BufWriter, Write};
    use tempfile::NamedTempFile;
    use transcriptome::Gene;

    /// Write a whitelist file to a `NamedTempFile`. Each entry is a
    /// tab-separated `raw<TAB>[translated]<TAB>[id]` row; `translated`
    /// and `id` are optional. For Plain fixtures pass single-column
    /// rows.
    fn write_whitelist(lines: &[&str]) -> NamedTempFile {
        let mut f = NamedTempFile::new().unwrap();
        {
            let mut w = BufWriter::new(&mut f);
            for line in lines {
                writeln!(w, "{line}").unwrap();
            }
        }
        f
    }

    // ─── 2-bit UMI codec ───────────────────────────────────────────────────

    #[test]
    fn umi_codec_roundtrip_all_12mers_sampled() {
        // 4^12 is 16M — reasonable to exhaustively test, but keep CI fast
        // by sampling every N-th sequence.
        for seed in (0..4u64.pow(12)).step_by(4096) {
            let bytes: [u8; 12] =
                std::array::from_fn(|i| b"ACGT"[((seed >> (2 * i)) & 3) as usize]);
            let umi = UmiSeq::from_bytes(&bytes);
            let packed = encode_umi_2bit(umi);
            let decoded = decode_umi_2bit(packed, 12);
            assert_eq!(decoded.seq(), umi.seq());
        }
    }

    #[test]
    fn umi_codec_known_vector() {
        let umi = UmiSeq::from_bytes(b"ACGT");
        assert_eq!(encode_umi_2bit(umi), 0b00_01_10_11);
        let back = decode_umi_2bit(0b00_01_10_11, 4);
        assert_eq!(back.seq(), b"ACGT");
    }

    #[test]
    fn umi_codec_zero_length() {
        let umi = UmiSeq::from_bytes(b"");
        assert_eq!(encode_umi_2bit(umi), 0);
        assert_eq!(decode_umi_2bit(0, 0).seq(), b"");
    }

    #[test]
    #[should_panic(expected = "non-ACGT sequence")]
    fn umi_codec_panics_on_non_acgt() {
        // 2-bit packing cannot represent a non-ACGT base. A UMI containing `N`
        // is `umi::is_valid == false`, so callers that may hold an unvalidated
        // UMI (the barcode-invalid shunt) must gate on validity before encoding.
        let _ = encode_umi_2bit(UmiSeq::from_bytes(b"ACGTN"));
    }

    #[test]
    #[should_panic(expected = "UMI length")]
    fn umi_codec_rejects_oversize_length() {
        decode_umi_2bit(0, 17);
    }

    // ─── AlignedRead serde size ─────────────────────────────────────────────

    #[test]
    fn aligned_read_bincode_size_is_16_bytes() {
        // Correction bits on both barcode indices and the fallback bit on the
        // feature index still serialize to 16 bytes.
        let r = AlignedRead {
            primary_bc_idx: CanonicalPrimaryBcIdx::valid(0x0034_5678).with_corrected(),
            secondary_bc_idx: CanonicalSecondaryBcIdx::new(0x0204, true),
            library_id: 0,
            feature_or_probe_idx: PackedFeatureOrProbeIdx::new(42).with_fallback_rescue(),
            umi_packed: 0x0102_0304,
        };
        let bytes = bincode::serialize(&r).unwrap();
        assert_eq!(bytes.len(), 16, "AlignedRead wire size must stay at 16 B");
        assert_eq!(
            size_of::<AlignedRead>(),
            16,
            "AlignedRead in-memory size must stay at 16 B"
        );
        let back: AlignedRead = bincode::deserialize(&bytes).unwrap();
        assert_eq!(back, r);
        assert!(back.primary_bc_idx.is_corrected());
        assert!(back.secondary_bc_idx.is_corrected());
    }

    // ─── DiscardedRead ────────────────────────────────────────────────────────

    #[test]
    fn discarded_read_bincode_roundtrips_and_is_compact() {
        let r = DiscardedRead {
            primary_bc_idx: CanonicalPrimaryBcIdx::valid(0x0034_5678).with_corrected(),
            secondary_bc_idx: CanonicalSecondaryBcIdx::new(0x0204, true),
            library_id: 3,
            status: DiscardedStatus::Gex {
                umi_valid: false,
                mapped: MapClass::Mapped {
                    probes: ProbePair::new(Some(7), Some(9)),
                    mapq: 3,
                    fallback: true,
                },
            },
        };
        let bytes = bincode::serialize(&r).unwrap();
        // The 8 B of barcode/library fields, two nested bincode enum discriminants
        // (`DiscardedStatus`, `MapClass`) at 4 B each, the 8 B probe pair, and the
        // mapq/fallback/umi_valid bytes. This pins the wire size so a field addition
        // that bloats the record is caught.
        assert!(
            bytes.len() <= 28,
            "DiscardedRead wire size {} exceeds the compact budget",
            bytes.len()
        );
        let back: DiscardedRead = bincode::deserialize(&bytes).unwrap();
        assert_eq!(back, r);
        // Both per-segment correction flags survive the round-trip.
        assert!(back.primary_bc_idx.is_corrected());
        assert!(back.secondary_bc_idx.is_corrected());
    }

    #[test]
    fn fb_outcome_classification_covers_every_arm() {
        let fd = |ids: Vec<(usize, String)>| {
            Some(FeatureData {
                barcode: vec![b'A'; 8],
                corrected_barcode: None,
                qual: vec![b'I'; 8],
                ids,
            })
        };
        assert_eq!(fb_outcome_from(None), FbOutcome::NotExtracted);
        assert_eq!(
            fb_outcome_from(fd(vec![]).as_ref()),
            FbOutcome::ExtractedInvalid
        );
        assert_eq!(
            fb_outcome_from(fd(vec![(7, "F7".to_string())]).as_ref()),
            FbOutcome::ConfMapped { feature_idx: 7 }
        );
        assert_eq!(
            fb_outcome_from(fd(vec![(7, "F7".to_string()), (9, "F9".to_string())]).as_ref()),
            FbOutcome::Ambiguous
        );
    }

    #[test]
    fn discarded_status_from_decided_threads_umi_bit() {
        assert_eq!(
            DiscardedStatus::from_decided(false, DecidedMapping::Gex(MapClass::Unmapped)),
            DiscardedStatus::Gex {
                umi_valid: false,
                mapped: MapClass::Unmapped
            }
        );
        assert_eq!(
            DiscardedStatus::from_decided(true, DecidedMapping::Fb(FbOutcome::Ambiguous)),
            DiscardedStatus::Fb {
                umi_valid: true,
                outcome: FbOutcome::Ambiguous
            }
        );
    }

    #[test]
    fn map_class_unmapped_probe() {
        use crate::probe_set::MappedProbe;
        let (psr, _f) = minimal_probe_set_reference();
        assert_eq!(
            MapClass::from_mapped_probe(&MappedProbe::new(None, None), &psr),
            MapClass::Unmapped
        );
    }

    #[test]
    fn map_class_from_real_conf_mapped_probe() {
        let (psr, _f) = minimal_probe_set_reference();
        // The fixture probe is 25 A's (LHS) + 25 T's (RHS), genome GRCh38. A read
        // of that sequence maps both halves to the same probe → conf-mapped.
        let seq = b"AAAAAAAAAAAAAAAAAAAAAAAAATTTTTTTTTTTTTTTTTTTTTTTTT";
        let mapped = psr.align_probe_read(seq);
        assert!(mapped.is_conf_mapped(), "fixture read should conf-map");
        let class = MapClass::from_mapped_probe(&mapped, &psr);
        let MapClass::Mapped { probes, mapq, .. } = class else {
            panic!("expected Mapped, got {class:?}");
        };
        // Both halves hit the one fixture probe (index 0), so the pair dedups to it,
        // and a conf-mapped probe carries mapq 255.
        assert_eq!(probes.distinct().collect::<Vec<_>>(), vec![0]);
        assert_eq!(mapq, MAPQ_CONF_MAPPED);
    }

    // ─── CanonicalPrimaryBcIdx correction-bit layout ─────────────────────────

    #[test]
    fn canonical_primary_idx_correction_bit_invariants() {
        use std::collections::{BTreeSet, HashSet};

        let idx = 0x1234_5678u32; // fits in 31 bits
        let plain = CanonicalPrimaryBcIdx::valid(idx);
        assert_eq!(plain.canonical_index(), idx);
        assert!(!plain.is_corrected());

        let corrected = plain.with_corrected();
        assert_eq!(corrected.canonical_index(), idx);
        assert!(corrected.is_corrected());

        // Eq / Ord / Hash ignore the correction flag: the two values are
        // indistinguishable to a barcode grouping/dedup keyed on this type.
        assert_eq!(plain, corrected);
        assert_eq!(plain.cmp(&corrected), std::cmp::Ordering::Equal);
        assert_eq!(HashSet::from([plain, corrected]).len(), 1);
        assert_eq!(BTreeSet::from([plain, corrected]).len(), 1);

        // A different index still orders/compares distinctly.
        let other = CanonicalPrimaryBcIdx::valid(idx + 1);
        assert_ne!(plain, other);
        assert!(plain < other);

        // The flag survives a bincode round-trip.
        let back: CanonicalPrimaryBcIdx =
            bincode::deserialize(&bincode::serialize(&corrected).unwrap()).unwrap();
        assert!(back.is_corrected());
        assert_eq!(back.canonical_index(), corrected.canonical_index());
    }

    #[test]
    #[should_panic(expected = "overflows 31 bits")]
    fn canonical_primary_idx_valid_rejects_high_bit() {
        CanonicalPrimaryBcIdx::valid(1 << 31);
    }

    #[test]
    fn canonical_secondary_idx_correction_bit_invariants() {
        use std::collections::{BTreeSet, HashSet};

        let idx = 0x1234u16;
        let plain = CanonicalSecondaryBcIdx::valid(idx);
        let corrected = CanonicalSecondaryBcIdx::new(idx, true);
        assert_eq!(plain.canonical_index(), idx);
        assert!(!plain.is_corrected());
        assert!(corrected.is_corrected());
        assert_eq!(plain, corrected);
        assert_eq!(plain.cmp(&corrected), std::cmp::Ordering::Equal);
        assert_eq!(HashSet::from([plain, corrected]).len(), 1);
        assert_eq!(BTreeSet::from([plain, corrected]).len(), 1);

        let back: CanonicalSecondaryBcIdx =
            bincode::deserialize(&bincode::serialize(&corrected).unwrap()).unwrap();
        assert!(back.is_corrected());
        assert_eq!(back.canonical_index(), idx);
    }

    #[test]
    #[should_panic(expected = "overflows 15 bits")]
    fn canonical_secondary_idx_valid_rejects_high_bit() {
        CanonicalSecondaryBcIdx::valid(1 << 15);
    }

    // ─── PackedFeatureOrProbeIdx provenance-bit layout ───────────────────────

    #[test]
    fn packed_feature_or_probe_idx_provenance_bit_invariants() {
        use std::collections::{BTreeSet, HashSet};

        let idx = 0x1234_5678u32; // fits in 31 bits
        let plain = PackedFeatureOrProbeIdx::new(idx);
        assert_eq!(plain.index(), idx);
        assert!(!plain.is_fallback_rescue());

        let rescued = plain.with_fallback_rescue();
        assert_eq!(rescued.index(), idx);
        assert!(rescued.is_fallback_rescue());
        assert!(rescued.is_feature_corrected());
        assert_eq!(plain.with_feature_corrected(), rescued);

        // Eq / Ord / Hash ignore the flag, so the UMI grouping in
        // COUNT_UMIS_BY_BARCODE cannot split one probe into two.
        assert_eq!(plain, rescued);
        assert_eq!(plain.cmp(&rescued), std::cmp::Ordering::Equal);
        assert_eq!(HashSet::from([plain, rescued]).len(), 1);
        assert_eq!(BTreeSet::from([plain, rescued]).len(), 1);

        let other = PackedFeatureOrProbeIdx::new(idx + 1);
        assert_ne!(plain, other);
        assert!(plain < other);

        // The flag survives a bincode round-trip.
        let back: PackedFeatureOrProbeIdx =
            bincode::deserialize(&bincode::serialize(&rescued).unwrap()).unwrap();
        assert!(back.is_fallback_rescue());
        assert_eq!(back.index(), rescued.index());
    }

    #[test]
    fn decided_mapping_finalizes_feature_correction() {
        let pending = Resolution::Pending(FeatureCandidates::default());

        assert_eq!(
            DecidedMapping::Fb(FbOutcome::Ambiguous).finalize_feature(&pending, Some(7)),
            DecidedMapping::Fb(FbOutcome::Corrected { feature_idx: 7 })
        );
        assert_eq!(
            DecidedMapping::Fb(FbOutcome::Ambiguous).finalize_feature(&pending, None),
            DecidedMapping::Fb(FbOutcome::ExtractedInvalid)
        );
        assert_eq!(
            DecidedMapping::Fb(FbOutcome::NotExtracted).finalize_feature(&pending, None),
            DecidedMapping::Fb(FbOutcome::NotExtracted)
        );
    }

    #[test]
    #[should_panic(expected = "overflows 31 bits")]
    fn packed_feature_or_probe_idx_new_rejects_high_bit() {
        PackedFeatureOrProbeIdx::new(1 << 31);
    }

    // ─── ProbePair ───────────────────────────────────────────────────────────

    /// `ProbePair::distinct` dedups by value the way `MappedProbe::genomes` /
    /// `genes` do, so a half-mapped or same-probe pair yields one entry.
    #[test]
    fn probe_pair_distinct_dedups_by_value() {
        assert_eq!(
            ProbePair::new(Some(4), Some(9))
                .distinct()
                .collect::<Vec<_>>(),
            vec![4, 9]
        );
        assert_eq!(
            ProbePair::new(Some(4), Some(4))
                .distinct()
                .collect::<Vec<_>>(),
            vec![4]
        );
        assert_eq!(
            ProbePair::new(Some(4), None).distinct().collect::<Vec<_>>(),
            vec![4]
        );
        assert_eq!(
            ProbePair::new(None, Some(9)).distinct().collect::<Vec<_>>(),
            vec![9]
        );
    }

    #[test]
    #[should_panic(expected = "at least one mapped half")]
    fn probe_pair_rejects_a_fully_unmapped_pair() {
        ProbePair::new(None, None);
    }

    #[test]
    #[should_panic(expected = "probe index")]
    fn probe_pair_rejects_the_unmapped_sentinel() {
        ProbePair::new(Some(u32::MAX), None);
    }

    // ─── Resolution serialization ────────────────────────────────────────────

    /// `Resolution` and its `SegmentResolution` / `FeatureResolution` aliases
    /// round-trip through bincode for every variant: the `Resolved` payload and
    /// both strategy-tagged `Pending` candidate arms.
    #[test]
    fn resolution_roundtrips_through_bincode() {
        use barcode::{BarcodeSegmentState, BcSegSeq, EditType, PosteriorCandidates};

        let seg =
            BarcodeSegment::with_sequence(b"ACGTACGT", BarcodeSegmentState::ValidAfterCorrection);
        let resolved_seg = SegmentResolution::Resolved(seg);
        assert_eq!(
            bincode::deserialize::<SegmentResolution>(&bincode::serialize(&resolved_seg).unwrap())
                .unwrap(),
            resolved_seg
        );
        for feat in [
            FeatureResolution::Resolved(Some(7)),
            FeatureResolution::Pending(FeatureCandidates::default()),
        ] {
            assert_eq!(
                bincode::deserialize::<FeatureResolution>(&bincode::serialize(&feat).unwrap())
                    .unwrap(),
                feat
            );
        }

        // Both strategy-tagged segment-candidate arms round-trip through bincode.
        let observed = BarcodeSegment::with_sequence(b"ACGTACGA", BarcodeSegmentState::Invalid);
        let sub = PendingSegment {
            observed,
            candidates: SegmentCandidates::SubNotIndel(vec![(
                BcSegSeq::from_bytes(b"ACGTACGT"),
                EditType::Substitution,
            )]),
        };
        let post = PendingSegment {
            observed,
            candidates: SegmentCandidates::Posterior(PosteriorCandidates {
                candidates: vec![(BcSegSeq::from_bytes(b"ACGTACGT"), 40)],
                expected_errors: 0.5,
            }),
        };
        for pending in [sub, post] {
            let res = SegmentResolution::Pending(pending);
            let bytes = bincode::serialize(&res).unwrap();
            assert_eq!(
                bincode::deserialize::<SegmentResolution>(&bytes).unwrap(),
                res
            );
        }

        // Both probe-shunt variants round-trip: the fixed-offset per-segment probe
        // and the variable-offset (VMB) search.
        let fixed = ProbeShunt::FixedOffset(SegmentResolution::Resolved(seg));
        let variable =
            ProbeShunt::VariableOffset(ProbeResolution::Pending(ProbeOffsetCandidates {
                observed,
                offsets: vec![OffsetCandidates {
                    range: RpRange::new(WhichRead::R1, 0, Some(8)),
                    observed,
                    candidates: vec![(BcSegSeq::from_bytes(b"ACGTACGT"), EditType::Substitution)],
                }],
                unusual: false,
            }));
        for probe in [fixed, variable] {
            let bytes = bincode::serialize(&probe).unwrap();
            assert_eq!(bincode::deserialize::<ProbeShunt>(&bytes).unwrap(), probe);
        }
    }

    /// A `ShuntedRead` survives a bincode round-trip in both barcode states: the
    /// resolved-barcode form (carrying canonical indices, deferring only the
    /// feature) and the unresolved form (deferring the barcode itself); and in
    /// both `rna_read` states: carried (BAM output enabled) and `None` (`no_bam`).
    #[test]
    fn shunted_read_roundtrips_through_bincode() {
        use barcode::BarcodeSegmentState;

        let gel_bead = SegmentResolution::Resolved(BarcodeSegment::with_sequence(
            b"ACGTACGT",
            BarcodeSegmentState::ValidBeforeCorrection,
        ));
        let resolved = ShuntedRead {
            umi_2bit: 0x00AB_CDEF,
            umi_valid: true,
            feature: FeatureResolution::Pending(FeatureCandidates::default()),
            decided_mapping: DecidedMapping::Fb(FbOutcome::Ambiguous),
            barcode: ShuntedBarcode::GelBeadOnly(gel_bead.clone()),
            resolved_barcode: Some((
                CanonicalPrimaryBcIdx::valid(1234),
                CanonicalSecondaryBcIdx::valid(56),
            )),
            rna_read: Some(Box::new(RnaRead::for_testing(b"ACGTACGT", b"IIIIIIII"))),
            alignment_score: Some(AlignmentScore {
                alignment_score: 48,
                edit_distance: 1,
            }),
        };
        let unresolved = ShuntedRead {
            umi_2bit: 0,
            umi_valid: false,
            feature: FeatureResolution::Resolved(None),
            decided_mapping: DecidedMapping::Gex(MapClass::Unmapped),
            barcode: ShuntedBarcode::GelBeadOnly(gel_bead),
            resolved_barcode: None,
            rna_read: None,
            alignment_score: None,
        };
        for rec in [resolved, unresolved] {
            let back: ShuntedRead =
                bincode::deserialize(&bincode::serialize(&rec).unwrap()).unwrap();
            assert_eq!(back.umi_2bit, rec.umi_2bit);
            assert_eq!(back.umi_valid, rec.umi_valid);
            assert_eq!(back.feature, rec.feature);
            assert_eq!(back.decided_mapping, rec.decided_mapping);
            assert_eq!(back.resolved_barcode, rec.resolved_barcode);
            assert_eq!(back.alignment_score, rec.alignment_score);
            assert_eq!(
                back.rna_read.is_some(),
                rec.rna_read.is_some(),
                "rna_read presence must survive the round-trip"
            );
            assert_eq!(
                format!("{:?}", back.barcode),
                format!("{:?}", rec.barcode),
                "barcode arm must survive the round-trip"
            );
        }
    }

    // ─── BarcodeSortKey ordering ─────────────────────────────────────────────

    #[test]
    fn sort_key_orders_by_primary_then_secondary() {
        let a = AlignedRead {
            primary_bc_idx: CanonicalPrimaryBcIdx::valid(1),
            secondary_bc_idx: CanonicalSecondaryBcIdx::valid(5),
            library_id: 9,
            feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
            umi_packed: 0,
        };
        let b = AlignedRead {
            primary_bc_idx: CanonicalPrimaryBcIdx::valid(1),
            secondary_bc_idx: CanonicalSecondaryBcIdx::valid(6),
            library_id: 0,
            feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
            umi_packed: 0,
        };
        let c = AlignedRead {
            primary_bc_idx: CanonicalPrimaryBcIdx::valid(2),
            secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
            library_id: 0,
            feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
            umi_packed: 0,
        };
        assert!(
            BarcodeSortKey::sort_key(&a).into_owned() < BarcodeSortKey::sort_key(&b).into_owned()
        );
        assert!(
            BarcodeSortKey::sort_key(&b).into_owned() < BarcodeSortKey::sort_key(&c).into_owned()
        );
        // library_id does NOT participate:
        let d = AlignedRead {
            primary_bc_idx: CanonicalPrimaryBcIdx::valid(1),
            secondary_bc_idx: CanonicalSecondaryBcIdx::valid(5),
            library_id: 0,
            feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
            umi_packed: 0,
        };
        assert_eq!(
            BarcodeSortKey::sort_key(&a).into_owned(),
            BarcodeSortKey::sort_key(&d).into_owned()
        );
    }

    // ─── CanonicalBarcodeSpace ─────────────────────────────────────────────

    #[test]
    fn canonical_space_plain_bijection() {
        // Plain whitelist — no translation column. Each raw gets its own
        // canonical_idx in enumerate order.
        let f = write_whitelist(&["AAAA", "CCCC", "GGGG"]);
        let src = WhitelistSource::TxtFile {
            path: f.path().into(),
            strand: ReqStrand::Forward,
        };
        let space = CanonicalBarcodeSpace::from_sources_union([&src]).unwrap();
        assert_eq!(space.len(), 3);
        assert_eq!(space.lookup(&BcSegSeq::from_bytes(b"AAAA")), Some(0));
        assert_eq!(space.lookup(&BcSegSeq::from_bytes(b"CCCC")), Some(1));
        assert_eq!(space.lookup(&BcSegSeq::from_bytes(b"GGGG")), Some(2));
        assert_eq!(space.lookup(&BcSegSeq::from_bytes(b"TTTT")), None);
        assert_eq!(space.canonical_bytes(0).seq(), b"AAAA");
        assert_eq!(space.canonical_bytes(2).seq(), b"GGGG");
    }

    #[test]
    fn canonical_space_trans_collapses_variants() {
        // Trans whitelist: 4 raws → 2 canonicals (2 variants per canonical).
        // Block for canonical AAAA: itself + raw variant ACAC.
        // Block for canonical GGGG: itself + raw variant GTGT.
        let f = write_whitelist(&[
            "AAAA\tAAAA\tBC0",
            "ACAC\tAAAA\tBC0",
            "GGGG\tGGGG\tBC1",
            "GTGT\tGGGG\tBC1",
        ]);
        // `is_translation()` checks that the file's parent directory is
        // named `translation`, so use `DynamicTranslation` to bypass that
        // layout requirement in-test.
        let src = WhitelistSource::DynamicTranslation {
            path: f.path().into(),
        };
        let space = CanonicalBarcodeSpace::from_sources_union([&src]).unwrap();
        assert_eq!(space.len(), 2, "unique canonicals should be deduped");
        // Both variants of canonical AAAA resolve to the same idx.
        let idx_aaaa = space.lookup(&BcSegSeq::from_bytes(b"AAAA")).unwrap();
        // Note: Trans whitelist's canonical_to_idx is keyed on *canonical*
        // bytes. Raw-only variants (e.g. ACAC) are not canonical bytes
        // themselves, so lookup() returns None for them — that's why
        // correction always goes through `check_and_update` first to
        // translate raw → canonical before we look up the idx.
        assert_eq!(space.lookup(&BcSegSeq::from_bytes(b"ACAC")), None);
        let idx_gggg = space.lookup(&BcSegSeq::from_bytes(b"GGGG")).unwrap();
        assert_ne!(idx_aaaa, idx_gggg);
        assert_eq!(space.canonical_bytes(idx_aaaa).seq(), b"AAAA");
        assert_eq!(space.canonical_bytes(idx_gggg).seq(), b"GGGG");

        // Driving the full translate-then-lookup flow: `check_and_update`
        // on a raw variant mutates the segment to canonical, then lookup
        // succeeds.
        use barcode::{BarcodeSegment, BarcodeSegmentState};
        let whitelist = src.as_whitelist().unwrap();
        let mut seg = BarcodeSegment::with_sequence(b"ACAC", BarcodeSegmentState::NotChecked);
        assert!(whitelist.check_and_update(&mut seg));
        assert_eq!(seg.sequence().seq(), b"AAAA");
        assert_eq!(space.lookup(seg.sequence()), Some(idx_aaaa));
    }

    /// Plain `WhitelistSource` over the given canonical entries, keeping the
    /// backing temp file alive for the caller.
    fn plain_source(lines: &[&str]) -> (NamedTempFile, WhitelistSource) {
        let f = write_whitelist(lines);
        let src = WhitelistSource::TxtFile {
            path: f.path().into(),
            strand: ReqStrand::Forward,
        };
        (f, src)
    }

    #[test]
    fn canonical_space_union_primary_keeps_own_indices() {
        let (_pf, primary) = plain_source(&["AAAA", "CCCC"]);
        let (_of, other) = plain_source(&["AAAA", "GGGG"]);
        let union = CanonicalBarcodeSpace::from_sources_union([&primary, &other]).unwrap();

        assert_eq!(union.len(), 3);
        assert_eq!(union.lookup(&BcSegSeq::from_bytes(b"AAAA")), Some(0));
        assert_eq!(union.lookup(&BcSegSeq::from_bytes(b"CCCC")), Some(1));
        assert_eq!(union.lookup(&BcSegSeq::from_bytes(b"GGGG")), Some(2));
    }

    #[test]
    fn canonical_space_union_second_source_paired_entry_reuses_primary_index() {
        let (_pf, primary) = plain_source(&["AAAA", "CCCC"]);
        let (_of, other) = plain_source(&["AAAA", "CCCC"]);
        let alone = CanonicalBarcodeSpace::from_sources_union([&primary]).unwrap();
        let union = CanonicalBarcodeSpace::from_sources_union([&primary, &other]).unwrap();

        assert_eq!(union.len(), alone.len());
        for bytes in [b"AAAA", b"CCCC"] {
            let seq = BcSegSeq::from_bytes(bytes);
            assert_eq!(union.lookup(&seq), alone.lookup(&seq));
        }
    }

    #[test]
    fn canonical_space_union_unpaired_entry_gets_new_index() {
        let (_pf, primary) = plain_source(&["AAAA", "CCCC"]);
        let (_of, other) = plain_source(&["TTTT"]);
        let alone = CanonicalBarcodeSpace::from_sources_union([&primary]).unwrap();
        let union = CanonicalBarcodeSpace::from_sources_union([&primary, &other]).unwrap();

        assert_eq!(
            union.lookup(&BcSegSeq::from_bytes(b"TTTT")),
            Some(u32::try_from(alone.len()).unwrap())
        );
    }

    #[test]
    fn canonical_space_union_deterministic_given_same_order() {
        let (_pf, primary) = plain_source(&["AAAA", "CCCC"]);
        let (_af, other_a) = plain_source(&["GGGG", "AAAA"]);
        let (_bf, other_b) = plain_source(&["TTTT", "GGGG"]);
        let others = [&other_a, &other_b];
        let first =
            CanonicalBarcodeSpace::from_sources_union(std::iter::once(&primary).chain(others))
                .unwrap();
        let second =
            CanonicalBarcodeSpace::from_sources_union(std::iter::once(&primary).chain(others))
                .unwrap();

        assert_eq!(first.len(), second.len());
        for idx in 0..u32::try_from(first.len()).unwrap() {
            assert_eq!(first.canonical_bytes(idx), second.canonical_bytes(idx));
            assert_eq!(
                second.lookup(first.canonical_bytes(idx)),
                Some(idx),
                "canonical bytes at idx {idx} do not round-trip"
            );
        }
    }

    #[test]
    fn canonical_space_union_rejects_mismatched_barcode_lengths() {
        // A second library type whose whitelist has a different barcode
        // length than the primary is a real chemistry-mismatch bug, not a
        // condition the union should silently absorb.
        let (_pf, primary) = plain_source(&["AAAA", "CCCC"]);
        let (_of, other) = plain_source(&["TTTTT"]);
        match CanonicalBarcodeSpace::from_sources_union([&primary, &other]) {
            Ok(_) => panic!("expected an error for mismatched barcode lengths"),
            Err(err) => assert!(
                err.to_string().contains("lengths disagree"),
                "unexpected error: {err}"
            ),
        }
    }

    #[test]
    fn reconstruct_barcode_returns_canonical_bytes() {
        // Build a Trans secondary space (two canonical secondary barcodes) and
        // a Plain primary space (two gel-bead barcodes).
        let gel_f = write_whitelist(&["AAAACCCCGGGGTTTT", "CCCCGGGGTTTTAAAA"]);
        let sample_f = write_whitelist(&[
            "AAAAAAAA\tAAAAAAAA\tSBC0",
            "ACACACAC\tAAAAAAAA\tSBC0",
            "TTTTTTTT\tTTTTTTTT\tSBC1",
        ]);
        let pair = CanonicalBarcodeSpacePair {
            primary: CanonicalBarcodeSpace::from_sources_union([&WhitelistSource::TxtFile {
                path: gel_f.path().into(),
                strand: ReqStrand::Forward,
            }])
            .unwrap(),
            secondary: Some(
                CanonicalBarcodeSpace::from_sources_union([&WhitelistSource::DynamicTranslation {
                    path: sample_f.path().into(),
                }])
                .unwrap(),
            ),
            spatial_size_um: None,
        };

        // primary idx 1 = CCCCGGGGTTTTAAAA.
        // secondary idx for canonical AAAAAAAA — the first canonical encountered.
        let secondary_idx = pair
            .lookup_secondary(&BcSegSeq::from_bytes(b"AAAAAAAA"))
            .unwrap();
        let bc = reconstruct_barcode(CanonicalPrimaryBcIdx::valid(1), secondary_idx, &pair);
        assert_eq!(bc.sequence().as_bytes(), b"CCCCGGGGTTTTAAAAAAAAAAAA");
        assert!(bc.is_valid());
        assert_eq!(bc.gem_group(), 1);
    }

    #[test]
    fn reconstruct_gel_bead_only_barcode() {
        let gel_f = write_whitelist(&["AAAACCCCGGGGTTTT"]);
        let gel_src = WhitelistSource::TxtFile {
            path: gel_f.path().into(),
            strand: ReqStrand::Forward,
        };
        let spaces = CanonicalBarcodeSpacePair {
            primary: CanonicalBarcodeSpace::from_sources_union([&gel_src]).unwrap(),
            secondary: None,
            spatial_size_um: None,
        };

        assert!(!spaces.has_secondary_barcode());
        let barcode = reconstruct_barcode(
            CanonicalPrimaryBcIdx::valid(0),
            CanonicalSecondaryBcIdx::valid(0),
            &spaces,
        );
        assert_eq!(barcode.sequence().as_bytes(), b"AAAACCCCGGGGTTTT");
    }

    // ─── Test fixtures ────────────────────────────────────────────────────────

    /// Minimal `FeatureReference` with one GEX gene (Gene0, id=GENE0, index=0)
    /// for resolve_gene tests.
    fn minimal_feature_reference() -> FeatureReference {
        let gene = Gene {
            id: "GENE0".to_string(),
            name: "Gene0".to_string(),
        };
        let fdef = FeatureDef {
            index: 0,
            id: gene.id.clone(),
            name: gene.name.clone(),
            genome: GenomeName::from("GRCh38"),
            sequence: String::new(),
            pattern: String::new(),
            read: WhichRead::R2,
            feature_type: FeatureType::Gene,
            tags: HashMap::new(),
        };
        let mut gene_to_index = HashMap::new();
        gene_to_index.insert(gene, 0usize);
        FeatureReference {
            feature_defs: vec![fdef],
            feature_maps: HashMap::new(),
            gene_to_index,
            target_set: None,
        }
    }

    /// Minimal `ProbeSetReference` built from a small in-memory tempfile.
    /// The CSV has two probes that both map to GENE0 (gene_name=Gene0).
    /// Sorted probe order: GENE0|Gene0|probe0 (idx 0), GENE0|Gene0|probe1 (idx 1).
    /// Returns the PSR together with a NamedTempFile handle (keeps the file alive).
    fn minimal_probe_set_reference() -> (ProbeSetReference, NamedTempFile) {
        // Probe sequences must be non-ACGT-valid DNA. We use 50-char ACGT strings
        // (no hyphens) so ProbeSequence::from_str splits them 25+25 (RTL path).
        // All probes must have the same LHS length.
        let lhs = "AAAAAAAAAAAAAAAAAAAAAAAAA"; // 25 A's
        let rhs = "TTTTTTTTTTTTTTTTTTTTTTTTT"; // 25 T's
        let probe_seq = format!("{lhs}{rhs}");

        // NamedTempFile must have a .csv suffix because TargetSetPath is a
        // martian filetype that expects that extension.
        let mut f = NamedTempFile::with_suffix(".csv").unwrap();
        {
            let mut w = BufWriter::new(&mut f);
            writeln!(w, "#probe_set_file_format=3.0").unwrap();
            writeln!(w, "#panel_name=test").unwrap();
            writeln!(w, "#panel_type=predesigned").unwrap();
            writeln!(w, "#reference_genome=GRCh38").unwrap();
            writeln!(w, "#reference_version=2020-A").unwrap();
            writeln!(w, "gene_id,probe_seq,probe_id,included,region,gene_name").unwrap();
            // Two probes for GENE0; sorted alphabetically by probe_id:
            //   GENE0|Gene0|probe0 → sorted index 0
            //   GENE0|Gene0|probe1 → sorted index 1
            writeln!(w, "GENE0,{probe_seq},GENE0|Gene0|probe0,TRUE,spliced,Gene0").unwrap();
            writeln!(w, "GENE0,{probe_seq},GENE0|Gene0|probe1,TRUE,spliced,Gene0").unwrap();
        }

        let psr = ProbeSetReference::from_path(&TargetSetPath::from(f.path()), None, 0)
            .expect("minimal PSR construction failed");
        (psr, f)
    }

    // ─── resolve_gene tests ──────────────────────────────────────────────────

    #[test]
    fn resolve_gene_non_gex_is_identity() {
        // For non-GEX library types, resolve_gene() should ignore
        // sorted_probes entirely and return the feature index.
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        assert_eq!(
            resolve_gene(
                7,
                LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody),
                &sorted_probes,
                &fr,
            ),
            Some(7),
        );
    }

    #[test]
    fn resolve_gene_gex_walks_probe_to_gene_index() {
        // For GEX, resolve_gene(0, GEX, ...) looks up probe 0 in sorted probes,
        // gets its Gene (GENE0/Gene0), and returns the gene_index from FeatureReference.
        // The minimal fixture maps GENE0 → gene_to_index 0.
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        assert_eq!(
            resolve_gene(0, LibraryType::GeneExpression, &sorted_probes, &fr),
            Some(0),
        );
    }

    #[test]
    fn local_wrap_populates_all_derived_fields() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let r = AlignedRead {
            primary_bc_idx: CanonicalPrimaryBcIdx::valid(0),
            secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
            library_id: 1,
            feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
            umi_packed: 0b00_01_10_11, // "ACGT"
        };
        let lib_types = vec![
            LibraryType::GeneExpression,
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody),
        ];
        let w = LocalAlignedRead::wrap(&r, 42, &lib_types, 4, &sorted_probes, &fr);
        assert_eq!(w.local_idx, 42);
        assert_eq!(
            w.library_type,
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody)
        );
        assert_eq!(w.umi_seq.seq(), b"ACGT");
        // library_id=1 → Antibody (non-GEX): feature_or_probe_idx=0 is identity.
        assert_eq!(w.gene, Some(0));
    }
}
