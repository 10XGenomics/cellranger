//! Martian stage ALIGN_FIRST_PROCESS_READS
//!
//! Ingests FASTQs, drives `MakeShardVisitor` for per-read metrics, performs
//! a conservative count-free correction of unique substitutions on both GelBead + Sample
//! segments, then
//! dispatches on library type:
//! - `GeneExpression` → probe-hash alignment via `ProbeSetReference::align_probe_read`.
//! - `FeatureBarcodes(_)` → regex extraction via `FeatureExtractor::match_read`.
//!
//! Reads are routed to one of three destinations:
//! - Main shard (`AlignedRead`) for valid-barcode + confidently-mapped reads.
//! - Shunt stream (`ShuntedRead`) for remaining non-exact-valid barcodes.
//! - Discarded (counted in `AlignmentOutcomeMetrics`) otherwise.
//!
//! `alignments.bam` is unsorted and covers every read except trim-rejected and
//! unprocessed reads, which dropped before `RnaRead` construction.
//! No read data exists for them, so they cannot appear in the BAM.

use crate::barcode_correction_metrics::{BarcodeCorrectionMetrics, BarcodeCorrectionMetricsFormat};
use crate::barcode_sort::{PerReadMetrics, ReadTrimmingMetrics};
use crate::make_shard_metrics::{
    MAX_UNKNOWN_FBC_TO_REPORT, MIN_FRAC_READS_UNKNOWN_FBC, MakeShardHistograms,
    MakeShardMetricProc, MakeShardMetrics, MakeShardMetricsAccum, UnknownFbcCountsFormat,
    finish_unknown_fbc_counts, top_unknown_fbcs_per_library, unknown_fbc_histogram_factory,
};
use crate::stages::barcode_correction::{
    enumerate_joint_bc1_bc2, enumerate_offsets, is_unusual_flex_molecule, probe_offset_range,
};
use crate::stages::make_shard::{calculate_feature_metrics, infer_sequencing_platform};
use crate::{BamFile, SequencingMetricsFormat};
use anyhow::{Result, bail, ensure};
use barcode::{
    Barcode, BarcodeConstruct, BarcodeConstructMetric, BarcodeSegment, BarcodeSegmentState,
    BcSegQual, BcSegSeq, CorrectBarcode, CorrectSubNotIndel, Posterior, UniqueCorrection,
    Whitelist, WhitelistSource, WhitelistSpec, enumerate_one_edit_candidates,
};
use cr_types::{
    AlignedRead, AlignerParam, AlignmentScore, BarcodeExtraction, BarcodeSortKey,
    BcSegmentCountFormat, CanonicalBarcodeSpace, CanonicalBarcodeSpacePair, CanonicalPrimaryBcIdx,
    CanonicalSecondaryBcIdx, ChemistryDef, ChemistryDefs, ChemistryDefsExt, DecidedMapping,
    DiscardedRead, DiscardedStatus, FeatureConfig, FeatureCountFormat, FeatureData,
    FeatureExtractor, FeatureReference, FeatureReferenceFormat, FeatureReferencePath,
    FeatureResolution, LibraryType, MAPQ_HALF_MAPPED, MAPQ_SPLIT_MAPPED, MapClass, MappedProbe,
    MetricsFile, PackedFeatureOrProbeIdx, PendingSegment, PerLibrarySortedBarcodeCounts,
    ProbeOffsetCandidates, ProbeResolution, ProbeSetReference, ProbeShunt, ReferenceInfo,
    Resolution, RnaChunk, RnaProcessor, RnaRead, SegmentCandidates, SegmentResolution,
    ShuntedBarcode, ShuntedRead, SortedBarcodeCountFile, SpillingBarcodeHistogram,
    TargetGeneIndicesFile, TargetSetPath, encode_umi_2bit, fb_outcome_from,
};
use fastq_set::{
    BackgroundIteratorScopedExt, HammingIterOpt, LongReadTrimmer, ProcessResult, ReadHeader,
    ReadPair, ReadPairLengthTrimmer, ReadPairStorage, WhichRead,
};
use itertools::{Itertools, process_results, zip_eq};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro, martian_filetype};
use martian_filetypes::bin_file::BinaryFormat;
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::zstd_file::Zstd;
use martian_filetypes::{FileTypeRead, FileTypeWrite, LazyFileTypeIO, LazyWrite};
use metric::{CountMetric, JsonReport, JsonReporter, Metric, TxHashMap};
use par_proc::DropFoldShard;
use pariter::IteratorExt;
use rust_htslib::bam::{self, Header, Record};
use serde::{Deserialize, Serialize};
use serde_json::json;
use shardio::{Compressor, ShardWriter};
use std::sync::Arc;
use tx_annotation::{ReadAnnotations, RecordAnnotation};
use umi::UmiInfo;

// ── New martian file-type aliases ────────────────────────────────────────────

// Shard file containing compact `AlignedRead` records.
martian_filetype!(AlignedShardFiletype, "alr");
// Type alias for the shard file written by ALIGN_FIRST_PROCESS_READS.
pub type AlignedShardFile = AlignedShardFiletype;

// Streaming bincode file containing `ShuntedRead` records.
martian_filetype!(AmbiguousReadFiletype, "amr");
// Type alias for the serial ambiguous-read stream. The bincode payload is highly
// redundant (repeated barcode/UMI/feature bytes across shunted reads), so it is
// zstd-compressed on write; `Zstd` is lossless, so rescue reads back an identical
// record stream.
pub type AmbiguousReadFile = Zstd<BinaryFormat<AmbiguousReadFiletype, Vec<ShuntedRead>>>;

// Shard file containing compact `DiscardedRead` records — the shed valid-barcode
// population that feeds COUNT_UMIS_BY_BARCODE's full-population metrics. A plain
// sharded file like `.alr` (not the `.amr` serial stream) so COUNT can open it as
// a `ShardReader` with random range access.
martian_filetype!(DiscardedShardFiletype, "drd");
// Type alias for the discarded-read shard written by ALIGN_FIRST_PROCESS_READS and
// RESCUE_SHUNTED_READS.
pub type DiscardedShardFile = DiscardedShardFiletype;

/// One serial [`ShuntedRead`] stream plus the constants every record in it shares.
///
/// A stream is written by a single Martian chunk, which processes a single
/// `RnaChunk`, so its library and GEM group are fixed for the whole file.
/// RESCUE_SHUNTED_READS reads them from here rather than from each record.
#[derive(Clone, Debug, Serialize, Deserialize, MartianStruct)]
pub struct ShuntedReadStream {
    /// The serial `ShuntedRead` records.
    pub reads: AmbiguousReadFile,
    /// `RnaChunk::library_id`, propagated verbatim into each emitted `AlignedRead`.
    pub library_id: u16,
    /// Library type of every record; selects the per-segment barcode corrector.
    ///
    /// Rescue applies that corrector's count prior to the carried candidate lists.
    pub library_type: LibraryType,
    /// GEM group of every record; rebuilds the corrected `SegmentedBarcode`.
    ///
    /// That barcode is what gets counted into the matrix universe.
    pub gem_group: u16,
}

/// Maximum number of ambiguous (shunted) reads written to a single
/// `AmbiguousReadFile`. The ambiguous writer rolls to a new file once the
/// current file reaches this many reads, so every emitted file holds ≤ this many
/// reads. This caps the work of a single `RESCUE_SHUNTED_READS` chunk and
/// decouples rescue-chunk granularity from this stage's alignment-tuned chunk
/// size. Mirrors `BARCODE_CORRECTION`'s `MIN_BC_CORRECT_READ_PAIRS_PER_CHUNK`.
pub const MAX_READS_PER_RESCUE_CHUNK: usize = 500_000;

// Per-chunk `AlignmentOutcomeMetrics` blob (bincode).
martian_filetype!(AlignmentOutcomeMetricsFiletype, "aom");

// ── Shardio writer sizing constants ─────────────────────────────────────────

/// Item buffer for the compact `AlignedRead` shard.
/// ~256 MB at peak (16 M items × 16 B).
const ALN_FIRST_ITEM_BUFFER_SZ: usize = 16_777_216;
/// Send buffer for the compact `AlignedRead` shard.
const ALN_FIRST_SEND_BUFFER_SZ: usize = 65_536;
/// Disk chunk size for the compact `AlignedRead` shard.
const ALN_FIRST_DISK_CHUNK_SZ: usize = 65_536;

// ── Background read-ahead constant ──────────────────────────────────────────
const BG_FASTA_READAHEAD: usize = 1024;

/// Number of reads collected per batch before hand-off to a parallel worker.
/// Mirrors `barcode_sort::BATCH_SIZE`; large enough to amortize inter-thread
/// hand-off, small enough to keep only ~`N_WORKERS × BATCH_SIZE` SharedBuffer
/// read views in flight (buffers recycle as batches drop).
const BATCH_SIZE: usize = 1024;

/// Default number of parallel worker threads for the per-read compute loop. Both
/// short-read (Illumina) and long-read (SBX) chemistries scale near-linearly
/// through ~8 cores (~80-95% parallel efficiency at 8 threads), so 8 is the
/// high-efficiency default for both. Set explicitly (not derived from the Martian
/// resource) because the in-process `test_run` used by the `count_slfe` /
/// `profile_afpr` twins does not propagate the reserved thread count to `main`; the
/// `threads(N)` reservation in `split()` is kept in sync via `num_workers`.
const DEFAULT_N_WORKERS: usize = 8;

/// Number of threads to use for BAM writing.
pub(super) const BAM_WRITER_THREADS: usize = 2;

/// Environment variable to override the worker-thread count. Used by the
/// `profile_afpr` thread-scaling sweep; unset in production (→ `DEFAULT_N_WORKERS`).
const N_WORKERS_ENV: &str = "AFPR_NUM_WORKERS";

/// Resolve the per-read worker-thread count: `AFPR_NUM_WORKERS` if set to a
/// positive integer, else `DEFAULT_N_WORKERS`. Never returns 0.
fn num_workers() -> usize {
    match std::env::var(N_WORKERS_ENV) {
        Ok(s) => s
            .parse::<usize>()
            .ok()
            .filter(|&n| n > 0)
            .unwrap_or(DEFAULT_N_WORKERS),
        Err(_) => DEFAULT_N_WORKERS,
    }
}

/// Number of distinct barcodes the per-chunk barcode counter holds in memory
/// before writing them to disk as a sorted run. 2M entries take a few hundred MB,
/// whereas high-diversity chunks can have enough distinct barcodes to need
/// several GB.
const MAX_BARCODES_IN_MEMORY: usize = 2_000_000;

// ── Stage struct ─────────────────────────────────────────────────────────────

/// ALIGN_FIRST_PROCESS_READS stage.
pub struct AlignFirstProcessReads;

// ── Stage I/O structs ────────────────────────────────────────────────────────

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[expect(missing_docs)]
pub struct AlignFirstProcessReadsStageInputs {
    pub chemistry_defs: ChemistryDefs,
    pub read_chunks: JsonFile<Vec<RnaChunk>>,
    pub r1_length: Option<usize>,
    pub r2_length: Option<usize>,
    pub subsample_rate: Option<f64>,
    pub initial_reads: Option<usize>,
    pub reference_info: Option<ReferenceInfo>,
    pub feature_reference: Option<FeatureReferencePath>,
    pub target_features: Option<TargetGeneIndicesFile>,
    pub target_set: Option<TargetSetPath>,
    pub target_set_name: Option<String>,
    pub feature_config: Option<FeatureConfig>,
    pub umi_min_read_length: Option<usize>,
    /// If true, do not include read IDs in the output data.
    pub skip_read_id: bool,
    /// Do not create a BAM file.
    pub no_bam: bool,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct AlignFirstProcessReadsChunkInputs {
    pub chunk_id: usize,
    pub feature_reference_binary: Option<FeatureReferenceFormat>,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct AlignFirstProcessReadsChunkOutputs {
    pub aligned_shard: AlignedShardFile,
    /// Shed valid-barcode reads (invalid UMI / not confidently mapped / FB
    /// no-match) as read-free `DiscardedRead` records for the full-population
    /// metrics in COUNT_UMIS_BY_BARCODE.
    pub discarded_shard: DiscardedShardFile,
    pub ambiguous_read_files: Vec<ShuntedReadStream>,
    pub valid_bc_counts: SortedBarcodeCountFile,
    pub chunk_summary: BinaryFormat<MakeShardMetricsFile, MakeShardMetrics>,
    pub chunk_hist: BinaryFormat<MakeShardHistogramsFile, MakeShardHistograms>,
    /// Sequence-sorted counts of feature-barcode sequences that matched a
    /// feature pattern but no single feature; absent when there are none.
    pub unknown_fbc_counts: Option<UnknownFbcCountsFormat>,
    pub chunk_outcome_metrics:
        BinaryFormat<AlignmentOutcomeMetricsFiletype, AlignmentOutcomeMetrics>,
    pub bc_correct_summary: BarcodeCorrectionMetricsFormat,
    /// Exact-match per-feature counts observed on this chunk (the count-free
    /// `feature_dist` prior), accumulated by the shared `MakeShardMetricProc`
    /// visitor exactly as sort-first's `MAKE_SHARD` does. Merged in `join` into
    /// the stage-level `feature_counts` that `RESCUE_SHUNTED_READS` turns into a
    /// `feature_dist` for abundance-weighted feature-barcode correction.
    pub chunk_feature_counts: FeatureCountFormat,
    pub total_read_pairs: i64,
    /// Unsorted BAM records.
    pub alignments_chunk: Option<BamFile>,
}

// Declare MakeShardMetricsFile and MakeShardHistogramsFile here (same names as in make_shard.rs).
martian_filetype!(MakeShardMetricsFile, "msm");
martian_filetype!(MakeShardHistogramsFile, "msh");

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct AlignFirstProcessReadsStageOutputs {
    pub aligned_reads: Vec<AlignedShardFile>,
    pub discarded_reads: Vec<DiscardedShardFile>,
    pub ambiguous_reads: Vec<ShuntedReadStream>,
    pub corrected_barcode_counts: PerLibrarySortedBarcodeCounts,
    pub barcode_segment_counts: BcSegmentCountFormat,
    pub feature_counts: FeatureCountFormat,
    pub feature_reference_binary: Option<FeatureReferenceFormat>,
    pub sequencing_metrics: SequencingMetricsFormat,
    pub bc_correct_summary: BarcodeCorrectionMetricsFormat,
    pub total_read_pairs: i64,
    pub summary: MetricsFile,
    /// Unsorted BAM records.
    pub alignments: Vec<BamFile>,
}

// ── AlignmentOutcomeMetrics ───────────────────────────────────────────────────

/// Per-chunk (and merged stage-level) outcome metrics for both the probe-hash
/// and feature-barcode dispatch paths, plus shared routing counters.
#[derive(Default, Serialize, Deserialize, Clone, Debug)]
pub struct AlignmentOutcomeMetrics {
    // ---- GEX probe path outcomes ----
    /// Both halves mapped to the same probe (mapq 255).
    pub probe_conf_mapped: u64,
    /// Both halves mapped but to different probes (mapq 3).
    pub probe_split_mapped: u64,
    /// One half mapped, one didn't (mapq 1).
    pub probe_half_mapped: u64,
    /// Neither half mapped (mapq 0 or is_mapped() == false).
    pub probe_unmapped: u64,

    // ---- Feature-barcode path outcomes ----
    /// match_read returned Some(data) with data.ids.len() == 1.
    pub fb_conf_mapped: u64,
    /// Some(data) with data.ids.len() >= 2.
    pub fb_ambiguous: u64,
    /// None from match_read, or ids.len() == 0.
    /// NOTE: with feature_dist: None (v0), this bucket also absorbs reads that
    /// would have been Hamming-1-rescued in the current pipeline.
    pub fb_no_match: u64,

    // ---- Shared routing outcomes ----
    /// Emitted to the main AlignedRead shard.
    pub emitted_main: u64,
    /// Emitted to the ambiguous AmbiguousAlignedRead shunt.
    pub emitted_shunt: u64,
    /// Discarded: barcode had zero Hamming-1 whitelist hits in at least one segment.
    pub skipped_invalid_barcode: u64,
    /// Discarded: UMI failed quality/homopolymer check.
    pub skipped_invalid_umi: u64,
}

impl AlignmentOutcomeMetrics {
    /// Increment probe_* buckets based on the `MappedProbe`'s mapq.
    pub fn observe_probe(&mut self, p: &MappedProbe) {
        if !p.is_mapped() {
            self.probe_unmapped += 1;
            return;
        }
        match p.mapq() {
            255 => self.probe_conf_mapped += 1,
            MAPQ_SPLIT_MAPPED => self.probe_split_mapped += 1,
            MAPQ_HALF_MAPPED => self.probe_half_mapped += 1,
            _ => {} // gap_mapped_not_within_max_error or unclassified
        }
    }

    /// Increment fb_conf_mapped.
    pub fn observe_fb_conf_mapped(&mut self) {
        self.fb_conf_mapped += 1;
    }

    /// Increment fb_ambiguous.
    pub fn observe_fb_ambiguous(&mut self) {
        self.fb_ambiguous += 1;
    }

    /// Increment fb_no_match.
    pub fn observe_fb_no_match(&mut self) {
        self.fb_no_match += 1;
    }

    /// Increment emitted_main.
    pub fn observe_emitted_main(&mut self) {
        self.emitted_main += 1;
    }

    /// Increment emitted_shunt.
    pub fn observe_emitted_shunt(&mut self) {
        self.emitted_shunt += 1;
    }

    /// Increment skipped_invalid_barcode.
    pub fn observe_skipped_invalid_barcode(&mut self) {
        self.skipped_invalid_barcode += 1;
    }

    /// Increment skipped_invalid_umi.
    pub fn observe_skipped_invalid_umi(&mut self) {
        self.skipped_invalid_umi += 1;
    }

    /// Field-wise sum; used in join() to merge per-chunk instances.
    pub fn merge(&mut self, other: &AlignmentOutcomeMetrics) {
        self.probe_conf_mapped += other.probe_conf_mapped;
        self.probe_split_mapped += other.probe_split_mapped;
        self.probe_half_mapped += other.probe_half_mapped;
        self.probe_unmapped += other.probe_unmapped;
        self.fb_conf_mapped += other.fb_conf_mapped;
        self.fb_ambiguous += other.fb_ambiguous;
        self.fb_no_match += other.fb_no_match;
        self.emitted_main += other.emitted_main;
        self.emitted_shunt += other.emitted_shunt;
        self.skipped_invalid_barcode += other.skipped_invalid_barcode;
        self.skipped_invalid_umi += other.skipped_invalid_umi;
    }
}

// ── BarcodeState ─────────────────────────────────────────────────────────────

/// Classification of a read's barcode after static whitelist correction.
pub enum BarcodeState {
    /// Both segments resolved to a canonical whitelist entry (either
    /// exact match or unambiguous translation-aware Hamming-1
    /// correction). Carries the typed canonical indices.
    Valid(CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx),
    /// At least one segment's Hamming-1 neighbourhood yielded ≥ 2
    /// distinct canonical corrections.
    Ambiguous,
    /// At least one segment has no whitelist hit in exact or Hamming-1.
    Invalid,
}

// ── Whitelist helper ──────────────────────────────────────────────────────────

/// Returns the barcode-segment whitelist sources from a chemistry definition.
pub fn build_barcode_whitelists(
    chemistry: &ChemistryDef,
) -> Result<BarcodeConstruct<WhitelistSource>> {
    chemistry.barcode_whitelist_source()
}

/// Build the union canonical barcode spaces across every library type in
/// `chemistry_defs`: the primary library type's own whitelist defines indices
/// `0..N-1` (in its own file order); every other library type — walked in a
/// fixed, deterministic order (sorted by `LibraryType`'s derived `Ord`, never
/// `HashMap` iteration order) — contributes new indices only for canonical
/// entries not already present. Deterministic given the same `chemistry_defs`.
///
/// One index space per axis shared by every library type is what makes a
/// customer-declared non-diagonal probe-barcode pairing safe: `DETECT_CHEMISTRY`
/// aligns the canonical byte *values* across chemistries, but each chemistry's
/// whitelist file keeps its own row order, so a per-library-type space can
/// assign disagreeing *positional* indices to bytes that now match.
pub fn build_union_canonical_spaces(
    chemistry_defs: &ChemistryDefs,
) -> Result<CanonicalBarcodeSpacePair> {
    let primary_library_type = chemistry_defs.primary_library_type();
    let primary_chem = &chemistry_defs[&primary_library_type];
    let primary_spec = primary_chem.barcode_whitelist_spec();
    let primary_sources = build_barcode_whitelists(primary_chem)?;

    let mut other_library_types: Vec<LibraryType> = chemistry_defs
        .keys()
        .copied()
        .filter(|&lt| lt != primary_library_type)
        .collect();
    other_library_types.sort_unstable();

    let other_specs: Vec<BarcodeConstruct<&WhitelistSpec>> = other_library_types
        .iter()
        .map(|lt| chemistry_defs[lt].barcode_whitelist_spec())
        .collect();
    let other_sources: Vec<BarcodeConstruct<WhitelistSource>> = other_library_types
        .iter()
        .map(|lt| build_barcode_whitelists(&chemistry_defs[lt]))
        .collect::<Result<_>>()?;

    for (lt, src) in other_library_types.iter().zip(&other_sources) {
        ensure!(
            std::mem::discriminant(&primary_sources) == std::mem::discriminant(src),
            "library type {lt:?} has a barcode construct incompatible with the primary \
             chemistry's ({primary_sources:?} vs {src:?})"
        );
    }

    match (&primary_spec, &primary_sources) {
        (
            BarcodeConstruct::GelBeadOnly(primary_gel_spec),
            BarcodeConstruct::GelBeadOnly(primary_gel_src),
        ) => {
            let other_gel =
                other_specs
                    .iter()
                    .zip(&other_sources)
                    .map(|(spec, src)| match (spec, src) {
                        (BarcodeConstruct::GelBeadOnly(s), BarcodeConstruct::GelBeadOnly(g)) => {
                            (*s, g)
                        }
                        _ => unreachable!("discriminant checked above"),
                    });
            let other_gel = dedup_by_spec(primary_gel_spec, other_gel);
            Ok(CanonicalBarcodeSpacePair {
                primary: CanonicalBarcodeSpace::from_sources_union(
                    std::iter::once(primary_gel_src).chain(other_gel),
                )?,
                secondary: None,
                spatial_size_um: None,
            })
        }
        (
            BarcodeConstruct::GelBeadAndProbe(primary_gp_spec),
            BarcodeConstruct::GelBeadAndProbe(primary_gp_src),
        ) => {
            let other_gel =
                other_specs
                    .iter()
                    .zip(&other_sources)
                    .map(|(spec, src)| match (spec, src) {
                        (
                            BarcodeConstruct::GelBeadAndProbe(s),
                            BarcodeConstruct::GelBeadAndProbe(g),
                        ) => (s.gel_bead, &g.gel_bead),
                        _ => unreachable!("discriminant checked above"),
                    });
            let other_probe =
                other_specs
                    .iter()
                    .zip(&other_sources)
                    .map(|(spec, src)| match (spec, src) {
                        (
                            BarcodeConstruct::GelBeadAndProbe(s),
                            BarcodeConstruct::GelBeadAndProbe(g),
                        ) => (s.probe, &g.probe),
                        _ => unreachable!("discriminant checked above"),
                    });
            let other_gel = dedup_by_spec(primary_gp_spec.gel_bead, other_gel);
            let other_probe = dedup_by_spec(primary_gp_spec.probe, other_probe);

            let secondary = CanonicalBarcodeSpace::from_sources_union(
                std::iter::once(&primary_gp_src.probe).chain(other_probe),
            )?;
            ensure!(
                secondary.len() <= (1usize << 15),
                "canonical secondary whitelist has {} entries; correction provenance reserves bit 15",
                secondary.len()
            );
            Ok(CanonicalBarcodeSpacePair {
                primary: CanonicalBarcodeSpace::from_sources_union(
                    std::iter::once(&primary_gp_src.gel_bead).chain(other_gel),
                )?,
                secondary: Some(secondary),
                spatial_size_um: None,
            })
        }
        // Visium HD is always single-library-type in practice, so no union across
        // `chemistry_defs` ever applies to a spatial construct; each axis is built
        // from the primary chemistry's own slide whitelist alone. Asserted, not just
        // assumed: a future spatial run with a second library type would otherwise
        // silently drop that library type's entries from the index space instead of
        // failing loudly.
        (BarcodeConstruct::SpatialSegmented(_), BarcodeConstruct::SpatialSegmented(segs)) => {
            ensure!(
                other_library_types.is_empty(),
                "spatial barcode construct does not support multiple library types \
                 (found {other_library_types:?} in addition to primary {primary_library_type:?})"
            );
            let (primary, size_um) = CanonicalBarcodeSpace::from_spatial_source(&segs[0])?;
            let (secondary, size_um2) = CanonicalBarcodeSpace::from_spatial_source(&segs[1])?;
            ensure!(
                secondary.len() <= (1usize << 15),
                "spatial row index space has {} entries; correction provenance reserves bit 15",
                secondary.len()
            );
            debug_assert_eq!(
                size_um, size_um2,
                "spatial segments have mismatched size_um"
            );
            Ok(CanonicalBarcodeSpacePair {
                primary,
                secondary: Some(secondary),
                spatial_size_um: Some(size_um),
            })
        }
        (other, _) => bail!("align-first does not support barcode construct {other:?}"),
    }
}

/// Keep only sources whose `WhitelistSpec` hasn't been seen yet (starting with
/// `primary_spec` as already-seen) — a whitelist file referenced by more than
/// one library type is read and hashed once, not once per library type that
/// references it. Pure performance: determinism is unaffected, since a
/// filtered-out duplicate would only ever have contributed no-op re-insertions
/// to the union anyway.
fn dedup_by_spec<'a>(
    primary_spec: &'a WhitelistSpec,
    other: impl IntoIterator<Item = (&'a WhitelistSpec, &'a WhitelistSource)>,
) -> Vec<&'a WhitelistSource> {
    std::iter::once((primary_spec, None))
        .chain(other.into_iter().map(|(spec, source)| (spec, Some(source))))
        .unique_by(|(spec, _)| *spec)
        .filter_map(|(_, source)| source)
        .collect()
}

// ── correct_segments_static ──────────────────────────────────────────────────

/// Per-segment static Hamming-1 correction delegating to the existing
/// `Whitelist` primitive for translation-aware hit-testing.
///
/// Upstream, `rna_read.rs`'s `get_barcode` has already called
/// `Whitelist::check_and_update` on each segment during `RnaRead`
/// construction. That call translates exact-match raws to canonical
/// bytes and sets the segment state to `ValidBeforeCorrection` (or
/// leaves it `Invalid`). This function:
///
/// - Skips the exact-match path when the segment is already valid
///   (bytes are canonical); it just resolves the canonical idx.
/// - Runs a translation-aware Hamming-1 search on `Invalid` segments:
///   iterates single-base neighbours, queries
///   `Whitelist::exact_match_with_translation` on each, and collects
///   the *distinct* set of canonicals. Correction is applied iff
///   exactly one distinct canonical was found. Two raw neighbours that
///   translate to the same canonical are one unique correction, not
///   ambiguous.
///
/// On unique Hamming-1 correction, writes the canonical bytes into the
/// segment and sets state to `ValidAfterCorrection`.
///
/// Matching (`whitelists`) and index lookup (`spaces`) are deliberately
/// separate: matching must use *this chunk's own chemistry's* whitelist, while
/// the canonical idx must come from the union space shared by every library
/// type, so the same canonical bytes get the same index in every chunk.
pub fn correct_segments_static(
    rna_read: &mut RnaRead,
    whitelists: BarcodeConstruct<&Whitelist>,
    spaces: &CanonicalBarcodeSpacePair,
) -> BarcodeState {
    use OneSegmentResult::{Ambiguous, Invalid, Valid};
    match rna_read.segmented_barcode.segments_mut() {
        BarcodeConstruct::GelBeadOnly(gel_bead) => {
            match correct_one_segment_static(gel_bead, whitelists.gel_bead(), &spaces.primary) {
                Invalid => BarcodeState::Invalid,
                Ambiguous => BarcodeState::Ambiguous,
                Valid(gel_idx) => BarcodeState::Valid(
                    CanonicalPrimaryBcIdx::new(gel_idx, gel_bead.is_valid_after_correction()),
                    CanonicalSecondaryBcIdx::valid(0),
                ),
            }
        }
        BarcodeConstruct::GelBeadAndProbe(gp) => {
            let gel_result =
                correct_one_segment_static(gp.gel_bead, whitelists.gel_bead(), &spaces.primary);
            let sample_result = correct_one_segment_static(
                gp.probe,
                whitelists.probe(),
                spaces.secondary.as_ref().unwrap(),
            );
            match (gel_result, sample_result) {
                (Invalid, _) | (_, Invalid) => BarcodeState::Invalid,
                (Ambiguous, _) | (_, Ambiguous) => BarcodeState::Ambiguous,
                (Valid(gel_idx), Valid(sample_idx)) => BarcodeState::Valid(
                    CanonicalPrimaryBcIdx::new(gel_idx, gp.gel_bead.is_valid_after_correction()),
                    CanonicalSecondaryBcIdx::new(
                        u16::try_from(sample_idx).unwrap(),
                        gp.probe.is_valid_after_correction(),
                    ),
                ),
            }
        }
        BarcodeConstruct::SpatialSegmented(segs) => {
            // Only exact-valid spatial (Visium HD) barcodes reach the resolve path;
            // non-exact-valid reads were shunted (correction is count-based). Each
            // segment's canonical idx is its slide axis index — col (first segment) into
            // the primary slot, row (second segment) into the secondary slot.
            let secondary_space = spaces.secondary.as_ref().unwrap();
            let segment_whitelists = whitelists.segments();
            let col = correct_one_segment_static(segs[0], segment_whitelists[0], &spaces.primary);
            let row = correct_one_segment_static(segs[1], segment_whitelists[1], secondary_space);
            match (col, row) {
                (Invalid, _) | (_, Invalid) => BarcodeState::Invalid,
                (Ambiguous, _) | (_, Ambiguous) => BarcodeState::Ambiguous,
                (Valid(col_idx), Valid(row_idx)) => BarcodeState::Valid(
                    CanonicalPrimaryBcIdx::new(col_idx, segs[0].is_valid_after_correction()),
                    CanonicalSecondaryBcIdx::new(
                        u16::try_from(row_idx).unwrap(),
                        segs[1].is_valid_after_correction(),
                    ),
                ),
            }
        }
        other @ BarcodeConstruct::SegmentedGelBeadAndSample(_) => {
            panic!("align-first does not support barcode construct {other:?}")
        }
    }
}

/// Result of correcting a single barcode segment.
enum OneSegmentResult {
    /// Segment resolved to a canonical whitelist entry. Carries the
    /// canonical idx (u32 within a single segment's space).
    Valid(u32),
    /// Hamming-1 neighbourhood yielded ≥ 2 distinct canonicals.
    Ambiguous,
    /// No whitelist hit (exact or Hamming-1).
    Invalid,
}

/// `whitelist` is this chunk's own chemistry's whitelist and decides what
/// matches; `space` is the cross-library-type union and decides only what index
/// a match resolves to. The union is built from every chemistry in
/// `chemistry_defs`, including this one, so every canonical `whitelist` can
/// produce is a key in `space` by construction.
fn correct_one_segment_static(
    segment: &mut BarcodeSegment,
    whitelist: &Whitelist,
    space: &CanonicalBarcodeSpace,
) -> OneSegmentResult {
    // Fast path: segment was validated upstream by `check_and_update`
    // during RnaRead construction; its bytes are already canonical.
    if matches!(
        segment.state,
        BarcodeSegmentState::ValidBeforeCorrection | BarcodeSegmentState::ValidAfterCorrection
    ) {
        return match space.lookup(segment.sequence()) {
            Some(idx) => OneSegmentResult::Valid(idx),
            None => unreachable!(
                "upstream check_and_update only marks a segment valid after a hit in \
                 this chemistry's own whitelist, and the union is built from every \
                 chemistry in chemistry_defs including this one, so this chemistry's \
                 canonical must be present in the union canonical space"
            ),
        };
    }

    // Slow path: run Hamming-1 over raw bytes, translating each
    // neighbour hit to its canonical via the Whitelist primitive.
    let mut found: Option<BcSegSeq> = None;
    for neighbor in segment
        .sequence()
        .one_hamming_iter(HammingIterOpt::SkipNBase)
    {
        if let Some(canonical) = whitelist.exact_match_with_translation(&neighbor) {
            match found {
                None => found = Some(canonical),
                Some(existing) if existing == canonical => {}
                Some(_) => return OneSegmentResult::Ambiguous,
            }
        }
    }

    match found {
        None => OneSegmentResult::Invalid,
        Some(canonical) => {
            *segment.sequence_mut() = canonical;
            segment.state = BarcodeSegmentState::ValidAfterCorrection;
            match space.lookup(&canonical) {
                Some(idx) => OneSegmentResult::Valid(idx),
                None => unreachable!(
                    "this chemistry's whitelist matched a canonical absent from the union \
                     canonical space, but the union is built from every chemistry in \
                     chemistry_defs including this one, so it must contain every canonical \
                     this whitelist can produce"
                ),
            }
        }
    }
}

// ── In-place correction (Item 1) ─────────────────────────────────────────────

/// Whether — and how — `ALIGN_FIRST_PROCESS_READS` may resolve a non-exact-valid
/// barcode in place instead of shunting it to `RESCUE_SHUNTED_READS`.
///
/// Only the provably **count-independent** single-substitution case is resolved
/// here; every other read is shunted so `RESCUE_SHUNTED_READS` reproduces
/// sort-first's count-based correction against the global per-segment histogram
/// byte-for-byte. This keeps the concatenated corrected barcodes identical to
/// sort-first regardless of which pass performs the correction.
#[derive(Clone, Copy)]
enum InPlaceCorrection {
    /// Never resolve in place; shunt every non-exact-valid read. Used when the
    /// count-based strategy for this chemistry (e.g. `Posterior`) cannot be
    /// classified count-free here without the per-base qualities, so deferring
    /// is the byte-identity-safe choice.
    Disabled,
    /// Resolve a segment iff its one-edit whitelist neighbourhood is a single
    /// substitution (`CorrectSubNotIndel`); anything else (no candidate, an
    /// indel, or ≥ 2 candidates) is deferred. When `probe_variable_offset` is
    /// set, the probe segment uses a count-dependent offset search downstream,
    /// so an invalid probe is always deferred.
    SubNotIndel { probe_variable_offset: bool },
}

impl InPlaceCorrection {
    /// Select the in-place correction policy from the chemistry's barcode
    /// extraction, mirroring `barcode_extensions::select_barcode_corrector`:
    /// `None` ⇒ `Posterior` (deferred here); `VariableMultiplexingBarcode`
    /// ⇒ `CorrectSubNotIndel` on both segments with a count-dependent probe
    /// offset search.
    fn from_extraction(extraction: Option<&BarcodeExtraction>) -> Self {
        match extraction {
            None => InPlaceCorrection::Disabled,
            Some(BarcodeExtraction::VariableMultiplexingBarcode { .. }) => {
                InPlaceCorrection::SubNotIndel {
                    probe_variable_offset: true,
                }
            }
            Some(BarcodeExtraction::JointBc1Bc2 { .. }) => {
                // Spatial (Visium HD): correction re-searches read offsets against the
                // count-built `CorrectionMap`, so there is no count-free in-place case.
                // Every non-exact-valid read is shunted for `RESCUE_SHUNTED_READS`.
                InPlaceCorrection::Disabled
            }
        }
    }
}

/// Attempt count-free, in-place correction of a non-exact-valid barcode.
///
/// Returns `true` iff **every** invalid segment resolves to a single-substitution
/// whitelist candidate (count-independent, likelihood ratio `1.0`), leaving the
/// read fully whitelist-valid with each corrected segment marked
/// `ValidAfterCorrection`. Otherwise the read is left byte-for-byte untouched and
/// `false` is returned so the caller shunts it unchanged.
///
/// Segments are classified before any mutation so a partial correction can never
/// leak into a shunt record: the read is either fully resolved or wholly
/// deferred.
fn try_resolve_in_place(rna_read: &mut RnaRead, ctx: &WorkerContext<'_>) -> bool {
    let InPlaceCorrection::SubNotIndel {
        probe_variable_offset,
    } = ctx.in_place_correction
    else {
        return false;
    };
    let corrector = CorrectSubNotIndel;

    // Classify each invalid segment WITHOUT mutating the read. `BcSegSeq` is
    // `Copy`, so we snapshot the observed sequences out of the mutable borrow
    // before consulting the (separately-borrowed) whitelists.
    let (gel_invalid, gel_seq, probe_invalid, probe_seq) = {
        let mut segs = rna_read.segmented_barcode.segments_mut();
        let gp = match segs {
            BarcodeConstruct::GelBeadAndProbe(ref mut gp) => gp,
            ref other => panic!("align-first expected GelBeadAndProbe, got {other:?}"),
        };
        (
            !gp.gel_bead.is_valid(),
            *gp.gel_bead.sequence(),
            !gp.probe.is_valid(),
            *gp.probe.sequence(),
        )
    };

    let gel_target = if gel_invalid {
        match corrector.unique_correction(ctx.whitelists.as_ref().gel_bead(), &gel_seq) {
            UniqueCorrection::UniqueSubstitution(canonical) => Some(canonical),
            _ => return false,
        }
    } else {
        None
    };

    let probe_target = if probe_invalid {
        if probe_variable_offset {
            // Probe uses a count-dependent offset search downstream; defer.
            return false;
        }
        match corrector
            .unique_correction(ctx.whitelists.as_ref().option_probe().unwrap(), &probe_seq)
        {
            UniqueCorrection::UniqueSubstitution(canonical) => Some(canonical),
            _ => return false,
        }
    } else {
        None
    };

    // Both invalid segments resolved uniquely: apply the corrections.
    let mut segs = rna_read.segmented_barcode.segments_mut();
    let gp = match segs {
        BarcodeConstruct::GelBeadAndProbe(ref mut gp) => gp,
        ref other => panic!("align-first expected GelBeadAndProbe, got {other:?}"),
    };
    if let Some(canonical) = gel_target {
        *gp.gel_bead.sequence_mut() = canonical;
        gp.gel_bead.state = BarcodeSegmentState::ValidAfterCorrection;
    }
    if let Some(canonical) = probe_target {
        *gp.probe.sequence_mut() = canonical;
        gp.probe.state = BarcodeSegmentState::ValidAfterCorrection;
    }
    true
}

// ── Intra-chunk parallelism ──────────────────────────────────────────────────

/// Per-read routing decision produced by a parallel worker and consumed by the
/// order-preserving sequential tail on the main thread.
///
/// A `Valid` barcode is counted toward `valid_bc_counts` before the
/// UMI/mapping gates, so both `Emit` and `SkippedValidBarcode` carry the
/// barcode to count;
/// an `Ambiguous` barcode is never counted (shunted or dropped).
enum Outcome {
    /// Valid barcode, good UMI, confidently mapped → count + emit to main shard.
    Emit(Barcode, AlignedRead),
    /// Valid barcode, then skipped (bad UMI OR not mapped OR GEX no-match) → count
    /// the barcode AND emit a read-free `DiscardedRead` carrying the resolved
    /// mapping status, so COUNT_UMIS_BY_BARCODE can tally the full read population
    /// without the read reaching the matrix.
    SkippedValidBarcode(Barcode, DiscardedRead),
    /// Valid barcode (counted) whose feature-barcode feature was not an exact
    /// single match → count the barcode here (as sort-first's MAKE_SHARD does)
    /// AND shunt for `feature_dist` correction in RESCUE_SHUNTED_READS. The
    /// barcode dimension is fully resolved and metric-accounted here; only the
    /// feature decision is deferred.
    CountAndShunt(Barcode, Box<ShuntedRead>),
    /// Ambiguous/invalid barcode → shunt (no count; rescue count-corrects).
    Shunt(Box<ShuntedRead>),
    /// Unprocessed, Invalid barcode, or Ambiguous-then-skipped → nothing.
    Drop,
}

/// Per-worker accumulators, merged after the scope. Additive by construction so
/// the (nondeterministic) merge fold order is irrelevant to the output bytes.
struct WorkerState {
    metrics: MakeShardMetricsAccum,
    read_trimming_metrics: ReadTrimmingMetrics,
    outcome: AlignmentOutcomeMetrics,
    /// Count of exact-valid reads (the non-shunt branch), per library. Seeds the
    /// `with_valid` half of the barcode-correction metrics at join, mirroring
    /// sort-first's `MAKE_SHARD` (which only counts fully-valid reads); the invalid
    /// half is contributed by RESCUE_SHUNTED_READS.
    n_exact_valid: TxHashMap<LibraryType, i64>,
    /// Barcode-correction metrics for reads corrected **in place** here:
    /// the count-independent single-substitution reads that sort-first routes to its
    /// invalid shard and corrects in `BARCODE_CORRECTION`. Accumulated by calling
    /// `visit_processed_read` on each such read after correction, then merged
    /// into `bc_correct_summary` at join alongside the exact-valid `with_valid`
    /// seed. `RESCUE_SHUNTED_READS` contributes the still-shunted remainder, so
    /// the three together cover sort-first's full invalid-read half exactly once.
    bc_correct_metrics: BarcodeCorrectionMetrics,
    /// Read pairs that survived the trim step on this worker (for Illumina:
    /// every read this worker saw). Summed across workers into the chunk's
    /// `total_read_pairs` output.
    total_read_pairs: i64,
}

impl WorkerState {
    fn merge(&mut self, other: WorkerState) -> Result<()> {
        self.metrics.merge(other.metrics)?;
        self.read_trimming_metrics
            .merge(other.read_trimming_metrics);
        self.outcome.merge(&other.outcome);
        for (lib, n) in other.n_exact_valid {
            *self.n_exact_valid.entry(lib).or_default() += n;
        }
        self.bc_correct_metrics.merge(other.bc_correct_metrics);
        self.total_read_pairs += other.total_read_pairs;
        Ok(())
    }
}

impl par_proc::Merge for WorkerState {
    fn merge(&mut self, other: Self) -> Result<()> {
        WorkerState::merge(self, other)
    }
}

/// Parameters for the spatial (Visium HD) `JointBc1Bc2` offset search, derived once
/// from the chemistry + whitelists, used to enumerate the read-free correction
/// candidates for a shunted spatial barcode.
#[derive(Clone)]
struct SpatialCorrectionParams {
    min_offset: usize,
    max_offset: usize,
    /// Per-segment whitelist length ranges: segment1 = col, segment2 = row.
    length_ranges: [std::ops::Range<usize>; 2],
}

/// Shared read-only context handed to every parallel worker.
struct WorkerContext<'a> {
    /// RNA processor.
    processor: &'a RnaProcessor,
    /// Shard metric processor.
    proc: &'a MakeShardMetricProc,
    /// This chunk's own chemistry's whitelists — the only thing raw sequences
    /// are ever matched against.
    whitelists: &'a BarcodeConstruct<Whitelist>,
    /// Union canonical index spaces across every library type in
    /// `chemistry_defs`, used to convert an already-matched canonical byte
    /// sequence into its index. See [`build_union_canonical_spaces`].
    canonical_spaces: &'a CanonicalBarcodeSpacePair,
    // Library ID of this chunk's `RnaChunk`.
    library_id: u16,
    /// Library type of this chunk's `RnaChunk`.
    library_type: LibraryType,
    /// GEM group of this chunk's `RnaChunk`.
    gem_group: u16,
    /// Read group of this chunk's `RnaChunk`.
    read_group: &'a str,
    /// Probe set reference.
    probe_set_reference: Option<&'a ProbeSetReference>,
    /// Feature extractor for feature-barcode libraries.
    feature_extractor: Option<&'a FeatureExtractor>,
    /// Policy for resolving a non-exact-valid barcode in place (Item 1) instead
    /// of shunting it to `RESCUE_SHUNTED_READS`.
    in_place_correction: InPlaceCorrection,
    /// Per-segment: does this segment's deferred correction use the count-only
    /// [`CorrectSubNotIndel`] one-edit kernel rather than the quality-weighted
    /// `Posterior`? See [`barcode_extensions::sub_not_indel_segments`]. Every
    /// shunted read is read-free regardless; this only picks which kernel
    /// enumerates and decides each invalid segment's candidates.
    sub_not_indel_segments: BarcodeConstruct<bool>,
    /// VMB probe offset search window `(min_offset, max_offset)`, present only for
    /// a `VariableMultiplexingBarcode` chemistry. Drives the read-free probe shunt
    /// in [`probe_resolution`].
    probe_offset_window: Option<(i64, i64)>,
    /// Present only for a spatial (Visium HD) `JointBc1Bc2` chemistry; drives the
    /// read-free correction-candidate enumeration in [`build_shunted_barcode`].
    spatial_correction: Option<SpatialCorrectionParams>,
    /// Do not output BAM files.
    no_bam: bool,
}

/// A `Valid` barcode that hit a downstream gate is still counted
/// (`SkippedValidBarcode`, now also emitting a read-free `DiscardedRead` for the
/// full-population metrics); an `Ambiguous` barcode is dropped.
fn count_or_drop(
    bc_state: &BarcodeState,
    rna_read: &RnaRead,
    library_id: u16,
    status: DiscardedStatus,
) -> Outcome {
    match bc_state {
        BarcodeState::Valid(primary_bc_idx, secondary_bc_idx) => Outcome::SkippedValidBarcode(
            rna_read.barcode(),
            DiscardedRead {
                primary_bc_idx: *primary_bc_idx,
                secondary_bc_idx: *secondary_bc_idx,
                library_id,
                status,
            },
        ),
        _ => Outcome::Drop,
    }
}

/// Build the [`DiscardedStatus`] for a valid-barcode read excluded before
/// molecule counting.
fn discarded_status_from_pre(
    pre: &PreAlign,
    umi_valid: bool,
    ctx: &WorkerContext<'_>,
) -> DiscardedStatus {
    match pre {
        PreAlign::Gex(mapped) => DiscardedStatus::Gex {
            umi_valid,
            mapped: MapClass::from_mapped_probe(mapped, ctx.probe_set_reference.unwrap()),
        },
        PreAlign::Fb(matched) => DiscardedStatus::Fb {
            umi_valid,
            outcome: fb_outcome_from(matched.as_ref()),
        },
    }
}

#[derive(Clone)]
struct WorkerReadTrimmer {
    adapter: Option<LongReadTrimmer>,
    length: ReadPairLengthTrimmer,
    header_handling: ReadHeader,
}

impl WorkerReadTrimmer {
    fn trim(
        &mut self,
        read_pair: ReadPair,
        metrics: &mut ReadTrimmingMetrics,
    ) -> Result<Option<ReadPair>> {
        let read_pair = match self.adapter.as_ref() {
            Some(trimmer) => {
                let mut per_read_metrics = PerReadMetrics::default();
                let trimmed =
                    trimmer.trim_read(read_pair, self.header_handling, &mut per_read_metrics)?;
                metrics.update(per_read_metrics);
                match trimmed {
                    Some(trimmed) => trimmed,
                    None => return Ok(None),
                }
            }
            None => read_pair,
        };
        Ok(Some(self.length.trim(read_pair)))
    }
}

/// Resolve a read's feature-barcode decision on the shunt path, without recording
/// outcome metrics. GEX probe alignment and exact single feature matches are
/// count-free, so they resolve to [`FeatureResolution::Resolved`]; every non-exact
/// feature-barcode read defers as [`FeatureResolution::Pending`] carrying the
/// count-free whitelist-hit candidates, which RESCUE_SHUNTED_READS decides against
/// the abundance-weighted `feature_dist` prior via `decide_candidates_feature`.
/// Alignment reads `r1_range` / the feature read, which `correct_barcode_in_read`
/// never rewrites, so the decision is identical whether computed here or after
/// correction. Also returns the alignment score tags of a mapped GEX read.
fn resolve_feature_shunt(
    rna_read: &RnaRead,
    ctx: &WorkerContext<'_>,
) -> (FeatureResolution, DecidedMapping, Option<AlignmentScore>) {
    match rna_read.library_type {
        LibraryType::GeneExpression => {
            let probe_set = ctx.probe_set_reference.unwrap();
            let mapped = probe_set.align_probe_read(rna_read.r1_seq());
            let idx = mapped
                .is_conf_mapped()
                .then(|| mapped.lhs_probe())
                .flatten()
                .map(|probe| probe_set.probe_id_to_index(&probe.probe_id) as u32);
            // Capture the full-fidelity mapping (genome-set / mapq / half-split /
            // fallback) so rescue can emit a full-population `DiscardedRead` if this
            // read is later shed at a gate — without re-aligning.
            let decided = DecidedMapping::Gex(MapClass::from_mapped_probe(&mapped, probe_set));
            (Resolution::Resolved(idx), decided, mapped.alignment_score())
        }
        LibraryType::FeatureBarcodes(_) => {
            let extractor = ctx.feature_extractor.unwrap();
            let matched = extractor.match_read(rna_read);
            let decided = DecidedMapping::Fb(fb_outcome_from(matched.as_ref()));
            let feature = match &matched {
                Some(data) if data.ids.len() == 1 => {
                    Resolution::Resolved(Some(data.ids[0].0 as u32))
                }
                // Ambiguous or no exact match — carry the count-free whitelist-hit
                // candidates for the `feature_dist` decision in RESCUE_SHUNTED_READS.
                _ => Resolution::Pending(extractor.enumerate_candidates(rna_read)),
            };
            (feature, decided, None)
        }
        LibraryType::Vdj(_) | LibraryType::Atac => {
            unreachable!("align-first does not support {:?}", rna_read.library_type);
        }
    }
}

/// The deferred barcode-correction state for one invalid segment.
///
/// A whitelist-valid segment is carried verbatim (`Resolved`); an invalid segment
/// carries its count-free candidate set (`Pending`), tagged by the corrector
/// strategy the chemistry uses so `RESCUE_SHUNTED_READS` decides it against the
/// global count prior with the matching kernel, reproducing the inline correction
/// exactly:
///
/// - `sub_not_indel` (flex-v2 / VMB gel-bead) → `CorrectSubNotIndel` one-edit
///   candidate list (quality-free).
/// - otherwise (`Posterior`; e.g. Flex v1, 3'/5' GEX) → the quality-weighted
///   substitution candidates from `Posterior::enumerate`, carrying the per-base qv.
fn segment_resolution(
    segment: BarcodeSegment,
    whitelist: &Whitelist,
    qual: BcSegQual,
    sub_not_indel: bool,
) -> SegmentResolution {
    if segment.is_valid() {
        return Resolution::Resolved(segment);
    }
    let candidates = if sub_not_indel {
        SegmentCandidates::SubNotIndel(enumerate_one_edit_candidates(whitelist, segment.sequence()))
    } else {
        SegmentCandidates::Posterior(Posterior::enumerate(whitelist, segment, Some(qual)))
    };
    Resolution::Pending(PendingSegment {
        observed: segment,
        candidates,
    })
}

/// The deferred probe resolution for a `GelBeadAndProbe` (VMB) barcode.
///
/// A whitelist-valid probe is carried verbatim (a valid probe short-circuits the
/// VMB search). An invalid probe carries the bounded variable-offset search as a
/// read-free [`ProbeOffsetCandidates`]: the per-offset one-edit candidate sets
/// ([`enumerate_offsets`]) plus the structural-unusuality bit
/// ([`is_unusual_flex_molecule`], computed count-free from the full R1). When the
/// molecule is unusual the search is short-circuited before enumeration — exactly
/// as the inline VMB path does — so no offsets are carried.
fn probe_resolution(rna_read: &RnaRead, ctx: &WorkerContext<'_>) -> ProbeResolution {
    let probe = rna_read.segmented_barcode.segments().probe();
    if probe.is_valid() {
        return Resolution::Resolved(probe);
    }
    let (min_offset, max_offset) = ctx.probe_offset_window.unwrap();
    let whitelist = ctx.whitelists.as_ref().option_probe().unwrap();
    let default_bc_range = rna_read.bc_range().probe();
    let default_offset = default_bc_range.offset() as i64;
    let offset_range = probe_offset_range(default_offset, min_offset, max_offset);
    let unusual = default_bc_range.read() == WhichRead::R1
        && is_unusual_flex_molecule(rna_read.raw_illumina_read1_seq(), &offset_range);
    let offsets = if unusual {
        Vec::new()
    } else {
        enumerate_offsets(
            rna_read.readpair(),
            default_bc_range.read(),
            default_bc_range.len(),
            offset_range,
            whitelist,
        )
    };
    Resolution::Pending(ProbeOffsetCandidates {
        observed: probe,
        offsets,
        unusual,
    })
}

/// Build the deferred barcode-correction state for a shunted read, shaped by the
/// chemistry's barcode construct: a single gel-bead segment (singleplex) or a
/// gel-bead segment plus a variable-offset probe (multiplex Flex / VMB).
fn build_shunted_barcode(rna_read: &RnaRead, ctx: &WorkerContext<'_>) -> ShuntedBarcode {
    // A spatial (Visium HD) barcode has no gel-bead segment; enumerate the read-free
    // `JointBc1Bc2` correction candidates instead of the gel-bead/probe segments.
    if let BarcodeConstruct::SpatialSegmented(_) = rna_read.segmented_barcode.segments() {
        let params = ctx.spatial_correction.as_ref().unwrap();
        let valid = rna_read.segmented_barcode.segments_valid().array_vec();
        return ShuntedBarcode::SpatialSegmented(enumerate_joint_bc1_bc2(
            rna_read.readpair(),
            rna_read.bc_range(),
            (valid[0], valid[1]),
            params.length_ranges.clone(),
            params.min_offset,
            params.max_offset,
            rna_read.segmented_barcode.segments(),
        ));
    }

    let primary_whitelist = ctx.whitelists.as_ref().gel_bead();
    let gel_bead_sub_not_indel = ctx.sub_not_indel_segments.gel_bead();
    // Per-segment qualities for the quality-weighted `Posterior` gel-bead.
    let gel_bead_qual = rna_read.raw_bc_construct_qual().gel_bead();
    match rna_read.segmented_barcode.segments() {
        BarcodeConstruct::GelBeadOnly(gel_bead) => ShuntedBarcode::GelBeadOnly(segment_resolution(
            gel_bead,
            primary_whitelist,
            gel_bead_qual,
            gel_bead_sub_not_indel,
        )),
        BarcodeConstruct::GelBeadAndProbe(gp) => {
            let gel_bead = segment_resolution(
                gp.gel_bead,
                primary_whitelist,
                gel_bead_qual,
                gel_bead_sub_not_indel,
            );
            let probe = if ctx.probe_offset_window.is_some() {
                ProbeShunt::VariableOffset(probe_resolution(rna_read, ctx))
            } else {
                // Fixed-offset probe: corrected at its default range by the
                // sample-whitelist `Posterior`, exactly as the gel-bead segment.
                let secondary_whitelist = ctx.whitelists.as_ref().option_probe().unwrap();
                let probe_qual = rna_read.raw_bc_construct_qual().probe();
                ProbeShunt::FixedOffset(segment_resolution(
                    gp.probe,
                    secondary_whitelist,
                    probe_qual,
                    false,
                ))
            };
            ShuntedBarcode::GelBeadAndProbe { gel_bead, probe }
        }
        other => panic!("align-first does not support barcode construct {other:?}"),
    }
}

/// Create a `ShuntedRead`.
fn make_shunted_read(
    rna_read: RnaRead,
    ctx: &WorkerContext<'_>,
    feature: FeatureResolution,
    decided_mapping: DecidedMapping,
    barcode: ShuntedBarcode,
    resolved_barcode: Option<(CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx)>,
    alignment_score: Option<AlignmentScore>,
) -> ShuntedRead {
    // The library and GEM group live on the enclosing `ShuntedReadStream`, which
    // takes them from the chunk. Every read in the chunk must therefore agree with
    // the chunk, or a stream would attribute its records to the wrong library.
    assert_eq!(
        rna_read.library_type, ctx.library_type,
        "read library type disagrees with its chunk"
    );
    assert_eq!(
        rna_read.segmented_barcode.gem_group(),
        ctx.gem_group,
        "read GEM group disagrees with its chunk"
    );
    // A barcode-invalid read is shunted before the UMI-validity gate, so its raw
    // UMI may contain non-ACGT bases that `encode_umi_2bit`'s 2-bit packing cannot
    // represent. RESCUE_SHUNTED_READS drops `umi_valid == false` reads before it
    // ever reads `umi_2bit`, so the packed value of an invalid UMI is unused;
    // encode only valid UMIs and store a placeholder otherwise.
    let umi_valid = rna_read.umi().is_valid();
    let umi_2bit = if umi_valid {
        encode_umi_2bit(rna_read.raw_umi_seq())
    } else {
        0
    };
    ShuntedRead {
        rna_read: (!ctx.no_bam).then(|| Box::new(rna_read)),
        alignment_score: alignment_score.filter(|_| !ctx.no_bam),
        umi_2bit,
        umi_valid,
        feature,
        decided_mapping,
        barcode,
        resolved_barcode,
    }
}

/// Probe/feature mapping status resolved for a valid-barcode read. Owned — it
/// borrows neither the read nor the reference — so it can be resolved uniformly
/// for every valid-barcode read and either consumed on the valid-UMI path or
/// dropped when the read is shed.
// A single value lives on the stack per read and is consumed or dropped within
// the same call; it is never stored in bulk. The `MappedProbe` variant is large
// but is moved by value out of `align_probe_read` regardless, so boxing it would
// only add a per-read heap allocation on the hot path.
#[expect(clippy::large_enum_variant)]
enum PreAlign {
    Gex(MappedProbe),
    Fb(Option<FeatureData>),
}

/// Classify a feature-barcode match and record its outcome metric, returning the
/// feature index for an exact single match. A non-exact match — ambiguous
/// (any hit count other than one) or no whitelist hit at all — returns `None`;
/// the caller counts the (valid) barcode and shunts the read so
/// RESCUE_SHUNTED_READS applies the abundance-weighted `feature_dist` prior.
fn observe_fb_match(
    matched: Option<&FeatureData>,
    outcome: &mut AlignmentOutcomeMetrics,
) -> Option<u32> {
    match matched {
        Some(data) if data.ids.len() == 1 => {
            outcome.observe_fb_conf_mapped();
            Some(data.ids[0].0 as u32)
        }
        Some(_) => {
            outcome.observe_fb_ambiguous();
            None
        }
        None => {
            outcome.observe_fb_no_match();
            None
        }
    }
}

/// Build the BAM record for a read, carrying whatever mapping status is
/// available at the point it was resolved: `mapq` set from the
/// mapped probe for a GEX read (mirroring `Aligner::align_probe_read`'s
/// no-STAR path), a matched feature ID for FeatureBarcode, or a plain unmapped
/// record when `pre` is `None` (barcode never resolved, so no mapping was
/// attempted). Reuses the same SAM-tag machinery sort-first's `ALIGN_AND_COUNT`
/// uses (`tx_annotation::ReadAnnotations`), so "as much information as
/// available" means the same tag vocabulary in both paths.
/// Returns `None` when `no_bam`.
fn build_bam_record(
    rna_read: RnaRead,
    pre: Option<PreAlign>,
    ctx: &WorkerContext<'_>,
) -> Option<Record> {
    if ctx.no_bam {
        return None;
    }
    let umi_info = UmiInfo::new(rna_read.raw_umi_seq(), rna_read.raw_umi_qual());
    let mut annotations = match pre {
        Some(PreAlign::Gex(probe)) => {
            ReadAnnotations::from_mapped_probe(rna_read, probe, umi_info, 0)
        }
        Some(PreAlign::Fb(matched)) => {
            let rec = rna_read.to_bam_record();
            let annotation = match matched {
                Some(data) => RecordAnnotation::FeatureExtracted(rec, data, None),
                None => RecordAnnotation::Unmapped(rec, None, AlignerParam::Hurtle),
            };
            ReadAnnotations::from_record(rna_read, annotation, umi_info, false, 0)
        }
        None => {
            let rec = rna_read.to_bam_record();
            ReadAnnotations::from_record(
                rna_read,
                RecordAnnotation::Unmapped(rec, None, AlignerParam::Hurtle),
                umi_info,
                false,
                0,
            )
        }
    };
    annotations.attach_tags_without_corrected_umi(ctx.read_group);
    Some(annotations.primary.into_record())
}

/// Run the full per-read pipeline for one read pair on a worker thread — split
/// long reads, apply read-length limits, barcode-correct, and process/align —
/// recording per-read metrics into the worker's own accumulators and returning
/// the read's routing `Outcome` alongside the BAM record.
/// `None` when no `RnaRead` was ever constructed for this read, when `no_bam`
/// is set, or when the read was shunted — a shunted read's BAM record is built
/// later by RESCUE_SHUNTED_READS instead, once its barcode is corrected.
fn compute_outcome(
    read_pair: ReadPair,
    trimmer: &mut WorkerReadTrimmer,
    st: &mut WorkerState,
    ctx: &WorkerContext<'_>,
) -> Result<(Outcome, Option<Record>)> {
    // Long-read adapter splitting and read-length trimming run on this worker.
    // Length limits are applied after splitting so they address pseudo-paired
    // R1/R2 rather than the raw concatenated read. A rejected or truncated
    // long read is dropped after its adapter-trimming metrics are recorded.
    // No `RnaRead` exists yet, so there is nothing to build a BAM record from.
    let Some(read_pair) = trimmer.trim(read_pair, &mut st.read_trimming_metrics)? else {
        return Ok((Outcome::Drop, None));
    };

    // 1. Construct RnaRead (transient; owned by this worker for this read).
    let mut rna_read = match ctx.processor.process_read(read_pair) {
        ProcessResult::Processed(r) => r,
        ProcessResult::Unprocessed { .. } => {
            // No `RnaRead` was produced, so — as above — there is no record.
            st.metrics.metrics.unprocessed_read_pairs += 1;
            return Ok((Outcome::Drop, None));
        }
    };

    // Count each successfully processed read pair. This matches MAKE_SHARD's
    // total_read_pairs = valid_items + invalid_items: both count reads that survive
    // trimming AND yield a processable construct, excluding trim-dropped and
    // unprocessed reads. Counted per-worker and merged in the fold.
    st.total_read_pairs += 1;

    // 2. Drive the shared MakeShardVisitor for Q30/segment/feature metrics.
    ctx.proc.visit_processed_read(&rna_read, &mut st.metrics)?;

    // 3. Split on exact-valid barcode — the identical predicate sort-first's
    //    MAKE_SHARD uses to route reads to `valid_shard` vs `invalid_shard`. A
    //    read whose barcode is not exact-valid on entry is shunted to
    //    RESCUE_SHUNTED_READS, which runs sort-first's count-based correction against
    //    the global per-segment histogram (no correction or counting happens
    //    here). Alignment is resolved here, once, and carried in the shunt
    //    record: it reads `r1_range`, which correction never rewrites, so the
    //    result is correction-independent. The barcode/feature correction itself
    //    is read-free — the shunt record carries the resolved alignment (a
    //    feature index or count-free candidate set) and the barcode's
    //    count-free candidates, never re-deriving either from a read. BAM-record
    //    construction for a shunted read is deferred to RESCUE_SHUNTED_READS
    //    (which needs the corrected barcode), so when BAM output is enabled the
    //    read is additionally carried verbatim on the shunt record for that
    //    purpose — see `ShuntedRead::rna_read`.
    let mut was_corrected_in_place = false;
    if !rna_read.barcode_is_valid() {
        // Resolve the provably count-independent single-substitution case here
        // (equivalent to the count-based correction for a lone whitelist
        // candidate, ratio 1.0). Everything else is shunted so
        // RESCUE_SHUNTED_READS applies the count-based tiebreak against the global
        // per-segment histogram.
        if !try_resolve_in_place(&mut rna_read, ctx) {
            // The barcode never resolved, so no mapping was attempted. BAM-record
            // construction is deferred to RESCUE_SHUNTED_READS, which builds it
            // after the barcode is corrected — see `ShuntedRead::rna_read`.
            let (feature, decided_mapping, alignment_score) = resolve_feature_shunt(&rna_read, ctx);
            let barcode = build_shunted_barcode(&rna_read, ctx);
            let shunt = make_shunted_read(
                rna_read,
                ctx,
                feature,
                decided_mapping,
                barcode,
                None,
                alignment_score,
            );
            st.outcome.observe_emitted_shunt();
            return Ok((Outcome::Shunt(Box::new(shunt)), None));
        }
        // Corrected in place: fall through. The segments are now
        // `ValidAfterCorrection`/`ValidBeforeCorrection`, so
        // `correct_segments_static` resolves the canonical indices via its fast
        // path, and the read is counted below via `visit_processed_read` (NOT
        // the exact-valid seed).
        was_corrected_in_place = true;
    }

    // Resolve the canonical indices via the fast path (every segment is now
    // whitelist-valid, so no Hamming search runs). Reads that were exact-valid
    // on entry seed the `with_valid` half of the barcode-correction metrics
    // (sort-first's MAKE_SHARD half); reads corrected in place above are instead
    // visited into `bc_correct_metrics` (sort-first's BARCODE_CORRECTION half), so
    // each not-exact-valid read is accounted exactly once across AFPR + RESCUE.
    let bc_state =
        correct_segments_static(&mut rna_read, ctx.whitelists.as_ref(), ctx.canonical_spaces);
    if was_corrected_in_place {
        st.bc_correct_metrics.visit_processed_read(&mut rna_read);
    } else {
        *st.n_exact_valid.entry(rna_read.library_type).or_default() += 1;
    }

    // 4b. Every valid-barcode read is counted (in the tail) BEFORE the UMI /
    //     mapping gates below, matching the reference's pre-alignment barcode
    //     counts. Ambiguous barcodes are excluded. The actual `observe_owned`
    //     happens on the main thread; here we route via `Outcome`.

    // Resolve the probe/feature mapping status for every valid-barcode read
    // before the UMI validity gate below, so the status is available at the
    // point a read is shed for an invalid UMI. The status is owned; on the
    // invalid-UMI path it is dropped. No outcome metric is recorded and no
    // routing decision is taken here — observation and routing stay on the
    // post-gate path, so the shed population is unchanged.
    let library_type = rna_read.library_type;
    let pre = match library_type {
        LibraryType::GeneExpression => PreAlign::Gex(
            ctx.probe_set_reference
                .unwrap()
                .align_probe_read(rna_read.r1_seq()),
        ),
        LibraryType::FeatureBarcodes(_) => {
            PreAlign::Fb(ctx.feature_extractor.unwrap().match_read(&rna_read))
        }
        LibraryType::Vdj(_) | LibraryType::Atac => {
            unreachable!("align-first does not support {:?}", rna_read.library_type);
        }
    };

    // 5. UMI validity check (fires for both Valid and Ambiguous bad-UMI reads).
    if !rna_read.umi().is_valid() {
        st.outcome.observe_skipped_invalid_umi();
        if let PreAlign::Fb(matched) = &pre {
            let extractor = ctx.feature_extractor.unwrap();
            let feature = match matched {
                Some(data) if data.ids.len() == 1 => {
                    Resolution::Resolved(Some(data.ids[0].0 as u32))
                }
                _ => Resolution::Pending(extractor.enumerate_candidates(&rna_read)),
            };
            let decided_mapping = DecidedMapping::Fb(fb_outcome_from(matched.as_ref()));
            let BarcodeState::Valid(primary_bc_idx, secondary_bc_idx) = bc_state else {
                unreachable!("invalid-barcode reads were shunted before the UMI gate");
            };
            let shunted_barcode = build_shunted_barcode(&rna_read, ctx);
            let barcode = rna_read.barcode();
            let shunt = make_shunted_read(
                rna_read,
                ctx,
                feature,
                decided_mapping,
                shunted_barcode,
                Some((primary_bc_idx, secondary_bc_idx)),
                None,
            );
            st.outcome.observe_emitted_shunt();
            return Ok((Outcome::CountAndShunt(barcode, Box::new(shunt)), None));
        }
        // The read is shed for an invalid UMI, but its resolved mapping status
        // (`pre`) still feeds the full-population metrics via the emitted
        // `DiscardedRead`.
        let status = discarded_status_from_pre(&pre, /* umi_valid = */ false, ctx);
        let outcome = count_or_drop(&bc_state, &rna_read, ctx.library_id, status);
        let record = build_bam_record(rna_read, Some(pre), ctx);
        return Ok((outcome, record));
    }

    // 6. Observe the mapping outcome and route, consuming the pre-gate status.
    // Matched by reference so the early-return branches below can still move the
    // owned `pre` into `build_bam_record`; the fallthrough (emitted) branches
    // leave `pre` untouched and it is consumed once, after the match, instead.
    let feature_or_probe_idx = match &pre {
        PreAlign::Gex(mapped) => {
            let probe_set = ctx.probe_set_reference.unwrap();
            st.outcome.observe_probe(mapped);
            // Classify once; the two shed exits below both carry this status (the
            // UMI is valid here, so `umi_valid = true`).
            let skipped_status = DiscardedStatus::Gex {
                umi_valid: true,
                mapped: MapClass::from_mapped_probe(mapped, probe_set),
            };
            if !mapped.is_conf_mapped() {
                let outcome = count_or_drop(&bc_state, &rna_read, ctx.library_id, skipped_status);
                let record = build_bam_record(rna_read, Some(pre), ctx);
                return Ok((outcome, record));
            }
            // lhs_probe() is always Some when is_conf_mapped() is true.
            let Some(probe) = mapped.lhs_probe() else {
                let outcome = count_or_drop(&bc_state, &rna_read, ctx.library_id, skipped_status);
                let record = build_bam_record(rna_read, Some(pre), ctx);
                return Ok((outcome, record));
            };
            let probe_idx =
                PackedFeatureOrProbeIdx::new(probe_set.probe_id_to_index(&probe.probe_id) as u32);
            // `is_fallback_rescue` gates every mapped metric bucket downstream, so it
            // rides along with the probe index rather than being recomputed (the read
            // is gone by then).
            if mapped.is_fallback_rescue() {
                probe_idx.with_fallback_rescue()
            } else {
                probe_idx
            }
        }
        PreAlign::Fb(matched) => match observe_fb_match(matched.as_ref(), &mut st.outcome) {
            // Feature-barcode reads have no probe alignment, so no fallback rescue.
            Some(index) => PackedFeatureOrProbeIdx::new(index),
            // Non-exact feature: the barcode is valid (invalid barcodes were
            // shunted above) and is counted here, but the feature needs
            // the abundance-weighted `feature_dist` correction that only
            // RESCUE_SHUNTED_READS can apply (it depends on the global exact
            // feature counts). Count the barcode and shunt the read with its
            // feature deferred, mirroring sort-first (MAKE_SHARD counts the
            // barcode; ALIGN_AND_COUNT corrects the feature against
            // `feature_dist`).
            None => {
                let extractor = ctx.feature_extractor.unwrap();
                let BarcodeState::Valid(primary_bc_idx, secondary_bc_idx) = bc_state else {
                    unreachable!("resolved barcode segment must be Valid");
                };
                let bc = rna_read.barcode();
                let resolved = Some((primary_bc_idx, secondary_bc_idx));
                // The barcode is valid and already counted; carry the feature as
                // count-free whitelist-hit candidates so the read never reaches
                // disk. RESCUE_SHUNTED_READS applies the `feature_dist` prior via
                // `decide_candidates_feature`, reproducing sort-first's
                // ALIGN_AND_COUNT feature correction. Every barcode segment is
                // valid, so the barcode axis is all-`Resolved`.
                let feature = Resolution::Pending(extractor.enumerate_candidates(&rna_read));
                // The barcode is valid and counted; the feature is non-exact. Carry
                // the observed feature outcome so rescue can emit a full-population
                // `DiscardedRead` if `feature_dist` still fails to resolve it.
                let decided_mapping = DecidedMapping::Fb(fb_outcome_from(matched.as_ref()));
                let barcode = build_shunted_barcode(&rna_read, ctx);
                let shunt = make_shunted_read(
                    rna_read,
                    ctx,
                    feature,
                    decided_mapping,
                    barcode,
                    resolved,
                    None,
                );
                st.outcome.observe_emitted_shunt();
                return Ok((Outcome::CountAndShunt(bc, Box::new(shunt)), None));
            }
        },
    };

    // 7. Emit the exact-valid read to the main shard. A barcode that was valid on
    //    entry always resolves to `Valid` via `correct_segments_static`'s fast path
    //    (both segments were whitelist-valid, so each canonical is present in the
    //    space); `Ambiguous`/`Invalid` are unreachable here because every
    //    not-exact-valid read was shunted above (step 3).
    let BarcodeState::Valid(primary_bc_idx, secondary_bc_idx) = bc_state else {
        unreachable!("exact-valid barcode did not resolve to a canonical index");
    };
    let packed_umi = encode_umi_2bit(rna_read.raw_umi_seq());
    let aligned = AlignedRead {
        primary_bc_idx,
        secondary_bc_idx,
        library_id: ctx.library_id,
        feature_or_probe_idx,
        umi_packed: packed_umi,
    };
    st.outcome.observe_emitted_main();
    let bc = rna_read.barcode();
    let record = build_bam_record(rna_read, Some(pre), ctx);
    Ok((Outcome::Emit(bc, aligned), record))
}

// ── MartianStage impl ────────────────────────────────────────────────────────

#[make_mro(mem_gb = 2, volatile = strict)]
impl MartianStage for AlignFirstProcessReads {
    type StageInputs = AlignFirstProcessReadsStageInputs;
    type StageOutputs = AlignFirstProcessReadsStageOutputs;
    type ChunkInputs = AlignFirstProcessReadsChunkInputs;
    type ChunkOutputs = AlignFirstProcessReadsChunkOutputs;

    fn split(
        &self,
        args: Self::StageInputs,
        rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        let reference_path = args
            .reference_info
            .as_ref()
            .and_then(|x| x.get_reference_path());

        let feature_reference = if reference_path.is_some()
            || args.target_set.is_some()
            || args.feature_reference.is_some()
        {
            let feature_reference: FeatureReferenceFormat = rover.make_path("feature_reference");
            feature_reference.write(&FeatureReference::from_paths(
                reference_path,
                args.feature_reference.as_ref(),
                args.target_set_name.as_deref(),
                args.target_set.as_ref(),
                args.target_features.as_ref(),
                args.feature_config.as_ref(),
            )?)?;
            Some(feature_reference)
        } else {
            None
        };

        let read_chunks = args.read_chunks.read()?;
        Ok((0..read_chunks.len())
            .map(|chunk_id| {
                // Keep the `threads(N)` reservation in sync with main()'s worker
                // pool (`num_workers`).
                (
                    AlignFirstProcessReadsChunkInputs {
                        chunk_id,
                        feature_reference_binary: feature_reference.clone(),
                    },
                    Resource::with_mem_gb(6).threads(num_workers() as isize),
                )
            })
            .collect::<StageDef<_>>()
            .join_resource(Resource::with_mem_gb(6)))
    }

    fn main(
        &self,
        args: Self::StageInputs,
        chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        let id = chunk_args.chunk_id;
        let read_chunks = args.read_chunks.read()?;

        // Optional phase timing (`AFPR_PHASE_LOG` env): decompose the chunk's wall
        // into serial prologue / parallel read-loop / serial epilogue, plus the
        // main-thread drain busy-time inside the loop (the serial floor the worker
        // pool races against). Inert unless the env var is set.
        let phase_timing = std::env::var_os("AFPR_PHASE_LOG").is_some();
        let phase_t0 = std::time::Instant::now();
        let mut drain_busy = std::time::Duration::ZERO;

        // Apply overrides to the chunk and chemistry.
        let (rna_chunk, chemistry) = {
            let mut chunk = read_chunks[id].clone();
            let mut chemistry = args.chemistry_defs[&chunk.library_type].clone();
            if let Some(subsample_rate) = args.subsample_rate {
                chunk.set_subsample_rate(subsample_rate);
            }
            if let Some(r1_length) = args.r1_length {
                chunk.set_illumina_r1_trim_length(r1_length);
            }
            if let Some(r2_length) = args.r2_length {
                chunk.set_illumina_r2_trim_length(r2_length);
            }
            if chunk.adapter_trimmer_config.is_some() {
                // Long-read sequencing (e.g. SBX): require the full nominal UMI
                // length by clearing `min_length`; `--umi-min-read-length` is not
                // valid here. Mirrors `make_shard.rs`.
                assert_eq!(
                    args.umi_min_read_length, None,
                    "The --umi-min-read-length parameter is not valid for long-read sequencing."
                );
                for umi in &mut chemistry.umi {
                    umi.min_length = None;
                }
            } else if let Some(umi_min_read_length) = args.umi_min_read_length {
                for umi in &mut chemistry.umi {
                    if umi.length > umi_min_read_length {
                        umi.min_length = Some(umi_min_read_length);
                    }
                }
            }
            (chunk, chemistry)
        };

        // ── References ──────────────────────────────────────────────────────

        // One feature reference and one extractor serve both the metrics visitor
        // and the per-read feature matching; a large feature reference costs
        // several hundred MB per copy.
        let feature_extractor: Option<Arc<FeatureExtractor>> = chunk_args
            .feature_reference_binary
            .as_ref()
            .map(|path| -> Result<_> {
                let feature_reference: FeatureReference = path.read()?;
                Ok(Arc::new(FeatureExtractor::new(
                    Arc::new(feature_reference),
                    /* feature_dist = */ None,
                )?))
            })
            .transpose()?;

        // Load ProbeSetReference for GEX probe alignment.
        let probe_set_reference = args
            .target_set
            .as_ref()
            .map(|ts| {
                let ref_path = args
                    .reference_info
                    .as_ref()
                    .and_then(|r| r.get_reference_path());
                ProbeSetReference::from_path(ts, ref_path, /* transcriptome_min_score = */ 30)
            })
            .transpose()?;

        // ── Visitor + whitelist maps ─────────────────────────────────────────

        let proc = MakeShardMetricProc::with_extractor(feature_extractor.clone());

        // Raw sequences are matched against this chunk's OWN chemistry's
        // whitelists, but the resulting canonical bytes are indexed through the
        // union space shared by every library type, so that two library types
        // agreeing on a canonical byte also agree on its index.
        let whitelists = chemistry.barcode_whitelist()?;
        let canonical_spaces = build_union_canonical_spaces(&args.chemistry_defs)?;

        // Item 1 in-place correction policy, derived from the chemistry's barcode
        // extraction before `chemistry` is moved into `RnaProcessor::new` below.
        let in_place_correction =
            InPlaceCorrection::from_extraction(chemistry.barcode_extraction());

        // Per-segment correction kernel (`CorrectSubNotIndel` vs `Posterior`),
        // derived from the same chemistry fields as `InPlaceCorrection` (before
        // `chemistry` is moved into `RnaProcessor::new`). Every invalid barcode
        // segment is serialized as a count-free candidate list regardless, so
        // shunted reads are always read-free.
        let sub_not_indel_segments = barcode_extensions::sub_not_indel_segments(
            chemistry.barcode_whitelist_spec(),
            chemistry.barcode_extraction(),
        );

        // VMB probe offset search window, when the chemistry uses a variable
        // multiplexing barcode. Drives the read-free probe shunt (`probe_resolution`).
        let probe_offset_window = match chemistry.barcode_extraction() {
            Some(BarcodeExtraction::VariableMultiplexingBarcode {
                min_offset,
                max_offset,
            }) => Some((*min_offset, *max_offset)),
            _ => None,
        };

        // Spatial (Visium HD) JointBc1Bc2 correction params, when the chemistry uses a
        // two-segment spatial construct. The per-segment length ranges come from the
        // slide whitelists (segment1 = col, segment2 = row).
        let spatial_correction = match chemistry.barcode_extraction() {
            Some(BarcodeExtraction::JointBc1Bc2 {
                min_offset,
                max_offset,
            }) => {
                let segment_whitelists = whitelists.as_ref().segments();
                assert_eq!(
                    segment_whitelists.len(),
                    2,
                    "JointBc1Bc2 correction requires exactly 2 barcode segments, found {}",
                    segment_whitelists.len()
                );
                Some(SpatialCorrectionParams {
                    min_offset: *min_offset,
                    max_offset: *max_offset,
                    length_ranges: [
                        segment_whitelists[0].sequence_lengths(),
                        segment_whitelists[1].sequence_lengths(),
                    ],
                })
            }
            _ => None,
        };

        // ── Output writers ───────────────────────────────────────────────────

        let aligned_shard: AlignedShardFile = rover.make_path("aligned_shard");

        let mut aligned_writer: ShardWriter<AlignedRead, BarcodeSortKey> =
            ShardWriter::with_compressor(
                &aligned_shard,
                ALN_FIRST_SEND_BUFFER_SZ,
                ALN_FIRST_DISK_CHUNK_SZ,
                ALN_FIRST_ITEM_BUFFER_SZ,
                Compressor::Lz4,
            )?;

        // Read-free shed-read shard (sorted by the same `BarcodeSortKey` as the
        // aligned shard so COUNT_UMIS_BY_BARCODE merge-joins the two by barcode).
        let discarded_shard: DiscardedShardFile = rover.make_path("discarded_shard");
        let mut discarded_writer: ShardWriter<DiscardedRead, BarcodeSortKey> =
            ShardWriter::with_compressor(
                &discarded_shard,
                ALN_FIRST_SEND_BUFFER_SZ,
                ALN_FIRST_DISK_CHUNK_SZ,
                ALN_FIRST_ITEM_BUFFER_SZ,
                Compressor::Lz4,
            )?;

        // Rolling ambiguous-read writer: emit a new `AmbiguousReadFile` whenever
        // the current file reaches `MAX_READS_PER_RESCUE_CHUNK` reads, so every
        // file holds ≤ that many reads. `RESCUE_SHUNTED_READS` groups these files
        // into chunks, one file's worth of work at a time.
        let mut ambiguous_read_files: Vec<AmbiguousReadFile> = Vec::new();
        let mut ambiguous_reads: AmbiguousReadFile = rover.make_path("ambiguous_reads_0");
        let mut ambiguous_writer = ambiguous_reads.lazy_writer()?;
        let mut ambiguous_read_count: usize = 0;

        // Create the BAM writer.
        let (alignments_chunk, mut alignments_writer) = if args.no_bam {
            (None, None)
        } else {
            let alignments_chunk: BamFile = rover.make_path("alignments");
            let mut writer =
                bam::Writer::from_path(&alignments_chunk, &Header::new(), bam::Format::Bam)?;
            writer.set_threads(BAM_WRITER_THREADS)?;
            (Some(alignments_chunk), Some(writer))
        };

        let mut aligned_sender = aligned_writer.get_sender();
        let mut discarded_sender = discarded_writer.get_sender();

        // ── Per-chunk accumulators (main-thread tail) ────────────────────────

        // Counts of every valid or corrected barcode, held in bounded memory.
        // This counter and the output writers form the order-preserving
        // SEQUENTIAL tail; per-read compute (process/metrics/correct/align) runs
        // in parallel workers.
        let mut valid_bc_counts = SpillingBarcodeHistogram::new(
            MAX_BARCODES_IN_MEMORY,
            rover.make_path("valid_bc_count_run"),
        );

        // ── initial_reads slicing ─────────────────────────────────────────────

        let max_iters = args.initial_reads.map(|i| {
            let frac = i as f64 / read_chunks.len() as f64;
            let lwr = (frac * id as f64).round() as usize;
            let upr = (frac * (1 + id) as f64).round() as usize;
            upr - lwr
        });

        // ── FASTQ iteration ──────────────────────────────────────────────────

        let header_handling = if args.skip_read_id {
            ReadHeader::SkipId
        } else {
            ReadHeader::KeepId
        };

        // Builds an empty per-worker accumulator. All of a chunk's accumulators
        // share one unknown feature-barcode histogram factory so that they can
        // be merged. Captures its own copy of `chemistry`, which
        // `RnaProcessor::new` consumes below.
        let new_worker_state = {
            let feature_count = proc.feature_count;
            let library_id = rna_chunk.library_id();
            let chemistry = chemistry.clone();
            let unknown_fbcs = unknown_fbc_histogram_factory(rover.make_path("unknown_fbc_run"));
            move || WorkerState {
                metrics: MakeShardMetricsAccum::new(
                    feature_count,
                    library_id,
                    &chemistry,
                    &unknown_fbcs,
                ),
                read_trimming_metrics: ReadTrimmingMetrics::default(),
                outcome: AlignmentOutcomeMetrics::default(),
                n_exact_valid: TxHashMap::default(),
                bc_correct_metrics: BarcodeCorrectionMetrics::default(),
                total_read_pairs: 0,
            }
        };

        // Read transforms run on the same worker threads as compute. The worker
        // closure is cloned per thread, giving each worker its own long-read
        // adapter trimmer and reusable length-trim staging buffer.
        let mut trimmer = WorkerReadTrimmer {
            adapter: rna_chunk
                .adapter_trimmer_config
                .as_ref()
                .map(|config| config.clone().into_trimmer()),
            length: ReadPairLengthTrimmer::new(rna_chunk.trim_lengths()),
            header_handling,
        };

        let processor = RnaProcessor::new(rna_chunk.clone(), chemistry)?;

        // Shared read-only context handed to every parallel worker.
        let ctx = WorkerContext {
            processor: &processor,
            proc: &proc,
            whitelists: &whitelists,
            canonical_spaces: &canonical_spaces,
            library_id: rna_chunk.library_id(),
            library_type: rna_chunk.library_type(),
            gem_group: rna_chunk.gem_group(),
            read_group: rna_chunk.read_group.as_ref(),
            probe_set_reference: probe_set_reference.as_ref(),
            feature_extractor: feature_extractor.as_deref(),
            in_place_correction,
            sub_not_indel_segments,
            probe_offset_window,
            spatial_correction,
            no_bam: args.no_bam,
        };
        let ctx = &ctx;

        // Worker-thread count (env-overridable for the profile_afpr sweep; logged
        // so scaling runs record the value they measured). The chunk's
        // adapter-trimmer config marks long-read (SBX) chemistries; logged for
        // profiling context.
        let is_long_read = rna_chunk.adapter_trimmer_config.is_some();
        let n_workers = num_workers();
        eprintln!(
            "[ALIGN_FIRST_PROCESS_READS] chunk {id}: n_workers={n_workers} (long_read={is_long_read})"
        );

        // Drop-trick sink: each worker hands back its accumulated state on Drop;
        // folded after the scope. See `DropFoldShard`.
        let (mut worker_shard, worker_sink) = DropFoldShard::new(new_worker_state.clone());

        // ── Parallel read loop ────────────────────────────────────────────────
        // A scoped background reader feeds batches to `N_WORKERS` scoped workers
        // (per-read compute + per-worker metrics); the ordered `Outcome`s are
        // drained by the main-thread sequential tail (barcode counting + output
        // writes). Per-worker accumulators are additive, so the order in which
        // they are merged does not affect the output.
        let phase_prologue = phase_t0.elapsed();
        let phase_par_start = std::time::Instant::now();
        std::thread::scope(|s| -> Result<()> {
            // Zero-copy read storage: reads are slice-views into shared 16 KB buffers.
            // Every read — conf-mapped (-> compact 16-byte AlignedRead) or shunted
            // (-> read-free ShuntedRead) — copies out the few fields it needs and
            // drops the read, so buffers recycle and no read is pinned past the
            // worker or written to disk.
            let base_iter = rna_chunk
                .read_iter(header_handling, None, None)?
                .storage(ReadPairStorage::SharedBuffer)
                .background_scoped(s, BG_FASTA_READAHEAD)
                .flatten();

            // Cap on the number of input reads. For long-read chemistries this
            // caps RAW (pre-split) reads; uncapped runs are unaffected.
            // `total_read_pairs` is counted post-trim in the worker (below)
            // regardless of the cap.
            let iter = base_iter.take(max_iters.unwrap_or(usize::MAX));

            process_results(iter, |reads| -> Result<()> {
                let batched = reads.batching(|i| {
                    let batch: Vec<ReadPair> = i.take(BATCH_SIZE).collect();
                    (!batch.is_empty()).then_some(batch)
                });

                let mapped = batched.parallel_map_scoped_custom(
                    s,
                    |o| o.threads(n_workers),
                    // `trimmer` is captured by move; pariter clones this closure
                    // (and thus the trimmer) once per worker thread.
                    move |batch| -> Result<Vec<(Outcome, Option<Record>)>> {
                        let st = worker_shard.state_mut();
                        batch
                            .into_iter()
                            .map(|read_pair| compute_outcome(read_pair, &mut trimmer, st, ctx))
                            .try_collect()
                    },
                );

                // Order-preserving sequential tail (main thread).
                for batch in mapped {
                    let batch = batch?;
                    let drain_t = phase_timing.then(std::time::Instant::now);
                    for (outcome, record) in batch {
                        if let (Some(record), Some(writer)) = (record, alignments_writer.as_mut()) {
                            writer.write(&record)?;
                        }
                        match outcome {
                            Outcome::Emit(bc, aligned) => {
                                valid_bc_counts.observe_owned(bc)?;
                                aligned_sender.send(aligned)?;
                            }
                            Outcome::SkippedValidBarcode(bc, discarded) => {
                                valid_bc_counts.observe_owned(bc)?;
                                discarded_sender.send(discarded)?;
                            }
                            Outcome::CountAndShunt(bc, amb) => {
                                // Barcode is valid: count it here (exactly as
                                // SkippedValidBarcode / sort-first's MAKE_SHARD),
                                // then shunt so rescue resolves the deferred
                                // feature against `feature_dist`.
                                valid_bc_counts.observe_owned(bc)?;
                                ambiguous_writer.write_item(amb.as_ref())?;
                                ambiguous_read_count += 1;
                                if ambiguous_read_count >= MAX_READS_PER_RESCUE_CHUNK {
                                    let next_reads: AmbiguousReadFile = rover.make_path(format!(
                                        "ambiguous_reads_{}",
                                        ambiguous_read_files.len() + 1
                                    ));
                                    let next_writer = next_reads.lazy_writer()?;
                                    std::mem::replace(&mut ambiguous_writer, next_writer)
                                        .finish()?;
                                    ambiguous_read_files
                                        .push(std::mem::replace(&mut ambiguous_reads, next_reads));
                                    ambiguous_read_count = 0;
                                }
                            }
                            Outcome::Shunt(amb) => {
                                ambiguous_writer.write_item(amb.as_ref())?;
                                ambiguous_read_count += 1;
                                if ambiguous_read_count >= MAX_READS_PER_RESCUE_CHUNK {
                                    // Roll to a fresh file. `finish()` consumes the
                                    // writer, so swap it out through the `&mut`
                                    // captured by the scope closure (a direct move
                                    // would poison the binding used after the scope).
                                    let next_reads: AmbiguousReadFile = rover.make_path(format!(
                                        "ambiguous_reads_{}",
                                        ambiguous_read_files.len() + 1
                                    ));
                                    let next_writer = next_reads.lazy_writer()?;
                                    std::mem::replace(&mut ambiguous_writer, next_writer)
                                        .finish()?;
                                    ambiguous_read_files
                                        .push(std::mem::replace(&mut ambiguous_reads, next_reads));
                                    ambiguous_read_count = 0;
                                }
                            }
                            Outcome::Drop => {}
                        }
                    }
                    if let Some(t) = drain_t {
                        drain_busy += t.elapsed();
                    }
                }
                Ok(())
            })?
        })?;
        let phase_parallel = phase_par_start.elapsed();
        let phase_epi_start = std::time::Instant::now();

        // Fold per-worker accumulators (order-independent; all fields additive).
        // Outside the scope so every worker has joined and dropped its state.
        let merged = worker_sink.fold()?.unwrap_or_else(new_worker_state);
        // Read pairs surviving the trim step, summed over workers (post-trim, so
        // identical in value to the former producer-side count).
        let total_read_pairs = merged.total_read_pairs;
        let mut metrics_accum = merged.metrics;
        if merged.read_trimming_metrics.has_raw_reads() {
            metrics_accum.metrics.read_trimming_metrics = Some(merged.read_trimming_metrics);
        }
        metrics_accum.metrics.platform = Some(infer_sequencing_platform(&rna_chunk)?);
        let outcome_metrics = merged.outcome;
        // Seed the barcode-correction metrics with the exact-valid reads, exactly
        // as sort-first's MAKE_SHARD does (`make_shard.rs:280-288`): each fully-valid
        // read contributes `corrected_bc=0/1`, `good_bc=1/1`, and each segment
        // likewise. RESCUE_SHUNTED_READS
        // merges the invalid-read half into this seed before emitting the JSON
        // summary.
        let mut bc_correct_summary = BarcodeCorrectionMetrics::default();
        for (library_type, n_valid) in merged.n_exact_valid {
            let segments = match args.chemistry_defs[&library_type].barcode_construct() {
                BarcodeConstruct::GelBeadOnly(_) => BarcodeConstructMetric::from(
                    BarcodeConstruct::GelBeadOnly(CountMetric::from(n_valid)),
                ),
                BarcodeConstruct::GelBeadAndProbe(_) => {
                    BarcodeConstructMetric::from(BarcodeConstruct::new_gel_bead_and_probe(
                        CountMetric::from(n_valid),
                        CountMetric::from(n_valid),
                    ))
                }
                BarcodeConstruct::SpatialSegmented(_) => {
                    BarcodeConstructMetric::from(BarcodeConstruct::SpatialSegmented([
                        CountMetric::from(n_valid),
                        CountMetric::from(n_valid),
                    ]))
                }
                other @ BarcodeConstruct::SegmentedGelBeadAndSample(_) => {
                    panic!("align-first does not support barcode construct {other:?}")
                }
            };
            bc_correct_summary.merge(BarcodeCorrectionMetrics::with_valid(
                library_type,
                n_valid,
                segments,
            ));
        }
        // Fold in the reads corrected in place by this stage (the
        // count-independent single-substitution half of sort-first's
        // BARCODE_CORRECTION visit). RESCUE_SHUNTED_READS merges the remaining
        // shunted-read half into this seed before emitting the JSON summary, so
        // the three contributions together cover sort-first's invalid-read half.
        bc_correct_summary.merge(merged.bc_correct_metrics);

        // ── Flush and serialize chunk state ──────────────────────────────────

        drop(aligned_sender);
        aligned_writer.finish()?;
        drop(discarded_sender);
        discarded_writer.finish()?;
        drop(alignments_writer.take());
        // Flush the final (possibly partial) ambiguous file. Skip a trailing empty
        // file when the last read exactly filled the previous roll, but always
        // emit at least one file so an empty chunk still yields a valid `Vec`.
        ambiguous_writer.finish()?;
        if ambiguous_read_count > 0 || ambiguous_read_files.is_empty() {
            ambiguous_read_files.push(ambiguous_reads);
        }

        // Attach the constants every record in these streams shares. They come from
        // the chunk, which is also where each read took them from.
        let ambiguous_read_files: Vec<ShuntedReadStream> = ambiguous_read_files
            .into_iter()
            .map(|reads| ShuntedReadStream {
                reads,
                library_id: rna_chunk.library_id(),
                library_type: rna_chunk.library_type(),
                gem_group: rna_chunk.gem_group(),
            })
            .collect();

        let chunk_summary: BinaryFormat<MakeShardMetricsFile, MakeShardMetrics> =
            rover.make_path("chunk_summary");
        let chunk_hist: BinaryFormat<MakeShardHistogramsFile, MakeShardHistograms> =
            rover.make_path("chunk_hist");
        let chunk_outcome_metrics: BinaryFormat<
            AlignmentOutcomeMetricsFiletype,
            AlignmentOutcomeMetrics,
        > = rover.make_path("chunk_outcome_metrics");

        chunk_summary.write(&metrics_accum.metrics)?;
        chunk_hist.write(&metrics_accum.histograms)?;
        let unknown_fbc_counts = finish_unknown_fbc_counts(
            metrics_accum.unknown_feature_bcs,
            &rover.make_path::<std::path::PathBuf>("unknown_fbc_counts"),
        )?;
        chunk_outcome_metrics.write(&outcome_metrics)?;

        // Write the per-chunk `valid_bc_counts` from our post-correction
        // histogram. `visitor.valid_bc_counts()` is NOT suitable here: the
        // visitor runs BEFORE `correct_segments_static`, so it only counts
        // reads whose segments were already valid after upstream
        // `check_and_update` (i.e. exact whitelist matches). It misses
        // every Hamming-1-rescued read. `valid_bc_counts` is populated
        // in step 4b for EVERY valid/corrected barcode — before the
        // UMI-validity and mapping gates — matching the reference's
        // pre-alignment barcode counts. Its barcode set is therefore a
        // SUPERSET of the barcodes that reach the `aligned_reads` shard: it
        // additionally includes valid barcodes whose reads had an invalid UMI
        // or did not confidently map (these become zero-count barcodes in the
        // raw matrix, exactly as in ref). The superset is still safe for the
        // `BarcodeIndex` → `WRITE_H5_MATRIX::must_get` lookup, which only
        // requires the index to CONTAIN every emitted barcode; the extra
        // entries simply carry no counts.
        let valid_bc_counts =
            valid_bc_counts.finish(&rover.make_path::<std::path::PathBuf>("valid_bc_counts"))?;

        let bc_correct_summary_file: BarcodeCorrectionMetricsFormat =
            rover.make_path("bc_correct_summary");
        bc_correct_summary_file.write(&bc_correct_summary)?;

        // Exact-match per-feature counts accumulated by the shared visitor
        // (`MakeShardMetricProc::visit_processed_read`), identical to sort-first's
        // MAKE_SHARD. Serialized per chunk and merged in `join` into the
        // `feature_counts` that seeds RESCUE_SHUNTED_READS' `feature_dist`.
        let chunk_feature_counts_file: FeatureCountFormat = rover.make_path("chunk_feature_counts");
        chunk_feature_counts_file.write(&metrics_accum.feature_counts)?;

        if phase_timing {
            let phase_epilogue = phase_epi_start.elapsed();
            eprintln!(
                "[ALIGN_FIRST_PROCESS_READS] chunk {id}: phase prologue_s={:.2} parallel_s={:.2} \
                 epilogue_s={:.2} drain_busy_s={:.2} total_s={:.2}",
                phase_prologue.as_secs_f64(),
                phase_parallel.as_secs_f64(),
                phase_epilogue.as_secs_f64(),
                drain_busy.as_secs_f64(),
                phase_t0.elapsed().as_secs_f64(),
            );
        }

        Ok(AlignFirstProcessReadsChunkOutputs {
            aligned_shard,
            discarded_shard,
            ambiguous_read_files,
            valid_bc_counts,
            chunk_summary,
            chunk_hist,
            unknown_fbc_counts,
            chunk_outcome_metrics,
            bc_correct_summary: bc_correct_summary_file,
            chunk_feature_counts: chunk_feature_counts_file,
            total_read_pairs,
            alignments_chunk,
        })
    }

    fn join(
        &self,
        args: Self::StageInputs,
        chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        let read_chunks = args.read_chunks.read()?;

        let feature_reference_binary = chunk_defs
            .into_iter()
            .next()
            .and_then(|x| x.feature_reference_binary);

        // ── Feature counts merge ─────────────────────────────────────────────
        // Sum the per-chunk exact-match feature counts into the stage-level
        // `feature_counts` — the count-free abundance prior sort-first's
        // MAKE_SHARD produces and ALIGN_AND_COUNT consumes. In the align-first
        // graph RESCUE_SHUNTED_READS consumes it to build the `feature_dist`
        // used for abundance-weighted feature-barcode correction of the shunted
        // (feature-unresolved) reads, closing the antibody undercount without a
        // second pass over the feature-barcode FASTQs.
        let feature_counts_file: FeatureCountFormat = rover.make_path("feature_counts");
        let mut feature_counts: Vec<i64> = Vec::new();
        for chunk_out in &chunk_outs {
            feature_counts.merge(chunk_out.chunk_feature_counts.read()?);
        }
        feature_counts_file.write(&feature_counts)?;
        let feature_metrics = if let Some(feature_reference_binary) = &feature_reference_binary {
            Some(calculate_feature_metrics(
                &feature_counts,
                &feature_reference_binary.read()?,
            ))
        } else {
            None
        };
        drop(feature_counts);

        // ── bc_correct_summary merge ─────────────────────────────────────────
        let bc_correct_metrics: BarcodeCorrectionMetrics = chunk_outs
            .iter()
            .map(|x| x.bc_correct_summary.read())
            .sum::<Result<_>>()?;
        let bc_correct_summary: BarcodeCorrectionMetricsFormat =
            rover.make_path("bc_correct_summary");
        bc_correct_summary.write(&bc_correct_metrics)?;

        // ── total_read_pairs ─────────────────────────────────────────────────
        let total_read_pairs: i64 = chunk_outs.iter().map(|co| co.total_read_pairs).sum();

        // ── Merge MakeShardMetrics + MakeShardHistograms ─────────────────────
        let mut per_lib_per_fastq_id_metrics: TxHashMap<_, TxHashMap<_, MakeShardMetrics>> =
            TxHashMap::default();
        let mut per_lib_hist = TxHashMap::default();

        for (read_chunk, chunk_out) in zip_eq(&read_chunks, &chunk_outs) {
            let library_type = read_chunk.library_type();
            let barcode_construct = args.chemistry_defs[&library_type]
                .barcode_construct()
                .map(|_| ());

            let metric = chunk_out.chunk_summary.read()?;
            per_lib_per_fastq_id_metrics
                .entry(library_type)
                .or_default()
                .entry(read_chunk.fastq_id.as_ref())
                .or_default()
                .merge(metric);

            let hist = chunk_out.chunk_hist.read()?;
            per_lib_hist
                .entry(library_type)
                .or_insert_with(|| MakeShardHistograms::new(barcode_construct))
                .merge(hist);
        }

        // ── Decompose histograms ─────────────────────────────────────────────
        let valid_bc_segment_counts: TxHashMap<_, _> = per_lib_hist
            .into_iter()
            .map(|(lib_type, x)| (lib_type, x.valid_bc_segment_counts))
            .collect();

        let barcode_segment_counts = rover
            .make_path::<BcSegmentCountFormat>("barcode_segment_counts")
            .with_content(&valid_bc_segment_counts)?;
        drop(valid_bc_segment_counts);

        let top_unknown_fbc_seqs = top_unknown_fbcs_per_library(
            zip_eq(&read_chunks, &chunk_outs).map(|(read_chunk, chunk_out)| {
                (
                    read_chunk.library_type(),
                    chunk_out.unknown_fbc_counts.clone(),
                )
            }),
            MAX_UNKNOWN_FBC_TO_REPORT,
        )?;

        // ── Sequencing metrics ───────────────────────────────────────────────
        // `library_id` is the positional index of the library type within
        // `per_lib_per_fastq_id_metrics`, matching how MAKE_SHARD derives it.
        // It is not `RnaChunk::library_id`, so it selects an unknown-feature-
        // barcode denominator only when the two happen to coincide; otherwise
        // `report_unknown_fbc` reports nothing. Both stages build this map from
        // `read_chunks` keyed on library type, so the two paths agree.
        let mut per_lib_seq_metrics = TxHashMap::default();
        let mut per_lib_metrics = TxHashMap::default();
        for (library_id, (library_type, per_fastq_id_metrics)) in
            (0_u16..).zip(per_lib_per_fastq_id_metrics)
        {
            let mut lib_metrics = MakeShardMetrics::default();
            let mut seq_metrics_rows = Vec::new();
            for (fastq_id, metrics) in per_fastq_id_metrics {
                seq_metrics_rows.push(
                    metrics.sequencing_metrics_for_fastq(fastq_id.cloned().unwrap_or_default()),
                );
                lib_metrics.merge(metrics);
                if let Some(feature_bc_hist) = top_unknown_fbc_seqs.get(&library_type) {
                    lib_metrics.report_unknown_fbc(
                        library_id,
                        feature_bc_hist,
                        MIN_FRAC_READS_UNKNOWN_FBC,
                    );
                }
            }
            per_lib_metrics.insert(library_type, lib_metrics);
            per_lib_seq_metrics.insert(library_type, seq_metrics_rows);
        }

        let sequencing_metrics_file: SequencingMetricsFormat =
            rover.make_path("sequencing_metrics");
        sequencing_metrics_file.write(&per_lib_seq_metrics)?;

        // ── AlignmentOutcomeMetrics merge ────────────────────────────────────
        let mut merged_outcome_metrics = AlignmentOutcomeMetrics::default();
        for co in &chunk_outs {
            let chunk_metrics: AlignmentOutcomeMetrics = co.chunk_outcome_metrics.read()?;
            merged_outcome_metrics.merge(&chunk_metrics);
        }

        // ── corrected_barcode_counts ─────────────────────────────────────────
        let corrected_barcode_counts = PerLibrarySortedBarcodeCounts::merge_from_iter(
            chunk_outs
                .iter()
                .zip(&read_chunks)
                .map(|(chunk_out, read_chunk)| {
                    (read_chunk.library_type(), chunk_out.valid_bc_counts.clone())
                }),
            |lib_type| rover.make_path(format!("{lib_type}_corrected_barcode_counts")),
        )?;

        // ── Summary JSON ─────────────────────────────────────────────────────
        // The barcode-correction fractions and BarcodeDiversityMetrics are NOT
        // emitted here. Master computes them in `BARCODE_CORRECTION::join`, over
        // the seed + the invalid-read (corrected) contributions and the FINAL
        // barcode universe — neither of which is complete until after
        // RESCUE_SHUNTED_READS. This stage emits only the binary `with_valid`
        // seed (`bc_correct_summary`); RESCUE combines it with the invalid half
        // and emits the JSON `summary` carrying those metrics.
        let per_lib_reporter = per_lib_metrics.to_json_reporter();
        let outcome_reporter = JsonReporter::from(("alignment_outcome_metrics", {
            serde_json::to_value(&merged_outcome_metrics)?
        }));

        let summary: JsonReporter =
            JsonReporter::from(("cellranger_version", rover.pipelines_version()))
                + per_lib_reporter
                + outcome_reporter
                + [
                    ("alignment_aligner", json!(AlignerParam::Hurtle)),
                    (
                        "alignment_high_conf_mapq",
                        json!(AlignerParam::Hurtle.high_conf_mapq()),
                    ),
                ]
                .into_iter()
                .collect::<JsonReporter>()
                + feature_metrics.unwrap_or_default()
                + args.chemistry_defs.primary().to_json_reporter();

        let alignments = chunk_outs
            .iter()
            .filter_map(|x| x.alignments_chunk.clone())
            .collect();

        Ok(AlignFirstProcessReadsStageOutputs {
            aligned_reads: chunk_outs.iter().map(|x| x.aligned_shard.clone()).collect(),
            discarded_reads: chunk_outs
                .iter()
                .map(|x| x.discarded_shard.clone())
                .collect(),
            ambiguous_reads: chunk_outs
                .iter()
                .flat_map(|x| x.ambiguous_read_files.iter().cloned())
                .collect(),
            corrected_barcode_counts,
            barcode_segment_counts,
            feature_counts: feature_counts_file,
            feature_reference_binary,
            sequencing_metrics: sequencing_metrics_file,
            bc_correct_summary,
            total_read_pairs,
            summary: MetricsFile::from_reporter(&rover, "summary", &summary)?,
            alignments,
        })
    }
}

// ── Unit tests ────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use barcode::{BarcodeSegment, BarcodeSegmentState, ReqStrand};
    use cr_types::{CanonicalBarcodeSpace, layouts};
    use fastq::OwnedRecord;
    use fastq_set::{DEFAULT_MAX_R2_LENGTH, ReadSplittingStrategy, TrimLengths, TrimmerConfig};
    use std::io::{BufWriter, Write};
    use tempfile::NamedTempFile;

    const RTL_V2_GEX: TrimmerConfig = TrimmerConfig {
        layout: layouts::FLEX_V2_GEX,
        splitting_strategy: ReadSplittingStrategy::AdapterLocated {},
        allow_truncated_constructs: false,
        is_directional: true,
        max_r2_length: DEFAULT_MAX_R2_LENGTH,
    };

    fn make_read_pair(seq: &[u8]) -> ReadPair {
        let record = OwnedRecord {
            head: b"test".to_vec(),
            seq: seq.to_vec(),
            qual: vec![b'I'; seq.len()],
            sep: None,
        };
        ReadPair::new([Some(record), None, None, None], ReadHeader::KeepId)
    }

    #[test]
    fn length_trim_follows_long_read_adapter_split() {
        let seq = b"CTACACGACGCTCTTCCGATCTGGGGTTGCTAGGACCGTTTCTTATATGGGATGCATGGAATTCTCGG";
        let mut trimmer = WorkerReadTrimmer {
            adapter: Some(RTL_V2_GEX.into_trimmer()),
            length: ReadPairLengthTrimmer::new(TrimLengths {
                r1: None,
                r2: Some(3),
            }),
            header_handling: ReadHeader::KeepId,
        };
        let mut metrics = ReadTrimmingMetrics::default();

        let trimmed = trimmer
            .trim(make_read_pair(seq), &mut metrics)
            .unwrap()
            .unwrap();
        assert_eq!(trimmed.len(WhichRead::R2), Some(3));
        assert!(metrics.has_raw_reads());
    }

    #[test]
    fn adapter_trim_metrics_include_dropped_reads() {
        let seq = b"CTACACGACGCTCTTCCGATCTGGGGTTGCTAGGACCGTTTCTTATATGGGATGCA";
        let mut trimmer = WorkerReadTrimmer {
            adapter: Some(RTL_V2_GEX.into_trimmer()),
            length: ReadPairLengthTrimmer::new(TrimLengths::default()),
            header_handling: ReadHeader::KeepId,
        };
        let mut metrics = ReadTrimmingMetrics::default();

        assert!(
            trimmer
                .trim(make_read_pair(seq), &mut metrics)
                .unwrap()
                .is_none()
        );
        assert!(metrics.has_raw_reads());
    }

    #[test]
    fn illumina_trim_does_not_emit_adapter_metrics() {
        let seq = b"ACGT";
        let mut trimmer = WorkerReadTrimmer {
            adapter: None,
            length: ReadPairLengthTrimmer::new(TrimLengths::default()),
            header_handling: ReadHeader::KeepId,
        };
        let mut metrics = ReadTrimmingMetrics::default();

        assert!(
            trimmer
                .trim(make_read_pair(seq), &mut metrics)
                .unwrap()
                .is_some()
        );
        assert!(!metrics.has_raw_reads());
    }

    // ── Whitelist fixture helpers ────────────────────────────────────────────

    /// Write a text whitelist file (one entry per line; columns
    /// whitespace-separated per `WhitelistSource::iter`'s parser).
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

    fn plain_source(lines: &[&str]) -> (WhitelistSource, NamedTempFile) {
        let f = write_whitelist(lines);
        let src = WhitelistSource::TxtFile {
            path: f.path().into(),
            strand: ReqStrand::Forward,
        };
        (src, f)
    }

    fn trans_source(lines: &[&str]) -> (WhitelistSource, NamedTempFile) {
        let f = write_whitelist(lines);
        let src = WhitelistSource::DynamicTranslation {
            path: f.path().into(),
        };
        (src, f)
    }

    /// A matching `Whitelist` and an index space built from the same source, so
    /// the two arguments to `correct_one_segment_static` agree — the shape the
    /// pre-union tests were written against.
    fn plain_space(lines: &[&str]) -> (Whitelist, CanonicalBarcodeSpace, NamedTempFile) {
        let (src, f) = plain_source(lines);
        (
            src.as_whitelist().unwrap(),
            CanonicalBarcodeSpace::from_sources_union([&src]).unwrap(),
            f,
        )
    }

    fn trans_space(lines: &[&str]) -> (Whitelist, CanonicalBarcodeSpace, NamedTempFile) {
        let (src, f) = trans_source(lines);
        (
            src.as_whitelist().unwrap(),
            CanonicalBarcodeSpace::from_sources_union([&src]).unwrap(),
            f,
        )
    }

    /// Simulate what `rna_read.rs:452`'s `check_and_update` would do for
    /// a raw observation against the whitelist, producing the segment
    /// state `correct_one_segment_static` expects to see on entry.
    fn prime_segment(raw: &[u8], whitelist: &Whitelist) -> BarcodeSegment {
        let mut seg = BarcodeSegment::with_sequence(raw, BarcodeSegmentState::NotChecked);
        whitelist.check_and_update(&mut seg);
        seg
    }

    // ── correct_one_segment_static tests ─────────────────────────────────────

    #[test]
    fn correct_one_segment_static_plain_is_identity() {
        // Plain whitelist: observation equals a raw key → already Valid
        // after prime_segment; post-correction bytes equal raw.
        let (wl, space, _f) = plain_space(&["AAAA", "CCCC", "GGGG"]);
        let mut seg = prime_segment(b"CCCC", &wl);
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Valid(idx) => {
                assert_eq!(idx, 1);
                assert_eq!(seg.sequence().seq(), b"CCCC");
                assert_eq!(seg.state, BarcodeSegmentState::ValidBeforeCorrection);
            }
            _ => panic!("expected Valid"),
        }
    }

    #[test]
    fn correct_one_segment_static_plain_hamming1_unambiguous() {
        let (wl, space, _f) = plain_space(&["AAAA", "TTTT", "CCCC"]);
        // AAAT is 1 sub from AAAA, ≥2 from TTTT/CCCC.
        let mut seg = prime_segment(b"AAAT", &wl);
        assert_eq!(seg.state, BarcodeSegmentState::Invalid);
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Valid(idx) => {
                assert_eq!(idx, 0);
                assert_eq!(seg.sequence().seq(), b"AAAA");
                assert_eq!(seg.state, BarcodeSegmentState::ValidAfterCorrection);
            }
            _ => panic!("expected Valid"),
        }
    }

    #[test]
    fn correct_one_segment_static_plain_ambiguous() {
        // AAAG is Hamming-1 from both AAAA and AAAC → ambiguous (two
        // distinct canonicals in a Plain whitelist).
        let (wl, space, _f) = plain_space(&["AAAA", "AAAC"]);
        let mut seg = prime_segment(b"AAAG", &wl);
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Ambiguous => {}
            _ => panic!("expected Ambiguous"),
        }
    }

    #[test]
    fn correct_one_segment_static_plain_invalid() {
        let (wl, space, _f) = plain_space(&["AAAA"]);
        // TTTT is ≥ 2 subs from AAAA.
        let mut seg = prime_segment(b"TTTT", &wl);
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Invalid => {}
            _ => panic!("expected Invalid"),
        }
    }

    #[test]
    fn correct_one_segment_static_translates_on_exact_match() {
        // Trans whitelist: canonical AAAA has variant ACAC.
        // Upstream `check_and_update` on observed ACAC translates it to
        // AAAA and sets state=ValidBeforeCorrection. We then look up
        // the canonical idx.
        let (wl, space, _f) =
            trans_space(&["AAAA\tAAAA\tBC0", "ACAC\tAAAA\tBC0", "GGGG\tGGGG\tBC1"]);
        let mut seg = prime_segment(b"ACAC", &wl);
        assert_eq!(seg.sequence().seq(), b"AAAA");
        assert_eq!(seg.state, BarcodeSegmentState::ValidBeforeCorrection);
        let idx_aaaa = space.lookup(&BcSegSeq::from_bytes(b"AAAA")).unwrap();
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Valid(idx) => {
                assert_eq!(idx, idx_aaaa);
                assert_eq!(seg.sequence().seq(), b"AAAA");
            }
            _ => panic!("expected Valid"),
        }
    }

    #[test]
    fn correct_one_segment_static_translates_on_hamming1() {
        // Trans whitelist; observation is 1-sub from raw variant ACAC
        // which translates to canonical AAAA. Post-correction the
        // segment should hold AAAA.
        let (wl, space, _f) =
            trans_space(&["AAAA\tAAAA\tBC0", "ACAC\tAAAA\tBC0", "GGGG\tGGGG\tBC1"]);
        let mut seg = prime_segment(b"ACAT", &wl); // 1 sub from ACAC
        assert_eq!(seg.state, BarcodeSegmentState::Invalid);
        let idx_aaaa = space.lookup(&BcSegSeq::from_bytes(b"AAAA")).unwrap();
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Valid(idx) => {
                assert_eq!(idx, idx_aaaa);
                assert_eq!(seg.sequence().seq(), b"AAAA");
                assert_eq!(seg.state, BarcodeSegmentState::ValidAfterCorrection);
            }
            other => panic!("expected Valid; got {:?}", discriminant(&other)),
        }
    }

    #[test]
    fn correct_one_segment_static_not_ambiguous_on_shared_canonical() {
        // Regression: two Hamming-1 raw neighbours that both translate
        // to the same canonical should count as ONE correction, not
        // ambiguous. Here observed AAAC has neighbours AAAA (canonical)
        // and AAAG → AAAA (variant). Both translate to canonical AAAA,
        // so the result should be Valid(idx_AAAA) — not Ambiguous.
        let (wl, space, _f) =
            trans_space(&["AAAA\tAAAA\tBC0", "AAAG\tAAAA\tBC0", "TTTT\tTTTT\tBC1"]);
        let mut seg = prime_segment(b"AAAC", &wl); // Hamming-1 to AAAA and AAAG
        assert_eq!(seg.state, BarcodeSegmentState::Invalid);
        let idx_aaaa = space.lookup(&BcSegSeq::from_bytes(b"AAAA")).unwrap();
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Valid(idx) => {
                assert_eq!(idx, idx_aaaa);
                assert_eq!(seg.sequence().seq(), b"AAAA");
                assert_eq!(seg.state, BarcodeSegmentState::ValidAfterCorrection);
            }
            _ => panic!("expected Valid (shared canonical collapses variants)"),
        }
    }

    #[test]
    fn correct_one_segment_static_trans_truly_ambiguous() {
        // Two *distinct* canonicals reachable via Hamming-1 → Ambiguous.
        // Observed AAAC is Hamming-1 from AAAA (canonical 0) and AAAT
        // (canonical 1).
        let (wl, space, _f) = trans_space(&["AAAA\tAAAA\tBC0", "AAAT\tAAAT\tBC1"]);
        let mut seg = prime_segment(b"AAAC", &wl);
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Ambiguous => {}
            _ => panic!("expected Ambiguous"),
        }
    }

    #[test]
    fn correct_one_segment_static_uses_union_for_lookup_not_local_whitelist() {
        // This chunk's own chemistry matches against AAAA/CCCC/GGGG, where GGGG
        // is locally index 2. The union space is seeded by a *different*
        // library type's whitelist (TTTT, GGGG) and only then absorbs this
        // chemistry's extra entries, so GGGG is union index 1. The returned idx
        // must be the union's — that disagreement between two library types
        // that agree on the bytes is exactly the bug this split fixes.
        let (local_src, _f1) = plain_source(&["AAAA", "CCCC", "GGGG"]);
        let (union_primary_src, _f2) = plain_source(&["TTTT", "GGGG"]);
        let wl = local_src.as_whitelist().unwrap();
        let space =
            CanonicalBarcodeSpace::from_sources_union([&union_primary_src, &local_src]).unwrap();

        let gggg = BcSegSeq::from_bytes(b"GGGG");
        assert_eq!(
            CanonicalBarcodeSpace::from_sources_union([&local_src])
                .unwrap()
                .lookup(&gggg),
            Some(2),
            "local numbering must differ from the union for this test to mean anything"
        );
        assert_eq!(space.lookup(&gggg), Some(1));

        // Fast path: an exact whitelist hit resolves through the union.
        let mut seg = prime_segment(b"GGGG", &wl);
        assert_eq!(seg.state, BarcodeSegmentState::ValidBeforeCorrection);
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Valid(idx) => assert_eq!(idx, 1),
            other => panic!("expected Valid; got {}", discriminant(&other)),
        }

        // Slow path: a Hamming-1 correction also resolves through the union.
        let mut seg = prime_segment(b"GGGT", &wl);
        assert_eq!(seg.state, BarcodeSegmentState::Invalid);
        match correct_one_segment_static(&mut seg, &wl, &space) {
            OneSegmentResult::Valid(idx) => {
                assert_eq!(idx, 1);
                assert_eq!(seg.sequence().seq(), b"GGGG");
                assert_eq!(seg.state, BarcodeSegmentState::ValidAfterCorrection);
            }
            other => panic!("expected Valid; got {}", discriminant(&other)),
        }
    }

    #[test]
    #[should_panic(expected = "must be present in the union")]
    fn correct_one_segment_static_fast_path_miss_in_union_panics() {
        // A canonical the local whitelist accepts but the union lacks can only
        // happen if the union was built from the wrong chemistry set — a real
        // invariant violation, not a data condition to degrade gracefully.
        let (local_src, _f1) = plain_source(&["AAAA"]);
        let (union_src, _f2) = plain_source(&["CCCC"]);
        let wl = local_src.as_whitelist().unwrap();
        let space = CanonicalBarcodeSpace::from_sources_union([&union_src]).unwrap();

        let mut seg = prime_segment(b"AAAA", &wl);
        assert_eq!(seg.state, BarcodeSegmentState::ValidBeforeCorrection);
        let _ = correct_one_segment_static(&mut seg, &wl, &space);
    }

    #[test]
    #[should_panic(expected = "absent from the union")]
    fn correct_one_segment_static_slow_path_miss_in_union_panics() {
        // The same broken-plumbing situation on the correction path, where the
        // invariant is asserted rather than degraded. Pins the `unreachable!`.
        let (local_src, _f1) = plain_source(&["AAAA"]);
        let (union_src, _f2) = plain_source(&["CCCC"]);
        let wl = local_src.as_whitelist().unwrap();
        let space = CanonicalBarcodeSpace::from_sources_union([&union_src]).unwrap();

        let mut seg = prime_segment(b"AAAT", &wl);
        assert_eq!(seg.state, BarcodeSegmentState::Invalid);
        let _ = correct_one_segment_static(&mut seg, &wl, &space);
    }

    // Helper so tests above can print a non-Debug OneSegmentResult.
    fn discriminant(r: &OneSegmentResult) -> &'static str {
        match r {
            OneSegmentResult::Valid(_) => "Valid",
            OneSegmentResult::Ambiguous => "Ambiguous",
            OneSegmentResult::Invalid => "Invalid",
        }
    }

    // ── AlignmentOutcomeMetrics tests ────────────────────────────────────────

    #[test]
    fn alignment_outcome_metrics_classify_probe_by_mapq() {
        // Build a MappedProbe via the public constructor isn't straightforward,
        // so we test observe_probe with known mapq values by constructing
        // MappedProbe objects via test fixture.
        // Since MappedProbe is non-pub constructed, we test the metrics
        // counters indirectly via the observe_* helpers.

        let mut m = AlignmentOutcomeMetrics::default();

        // Test fb counters (we can call these directly)
        m.observe_fb_conf_mapped();
        m.observe_fb_conf_mapped();
        m.observe_fb_ambiguous();
        m.observe_fb_no_match();
        m.observe_fb_no_match();
        m.observe_fb_no_match();

        assert_eq!(m.fb_conf_mapped, 2);
        assert_eq!(m.fb_ambiguous, 1);
        assert_eq!(m.fb_no_match, 3);

        m.observe_emitted_main();
        m.observe_emitted_main();
        m.observe_emitted_shunt();
        m.observe_skipped_invalid_barcode();
        m.observe_skipped_invalid_umi();
        m.observe_skipped_invalid_umi();

        assert_eq!(m.emitted_main, 2);
        assert_eq!(m.emitted_shunt, 1);
        assert_eq!(m.skipped_invalid_barcode, 1);
        assert_eq!(m.skipped_invalid_umi, 2);
    }

    #[test]
    fn alignment_outcome_metrics_merge_sums_fields() {
        let mut a = AlignmentOutcomeMetrics {
            probe_conf_mapped: 1,
            probe_split_mapped: 2,
            probe_half_mapped: 3,
            probe_unmapped: 4,
            fb_conf_mapped: 5,
            fb_ambiguous: 6,
            fb_no_match: 7,
            emitted_main: 8,
            emitted_shunt: 9,
            skipped_invalid_barcode: 10,
            skipped_invalid_umi: 11,
        };
        let b = AlignmentOutcomeMetrics {
            probe_conf_mapped: 10,
            probe_split_mapped: 20,
            probe_half_mapped: 30,
            probe_unmapped: 40,
            fb_conf_mapped: 50,
            fb_ambiguous: 60,
            fb_no_match: 70,
            emitted_main: 80,
            emitted_shunt: 90,
            skipped_invalid_barcode: 100,
            skipped_invalid_umi: 110,
        };
        a.merge(&b);
        assert_eq!(a.probe_conf_mapped, 11);
        assert_eq!(a.probe_split_mapped, 22);
        assert_eq!(a.probe_half_mapped, 33);
        assert_eq!(a.probe_unmapped, 44);
        assert_eq!(a.fb_conf_mapped, 55);
        assert_eq!(a.fb_ambiguous, 66);
        assert_eq!(a.fb_no_match, 77);
        assert_eq!(a.emitted_main, 88);
        assert_eq!(a.emitted_shunt, 99);
        assert_eq!(a.skipped_invalid_barcode, 110);
        assert_eq!(a.skipped_invalid_umi, 121);
    }

    #[test]
    fn alignment_outcome_metrics_classify_fb_by_ids_len() {
        let mut m = AlignmentOutcomeMetrics::default();

        // Simulate what the main loop does for each ids.len() case:
        // ids.len() == 1 → observe_fb_conf_mapped
        m.observe_fb_conf_mapped();
        // ids.len() == 0 or None → observe_fb_no_match
        m.observe_fb_no_match();
        // ids.len() >= 2 → observe_fb_ambiguous
        m.observe_fb_ambiguous();

        assert_eq!(m.fb_conf_mapped, 1);
        assert_eq!(m.fb_no_match, 1);
        assert_eq!(m.fb_ambiguous, 1);
    }

    // ── observe_fb_match: hoisted feature classification ─────────────────────
    // The mapping status is resolved before the UMI gate and consumed here; these
    // pin the classify+observe contract that the hoist must preserve — the exact
    // feature index it returns, and that each match class records exactly its own
    // bucket (and no routing counter).

    fn feature_data(ids: Vec<(usize, String)>) -> FeatureData {
        FeatureData {
            barcode: b"ACGTACGT".to_vec(),
            corrected_barcode: None,
            qual: b"IIIIIIII".to_vec(),
            ids,
        }
    }

    #[test]
    fn observe_fb_match_exact_returns_index_and_counts_conf_mapped() {
        let mut m = AlignmentOutcomeMetrics::default();
        let matched = Some(feature_data(vec![(7, "F7".to_string())]));
        assert_eq!(observe_fb_match(matched.as_ref(), &mut m), Some(7));
        assert_eq!(m.fb_conf_mapped, 1);
        assert_eq!(m.fb_ambiguous, 0);
        assert_eq!(m.fb_no_match, 0);
        // Classification alone routes nothing: the emit/shunt decision is the
        // caller's, so neither routing counter moves here.
        assert_eq!(m.emitted_main, 0);
        assert_eq!(m.emitted_shunt, 0);
    }

    #[test]
    fn observe_fb_match_ambiguous_returns_none_and_counts_ambiguous() {
        let mut m = AlignmentOutcomeMetrics::default();
        let matched = Some(feature_data(vec![
            (3, "F3".to_string()),
            (9, "F9".to_string()),
        ]));
        assert_eq!(observe_fb_match(matched.as_ref(), &mut m), None);
        assert_eq!(m.fb_ambiguous, 1);
        assert_eq!(m.fb_conf_mapped, 0);
        assert_eq!(m.fb_no_match, 0);
        assert_eq!(m.emitted_shunt, 0);
    }

    #[test]
    fn observe_fb_match_no_hit_returns_none_and_counts_no_match() {
        let mut m = AlignmentOutcomeMetrics::default();
        assert_eq!(observe_fb_match(None, &mut m), None);
        assert_eq!(m.fb_no_match, 1);
        assert_eq!(m.fb_conf_mapped, 0);
        assert_eq!(m.fb_ambiguous, 0);
        assert_eq!(m.emitted_shunt, 0);
    }
}
