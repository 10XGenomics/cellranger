//! Martian stage COUNT_UMIS_BY_BARCODE
//!
//! Reads compact `AlignedRead` records in barcode-sort order, groups by
//! barcode, runs `DupBuilder` + `BarcodeDupMarker` via the `DupInput` trait,
//! and emits the same output shards that `ALIGN_AND_COUNT` produces:
//! `counts_bc_order`, `bc_umi_info`, `probe_barcode_counts`,
//! `per_barcode_metrics`, and `barcode_summary`.

use crate::BcUmiInfoShardFile;
use crate::align_metrics::{
    BarcodeKind, BarcodeMetrics, ConfMappedGene, FeatureExtraction, GenomeAnnotationRegion,
    LibFeatThenBarcodeOrder, VisitorMetrics,
};
use crate::aligner::BarcodeSummary;
use crate::types::BarcodeMetricsShardFile;
use anyhow::{Result, anyhow};
use barcode::BcSegSeq;
use cr_bam::{ALN_BC_DISK_CHUNK_SZ, ALN_BC_ITEM_BUFFER_SZ, ALN_BC_SEND_BUFFER_SZ};

/// Maximum number of chunks in split(). Mirrors align_and_count.rs.
const MAX_ALIGN_CHUNKS_PER_LIB: usize = 100;
/// Target reads per chunk. Mirrors align_and_count.rs.
const READS_PER_CHUNK: usize = 15_000_000;
// Pull in the shard file types from the sibling stage module.
use super::align_first_process_reads::{AlignedShardFile, DiscardedShardFile};
use cr_types::{
    AlignedRead, BarcodeSortKey, BarcodeThenFeatureOrder, BcUmiInfo, CanonicalBarcodeSpacePair,
    CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx, ChemistryDef, ChemistryDefs, ChemistryDefsExt,
    ChemistryName, CountShardFile, DiscardedRead, DiscardedStatus, FbOutcome, FeatureBarcodeCount,
    FeatureBarcodeType, FeatureReference, FeatureReferenceFormat, LibraryType, LocalAlignedRead,
    MAPQ_CONF_MAPPED, MapClass, MetricsFile, PerLibrarySortedBarcodeCounts, Probe,
    ProbeBarcodeCount, ProbePair, ProbeSetReference, ReferenceInfo, RnaChunk, SequencingPlatform,
    TargetSetPath, reconstruct_barcode,
};
use io::hard_link_file;
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro, martian_filetype};
use martian_filetypes::bin_file::BinaryFormat;
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use martian_filetypes::{FileTypeRead, FileTypeWrite, LazyFileTypeIO, LazyWrite};
use metric::TxHashMap;
use rand::SeedableRng;
use rand::rngs::SmallRng;
use serde::{Deserialize, Serialize};
use shardio::{Compressor, Range, ShardReader, ShardSender, ShardWriter};
use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::iter::Peekable;
use std::sync::Arc;
use transcriptome::Gene;
use tx_annotation::{
    AnnotationRegion, BarcodeDupMarker, DupBuilder, UmiCorrection, UmiNeighborhood,
};

// ── Filetype declarations ─────────────────────────────────────────────────────

// Binary shard file for per-chunk `BarcodeSummary` records.
// Uses the same `bsf` extension as `align_and_count::BarcodeSummaryFile`.
martian_filetype!(BarcodeSummaryFile, "bsf");

type BarcodeSummaryShardFormat = BinaryFormat<BarcodeSummaryFile, Vec<BarcodeSummary>>;

// ── Constants ─────────────────────────────────────────────────────────────────

/// Number of worker threads per chunk (kept equal to ALIGN_AND_COUNT's NUM_CHUNK_THREADS).
const NUM_THREADS_PER_CHUNK: isize = 4;

/// Chunk memory not attributable to reading the input shards or to barcode groups.
const CHUNK_BASE_MEM_GB: f64 = 1.0;
/// Lower bound on a chunk's memory reservation.
const MIN_CHUNK_MEM_GB: usize = 8;
/// Sizing coefficient for the heap held per read of a barcode group in flight:
/// the grouped read vectors plus the per-library `DupBuilder` maps a worker
/// builds from them.
const BYTES_PER_GROUPED_READ: f64 = 64.0;
/// Capacity of the work channel from the reader thread to the workers, so the
/// reader can run ahead of busy workers.
const WORK_CHANNEL_CAPACITY: usize = 2 * NUM_THREADS_PER_CHUNK as usize;
/// Barcode groups that can be resident at once in a chunk: one per worker,
/// those queued in the work channel, one held by the reader thread in a
/// blocked send, and one peeked on the other input stream by the merge-join.
const MAX_GROUPS_IN_FLIGHT: usize = NUM_THREADS_PER_CHUNK as usize + WORK_CHANNEL_CAPACITY + 2;
/// Address space reserved above `mem_gb` for allocator and thread-stack
/// mappings that are not resident, plus the Martian job monitor.
const CHUNK_VMEM_SLACK_GB: usize = 6;

// ── Stage struct ─────────────────────────────────────────────────────────────

/// COUNT_UMIS_BY_BARCODE stage struct.
pub struct CountUmisByBarcode;

// ── Stage I/O structs ────────────────────────────────────────────────────────

#[derive(Clone, Deserialize, MartianStruct)]
pub struct CountUmisByBarcodeStageInputs {
    /// Chemistry definitions map (keyed by library type).
    pub chemistry_defs: ChemistryDefs,
    /// The sequencing platform of each library (declared, else implied by the
    /// FASTQ mode). If absent, all libraries are treated as Illumina.
    pub config_inferred_platforms: Option<TxHashMap<LibraryType, SequencingPlatform>>,
    /// JSON file containing the list of `RnaChunk`s.
    pub read_chunks: JsonFile<Vec<RnaChunk>>,
    /// Optional reference genome info (needed by `ProbeSetReference::from_path`).
    pub reference_info: Option<ReferenceInfo>,
    /// Probe target-set CSV file. Required for align-first (GEX).
    pub target_set: Option<TargetSetPath>,
    /// Shard files of compact `AlignedRead` records (from ALIGN_FIRST_PROCESS_READS).
    pub aligned_reads: Vec<AlignedShardFile>,
    /// Rescued `AlignedRead` shards (from RESCUE_SHUNTED_READS). Read as a second
    /// input alongside `aligned_reads`; `ShardReader::open_set` merge-sorts both,
    /// so input order is irrelevant to the output.
    pub rescued_reads: Vec<AlignedShardFile>,
    /// Read-free `DiscardedRead` shards from ALIGN_FIRST_PROCESS_READS (shed
    /// valid-barcode reads). Kept as a separate named input from
    /// `rescue_discarded_reads` — MRO has no array concatenation in a `call`, so
    /// the two are chained in Rust.
    pub afpr_discarded_reads: Vec<DiscardedShardFile>,
    /// Read-free `DiscardedRead` shards from RESCUE_SHUNTED_READS (rescue-path reads
    /// shed at the UMI or feature gate).
    pub rescue_discarded_reads: Vec<DiscardedShardFile>,
    /// Aggregate invalid-barcode metric shards from `RESCUE_SHUNTED_READS`.
    /// These contain no valid-barcode rows and contribute only to the downstream
    /// `NO_BARCODE` metric aggregate.
    pub invalid_barcode_metrics: Vec<BarcodeMetricsShardFile>,
    /// Serialized `FeatureReference` (bincode).
    pub feature_reference_binary: FeatureReferenceFormat,
    /// Per-library sorted barcode counts (for `split()` partitioning).
    pub corrected_barcode_counts: PerLibrarySortedBarcodeCounts,
    /// When true, enable low-support-UMI filtering.
    pub filter_umis: bool,
    /// Minimum number of CRISPR reads required for a UMI to be counted.
    pub min_crispr_reads_per_umi: usize,
}

/// A half-open range over the `(gel_bead_idx, sample_idx)` sort key space.
///
/// `start = None` means "from the beginning of the stream";
/// `end   = None` means "to the end of the stream".
/// Uses four separate integer fields to avoid MRO tuple serialization issues.
#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct AlignedReadRange {
    /// Gel-bead index of the inclusive lower bound, or -1 for beginning.
    pub start_gel_idx: i64,
    /// Sample index of the inclusive lower bound, or -1 for beginning.
    pub start_sample_idx: i64,
    /// Gel-bead index of the exclusive upper bound, or -1 for end.
    pub end_gel_idx: i64,
    /// Sample index of the exclusive upper bound, or -1 for end.
    pub end_sample_idx: i64,
}

impl AlignedReadRange {
    /// Construct a range with explicit start and end sort keys.
    pub fn from_keys(start: Option<(u32, u16)>, end: Option<(u32, u16)>) -> Self {
        match (start, end) {
            (None, None) => Self {
                start_gel_idx: -1,
                start_sample_idx: -1,
                end_gel_idx: -1,
                end_sample_idx: -1,
            },
            (Some((g, s)), None) => Self {
                start_gel_idx: g as i64,
                start_sample_idx: s as i64,
                end_gel_idx: -1,
                end_sample_idx: -1,
            },
            (None, Some((g, s))) => Self {
                start_gel_idx: -1,
                start_sample_idx: -1,
                end_gel_idx: g as i64,
                end_sample_idx: s as i64,
            },
            (Some((gs, ss)), Some((ge, se))) => Self {
                start_gel_idx: gs as i64,
                start_sample_idx: ss as i64,
                end_gel_idx: ge as i64,
                end_sample_idx: se as i64,
            },
        }
    }

    /// Extract the start key, or `None` if it denotes "beginning of stream".
    pub fn start_key(&self) -> Option<(u32, u16)> {
        if self.start_gel_idx < 0 {
            None
        } else {
            Some((self.start_gel_idx as u32, self.start_sample_idx as u16))
        }
    }

    /// Extract the end key, or `None` if it denotes "end of stream".
    pub fn end_key(&self) -> Option<(u32, u16)> {
        if self.end_gel_idx < 0 {
            None
        } else {
            Some((self.end_gel_idx as u32, self.end_sample_idx as u16))
        }
    }
}

#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct CountUmisByBarcodeChunkInputs {
    /// Barcode sort-key range for this chunk.
    pub range: AlignedReadRange,
}

#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct CountUmisByBarcodeChunkOutputs {
    /// Feature × barcode count shard (barcode-then-feature order).
    pub counts_bc_order_shard: CountShardFile,
    /// Per-barcode UMI info shard.
    pub bc_umi_info_shard: BcUmiInfoShardFile,
    /// Probe × barcode count shard.
    pub probe_barcode_counts_shard: CountShardFile,
    /// Per-barcode alignment metrics shard.
    pub per_barcode_metrics_shard: BarcodeMetricsShardFile,
    /// Per-chunk barcode summary (binary; merged to CSV in join).
    pub barcode_summary_shard: BarcodeSummaryShardFormat,
}

#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct CountUmisByBarcodeStageOutputs {
    /// Feature × barcode count shards (one per chunk; merged downstream).
    pub counts_bc_order: Vec<CountShardFile>,
    /// Per-barcode UMI info shards.
    pub bc_umi_info: Vec<BcUmiInfoShardFile>,
    /// Probe × barcode count shards.
    pub probe_barcode_counts: Vec<CountShardFile>,
    /// Per-barcode alignment metrics shards.
    pub per_barcode_metrics: Vec<BarcodeMetricsShardFile>,
    /// Final barcode summary CSV (all chunks concatenated).
    pub barcode_summary: CsvFile<BarcodeSummary>,
    /// Stage summary JSON.
    pub summary: MetricsFile,
}

// ── CountBarcodeProcessor ────────────────────────────────────────────────────

/// Per-worker state for processing one barcode group at a time.
/// Each worker thread owns one instance; workers share read-only stage state
/// via `Arc` and hold their own `ShardSender` clones (sender-pays model).
pub struct CountBarcodeProcessor<'a> {
    // ---- Shared read-only state ----
    feature_reference: Arc<FeatureReference>,
    probe_set_reference: Arc<ProbeSetReference>,
    /// Pre-computed sorted probe slice; borrows from `probe_set_reference`.
    /// Valid for the `thread::scope` lifetime in `main()`.
    sorted_probes: &'a [&'a Probe],
    canonical_spaces: Arc<CanonicalBarcodeSpacePair>,
    lib_types: Arc<Vec<LibraryType>>,
    read_chunks: Arc<Vec<RnaChunk>>,
    umi_len: u8,
    filter_umis: bool,
    /// Minimum number of CRISPR reads required for a UMI to be counted.
    min_crispr_reads_per_umi: usize,
    /// Primary chemistry name; drives the per-library `UmiCorrection`
    /// enable/disable rule.
    chemistry_name: ChemistryName,
    /// The sequencing platform of each library (declared, else implied by the
    /// FASTQ mode); selects the UMI correction neighborhood.
    config_inferred_platforms: Arc<TxHashMap<LibraryType, SequencingPlatform>>,
    /// The on-target gene set. `None` denotes an untargeted run; `Some(empty)`
    /// denotes a targeted run whose target set contains no reference genes.
    target_genes: Arc<Option<HashSet<Gene>>>,

    // ---- Per-processor shardio senders ----
    counts_bc_sender: ShardSender<FeatureBarcodeCount, BarcodeThenFeatureOrder>,
    bc_umi_sender: ShardSender<BcUmiInfo, BcUmiInfo>,
    probe_bc_sender: ShardSender<ProbeBarcodeCount>,
    per_bc_metrics_sender: ShardSender<BarcodeMetrics, LibFeatThenBarcodeOrder>,

    // ---- Per-processor accumulator ----
    barcode_summaries: Vec<BarcodeSummary>,
}

impl<'a> CountBarcodeProcessor<'a> {
    /// Process one barcode group: run two-pass dedup, emit to all four
    /// shardio streams, accumulate a `BarcodeSummary`.
    fn process(&mut self, item: BarcodeWorkItem) -> Result<()> {
        let BarcodeWorkItem {
            key: (primary_bc_idx, secondary_bc_idx),
            aligned: records,
            discarded,
        } = item;
        // ---- Pass 1: observe reads into a per-library DupBuilder ----
        // Dedup must be scoped per library_type. The low-support-UMI ("chimera")
        // filter (`determine_low_support_umi_features`, active when `filter_umis` is
        // set) groups by UMI *across all features* and discards every (UMI, gene)
        // below the top read count for that UMI. A single shared DupBuilder would
        // therefore let a feature-barcode (UMI, feature) suppress a gene-expression
        // (UMI, gene) that merely happens to share the same UMI in the same cell
        // barcode — dropping real UMIs across library boundaries. One DupBuilder
        // per library_type confines the chimera filter to a single library, which
        // is where a shared UMI legitimately implies a chimeric molecule.
        let mut dup_builders: HashMap<LibraryType, DupBuilder> = HashMap::new();
        for (local_idx, record) in records.iter().enumerate() {
            let wrap = LocalAlignedRead::wrap(
                record,
                local_idx as u32,
                &self.lib_types,
                self.umi_len,
                self.sorted_probes,
                &self.feature_reference,
            );
            dup_builders.entry(wrap.library_type).or_default().observe(
                &wrap,
                &self.feature_reference,
                Some(self.probe_set_reference.as_ref()),
            );
        }

        // Build one dup marker per library. UMI correction collapses UMIs within
        // Hamming distance 1 (within edit distance 1 for SBX libraries) and
        // is disabled for Multiplexing (CMO) feature barcodes except on 3'v4 / 5'v3
        // chemistries, and enabled for every other library.
        let mut dup_markers: HashMap<LibraryType, BarcodeDupMarker> = dup_builders
            .into_iter()
            .map(|(library_type, builder)| {
                // UMI correction is applied per the rule below only alongside
                // low-support filtering; when `filter_umis` is off it is disabled.
                let umi_correction = if self.filter_umis {
                    if library_type.is_fb_type(FeatureBarcodeType::Multiplexing)
                        && !(self.chemistry_name.is_sc_3p_v4() || self.chemistry_name.is_sc_5p_v3())
                    {
                        UmiCorrection::Disable
                    } else {
                        UmiCorrection::Enable(UmiNeighborhood::for_platform(
                            self.config_inferred_platforms
                                .get(&library_type)
                                .copied()
                                .unwrap_or_default(),
                        ))
                    }
                } else {
                    UmiCorrection::Disable
                };
                (
                    library_type,
                    builder.build(self.filter_umis, umi_correction),
                )
            })
            .collect();

        // ---- Pass 2: process + collect UmiCount + accumulate metrics ----
        let mut rng = deterministic_rng_for_barcode(primary_bc_idx, secondary_bc_idx);
        let barcode_subsample_rate: f64 = 1.0;

        let mut umi_counts = Vec::new();
        let barcode = reconstruct_barcode(primary_bc_idx, secondary_bc_idx, &self.canonical_spaces);
        // Metrics and summaries are partitioned by `library_type`: a barcode
        // group is keyed on (gel bead, sample) barcode only, so it may span
        // several libraries (e.g. GEX and Antibody share a cell barcode), and
        // each library gets its own row.
        let mut metrics_by_lib: HashMap<LibraryType, VisitorMetrics> = HashMap::new();
        let mut summary_by_lib: HashMap<LibraryType, BarcodeSummary> = HashMap::new();

        for (local_idx, record) in records.iter().enumerate() {
            let wrap = LocalAlignedRead::wrap(
                record,
                local_idx as u32,
                &self.lib_types,
                self.umi_len,
                self.sorted_probes,
                &self.feature_reference,
            );

            let dup_info = dup_markers
                .get_mut(&wrap.library_type)
                .expect("dup marker built for every observed library_type")
                .process(
                    &wrap,
                    &self.feature_reference,
                    Some(self.probe_set_reference.as_ref()),
                    &self.read_chunks,
                    barcode_subsample_rate,
                    &mut rng,
                );

            let is_gex = wrap.library_type == LibraryType::Gex;
            let metrics = metrics_by_lib.entry(wrap.library_type).or_default();
            let summary = summary_by_lib
                .entry(wrap.library_type)
                .or_insert_with(|| BarcodeSummary::new(barcode.to_string(), wrap.library_type));
            if is_gex {
                // An aligned record is by construction confidently mapped to one
                // probe and carries a valid UMI. The correction flag is per record,
                // not per barcode: it is masked out of the index's `Eq`/`Ord`/`Hash`
                // precisely so corrected and uncorrected reads of one barcode group
                // together, so the group key cannot be its source.
                metrics.observe_every_read(record.barcode_was_corrected());
                metrics.observe_valid_umi();
                self.observe_probe_mapping(
                    metrics,
                    ProbePair::new(Some(record.feature_or_probe_idx.index()), None),
                    MAPQ_CONF_MAPPED,
                    record.feature_or_probe_idx.is_fallback_rescue(),
                );
            } else {
                observe_feature_barcode_metrics(
                    metrics,
                    record.feature_or_probe_idx.feature_barcode_outcome(),
                    FeatureBarcodeReadContext::ValidBarcode {
                        barcode_was_corrected: record.barcode_was_corrected(),
                        umi_valid: true,
                    },
                );
            }
            summary.observe_read();

            if let Some(dup_info) = &dup_info {
                let min_reads_per_umi = if wrap.library_type == LibraryType::Crispr {
                    self.min_crispr_reads_per_umi
                } else {
                    0
                };
                if let Some(umi_count) = dup_info.umi_count()
                    && umi_count.has_enough_reads(min_reads_per_umi)
                {
                    umi_counts.push(umi_count);
                }
                if is_gex {
                    let probe = &self.sorted_probes[record.feature_or_probe_idx.index() as usize];
                    metrics.observe_dup_info(
                        dup_info,
                        Some(&probe.genome),
                        Some(GenomeAnnotationRegion::new(
                            probe.genome.clone(),
                            AnnotationRegion::Exonic,
                        )),
                    );
                    summary.observe_dup_fields(dup_info);
                } else {
                    metrics.observe_dup_info(dup_info, None, None);
                    summary.observe_dup_fields(dup_info);
                }
            }
        }

        // ---- The discarded population: valid-barcode reads shed before the matrix ----
        for record in &discarded {
            let library_type = self.lib_types[record.library_id as usize];
            let metrics = metrics_by_lib.entry(library_type).or_default();
            match record.status {
                DiscardedStatus::Gex { umi_valid, mapped } => {
                    metrics.observe_every_read(record.barcode_was_corrected());
                    if umi_valid {
                        metrics.observe_valid_umi();
                    } else {
                        metrics.observe_invalid_umi();
                    }
                    match mapped {
                        MapClass::Mapped {
                            probes,
                            mapq,
                            fallback,
                        } => self.observe_probe_mapping(metrics, probes, mapq, fallback),
                        MapClass::Unmapped => metrics.observe_unmapped_read(),
                    }
                }
                DiscardedStatus::Fb { umi_valid, outcome } => {
                    observe_feature_barcode_metrics(
                        metrics,
                        outcome,
                        FeatureBarcodeReadContext::ValidBarcode {
                            barcode_was_corrected: record.barcode_was_corrected(),
                            umi_valid,
                        },
                    );
                }
            }
            summary_by_lib
                .entry(library_type)
                .or_insert_with(|| BarcodeSummary::new(barcode.to_string(), library_type))
                .observe_read();
        }

        umi_counts.sort();

        // ---- Emit to shardio streams ----
        let bc_umi_info = BcUmiInfo {
            barcode,
            umi_counts,
        };

        // A barcode present only in the discarded stream contributes metrics but no
        // counts; it must not emit an empty row into the count streams, which are
        // defined over the barcodes that reach the matrix.
        if !records.is_empty() {
            for fbc in bc_umi_info.feature_counts() {
                self.counts_bc_sender.send(fbc)?;
            }
            for pbc in bc_umi_info.probe_counts() {
                self.probe_bc_sender.send(pbc)?;
            }
            self.bc_umi_sender.send(bc_umi_info)?;
        }

        // Emit one row per library_type, in a deterministic (sorted) order so
        // the shard contents do not depend on `HashMap` iteration order.
        let mut metrics_rows: Vec<_> = metrics_by_lib.into_iter().collect();
        metrics_rows.sort_unstable_by_key(|&(lt, _)| lt);
        for (library_type, metrics) in metrics_rows {
            self.per_bc_metrics_sender.send(BarcodeMetrics {
                barcode: BarcodeKind::Valid(barcode),
                library_type,
                metrics,
            })?;
        }

        let mut summary_rows: Vec<_> = summary_by_lib.into_iter().collect();
        summary_rows.sort_unstable_by_key(|&(lt, _)| lt);
        self.barcode_summaries
            .extend(summary_rows.into_iter().map(|(_, s)| s));

        Ok(())
    }

    /// Observe one probe-mapped gene expression read.
    ///
    /// A probe alignment's annotation is fully determined by the probes it hit: the
    /// region is always exonic, the read is never antisense, and it is confidently
    /// mapped exactly when its mapq is [`MAPQ_CONF_MAPPED`], in which case both
    /// halves hit one probe and so one genome and one gene.
    fn observe_probe_mapping(
        &self,
        metrics: &mut VisitorMetrics,
        probes: ProbePair,
        mapq: u8,
        fallback: bool,
    ) {
        observe_probe_mapping(
            metrics,
            probes,
            mapq,
            fallback,
            self.sorted_probes,
            self.target_genes.as_ref().as_ref(),
            BarcodeValidity::Valid,
        );
    }

    /// Consume the processor and return the accumulated `BarcodeSummary` rows.
    pub fn into_barcode_summaries(self) -> Vec<BarcodeSummary> {
        self.barcode_summaries
    }
}

// ── Helpers ──────────────────────────────────────────────────────────────────

/// Observe one compact probe-mapping decision through the shared alignment
/// metric callbacks.
///
/// All mapping-status counters include invalid barcodes. [`BarcodeValidity`]
/// controls only the confidently-mapped-and-barcoded numerators.
pub(crate) fn observe_probe_mapping(
    metrics: &mut VisitorMetrics,
    probes: ProbePair,
    mapq: u8,
    fallback: bool,
    sorted_probes: &[&Probe],
    target_genes: Option<&HashSet<Gene>>,
    barcode_validity: BarcodeValidity,
) {
    let probe_at = |idx: u32| sorted_probes[idx as usize];
    metrics.observe_mapped_probes(
        probes.lhs().map(probe_at),
        probes.rhs().map(probe_at),
        target_genes,
        mapq,
        fallback,
    );

    if mapq != MAPQ_CONF_MAPPED {
        return;
    }
    let probe = probe_at(
        probes
            .distinct()
            .exactly_one()
            .ok()
            .expect("a confidently mapped read maps to exactly one probe"),
    );
    let barcode_is_valid = barcode_validity == BarcodeValidity::Valid;
    metrics.observe_conf_mapped_read_genome(barcode_is_valid, &probe.genome);
    metrics.observe_conf_mapped_read_gene(
        barcode_is_valid,
        ConfMappedGene {
            genome: &probe.genome,
            gene: &probe.gene,
            target_genes,
            conf_mapped_region: Some(AnnotationRegion::Exonic),
            is_conf_mapped_unique_txomic: true,
            // Probe alignments carry no transcript alignment to measure.
            insert_size: None,
        },
    );
    metrics.observe_conf_mapped_read_region(
        barcode_is_valid,
        &probe.genome,
        AnnotationRegion::Exonic,
    );
}

/// Whether a read has a whitelist-valid barcode.
#[derive(Copy, Clone, Eq, PartialEq)]
pub(crate) enum BarcodeValidity {
    /// The barcode is whitelist-valid.
    Valid,
    /// The barcode is not whitelist-valid.
    Invalid,
}

/// Barcode and UMI state needed to observe one feature-barcode read.
pub(crate) enum FeatureBarcodeReadContext {
    /// A read whose barcode is not whitelist-valid.
    InvalidBarcode,
    /// A read with a whitelist-valid barcode.
    ValidBarcode {
        /// Whether either barcode segment was corrected.
        barcode_was_corrected: bool,
        /// Whether the UMI is valid.
        umi_valid: bool,
    },
}

/// Observe one feature-barcode read using the shared visitor counters.
pub(crate) fn observe_feature_barcode_metrics(
    metrics: &mut VisitorMetrics,
    outcome: FbOutcome,
    context: FeatureBarcodeReadContext,
) {
    match context {
        FeatureBarcodeReadContext::InvalidBarcode => metrics.observe_every_read(false),
        FeatureBarcodeReadContext::ValidBarcode {
            barcode_was_corrected,
            umi_valid,
        } => {
            metrics.observe_every_read(barcode_was_corrected);
            if umi_valid {
                metrics.observe_valid_umi();
            } else {
                metrics.observe_invalid_umi();
            }
        }
    }
    let extraction = match outcome {
        FbOutcome::NotExtracted => None,
        FbOutcome::ExtractedInvalid | FbOutcome::Ambiguous => Some(FeatureExtraction::Invalid),
        FbOutcome::ConfMapped { .. } => Some(FeatureExtraction::Exact),
        FbOutcome::Corrected { .. } => Some(FeatureExtraction::Corrected),
    };
    metrics.observe_feature_read(extraction);
    metrics.observe_unmapped_read();
}

/// The barcode a record group belongs to: the canonical primary/secondary pair
/// that `BarcodeSortKey` orders both record streams by.
type BarcodeKey = (CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx);

/// One barcode's aligned and metric-only read populations.
struct BarcodeWorkItem {
    /// Canonical barcode shared by both record collections.
    key: BarcodeKey,
    /// Records eligible for molecule counting.
    aligned: Vec<AlignedRead>,
    /// Records retained only for full-population metrics.
    discarded: Vec<DiscardedRead>,
}

/// Collapse a barcode-sorted record stream into one `(barcode, records)` item per
/// barcode. Errors are yielded in stream position, terminating the group in
/// progress at the following item.
fn group_by_barcode<T, E, I>(
    iter: I,
    key_of: impl Fn(&T) -> BarcodeKey,
) -> impl Iterator<Item = std::result::Result<(BarcodeKey, Vec<T>), E>>
where
    I: Iterator<Item = std::result::Result<T, E>>,
{
    let mut iter = iter.peekable();
    std::iter::from_fn(move || {
        let first = match iter.next()? {
            Ok(first) => first,
            Err(e) => return Some(Err(e)),
        };
        let key = key_of(&first);
        let mut group = vec![first];
        while let Some(Ok(next)) = iter.peek() {
            if key_of(next) != key {
                break;
            }
            let Some(Ok(next)) = iter.next() else {
                unreachable!("peeked an Ok item")
            };
            group.push(next);
        }
        Some(Ok((key, group)))
    })
}

/// The barcode of the next group, or `None` at end of stream. A pending error is
/// surfaced here rather than at the peek site, since an error cannot be moved out
/// of a `Peekable` by reference.
fn peek_barcode<T, E, I>(iter: &mut Peekable<I>) -> Result<Option<BarcodeKey>>
where
    E: Into<Error>,
    I: Iterator<Item = std::result::Result<(BarcodeKey, Vec<T>), E>>,
{
    if matches!(iter.peek(), Some(Err(_))) {
        let Some(Err(e)) = iter.next() else {
            unreachable!("peeked an Err item")
        };
        return Err(e.into());
    }
    Ok(match iter.peek() {
        Some(Ok((key, _))) => Some(*key),
        _ => None,
    })
}

/// Convert an `AlignedReadRange` to the `shardio::Range` used by
/// `ShardReader::iter_range`.
fn to_shardio_range(range: &AlignedReadRange) -> Range<(u32, u16)> {
    Range {
        start: range.start_key(),
        end: range.end_key(),
    }
}

/// Build the `lib_types` vector: position `i` holds the `LibraryType` for
/// `library_id == i`. Indexed by `AlignedRead::library_id`.
///
/// Panics if `chunks` is empty.
pub fn build_lib_types_vec(chunks: &[RnaChunk]) -> Vec<LibraryType> {
    if chunks.is_empty() {
        return vec![];
    }
    let max_id = chunks
        .iter()
        .map(|c| c.library_id() as usize)
        .max()
        .unwrap_or(0);
    let mut lib_types = vec![LibraryType::Gex; max_id + 1];
    for chunk in chunks {
        lib_types[chunk.library_id() as usize] = chunk.library_type();
    }
    lib_types
}

/// Resolve the UMI length from the primary chemistry definition.
/// Returns the `length` field of the first UMI read component.
pub fn resolve_umi_len(chemistry: &ChemistryDef) -> u8 {
    chemistry
        .umi
        .iter()
        .exactly_one()
        .expect("expected exactly one UMI length")
        .length as u8
}

/// Seed a `SmallRng` deterministically from the barcode sort key.
/// Ensures reproducible subsampling regardless of which worker thread handles
/// a given barcode group. With `barcode_subsample_rate = 1.0` the RNG output
/// is unused, but deterministic seeding future-proofs the stage.
pub fn deterministic_rng_for_barcode(
    primary_bc_idx: CanonicalPrimaryBcIdx,
    secondary_bc_idx: CanonicalSecondaryBcIdx,
) -> SmallRng {
    let seed = ((primary_bc_idx.canonical_index() as u64) << 16)
        ^ u64::from(secondary_bc_idx.canonical_index());
    SmallRng::seed_from_u64(seed)
}

/// Build a `BTreeMap<(primary_bc_idx, secondary_bc_idx), count>` from the
/// `corrected_barcode_counts` input, summing counts across all libraries
/// (library_id deliberately dropped — not part of the sort key).
///
/// `corrected_barcode_counts` barcodes are canonical (post-correction
/// segment bytes are canonical; see `correct_segments_static`). Each
/// barcode's `BcSeq` is split at the chemistry-defined gel-bead segment
/// length. Gel-bead-only chemistries use the reserved secondary index zero;
/// otherwise each segment is looked up in the canonical spaces.
///
/// Histogram keys are stored as `(u32, u16)` tuples so they can serve
/// directly as `BarcodeSortKey::Key` values in
/// `partition_sort_keys` / `to_shardio_range`.
pub fn sort_key_histogram_from_bc_counts(
    bc_counts: &PerLibrarySortedBarcodeCounts,
    spaces: &CanonicalBarcodeSpacePair,
) -> Result<BTreeMap<(u32, u16), u64>> {
    // Spatial (Visium HD): the counted barcodes carry a structured `SquareBinIndex`,
    // not a concatenated sequence. The sort key is `(col, row)`, matching the
    // `(primary_bc_idx = col, secondary_bc_idx = row)` layout `reconstruct_barcode`
    // assembles — so no sequence splitting.
    if spaces.spatial_size_um.is_some() {
        let mut hist: BTreeMap<(u32, u16), u64> = BTreeMap::new();
        for (_lib_type, iter) in bc_counts.iter_each_lib()? {
            for item in iter {
                let (barcode, count) = item?;
                if !barcode.is_valid() {
                    continue;
                }
                let sbi = barcode.spatial_index();
                *hist.entry((sbi.col as u32, sbi.row as u16)).or_insert(0) += count as u64;
            }
        }
        return Ok(hist);
    }

    // Derive the chemistry-defined gel-bead canonical segment length
    // once. All canonical entries share the same length by construction.
    // Empty space means no valid barcodes are possible; return empty.
    if spaces.primary.is_empty() {
        return Ok(BTreeMap::new());
    }
    let gel_len = spaces
        .canonical_primary_bytes(CanonicalPrimaryBcIdx::valid(0))
        .len();

    let mut hist: BTreeMap<(u32, u16), u64> = BTreeMap::new();
    let iters = bc_counts.iter_each_lib()?;
    for (_lib_type, iter) in iters {
        for item in iter {
            let (barcode, count) = item?;
            if !barcode.is_valid() {
                continue;
            }
            let bytes = barcode.sequence().as_bytes();
            if bytes.len() < gel_len {
                // Malformed — shorter than the gel segment alone. Skip.
                continue;
            }
            let gel_seg = BcSegSeq::from_bytes(&bytes[..gel_len]);
            let indices = if spaces.has_secondary_barcode() {
                let sample_seg = BcSegSeq::from_bytes(&bytes[gel_len..]);
                spaces
                    .lookup_primary(&gel_seg)
                    .zip(spaces.lookup_secondary(&sample_seg))
            } else if bytes.len() == gel_len {
                spaces
                    .lookup_primary(&gel_seg)
                    .map(|gel_idx| (gel_idx, CanonicalSecondaryBcIdx::valid(0)))
            } else {
                None
            };
            if let Some((gel_idx, sample_idx)) = indices {
                *hist
                    .entry((gel_idx.canonical_index(), sample_idx.canonical_index()))
                    .or_insert(0) += count as u64;
            }
        }
    }
    Ok(hist)
}

/// Partition the sort-key histogram into chunks of at most `target_per_chunk`
/// reads, walking the `BTreeMap` in key order.
///
/// Each range uses the first key of the chunk as `start` and the first key of
/// the next chunk as `end` (or `None` for the final chunk), matching
/// `align_and_count.rs:1131`'s sliding-window pattern.
pub fn partition_sort_keys(
    histogram: &BTreeMap<(u32, u16), u64>,
    target_per_chunk: u64,
) -> Vec<AlignedReadRange> {
    if histogram.is_empty() {
        // No reads at all — return a single do-nothing range.
        return vec![AlignedReadRange::from_keys(None, None)];
    }

    let mut ranges = Vec::new();
    let mut chunk_start: Option<(u32, u16)> = None;
    let mut accum: u64 = 0;

    for (&key, &count) in histogram {
        if chunk_start.is_none() {
            chunk_start = Some(key);
        }
        accum += count;
        if accum >= target_per_chunk {
            ranges.push((chunk_start, None)); // end filled below
            chunk_start = None;
            accum = 0;
        }
    }
    // Trailing chunk (if any keys remain after the last boundary).
    if chunk_start.is_some() {
        ranges.push((chunk_start, None));
    }

    // Fill in `end` fields: each chunk's end = next chunk's start.
    let n = ranges.len();
    for i in 0..n.saturating_sub(1) {
        let next_start = ranges[i + 1].0;
        ranges[i].1 = next_start;
    }
    // Open the first range's lower bound so the ranges provably partition the whole
    // key space. The histogram is built from the corrected barcode counts and so
    // covers every aligned read, but the discarded-read stream the chunks also
    // consume is not what the histogram was built from; an open lower bound makes
    // its coverage a property of the partition rather than of that correspondence.
    ranges[0].0 = None;

    ranges
        .into_iter()
        .map(|(start, end)| AlignedReadRange::from_keys(start, end))
        .collect()
}

/// Sum of the `k` largest per-key read counts of `histogram` within `range`.
fn top_counts_in_range(
    histogram: &BTreeMap<(u32, u16), u64>,
    range: &AlignedReadRange,
    k: usize,
) -> u64 {
    use std::ops::Bound::{Excluded, Included, Unbounded};
    let lower = range.start_key().map_or(Unbounded, Included);
    let upper = range.end_key().map_or(Unbounded, Excluded);
    let mut counts: Vec<u64> = histogram.range((lower, upper)).map(|(_, &c)| c).collect();
    if counts.len() > k {
        counts.select_nth_unstable_by(k, |a, b| b.cmp(a));
        counts.truncate(k);
    }
    counts.iter().sum()
}

/// Memory reservation in GiB for a chunk that needs `shard_read_bytes` to read
/// its input shards and whose deepest in-flight barcode groups hold
/// `top_group_reads` reads.
fn chunk_mem_gb(shard_read_bytes: u64, top_group_reads: u64) -> usize {
    const GIB: f64 = (1u64 << 30) as f64;
    let gb = CHUNK_BASE_MEM_GB
        + shard_read_bytes as f64 / GIB
        + top_group_reads as f64 * BYTES_PER_GROUPED_READ / GIB;
    (gb.ceil() as usize).max(MIN_CHUNK_MEM_GB)
}

// ── MartianStage impl ────────────────────────────────────────────────────────

#[make_mro(mem_gb = 4, threads = 1, volatile = strict)]
impl MartianStage for CountUmisByBarcode {
    type StageInputs = CountUmisByBarcodeStageInputs;
    type StageOutputs = CountUmisByBarcodeStageOutputs;
    type ChunkInputs = CountUmisByBarcodeChunkInputs;
    type ChunkOutputs = CountUmisByBarcodeChunkOutputs;

    fn split(
        &self,
        args: CountUmisByBarcodeStageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<CountUmisByBarcodeChunkInputs>> {
        // Build canonical barcode spaces for gel-bead and sample segments, unioned
        // across every library type's whitelist.
        let canonical_spaces =
            super::align_first_process_reads::build_union_canonical_spaces(&args.chemistry_defs)?;

        // Build a sort-key histogram.
        let sort_key_histogram =
            sort_key_histogram_from_bc_counts(&args.corrected_barcode_counts, &canonical_spaces)?;

        // Compute chunk count and target reads per chunk.
        let total: u64 = sort_key_histogram.values().sum();
        let num_chunks = if total == 0 {
            1
        } else {
            ((total / READS_PER_CHUNK as u64) as usize).clamp(1, MAX_ALIGN_CHUNKS_PER_LIB)
        };
        let target_per_chunk = if num_chunks == 0 || total == 0 {
            1
        } else {
            (total as usize).div_ceil(num_chunks) as u64
        };

        // Partition sort keys into chunk ranges.
        let chunks = partition_sort_keys(&sort_key_histogram, target_per_chunk.max(1));

        // Each chunk's memory is driven by reading its input shards and by its
        // deepest barcode groups, both measurable here. The shards are opened
        // as main() opens them: one reader over the aligned and rescued reads
        // and one over the discarded reads.
        let aligned: Vec<_> = args
            .aligned_reads
            .iter()
            .chain(&args.rescued_reads)
            .collect();
        let aligned = ShardReader::<AlignedRead, BarcodeSortKey>::open_set(&aligned)?;
        let discarded: Vec<_> = args
            .afpr_discarded_reads
            .iter()
            .chain(&args.rescue_discarded_reads)
            .collect();
        let discarded = ShardReader::<DiscardedRead, BarcodeSortKey>::open_set(&discarded)?;
        // Items and keys are plain-old-data, so their inline size is their full size.
        let key_bytes = size_of::<(u32, u16)>();

        let mut stage_def = StageDef::new();
        for range in chunks {
            let shard_range = to_shardio_range(&range);
            let shard_read_bytes = aligned
                .memory_estimate(&shard_range)
                .total_bytes(size_of::<AlignedRead>(), key_bytes)
                + discarded
                    .memory_estimate(&shard_range)
                    .total_bytes(size_of::<DiscardedRead>(), key_bytes);
            let top_group_reads =
                top_counts_in_range(&sort_key_histogram, &range, MAX_GROUPS_IN_FLIGHT);
            let mem_gb = chunk_mem_gb(shard_read_bytes as u64, top_group_reads);
            stage_def.add_chunk_with_resource(
                CountUmisByBarcodeChunkInputs { range },
                Resource::new()
                    .mem_gb(mem_gb as isize)
                    .vmem_gb((mem_gb + CHUNK_VMEM_SLACK_GB) as isize)
                    .threads(NUM_THREADS_PER_CHUNK),
            );
        }
        Ok(stage_def.join_resource(Resource::with_mem_gb(4)))
    }

    fn main(
        &self,
        args: CountUmisByBarcodeStageInputs,
        chunk_args: CountUmisByBarcodeChunkInputs,
        rover: MartianRover,
    ) -> Result<CountUmisByBarcodeChunkOutputs> {
        // ---- References ----
        let feature_reference = args.feature_reference_binary.read()?;
        let target_set = args
            .target_set
            .as_ref()
            .ok_or_else(|| anyhow!("align-first requires a probe target_set"))?;
        let ref_path = args
            .reference_info
            .as_ref()
            .and_then(|r| r.get_reference_path());
        let probe_set_reference = ProbeSetReference::from_path(
            target_set, ref_path, /* transcriptome_min_score = */ 30,
        )?;

        // ---- Chunk context ----
        let read_chunks = args.read_chunks.read()?;

        // ---- Per-stage lookups ----
        let chemistry = args.chemistry_defs.primary().clone();
        let chemistry_name = chemistry.name;
        let canonical_spaces =
            super::align_first_process_reads::build_union_canonical_spaces(&args.chemistry_defs)?;

        let lib_types = build_lib_types_vec(&read_chunks);
        let umi_len = resolve_umi_len(&chemistry);

        // ---- Wrap shared state in Arc for multi-thread access ----
        let target_genes = Arc::new(feature_reference.target_genes());
        let feature_reference = Arc::new(feature_reference);
        let probe_set_reference = Arc::new(probe_set_reference);
        let canonical_spaces = Arc::new(canonical_spaces);
        let config_inferred_platforms =
            Arc::new(args.config_inferred_platforms.clone().unwrap_or_default());
        let lib_types = Arc::new(lib_types);
        let read_chunks = Arc::new(read_chunks);

        // Pre-compute sorted probes ONCE per chunk startup.
        // `sorted_probes` borrows from `probe_set_reference` (Arc on the stack).
        // All workers run inside `thread::scope` so the borrow is valid.
        let sorted_probes: Vec<&Probe> = probe_set_reference.sorted_probes();

        // ---- Output shard paths ----
        let counts_bc_order_shard: CountShardFile = rover.make_path("counts_bc_order_shard");
        let bc_umi_info_shard: BcUmiInfoShardFile = rover.make_path("bc_umi_info_shard");
        let probe_bc_shard: CountShardFile = rover.make_path("probe_barcode_counts_shard");
        let per_bc_metrics_shard: BarcodeMetricsShardFile =
            rover.make_path("per_barcode_metrics_shard");

        // ---- Shard writers (created once on main thread) ----
        let mut counts_bc_writer =
            ShardWriter::<FeatureBarcodeCount, BarcodeThenFeatureOrder>::with_compressor(
                &counts_bc_order_shard,
                ALN_BC_SEND_BUFFER_SZ,
                ALN_BC_DISK_CHUNK_SZ,
                ALN_BC_ITEM_BUFFER_SZ,
                Compressor::Lz4,
            )?;
        let mut bc_umi_writer = ShardWriter::<BcUmiInfo, BcUmiInfo>::with_compressor(
            &bc_umi_info_shard,
            /* send_buffer_size = */ 1,
            /* disk_chunk_size = */ 256,
            /* item_buffer_size = */ 2048,
            Compressor::Lz4,
        )?;
        let mut probe_bc_writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
            &probe_bc_shard,
            ALN_BC_SEND_BUFFER_SZ,
            ALN_BC_DISK_CHUNK_SZ,
            ALN_BC_ITEM_BUFFER_SZ,
            Compressor::Lz4,
        )?;
        let mut per_bc_metrics_writer =
            ShardWriter::<BarcodeMetrics, LibFeatThenBarcodeOrder>::with_compressor(
                &per_bc_metrics_shard,
                /* send_buffer_size = */ 1024,
                /* disk_chunk_size = */ 8192,
                /* item_buffer_size = */ 100_000,
                Compressor::Lz4,
            )?;

        // ---- Reader ----
        // AFPR's exact-valid shards and RESCUE_SHUNTED_READS's rescued shards are
        // separate inputs; concatenate them for the reader. `open_set` merge-sorts
        // by `BarcodeSortKey`, so the input order does not affect the output.
        let aligned_reads: Vec<AlignedShardFile> = args
            .aligned_reads
            .iter()
            .chain(&args.rescued_reads)
            .cloned()
            .collect();
        let reader: ShardReader<AlignedRead, BarcodeSortKey> =
            ShardReader::open_set(&aligned_reads)?;
        let range = to_shardio_range(&chunk_args.range);

        // Discarded-read shards (AFPR + RESCUE): the valid-barcode reads that were
        // shed before reaching the matrix. Sorted on the same `BarcodeSortKey` as the
        // aligned reader, so the two streams merge-join below into the full
        // per-barcode read population the metrics are defined over.
        let discarded_shards: Vec<DiscardedShardFile> = args
            .afpr_discarded_reads
            .iter()
            .chain(&args.rescue_discarded_reads)
            .cloned()
            .collect();
        let discarded_reader: ShardReader<DiscardedRead, BarcodeSortKey> =
            ShardReader::open_set(&discarded_shards)?;
        // ---- Scoped-thread worker dispatch ----
        // The work channel capacity is fixed so the number of barcode groups
        // resident at once is bounded by MAX_GROUPS_IN_FLIGHT, which split()
        // uses to size the chunk.
        let n_threads = rover.get_threads().max(1);
        let (tx, rx) = crossbeam_channel::bounded::<BarcodeWorkItem>(WORK_CHANNEL_CAPACITY);

        let barcode_summaries: Vec<BarcodeSummary> = std::thread::scope(|scope| -> Result<_> {
            // Spawn N worker threads.
            let workers: Vec<_> = (0..n_threads)
                .map(|_| {
                    let rx = rx.clone();
                    let processor = CountBarcodeProcessor {
                        feature_reference: feature_reference.clone(),
                        probe_set_reference: probe_set_reference.clone(),
                        sorted_probes: &sorted_probes,
                        canonical_spaces: canonical_spaces.clone(),
                        lib_types: lib_types.clone(),
                        read_chunks: read_chunks.clone(),
                        umi_len,
                        filter_umis: args.filter_umis,
                        min_crispr_reads_per_umi: args.min_crispr_reads_per_umi,
                        chemistry_name,
                        config_inferred_platforms: config_inferred_platforms.clone(),
                        target_genes: target_genes.clone(),
                        counts_bc_sender: counts_bc_writer.get_sender(),
                        bc_umi_sender: bc_umi_writer.get_sender(),
                        probe_bc_sender: probe_bc_writer.get_sender(),
                        per_bc_metrics_sender: per_bc_metrics_writer.get_sender(),
                        barcode_summaries: Vec::new(),
                    };
                    scope.spawn(move || -> Result<Vec<BarcodeSummary>> {
                        let mut p = processor;
                        for item in rx {
                            p.process(item)?;
                        }
                        Ok(p.into_barcode_summaries())
                    })
                })
                .collect();
            // Drop the extra receiver clone held by this thread.
            drop(rx);

            // Reader + grouper (main thread). Both streams are sorted on the same
            // key, so a union merge-join yields every barcode present in either,
            // paired with whichever side(s) it appears on.
            let mut aligned = group_by_barcode(reader.iter_range(&range)?, |r: &AlignedRead| {
                (r.primary_bc_idx, r.secondary_bc_idx)
            })
            .peekable();
            let mut discarded =
                group_by_barcode(discarded_reader.iter_range(&range)?, |r: &DiscardedRead| {
                    (r.primary_bc_idx, r.secondary_bc_idx)
                })
                .peekable();

            loop {
                let item = match (peek_barcode(&mut aligned)?, peek_barcode(&mut discarded)?) {
                    (None, None) => break,
                    (Some(_), None) => {
                        let (key, aligned) = aligned.next().unwrap()?;
                        BarcodeWorkItem {
                            key,
                            aligned,
                            discarded: Vec::new(),
                        }
                    }
                    (None, Some(_)) => {
                        let (key, discarded) = discarded.next().unwrap()?;
                        BarcodeWorkItem {
                            key,
                            aligned: Vec::new(),
                            discarded,
                        }
                    }
                    (Some(a), Some(d)) => match a.cmp(&d) {
                        Ordering::Less => {
                            let (key, aligned) = aligned.next().unwrap()?;
                            BarcodeWorkItem {
                                key,
                                aligned,
                                discarded: Vec::new(),
                            }
                        }
                        Ordering::Greater => {
                            let (key, discarded) = discarded.next().unwrap()?;
                            BarcodeWorkItem {
                                key,
                                aligned: Vec::new(),
                                discarded,
                            }
                        }
                        Ordering::Equal => {
                            let (key, aligned) = aligned.next().unwrap()?;
                            let (_, discarded) = discarded.next().unwrap()?;
                            BarcodeWorkItem {
                                key,
                                aligned,
                                discarded,
                            }
                        }
                    },
                };
                tx.send(item).expect("worker threads dropped receiver");
            }
            drop(tx); // Close channel → workers exit their for-loops.

            // Collect per-worker results.
            let mut all: Vec<BarcodeSummary> = Vec::new();
            for w in workers {
                let mut part = w.join().expect("worker panicked")?;
                all.append(&mut part);
            }
            Ok(all)
        })?;

        // Sort barcode summaries so the join() CSV concat is in barcode order.
        let mut barcode_summaries = barcode_summaries;
        barcode_summaries.sort();

        // ---- Finish writers (all sender clones dropped inside scope) ----
        counts_bc_writer.finish()?;
        bc_umi_writer.finish()?;
        probe_bc_writer.finish()?;
        per_bc_metrics_writer.finish()?;

        // ---- BarcodeSummary per-chunk shard ----
        let barcode_summary_shard: BarcodeSummaryShardFormat =
            rover.make_path("barcode_summary_shard");
        barcode_summary_shard.write(&barcode_summaries)?;

        Ok(CountUmisByBarcodeChunkOutputs {
            counts_bc_order_shard,
            bc_umi_info_shard,
            probe_barcode_counts_shard: probe_bc_shard,
            per_barcode_metrics_shard: per_bc_metrics_shard,
            barcode_summary_shard,
        })
    }

    fn join(
        &self,
        args: CountUmisByBarcodeStageInputs,
        _chunk_defs: Vec<CountUmisByBarcodeChunkInputs>,
        chunk_outs: Vec<CountUmisByBarcodeChunkOutputs>,
        rover: MartianRover,
    ) -> Result<CountUmisByBarcodeStageOutputs> {
        // 1. Concatenate shard paths (merge-sorted downstream by ShardReader::open_set).
        let counts_bc_order: Vec<CountShardFile> = chunk_outs
            .iter()
            .map(|v| v.counts_bc_order_shard.clone())
            .collect();
        let bc_umi_info: Vec<BcUmiInfoShardFile> = chunk_outs
            .iter()
            .map(|v| v.bc_umi_info_shard.clone())
            .collect();
        let probe_barcode_counts: Vec<CountShardFile> = chunk_outs
            .iter()
            .map(|v| v.probe_barcode_counts_shard.clone())
            .collect();
        let mut per_barcode_metrics: Vec<BarcodeMetricsShardFile> = chunk_outs
            .iter()
            .map(|v| v.per_barcode_metrics_shard.clone())
            .collect();
        for (index, metrics) in args.invalid_barcode_metrics.into_iter().enumerate() {
            let linked: BarcodeMetricsShardFile =
                rover.make_path(format!("invalid_barcode_metrics_{index}"));
            hard_link_file(metrics.as_ref(), linked.as_ref())?;
            per_barcode_metrics.push(linked);
        }

        // 2. Merge per-chunk BarcodeSummary bincode shards into the final CSV.
        //    Chunks are non-overlapping in barcode range, so sequential
        //    concatenation preserves sort order.
        let summary_csv_path: CsvFile<BarcodeSummary> = rover.make_path("barcode_summary");
        let mut writer = summary_csv_path.lazy_writer()?;
        for co in &chunk_outs {
            for record in co.barcode_summary_shard.read()? {
                writer.write_item(&record)?;
            }
        }
        writer.finish()?;

        // 3. Write an empty stage-summary JSON. Per-barcode metrics are
        //    aggregated downstream by COLLATE_METRICS from
        //    `per_barcode_metrics` shards; barcode totals come from
        //    ALIGN_FIRST_PROCESS_READS's `barcode_diversity_metrics`.
        //    This stage has no independent metrics to contribute.
        let summary: MetricsFile = rover.make_path("summary");
        summary.write(&serde_json::json!({}))?;

        Ok(CountUmisByBarcodeStageOutputs {
            counts_bc_order,
            bc_umi_info,
            probe_barcode_counts,
            per_barcode_metrics,
            barcode_summary: summary_csv_path,
            summary,
        })
    }
}

// ── Tests ────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align_metrics::DedupScalarSnapshot;
    use barcode::{ReqStrand, WhitelistSource};
    use cr_types::{
        AlignedRead, CanonicalBarcodeSpace, FeatureBarcodeType, FeatureDef, FeatureReference,
        FeatureType, GenomeName, PackedFeatureOrProbeIdx, ProbeSetReference, TargetSetPath,
        encode_umi_2bit,
    };
    use fastq_set::WhichRead;
    use metric::TxHashMap;
    use std::collections::HashMap;
    use std::io::{BufWriter, Write};
    use transcriptome::Gene;
    use umi::UmiSeq;

    // ─── Fixtures ──────────────────────────────────────────────────────────────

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

    fn minimal_probe_set_reference() -> (ProbeSetReference, tempfile::NamedTempFile) {
        let lhs = "AAAAAAAAAAAAAAAAAAAAAAAAA"; // 25 A's
        let rhs = "TTTTTTTTTTTTTTTTTTTTTTTTT"; // 25 T's
        let probe_seq = format!("{lhs}{rhs}");
        let mut f = tempfile::NamedTempFile::with_suffix(".csv").unwrap();
        {
            let mut w = BufWriter::new(&mut f);
            writeln!(w, "#probe_set_file_format=3.0").unwrap();
            writeln!(w, "#panel_name=test").unwrap();
            writeln!(w, "#panel_type=predesigned").unwrap();
            writeln!(w, "#reference_genome=GRCh38").unwrap();
            writeln!(w, "#reference_version=2020-A").unwrap();
            writeln!(w, "gene_id,probe_seq,probe_id,included,region,gene_name").unwrap();
            writeln!(w, "GENE0,{probe_seq},GENE0|Gene0|probe0,TRUE,spliced,Gene0").unwrap();
            writeln!(w, "GENE0,{probe_seq},GENE0|Gene0|probe1,TRUE,spliced,Gene0").unwrap();
        }
        let psr = ProbeSetReference::from_path(&TargetSetPath::from(f.path()), None, 0)
            .expect("minimal PSR construction failed");
        (psr, f)
    }

    /// Build a minimal whitelist pair (gel=16-bp, sample=8-bp) backed by
    /// temp files. Returns `(canonical_spaces, gel_file, sample_file)` — callers
    /// must keep the file handles alive.
    fn minimal_canonical_spaces() -> (
        Arc<CanonicalBarcodeSpacePair>,
        tempfile::NamedTempFile,
        tempfile::NamedTempFile,
    ) {
        let gel_file = tempfile::NamedTempFile::with_suffix(".txt").unwrap();
        let sample_file = tempfile::NamedTempFile::with_suffix(".txt").unwrap();
        {
            let mut w = BufWriter::new(std::fs::File::create(gel_file.path()).unwrap());
            writeln!(w, "AAAAAAAAAAAAAAAA").unwrap(); // 16-bp gel barcode
        }
        {
            let mut w = BufWriter::new(std::fs::File::create(sample_file.path()).unwrap());
            writeln!(w, "ACGTACGT").unwrap(); // 8-bp sample barcode
        }
        let gel_src = WhitelistSource::TxtFile {
            path: gel_file.path().into(),
            strand: ReqStrand::Forward,
        };
        let sample_src = WhitelistSource::TxtFile {
            path: sample_file.path().into(),
            strand: ReqStrand::Forward,
        };
        let canonical_spaces = Arc::new(CanonicalBarcodeSpacePair {
            primary: CanonicalBarcodeSpace::from_sources_union([&gel_src]).unwrap(),
            secondary: Some(CanonicalBarcodeSpace::from_sources_union([&sample_src]).unwrap()),
            spatial_size_um: None,
        });
        (canonical_spaces, gel_file, sample_file)
    }

    // ─── build_lib_types_vec_from_chunks ──────────────────────────────────────

    #[test]
    fn build_lib_types_vec_from_chunks() {
        let chunk0 = make_test_chunk(0, LibraryType::Gex);
        let chunk1 = make_test_chunk(
            1,
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody),
        );
        let chunks = vec![chunk0, chunk1];
        let lib_types = build_lib_types_vec(&chunks);
        assert_eq!(lib_types.len(), 2);
        assert_eq!(lib_types[0], LibraryType::Gex);
        assert_eq!(
            lib_types[1],
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody)
        );
    }

    #[test]
    fn invalid_barcode_probe_observe_excludes_barcoded_numerators() {
        let (psr, _f) = minimal_probe_set_reference();
        let probes = psr.sorted_probes();
        let mapping = ProbePair::new(Some(0), None);

        let mut valid = VisitorMetrics::default();
        valid.observe_every_read(false);
        observe_probe_mapping(
            &mut valid,
            mapping,
            MAPQ_CONF_MAPPED,
            false,
            &probes,
            None,
            BarcodeValidity::Valid,
        );

        let mut invalid = VisitorMetrics::default();
        invalid.observe_every_read(false);
        observe_probe_mapping(
            &mut invalid,
            mapping,
            MAPQ_CONF_MAPPED,
            false,
            &probes,
            None,
            BarcodeValidity::Invalid,
        );

        let valid = valid.flat_counters();
        let invalid = invalid.flat_counters();
        assert_eq!(invalid["total_reads"], 1);
        assert_eq!(invalid["good_umi_with_good_bc_denominator"], 0);
        for (key, valid_count) in &valid {
            let invalid_count = invalid[key];
            if key.ends_with("/conf_mapped_bc") {
                assert_eq!(*valid_count, 1, "{key}");
                assert_eq!(invalid_count, 0, "{key}");
            } else {
                assert_eq!(*valid_count, invalid_count, "{key}");
            }
        }
    }

    #[test]
    fn invalid_barcode_probe_observe_preserves_mapping_status() {
        let (psr, _f) = minimal_probe_set_reference();
        let probes = psr.sorted_probes();
        let mut metrics = VisitorMetrics::default();
        metrics.observe_every_read(false);
        observe_probe_mapping(
            &mut metrics,
            ProbePair::new(Some(0), None),
            cr_types::MAPQ_HALF_MAPPED,
            true,
            &probes,
            None,
            BarcodeValidity::Invalid,
        );

        let counters = metrics.flat_counters();
        let half_mapped: i64 = counters
            .iter()
            .filter(|(key, _)| key.ends_with("/half_mapped"))
            .map(|(_, value)| value)
            .sum();
        let fallback: i64 = counters
            .iter()
            .filter(|(key, _)| key.ends_with("/fallback_rescue"))
            .map(|(_, value)| value)
            .sum();
        assert!(half_mapped > 0);
        assert!(fallback > 0);
        assert!(
            counters
                .iter()
                .filter(|(key, _)| key.ends_with("/conf_mapped"))
                .all(|(_, value)| *value == 0)
        );
    }

    #[test]
    fn feature_barcode_observe_preserves_extraction_and_validity() {
        let mut exact = VisitorMetrics::default();
        observe_feature_barcode_metrics(
            &mut exact,
            FbOutcome::ConfMapped { feature_idx: 7 },
            FeatureBarcodeReadContext::ValidBarcode {
                barcode_was_corrected: true,
                umi_valid: true,
            },
        );
        let exact = exact.flat_counters();
        assert_eq!(exact["total_reads"], 1);
        assert_eq!(exact["unmapped_reads"], 1);
        assert_eq!(exact["barcode_corrected_sequenced_reads"], 1);
        assert_eq!(exact["total_feature_bc_reads"], 1);
        assert_eq!(exact["extracted_feature_bc_reads"], 1);
        assert_eq!(exact["corrected_feature_bc_reads"], 0);
        assert_eq!(exact["invalid_feature_bc_reads"], 0);
        assert_eq!(exact["good_umi_with_good_bc_numerator"], 1);
        assert_eq!(exact["good_umi_with_good_bc_denominator"], 1);

        let mut invalid_barcode = VisitorMetrics::default();
        observe_feature_barcode_metrics(
            &mut invalid_barcode,
            FbOutcome::Corrected { feature_idx: 9 },
            FeatureBarcodeReadContext::InvalidBarcode,
        );
        let invalid_barcode = invalid_barcode.flat_counters();
        assert_eq!(invalid_barcode["corrected_feature_bc_reads"], 1);
        assert_eq!(invalid_barcode["good_umi_with_good_bc_denominator"], 0);

        let mut invalid_feature = VisitorMetrics::default();
        observe_feature_barcode_metrics(
            &mut invalid_feature,
            FbOutcome::ExtractedInvalid,
            FeatureBarcodeReadContext::ValidBarcode {
                barcode_was_corrected: false,
                umi_valid: false,
            },
        );
        let invalid_feature = invalid_feature.flat_counters();
        assert_eq!(invalid_feature["invalid_feature_bc_reads"], 1);
        assert_eq!(invalid_feature["good_umi_with_good_bc_numerator"], 0);
        assert_eq!(invalid_feature["good_umi_with_good_bc_denominator"], 1);
    }

    /// Construct a minimal `RnaChunk` for unit tests.
    fn make_test_chunk(library_id: u16, library_type: LibraryType) -> RnaChunk {
        use cr_types::{ChemistryDef, ChemistryName, FastqMode, SampleDefBuilder};
        use fastq_set::FastqSet;
        use universal_io::UniversalPath;

        let chem = ChemistryDef::named(ChemistryName::ThreePrimeV1);
        let sample_def = SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
            .library_type(library_type)
            .build();
        let fastqs = FastqSet {
            r1: UniversalPath::default(),
            r2: None,
            i1: None,
            i2: None,
            r1_interleaved: false,
        };
        RnaChunk::new(
            &chem,
            &sample_def,
            None,
            library_type,
            fastqs,
            "",
            library_id,
            0,
        )
        .expect("failed to construct minimal RnaChunk")
    }

    // ─── observe_dup_info branch accounting ───────────────────────────────────

    /// Drive `reads` (each `(library_id, feature_or_probe_idx, umi)`) through the real
    /// dedup engine and accumulate the resulting `DupInfo`s into one
    /// `VisitorMetrics` exactly as the align-first pass-2 loop does
    /// (`total_reads` + `observe_dup_info(_, None, None)`).
    fn dedup_metrics(
        reads: &[(u16, u32, &[u8])],
        lib_types: &[LibraryType],
        filter_umis: bool,
        umi_correction: UmiCorrection,
        fr: &FeatureReference,
        sorted_probes: &[&Probe],
    ) -> VisitorMetrics {
        let records: Vec<AlignedRead> = reads
            .iter()
            .map(|&(library_id, feature_or_probe_idx, umi)| AlignedRead {
                primary_bc_idx: CanonicalPrimaryBcIdx::valid(0),
                secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
                library_id,
                feature_or_probe_idx: PackedFeatureOrProbeIdx::new(feature_or_probe_idx),
                umi_packed: encode_umi_2bit(UmiSeq::from_bytes(umi)),
            })
            .collect();
        let wraps: Vec<LocalAlignedRead<'_>> = records
            .iter()
            .enumerate()
            .map(|(i, r)| LocalAlignedRead::wrap(r, i as u32, lib_types, 4, sorted_probes, fr))
            .collect();

        let mut dup_builder = DupBuilder::new();
        for w in &wraps {
            dup_builder.observe(w, fr, None);
        }
        let mut dup_marker = dup_builder.build(filter_umis, umi_correction);
        let mut rng = SmallRng::seed_from_u64(0);

        let mut metrics = VisitorMetrics::default();
        for w in &wraps {
            if let Some(di) = dup_marker.process(w, fr, None, &[], 1.0, &mut rng) {
                metrics.total_reads.increment();
                metrics.observe_dup_info(&di, None, None);
            }
        }
        metrics
    }

    #[test]
    fn observe_dup_info_low_support_is_not_a_dup() {
        // Two feature-barcode reads sharing one UMI across two features tie in
        // the low-support filter, so both are marked low-support. Each must
        // increment `low_support_umi_reads` and must NOT touch `dup_reads` or
        // `candidate_dup_reads` — the accounting bug this restores.
        let fr = minimal_feature_reference();
        let lib_types = vec![LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody)];
        let metrics = dedup_metrics(
            &[(0, 0, b"AAAA"), (0, 1, b"AAAA")],
            &lib_types,
            true,
            UmiCorrection::Disable,
            &fr,
            &[],
        );
        assert_eq!(
            metrics.dedup_scalar_snapshot(),
            DedupScalarSnapshot {
                corrected_umi_reads: 0,
                low_support_umi_reads: 2,
                candidate_dup_reads: 0,
                dup_reads: 0,
            }
        );
    }

    #[test]
    fn observe_dup_info_representative_and_duplicate() {
        // Two GEX reads with the same (UMI, gene): one is the representative
        // (read_count = 2, contributing 2 to usable_reads and 1 UMI), the other
        // is a PCR duplicate (a candidate dup that increments `dup_reads`).
        let (psr, _f) = minimal_probe_set_reference();
        let fr = minimal_feature_reference();
        let sorted_probes = psr.sorted_probes();
        let lib_types = vec![LibraryType::Gex];
        let metrics = dedup_metrics(
            &[(0, 0, b"AAAA"), (0, 0, b"AAAA")],
            &lib_types,
            false,
            UmiCorrection::Disable,
            &fr,
            &sorted_probes,
        );
        assert_eq!(metrics.umi_counts, 1);
        assert_eq!(
            metrics.usable_reads, 2,
            "representative contributes read_count"
        );
        assert_eq!(
            metrics.dedup_scalar_snapshot(),
            DedupScalarSnapshot {
                corrected_umi_reads: 0,
                low_support_umi_reads: 0,
                candidate_dup_reads: 2,
                dup_reads: 1,
            }
        );
    }

    #[test]
    fn observe_dup_info_corrected() {
        // Three GEX reads, gene0: AAAA×2 + AAAT×1. The minority AAAT is
        // Hamming-1 corrected to AAAA, so exactly one read is `is_corrected`.
        let (psr, _f) = minimal_probe_set_reference();
        let fr = minimal_feature_reference();
        let sorted_probes = psr.sorted_probes();
        let lib_types = vec![LibraryType::Gex];
        let metrics = dedup_metrics(
            &[(0, 0, b"AAAA"), (0, 0, b"AAAA"), (0, 0, b"AAAT")],
            &lib_types,
            true,
            UmiCorrection::Enable(UmiNeighborhood::Hamming1),
            &fr,
            &sorted_probes,
        );
        assert_eq!(metrics.dedup_scalar_snapshot().corrected_umi_reads, 1);
    }

    // ─── the per-record barcode-correction flag ───────────────────────────────

    /// The correction flags are masked out of both canonical indices' `Eq`/`Ord`/
    /// `Hash`, so corrected and uncorrected reads of one barcode arrive in the same
    /// group. Each read must therefore be counted from its own flags, in either input
    /// order, and discarded reads must count alongside aligned ones.
    #[test]
    fn barcode_corrected_reads_are_counted_per_record() {
        use tempfile::TempDir;

        for reverse in [false, true] {
            let dir = TempDir::new().unwrap();
            let fr = Arc::new(minimal_feature_reference());
            let (psr, _f) = minimal_probe_set_reference();
            let psr = Arc::new(psr);
            let sorted_probes = psr.sorted_probes();
            let (canonical_spaces, _gel_f, _sample_f) = minimal_canonical_spaces();

            let aligned_read =
                |primary_corrected: bool, secondary_corrected: bool, umi: &[u8]| AlignedRead {
                    primary_bc_idx: CanonicalPrimaryBcIdx::new(0, primary_corrected),
                    secondary_bc_idx: CanonicalSecondaryBcIdx::new(0, secondary_corrected),
                    library_id: 0,
                    feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
                    umi_packed: encode_umi_2bit(UmiSeq::from_bytes(umi)),
                };
            let mut records = vec![
                aligned_read(false, false, b"AAAA"),
                aligned_read(false, true, b"CCCC"),
            ];
            if reverse {
                records.reverse();
            }
            let group_key = (records[0].primary_bc_idx, records[0].secondary_bc_idx);
            // One shed read, also corrected: the metric is defined over the whole
            // per-barcode read population, not just the reads that reach the matrix.
            let discarded = vec![DiscardedRead {
                primary_bc_idx: CanonicalPrimaryBcIdx::new(0, true),
                secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
                library_id: 0,
                status: DiscardedStatus::Gex {
                    umi_valid: true,
                    mapped: MapClass::Unmapped,
                },
            }];

            let per_bc_path: BarcodeMetricsShardFile = dir.path().join("perbcm.bmsf").into();
            let mut per_bc_writer =
                ShardWriter::<BarcodeMetrics, LibFeatThenBarcodeOrder>::with_compressor(
                    &per_bc_path,
                    1024,
                    8192,
                    100_000,
                    Compressor::Lz4,
                )
                .unwrap();
            let counts_path: CountShardFile = dir.path().join("counts.csf").into();
            let mut counts_writer =
                ShardWriter::<FeatureBarcodeCount, BarcodeThenFeatureOrder>::with_compressor(
                    &counts_path,
                    256,
                    8192,
                    1_048_576,
                    Compressor::Lz4,
                )
                .unwrap();
            let bc_umi_path: BcUmiInfoShardFile = dir.path().join("bcumi.bui").into();
            let mut bc_umi_writer = ShardWriter::<BcUmiInfo, BcUmiInfo>::with_compressor(
                &bc_umi_path,
                1,
                256,
                2048,
                Compressor::Lz4,
            )
            .unwrap();
            let probe_bc_path: CountShardFile = dir.path().join("probe.csf").into();
            let mut probe_bc_writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
                &probe_bc_path,
                256,
                8192,
                1_048_576,
                Compressor::Lz4,
            )
            .unwrap();

            let mut processor = CountBarcodeProcessor {
                feature_reference: fr,
                probe_set_reference: Arc::clone(&psr),
                sorted_probes: &sorted_probes,
                canonical_spaces,
                lib_types: Arc::new(vec![LibraryType::Gex]),
                read_chunks: Arc::new(vec![]),
                umi_len: 4,
                filter_umis: false,
                min_crispr_reads_per_umi: 0,
                chemistry_name: ChemistryName::ThreePrimeV1,
                config_inferred_platforms: Arc::new(TxHashMap::default()),
                counts_bc_sender: counts_writer.get_sender(),
                bc_umi_sender: bc_umi_writer.get_sender(),
                probe_bc_sender: probe_bc_writer.get_sender(),
                per_bc_metrics_sender: per_bc_writer.get_sender(),
                target_genes: Arc::new(None),
                barcode_summaries: Vec::new(),
            };
            processor
                .process(BarcodeWorkItem {
                    key: group_key,
                    aligned: records,
                    discarded,
                })
                .unwrap();
            drop(processor);
            per_bc_writer.finish().unwrap();
            counts_writer.finish().unwrap();
            bc_umi_writer.finish().unwrap();
            probe_bc_writer.finish().unwrap();

            let rows: Vec<BarcodeMetrics> =
                ShardReader::<BarcodeMetrics, LibFeatThenBarcodeOrder>::open_set(&[per_bc_path])
                    .unwrap()
                    .iter()
                    .unwrap()
                    .try_collect()
                    .unwrap();
            assert_eq!(rows.len(), 1, "expected one gene expression row");
            assert_eq!(
                rows[0].metrics.total_reads.count(),
                3,
                "reverse={reverse}: every read of the population is counted"
            );
            assert_eq!(
                rows[0].metrics.barcode_corrected_sequenced_reads.count(),
                2,
                "reverse={reverse}: only the two corrected records count"
            );
        }
    }

    // ─── single_barcode_group_emits_expected_records ──────────────────────────

    #[test]
    fn single_barcode_group_emits_expected_records() {
        use tempfile::TempDir;

        let dir = TempDir::new().unwrap();
        let fr = Arc::new(minimal_feature_reference());
        let (psr, _f) = minimal_probe_set_reference();
        let psr = Arc::new(psr);
        let sorted_probes = psr.sorted_probes();

        let (canonical_spaces, _gel_f, _sample_f) = minimal_canonical_spaces();
        let lib_types = Arc::new(vec![LibraryType::Gex]);
        let read_chunks: Arc<Vec<RnaChunk>> = Arc::new(vec![]);
        let umi_len: u8 = 4;
        let filter_umis = false;

        // Three reads sharing the same barcode, feature (probe 0), and UMI.
        // Expected: 1 UmiCount with read_count=3.
        let umi = encode_umi_2bit(UmiSeq::from_bytes(b"AAAA"));
        let records: Vec<AlignedRead> = (0..3)
            .map(|_| AlignedRead {
                primary_bc_idx: CanonicalPrimaryBcIdx::valid(0),
                secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
                library_id: 0,
                feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0), // probe 0 → gene 0
                umi_packed: umi,
            })
            .collect();

        // Build shardio writers backed by temp files.
        let counts_path: CountShardFile = dir.path().join("counts.csf").into();
        let bc_umi_path: BcUmiInfoShardFile = dir.path().join("bcumi.bui").into();
        let probe_bc_path: CountShardFile = dir.path().join("probe.csf").into();
        let per_bc_path: BarcodeMetricsShardFile = dir.path().join("perbcm.bmsf").into();

        let mut counts_writer =
            ShardWriter::<FeatureBarcodeCount, BarcodeThenFeatureOrder>::with_compressor(
                &counts_path,
                256,
                8192,
                1_048_576,
                Compressor::Lz4,
            )
            .unwrap();
        let mut bc_umi_writer = ShardWriter::<BcUmiInfo, BcUmiInfo>::with_compressor(
            &bc_umi_path,
            1,
            256,
            2048,
            Compressor::Lz4,
        )
        .unwrap();
        let mut probe_bc_writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
            &probe_bc_path,
            256,
            8192,
            1_048_576,
            Compressor::Lz4,
        )
        .unwrap();
        let mut per_bc_writer =
            ShardWriter::<BarcodeMetrics, LibFeatThenBarcodeOrder>::with_compressor(
                &per_bc_path,
                1024,
                8192,
                100_000,
                Compressor::Lz4,
            )
            .unwrap();

        let counts_bc_sender = counts_writer.get_sender();
        let bc_umi_sender = bc_umi_writer.get_sender();
        let probe_bc_sender = probe_bc_writer.get_sender();
        let per_bc_metrics_sender = per_bc_writer.get_sender();

        let mut processor = CountBarcodeProcessor {
            feature_reference: fr,
            probe_set_reference: Arc::clone(&psr),
            sorted_probes: &sorted_probes,
            canonical_spaces,
            lib_types,
            read_chunks,
            umi_len,
            filter_umis,
            min_crispr_reads_per_umi: 0,
            chemistry_name: ChemistryName::ThreePrimeV1,
            config_inferred_platforms: Arc::new(TxHashMap::default()),
            counts_bc_sender,
            bc_umi_sender,
            probe_bc_sender,
            per_bc_metrics_sender,
            target_genes: Arc::new(None),
            barcode_summaries: Vec::new(),
        };

        processor
            .process(BarcodeWorkItem {
                key: (
                    CanonicalPrimaryBcIdx::valid(0),
                    CanonicalSecondaryBcIdx::valid(0),
                ),
                aligned: records,
                discarded: Vec::new(),
            })
            .unwrap();
        let summaries = processor.into_barcode_summaries();

        // Explicitly drop all senders before calling finish().
        // The processor is already consumed; its senders are dropped.
        // No extra drop needed.

        counts_writer.finish().unwrap();
        bc_umi_writer.finish().unwrap();
        probe_bc_writer.finish().unwrap();
        per_bc_writer.finish().unwrap();

        // --- Assertions ---
        assert_eq!(summaries.len(), 1, "expected 1 barcode summary");

        let counts: Vec<_> =
            ShardReader::<FeatureBarcodeCount, BarcodeThenFeatureOrder>::open_set(&[counts_path])
                .unwrap()
                .iter()
                .unwrap()
                .try_collect()
                .unwrap();
        assert_eq!(counts.len(), 1, "expected 1 feature-barcode count entry");
        assert_eq!(counts[0].umi_count, 1, "3 reads with same UMI → 1 UMI");
        assert_eq!(counts[0].feature_idx, 0);

        let umi_infos: Vec<_> = ShardReader::<BcUmiInfo, BcUmiInfo>::open_set(&[bc_umi_path])
            .unwrap()
            .iter()
            .unwrap()
            .try_collect()
            .unwrap();
        assert_eq!(umi_infos.len(), 1);
        assert_eq!(umi_infos[0].umi_counts.len(), 1);
        assert_eq!(umi_infos[0].umi_counts[0].read_count, 3);

        // probe_barcode_counts: 1 ProbeBarcodeCount (probe 0 → UMI count 1)
        let probe_counts: Vec<_> = ShardReader::<ProbeBarcodeCount>::open_set(&[probe_bc_path])
            .unwrap()
            .iter()
            .unwrap()
            .try_collect()
            .unwrap();
        assert_eq!(probe_counts.len(), 1);
        assert_eq!(probe_counts[0].umi_count, 1);

        // The emitted per-barcode metrics row: one merged `VisitorMetrics`.
        // 3 reads share one (UMI, gene) → 1 representative (read_count = 3) + 2
        // duplicates, so `usable_reads` is the read_count (3), not the count of
        // representative reads (1), and one of the reads is a PCR duplicate.
        let bc_metrics: Vec<_> =
            ShardReader::<BarcodeMetrics, LibFeatThenBarcodeOrder>::open_set(&[per_bc_path])
                .unwrap()
                .iter()
                .unwrap()
                .try_collect()
                .unwrap();
        assert_eq!(bc_metrics.len(), 1, "one merged metrics row per barcode");
        assert_eq!(bc_metrics[0].library_type, LibraryType::Gex);
        let m = &bc_metrics[0].metrics;
        assert_eq!(m.total_reads.count(), 3, "total_reads wired per read");
        assert_eq!(m.umi_counts, 1);
        assert_eq!(m.usable_reads, 3, "usable_reads = read_count, not 1");
        assert_eq!(
            m.dedup_scalar_snapshot(),
            DedupScalarSnapshot {
                corrected_umi_reads: 0,
                low_support_umi_reads: 0,
                candidate_dup_reads: 3,
                dup_reads: 2,
            }
        );
    }

    // ─── antigen_row_usable_reads_is_read_count ───────────────────────────────

    /// Targeted equivalent of the merged-row Antigen movement: on the emitted
    /// per-barcode metrics row for an Antigen library, `usable_reads` is the
    /// UMI's `read_count`. `COMPUTE_ANTIGEN_VDJ_METRICS` records exactly this
    /// field into `mean_usable_reads_per_cell`, so the `+= 1 → read_count`
    /// change moves that metric by this bounded delta.
    #[test]
    fn antigen_row_usable_reads_is_read_count() {
        use tempfile::TempDir;

        let dir = TempDir::new().unwrap();
        let fr = Arc::new(minimal_feature_reference());
        let (psr, _f) = minimal_probe_set_reference();
        let psr = Arc::new(psr);
        let sorted_probes = psr.sorted_probes();

        let (canonical_spaces, _gel_f, _sample_f) = minimal_canonical_spaces();
        let lib_types = Arc::new(vec![LibraryType::FeatureBarcodes(
            FeatureBarcodeType::Antigen,
        )]);
        let read_chunks: Arc<Vec<RnaChunk>> = Arc::new(vec![]);

        // Three Antigen reads sharing barcode, feature, and UMI → 1 UMI, read_count = 3.
        let umi = encode_umi_2bit(UmiSeq::from_bytes(b"AAAA"));
        let records: Vec<AlignedRead> = (0..3)
            .map(|_| AlignedRead {
                primary_bc_idx: CanonicalPrimaryBcIdx::valid(0),
                secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
                library_id: 0,
                feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
                umi_packed: umi,
            })
            .collect();

        let per_bc_path: BarcodeMetricsShardFile = dir.path().join("perbcm.bmsf").into();
        let mut per_bc_writer =
            ShardWriter::<BarcodeMetrics, LibFeatThenBarcodeOrder>::with_compressor(
                &per_bc_path,
                1024,
                8192,
                100_000,
                Compressor::Lz4,
            )
            .unwrap();
        // The other three streams are written but not inspected here.
        let counts_path: CountShardFile = dir.path().join("counts.csf").into();
        let bc_umi_path: BcUmiInfoShardFile = dir.path().join("bcumi.bui").into();
        let probe_bc_path: CountShardFile = dir.path().join("probe.csf").into();
        let mut counts_writer =
            ShardWriter::<FeatureBarcodeCount, BarcodeThenFeatureOrder>::with_compressor(
                &counts_path,
                256,
                8192,
                1_048_576,
                Compressor::Lz4,
            )
            .unwrap();
        let mut bc_umi_writer = ShardWriter::<BcUmiInfo, BcUmiInfo>::with_compressor(
            &bc_umi_path,
            1,
            256,
            2048,
            Compressor::Lz4,
        )
        .unwrap();
        let mut probe_bc_writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
            &probe_bc_path,
            256,
            8192,
            1_048_576,
            Compressor::Lz4,
        )
        .unwrap();

        let mut processor = CountBarcodeProcessor {
            feature_reference: fr,
            probe_set_reference: Arc::clone(&psr),
            sorted_probes: &sorted_probes,
            canonical_spaces,
            lib_types,
            read_chunks,
            umi_len: 4,
            filter_umis: false,
            min_crispr_reads_per_umi: 0,
            chemistry_name: ChemistryName::ThreePrimeV1,
            config_inferred_platforms: Arc::new(TxHashMap::default()),
            counts_bc_sender: counts_writer.get_sender(),
            bc_umi_sender: bc_umi_writer.get_sender(),
            probe_bc_sender: probe_bc_writer.get_sender(),
            per_bc_metrics_sender: per_bc_writer.get_sender(),
            target_genes: Arc::new(None),
            barcode_summaries: Vec::new(),
        };
        processor
            .process(BarcodeWorkItem {
                key: (
                    CanonicalPrimaryBcIdx::valid(0),
                    CanonicalSecondaryBcIdx::valid(0),
                ),
                aligned: records,
                discarded: Vec::new(),
            })
            .unwrap();
        drop(processor);
        counts_writer.finish().unwrap();
        bc_umi_writer.finish().unwrap();
        probe_bc_writer.finish().unwrap();
        per_bc_writer.finish().unwrap();

        let bc_metrics: Vec<_> =
            ShardReader::<BarcodeMetrics, LibFeatThenBarcodeOrder>::open_set(&[per_bc_path])
                .unwrap()
                .iter()
                .unwrap()
                .try_collect()
                .unwrap();
        assert_eq!(bc_metrics.len(), 1);
        assert!(
            bc_metrics[0]
                .library_type
                .is_fb_type(FeatureBarcodeType::Antigen),
            "row labeled Antigen"
        );
        assert_eq!(
            bc_metrics[0].metrics.usable_reads, 3,
            "Antigen usable_reads = read_count (feeds mean_usable_reads_per_cell)"
        );
    }

    // ─── empty_aligned_shard_fails_cleanly ────────────────────────────────────

    #[test]
    fn empty_aligned_shard_fails_cleanly() {
        use tempfile::TempDir;

        let dir = TempDir::new().unwrap();
        let fr = Arc::new(minimal_feature_reference());
        let (psr, _f) = minimal_probe_set_reference();
        let psr = Arc::new(psr);
        let sorted_probes = psr.sorted_probes();

        let (canonical_spaces, _gel_f, _sample_f) = minimal_canonical_spaces();

        let counts_path: CountShardFile = dir.path().join("counts.csf").into();
        let bc_umi_path: BcUmiInfoShardFile = dir.path().join("bcumi.bui").into();
        let probe_bc_path: CountShardFile = dir.path().join("probe.csf").into();
        let per_bc_path: BarcodeMetricsShardFile = dir.path().join("perbcm.bmsf").into();

        let mut counts_writer =
            ShardWriter::<FeatureBarcodeCount, BarcodeThenFeatureOrder>::with_compressor(
                &counts_path,
                256,
                8192,
                1_048_576,
                Compressor::Lz4,
            )
            .unwrap();
        let mut bc_umi_writer = ShardWriter::<BcUmiInfo, BcUmiInfo>::with_compressor(
            &bc_umi_path,
            1,
            256,
            2048,
            Compressor::Lz4,
        )
        .unwrap();
        let mut probe_bc_writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
            &probe_bc_path,
            256,
            8192,
            1_048_576,
            Compressor::Lz4,
        )
        .unwrap();
        let mut per_bc_writer =
            ShardWriter::<BarcodeMetrics, LibFeatThenBarcodeOrder>::with_compressor(
                &per_bc_path,
                1024,
                8192,
                100_000,
                Compressor::Lz4,
            )
            .unwrap();

        let mut processor = CountBarcodeProcessor {
            feature_reference: fr,
            probe_set_reference: Arc::clone(&psr),
            sorted_probes: &sorted_probes,
            canonical_spaces,
            lib_types: Arc::new(vec![LibraryType::Gex]),
            read_chunks: Arc::new(vec![]),
            umi_len: 4,
            filter_umis: false,
            min_crispr_reads_per_umi: 0,
            chemistry_name: ChemistryName::ThreePrimeV1,
            config_inferred_platforms: Arc::new(TxHashMap::default()),
            counts_bc_sender: counts_writer.get_sender(),
            bc_umi_sender: bc_umi_writer.get_sender(),
            probe_bc_sender: probe_bc_writer.get_sender(),
            per_bc_metrics_sender: per_bc_writer.get_sender(),
            target_genes: Arc::new(None),
            barcode_summaries: Vec::new(),
        };

        // Processing an empty group should be a no-op.
        processor
            .process(BarcodeWorkItem {
                key: (
                    CanonicalPrimaryBcIdx::valid(0),
                    CanonicalSecondaryBcIdx::valid(0),
                ),
                aligned: Vec::new(),
                discarded: Vec::new(),
            })
            .unwrap();
        let summaries = processor.into_barcode_summaries();
        assert!(summaries.is_empty(), "no summaries from empty group");

        counts_writer.finish().unwrap();
        bc_umi_writer.finish().unwrap();
        probe_bc_writer.finish().unwrap();
        per_bc_writer.finish().unwrap();
    }

    // ─── partition_sort_keys logic ────────────────────────────────────────────

    #[test]
    fn partition_sort_keys_empty_returns_single_range() {
        let hist = BTreeMap::new();
        let ranges = partition_sort_keys(&hist, 100);
        assert_eq!(ranges.len(), 1);
        assert!(ranges[0].start_key().is_none());
        assert!(ranges[0].end_key().is_none());
    }

    #[test]
    fn partition_sort_keys_splits_at_target() {
        let mut hist = BTreeMap::new();
        hist.insert((0u32, 0u16), 50u64);
        hist.insert((0, 1), 50);
        hist.insert((1, 0), 50);
        // target = 100 → first chunk hits 100 after (0,0)+(0,1), second chunk has (1,0)
        let ranges = partition_sort_keys(&hist, 100);
        assert_eq!(ranges.len(), 2, "expected two chunks");
        // The first range's lower bound is open so the partition provably covers
        // every key, including any below the histogram's minimum.
        assert_eq!(ranges[0].start_key(), None);
        assert_eq!(ranges[0].end_key(), Some((1, 0)));
        assert_eq!(ranges[1].start_key(), Some((1, 0)));
        assert!(ranges[1].end_key().is_none());
    }

    // ─── chunk resource sizing ────────────────────────────────────────────────

    #[test]
    fn top_counts_in_range_respects_bounds_and_k() {
        let mut hist = BTreeMap::new();
        hist.insert((0u32, 0u16), 900u64);
        hist.insert((1, 0), 10);
        hist.insert((1, 1), 30);
        hist.insert((2, 0), 20);
        hist.insert((3, 0), 800);
        // [(1,0), (3,0)) excludes both deep keys outside the range.
        let range = AlignedReadRange::from_keys(Some((1, 0)), Some((3, 0)));
        assert_eq!(top_counts_in_range(&hist, &range, 2), 50);
        assert_eq!(top_counts_in_range(&hist, &range, 10), 60);
        assert_eq!(top_counts_in_range(&hist, &range, 0), 0);
        // Open bounds cover the whole histogram; adjacent deep keys both count.
        let all = AlignedReadRange::from_keys(None, None);
        assert_eq!(top_counts_in_range(&hist, &all, 2), 1700);
        // A range with no keys contributes nothing.
        let empty = AlignedReadRange::from_keys(Some((5, 0)), None);
        assert_eq!(top_counts_in_range(&hist, &empty, 6), 0);
    }

    #[test]
    fn chunk_mem_gb_floor_and_monotone() {
        const GIB: u64 = 1 << 30;
        assert_eq!(chunk_mem_gb(0, 0), MIN_CHUNK_MEM_GB);
        let reads_per_gib = GIB / BYTES_PER_GROUPED_READ as u64;
        // 1 base + 4 shard reading + 6 reads -> 11.
        assert_eq!(chunk_mem_gb(4 * GIB, 6 * reads_per_gib), 11);
        assert!(
            chunk_mem_gb(5 * GIB, 6 * reads_per_gib) > chunk_mem_gb(4 * GIB, 6 * reads_per_gib)
        );
        assert!(
            chunk_mem_gb(4 * GIB, 7 * reads_per_gib) > chunk_mem_gb(4 * GIB, 6 * reads_per_gib)
        );
        // Fractional GiB round up.
        assert_eq!(chunk_mem_gb(9 * GIB + 1, 0), 11);
    }

    // ─── sort_key_histogram_from_bc_counts on real Flex-sized barcodes ────────
    //
    // Regression test for the brute-force-split panic where `BcSegSeq::from_bytes`
    // was handed >22 bytes and hit the `ByteArray::push_unchecked` capacity
    // assertion. With a 24-byte (16bp gel + 8bp sample) Flex Barcode the old
    // code panicked at the very first split=1 iteration (23-byte tail).
    /// Build a `CanonicalBarcodeSpacePair` from a pair of whitelist file
    /// line sets. Each pair of files is kept alive by the returned
    /// `NamedTempFile` handles.
    fn canonical_spaces_pair_from_lines(
        gel_lines: &[&str],
        sample_lines: &[&str],
        gel_is_translation: bool,
        sample_is_translation: bool,
    ) -> (
        CanonicalBarcodeSpacePair,
        tempfile::NamedTempFile,
        tempfile::NamedTempFile,
    ) {
        use barcode::WhitelistSource;
        let write = |lines: &[&str]| {
            let f = tempfile::NamedTempFile::new().unwrap();
            let mut w = BufWriter::new(std::fs::File::create(f.path()).unwrap());
            for line in lines {
                writeln!(w, "{line}").unwrap();
            }
            drop(w);
            f
        };
        let gel_f = write(gel_lines);
        let sample_f = write(sample_lines);
        let gel_src = if gel_is_translation {
            WhitelistSource::DynamicTranslation {
                path: gel_f.path().into(),
            }
        } else {
            WhitelistSource::TxtFile {
                path: gel_f.path().into(),
                strand: ReqStrand::Forward,
            }
        };
        let sample_src = if sample_is_translation {
            WhitelistSource::DynamicTranslation {
                path: sample_f.path().into(),
            }
        } else {
            WhitelistSource::TxtFile {
                path: sample_f.path().into(),
                strand: ReqStrand::Forward,
            }
        };
        (
            CanonicalBarcodeSpacePair {
                primary: CanonicalBarcodeSpace::from_sources_union([&gel_src]).unwrap(),
                secondary: Some(CanonicalBarcodeSpace::from_sources_union([&sample_src]).unwrap()),
                spatial_size_um: None,
            },
            gel_f,
            sample_f,
        )
    }

    #[test]
    fn sort_key_histogram_splits_flex_barcode() {
        use barcode::BcSeq;
        use cr_types::PerLibrarySortedBarcodeCounts;
        use metric::{Histogram, OrderedHistogram};
        use tempfile::TempDir;

        // 16-bp gel (Plain) + 8-bp sample (Plain).
        let (spaces, _g, _s) = canonical_spaces_pair_from_lines(
            &["AAAACCCCGGGGTTTT", "CCCCGGGGTTTTAAAA"],
            &["AAAAAAAA", "TTTTTTTT"],
            false,
            false,
        );

        // Build one valid 24-byte Barcode (gel=1, sample=1) with count=5
        // and stash it in a `PerLibrarySortedBarcodeCounts`.
        let dir = TempDir::new().unwrap();
        let bc =
            barcode::Barcode::with_seq(1, BcSeq::from_bytes(b"CCCCGGGGTTTTAAAATTTTTTTT"), true);
        let mut hist = OrderedHistogram::<barcode::Barcode>::default();
        hist.observe_by(&bc, 5i64);
        let mut by_lib: TxHashMap<LibraryType, OrderedHistogram<barcode::Barcode>> =
            TxHashMap::default();
        by_lib.insert(LibraryType::Gex, hist);
        let make_path = |lt: LibraryType| dir.path().join(format!("bc_counts_{lt}.sbc.bincode"));
        let bc_counts =
            PerLibrarySortedBarcodeCounts::write_histograms(&by_lib, make_path).unwrap();

        // Exercise the fixed path. On the pre-split() brute-force code
        // this panics inside BcSegSeq::from_bytes at split=1 (23-byte tail
        // exceeds the 22-byte MAX_BARCODE_SEGMENT_LENGTH).
        let result = sort_key_histogram_from_bc_counts(&bc_counts, &spaces).unwrap();
        assert_eq!(result.len(), 1);
        assert_eq!(result.get(&(1u32, 1u16)).copied(), Some(5u64));

        // A barcode whose sequence is shorter than gel_len is silently skipped.
        let bc_short = barcode::Barcode::with_seq(1, BcSeq::from_bytes(b"AAAA"), true);
        let mut hist_short = OrderedHistogram::<barcode::Barcode>::default();
        hist_short.observe_by(&bc_short, 1i64);
        let mut by_lib_short: TxHashMap<LibraryType, OrderedHistogram<barcode::Barcode>> =
            TxHashMap::default();
        by_lib_short.insert(LibraryType::Gex, hist_short);
        let make_path_short =
            |lt: LibraryType| dir.path().join(format!("bc_counts_short_{lt}.sbc.bincode"));
        let bc_counts_short =
            PerLibrarySortedBarcodeCounts::write_histograms(&by_lib_short, make_path_short)
                .unwrap();
        let result_short = sort_key_histogram_from_bc_counts(&bc_counts_short, &spaces).unwrap();
        assert!(result_short.is_empty());
    }

    /// Regression for the silent UMI-inflation bug: a Trans sample
    /// whitelist with multiple raw variants per canonical must produce
    /// a single histogram key per canonical, not one per variant.
    #[test]
    fn sort_key_histogram_collapses_trans_variants() {
        use barcode::BcSeq;
        use cr_types::PerLibrarySortedBarcodeCounts;
        use metric::{Histogram, OrderedHistogram};
        use tempfile::TempDir;

        // Plain 16-bp gel; Trans 8-bp sample with two canonicals, each
        // having two raw variants. Post-correction (upstream), the
        // barcode bytes are canonical.
        let (spaces, _g, _s) = canonical_spaces_pair_from_lines(
            &["AAAACCCCGGGGTTTT"],
            &[
                "AAAAAAAA\tAAAAAAAA\tSBC0",
                "CACACACA\tAAAAAAAA\tSBC0",
                "TTTTTTTT\tTTTTTTTT\tSBC1",
                "GTGTGTGT\tTTTTTTTT\tSBC1",
            ],
            false,
            true,
        );

        let dir = TempDir::new().unwrap();
        // Two Barcodes, both bearing canonical sample AAAAAAAA but
        // originally from distinct raw variants (upstream correction
        // already translated them). With the canonical-space lookup,
        // both should collapse to one histogram key.
        let bc1 =
            barcode::Barcode::with_seq(1, BcSeq::from_bytes(b"AAAACCCCGGGGTTTTAAAAAAAA"), true);
        let bc2 =
            barcode::Barcode::with_seq(1, BcSeq::from_bytes(b"AAAACCCCGGGGTTTTAAAAAAAA"), true);

        let mut hist = OrderedHistogram::<barcode::Barcode>::default();
        hist.observe_by(&bc1, 3i64);
        hist.observe_by(&bc2, 2i64);
        let mut by_lib: TxHashMap<LibraryType, OrderedHistogram<barcode::Barcode>> =
            TxHashMap::default();
        by_lib.insert(LibraryType::Gex, hist);
        let bc_counts = PerLibrarySortedBarcodeCounts::write_histograms(&by_lib, |lt| {
            dir.path().join(format!("bc_counts_{lt}.sbc.bincode"))
        })
        .unwrap();

        let result = sort_key_histogram_from_bc_counts(&bc_counts, &spaces).unwrap();
        assert_eq!(
            result.len(),
            1,
            "two reads for the same canonical must collapse to one histogram key"
        );
        let &count = result.values().next().unwrap();
        assert_eq!(count, 5);
    }

    // ─── build_lib_types_vec edge cases ───────────────────────────────────────

    #[test]
    fn build_lib_types_vec_single_chunk() {
        let chunk = make_test_chunk(0, LibraryType::Gex);
        let lib_types = build_lib_types_vec(&[chunk]);
        assert_eq!(lib_types.len(), 1);
        assert_eq!(lib_types[0], LibraryType::Gex);
    }

    // ─── multi_library_barcode_group ─────────────────────────────────────────

    #[test]
    fn multi_library_barcode_group() {
        use tempfile::TempDir;

        let dir = TempDir::new().unwrap();
        let fr = Arc::new(minimal_feature_reference());
        let (psr, _f) = minimal_probe_set_reference();
        let psr = Arc::new(psr);
        let sorted_probes = psr.sorted_probes();

        let (canonical_spaces, _gel_f, _sample_f) = minimal_canonical_spaces();

        // Two library types: library_id=0 → GEX, library_id=1 → Antibody.
        let lib_types = Arc::new(vec![
            LibraryType::Gex,
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody),
        ]);
        let read_chunks: Arc<Vec<RnaChunk>> = Arc::new(vec![]);

        // Two reads: one GEX (probe 0 → gene 0), one Antibody (feature 0).
        let umi_gex = encode_umi_2bit(UmiSeq::from_bytes(b"AAAA"));
        let umi_ab = encode_umi_2bit(UmiSeq::from_bytes(b"CCCC"));
        let records = vec![
            AlignedRead {
                primary_bc_idx: CanonicalPrimaryBcIdx::valid(0),
                secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
                library_id: 0, // GEX
                feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
                umi_packed: umi_gex,
            },
            AlignedRead {
                primary_bc_idx: CanonicalPrimaryBcIdx::valid(0),
                secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
                library_id: 1, // Antibody
                feature_or_probe_idx: PackedFeatureOrProbeIdx::new(0),
                umi_packed: umi_ab,
            },
        ];

        let counts_path: CountShardFile = dir.path().join("counts.csf").into();
        let bc_umi_path: BcUmiInfoShardFile = dir.path().join("bcumi.bui").into();
        let probe_bc_path: CountShardFile = dir.path().join("probe.csf").into();
        let per_bc_path: BarcodeMetricsShardFile = dir.path().join("perbcm.bmsf").into();

        let mut counts_writer =
            ShardWriter::<FeatureBarcodeCount, BarcodeThenFeatureOrder>::with_compressor(
                &counts_path,
                256,
                8192,
                1_048_576,
                Compressor::Lz4,
            )
            .unwrap();
        let mut bc_umi_writer = ShardWriter::<BcUmiInfo, BcUmiInfo>::with_compressor(
            &bc_umi_path,
            1,
            256,
            2048,
            Compressor::Lz4,
        )
        .unwrap();
        let mut probe_bc_writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
            &probe_bc_path,
            256,
            8192,
            1_048_576,
            Compressor::Lz4,
        )
        .unwrap();
        let mut per_bc_writer =
            ShardWriter::<BarcodeMetrics, LibFeatThenBarcodeOrder>::with_compressor(
                &per_bc_path,
                1024,
                8192,
                100_000,
                Compressor::Lz4,
            )
            .unwrap();

        let mut processor = CountBarcodeProcessor {
            feature_reference: fr,
            probe_set_reference: Arc::clone(&psr),
            sorted_probes: &sorted_probes,
            canonical_spaces,
            lib_types,
            read_chunks,
            umi_len: 4,
            filter_umis: false,
            min_crispr_reads_per_umi: 0,
            chemistry_name: ChemistryName::ThreePrimeV1,
            config_inferred_platforms: Arc::new(TxHashMap::default()),
            counts_bc_sender: counts_writer.get_sender(),
            bc_umi_sender: bc_umi_writer.get_sender(),
            probe_bc_sender: probe_bc_writer.get_sender(),
            per_bc_metrics_sender: per_bc_writer.get_sender(),
            target_genes: Arc::new(None),
            barcode_summaries: Vec::new(),
        };

        processor
            .process(BarcodeWorkItem {
                key: (
                    CanonicalPrimaryBcIdx::valid(0),
                    CanonicalSecondaryBcIdx::valid(0),
                ),
                aligned: records,
                discarded: Vec::new(),
            })
            .unwrap();
        let summaries = processor.into_barcode_summaries();

        counts_writer.finish().unwrap();
        bc_umi_writer.finish().unwrap();
        probe_bc_writer.finish().unwrap();
        per_bc_writer.finish().unwrap();

        // One summary per library_type present in the group.
        assert_eq!(summaries.len(), 2);
        assert_eq!(summaries[0].library_type(), LibraryType::Gex);
        assert_eq!(
            summaries[1].library_type(),
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody)
        );
        for s in &summaries {
            assert_eq!(s.reads(), 1, "each library sees only its own read");
        }

        // One metrics row per library_type, each counting only its own reads.
        let bc_metrics: Vec<_> =
            ShardReader::<BarcodeMetrics, LibFeatThenBarcodeOrder>::open_set(&[per_bc_path])
                .unwrap()
                .iter()
                .unwrap()
                .try_collect()
                .unwrap();
        assert_eq!(bc_metrics.len(), 2, "one metrics row per library_type");
        let lib_types_seen: Vec<_> = bc_metrics.iter().map(|m| m.library_type).collect();
        assert!(lib_types_seen.contains(&LibraryType::Gex));
        assert!(
            lib_types_seen.contains(&LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody))
        );
        for m in &bc_metrics {
            assert_eq!(
                m.metrics.total_reads.count(),
                1,
                "no cross-library read leak"
            );
            assert_eq!(m.metrics.umi_counts, 1);
        }

        // BcUmiInfo should have 2 UmiCounts (one per library × feature).
        let umi_infos: Vec<_> = ShardReader::<BcUmiInfo, BcUmiInfo>::open_set(&[bc_umi_path])
            .unwrap()
            .iter()
            .unwrap()
            .try_collect()
            .unwrap();
        assert_eq!(umi_infos.len(), 1);
        // 2 UMIs: one GEX, one Antibody (different library_ids → different UmiCounts
        // even if feature_or_probe_idx overlaps).
        assert_eq!(
            umi_infos[0].umi_counts.len(),
            2,
            "expected 2 UMI counts (one per library)"
        );
    }
}
