//! Martian stage RESCUE_SHUNTED_READS
//!
//! Second half of the align-first barcode-correction split, and the unified
//! feature-resolution pass. `ALIGN_FIRST_PROCESS_READS` emits an `AlignedRead`
//! directly only when BOTH the barcode is exact-valid and the feature is exactly
//! resolved (GEX, or a feature barcode with a single exact whitelist hit). Every
//! other read is shunted here as a [`ShuntedRead`], tagged with two orthogonal
//! bits of deferred state:
//!
//! - `resolved_barcode`: `Some((gel, sample))` when the barcode was already
//!   exact-valid and counted in `ALIGN_FIRST_PROCESS_READS` (only the feature is
//!   deferred); `None` when the barcode itself is unresolved and still needs
//!   count-based correction here (the align-first analogue of `MAKE_SHARD`'s
//!   `invalid_shard`: count-contested, no-candidate, indel, or
//!   variable-probe-offset barcodes).
//! - `feature`: [`FeatureResolution::Resolved`] when the feature idx is already
//!   known (correction-independent), or [`FeatureResolution::Pending`] carrying
//!   the count-free whitelist-hit candidates when a non-exact feature barcode must
//!   be decided against the abundance-weighted `feature_dist` prior.
//!
//! This stage applies both corrections in one pass — count-based barcode
//! correction on the deferred candidate sets (`decide_shunted_barcode`, calling
//! the same `decide` kernels the inline path uses) for `resolved_barcode == None`,
//! and `feature_dist`-weighted feature decision
//! (`FeatureExtractor::decide_candidates_feature` with the prior built from the
//! global exact `feature_counts`) for a `Pending` feature — and emits an
//! `AlignedRead` only for reads that are fully resolved
//! with a valid UMI. A read whose barcode was already valid is neither
//! re-corrected, re-counted, nor re-metricked here; only its feature and UMI gate
//! are resolved. This mirrors sort-first, where `MAKE_SHARD` counts the barcode
//! and `ALIGN_AND_COUNT` corrects the feature against `feature_dist` on the
//! combined stream.
//!
//! Two histograms are threaded, matching sort-first's single-pass model:
//! - The **pre-correction exact-valid** per-segment histogram (`barcode_segment_counts`)
//!   is the frozen prior the count-based corrector uses for the ambiguous minority. It
//!   contains only exact-valid counts (not the first pass's unique corrections), so the
//!   ambiguous tiebreak matches sort-first, which fixes the prior at exact-valid counts and
//!   corrects everything against it in one `BARCODE_CORRECTION` pass.
//! - The **all-match** barcode histogram (`corrected_barcode_counts`) is exact-valid +
//!   first-pass unique-corrected + rescued; it is the barcode universe consumed downstream.
//!
//! Alignment is resolved upstream, not here: it reads `r1_range`, which
//! `correct_barcode_in_read` never rewrites (only `bc_range`), so aligning before
//! correction in AFPR yields the identical result while letting the shunt record drop the
//! alignment-only read bytes. A corrected-valid barcode is added to the matrix barcode
//! universe whether or not the read confidently maps or has a valid UMI — those become
//! zero-count barcodes in the matrix, exactly as in sort-first.

use crate::BamFile;
use crate::align_metrics::{BarcodeKind, BarcodeMetrics, LibFeatThenBarcodeOrder, VisitorMetrics};
use crate::barcode_correction_metrics::{
    BarcodeCorrectionMetrics, BarcodeCorrectionMetricsFormat, build_correction_summary,
};
use crate::stages::align_first_process_reads::{
    AlignedShardFile, BAM_WRITER_THREADS, DiscardedShardFile, ShuntedReadStream,
    build_union_canonical_spaces,
};
use crate::stages::barcode_correction::{
    decide_joint_bc1_bc2, decide_offsets, finalize_probe_segment,
};
use crate::stages::count_umis_by_barcode::{
    BarcodeValidity, FeatureBarcodeReadContext, observe_feature_barcode_metrics,
    observe_probe_mapping,
};
use crate::stages::make_correction_map::CorrectionMapFormat;
use crate::types::BarcodeMetricsShardFile;
use anyhow::{Result, bail};
use barcode::{
    Barcode, BarcodeConstruct, BarcodeCorrector, BarcodeSegment, BarcodeSegmentState,
    CorrectSubNotIndel, Posterior, SegmentedBarcode,
};
use barcode_extensions::select_barcode_corrector;
use cr_bam::{ALN_BC_DISK_CHUNK_SZ, ALN_BC_ITEM_BUFFER_SZ, ALN_BC_SEND_BUFFER_SZ};
use cr_types::{
    AlignedRead, AlignerParam, AlignmentScore, BarcodeSortKey, BcSegmentCountFormat,
    CanonicalBarcodeSpacePair, CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx, ChemistryDefs,
    DecidedMapping, DiscardedRead, DiscardedStatus, FbOutcome, FeatureCountFormat,
    FeatureExtractor, FeatureReference, FeatureReferenceFormat, FeatureResolution, LibraryType,
    MapClass, MappedProbe, MappedProbeHalf, MetricsFile, PackedFeatureOrProbeIdx,
    PerLibrarySortedBarcodeCounts, Probe, ProbeOffsetCandidates, ProbePair, ProbeResolution,
    ProbeSetReference, ProbeShunt, ReferenceInfo, Resolution, RnaChunk, RnaRead, SegmentCandidates,
    SegmentResolution, ShuntedBarcode, ShuntedRead, TargetSetPath, compute_feature_dist,
};
use fastq_set::RpRange;
use io::hard_link_file;
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::{FileTypeRead, FileTypeWrite, LazyFileTypeIO};
use metric::{Histogram, Metric, OrderedHistogram, TxHashMap};
use rust_htslib::bam::{self, Header, Record};
use serde::{Deserialize, Serialize};
use shardio::{Compressor, ShardWriter};
use std::iter::chain;
use std::ops::Range;
use std::sync::Arc;
use tx_annotation::{ReadAnnotations, RecordAnnotation};
use umi::UmiInfo;

/// `RESCUE_SHUNTED_READS` stage inputs.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct RescueShuntedReadsStageInputs {
    /// Serial `ShuntedRead` streams for every shunted (count-contested) read, each
    /// carrying the library and GEM group its records share.
    pub ambiguous_reads: Vec<ShuntedReadStream>,
    /// Exact-valid barcode counts (the matrix universe so far). This stage adds
    /// its corrected-valid barcodes and re-emits the merged collection.
    pub corrected_barcode_counts: PerLibrarySortedBarcodeCounts,
    /// Pre-correction per-segment histogram — the corrector prior, constructed
    /// identically to sort-first's `MAKE_SHARD.barcode_segment_counts`.
    pub barcode_segment_counts: BcSegmentCountFormat,
    /// Per-library, per-segment HD correction maps built once by
    /// `MAKE_CORRECTION_MAP`. `None` for non-spatial chemistries.
    pub correction_map: Option<CorrectionMapFormat>,
    /// The `with_valid` seed for the barcode-correction metrics: the exact-valid
    /// half, emitted by `ALIGN_FIRST_PROCESS_READS` (the MAKE_SHARD analogue).
    /// This stage merges the invalid-read half into it and emits `summary`.
    pub valid_read_metrics: BarcodeCorrectionMetricsFormat,
    /// Chemistry definitions.
    pub chemistry_defs: ChemistryDefs,
    /// Read chunks.
    pub read_chunks: JsonFile<Vec<RnaChunk>>,
    /// Global exact feature-barcode counts accumulated across all
    /// `ALIGN_FIRST_PROCESS_READS` chunks. Normalized by `compute_feature_dist`
    /// into the abundance prior for deciding `FeatureResolution::Pending`
    /// feature barcodes — the align-first analogue of sort-first's
    /// `MAKE_SHARD.feature_counts` feeding `ALIGN_AND_COUNT`.
    pub feature_counts: FeatureCountFormat,
    /// Optional reference genome information used to resolve probe metadata.
    pub reference_info: Option<ReferenceInfo>,
    /// Probe target-set CSV used to reconstruct the compact mapping decisions.
    pub target_set: Option<TargetSetPath>,
    /// Feature reference (present iff the library has feature-barcode
    /// libraries). `None` for pure GEX runs, where every shunted feature is
    /// already `FeatureResolution::Resolved`.
    pub feature_reference_binary: Option<FeatureReferenceFormat>,
    /// Do not create a BAM file.
    pub no_bam: bool,
    /// BAM files created by `ALIGN_FIRST_PROCESS_READS`.
    pub alignments: Vec<BamFile>,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct RescueShuntedReadsStageOutputs {
    /// The rescued `AlignedRead` shards (one per chunk). `COUNT_UMIS_BY_BARCODE`
    /// consumes these alongside `ALIGN_FIRST_PROCESS_READS`'s own shards as a
    /// separate input, so no pass-through hard-linking is needed here.
    pub rescued_reads: Vec<AlignedShardFile>,
    /// Read-free `DiscardedRead` shards for the rescue-path reads shed at the UMI or
    /// feature gate (one per chunk). Consumed by `COUNT_UMIS_BY_BARCODE` alongside
    /// `ALIGN_FIRST_PROCESS_READS`'s own discarded shards for the full-population
    /// metrics.
    pub discarded_reads: Vec<DiscardedShardFile>,
    /// Partial per-library `NO_BARCODE` metric shards from rescue chunks.
    pub invalid_barcode_metrics: Vec<BarcodeMetricsShardFile>,
    /// `corrected_barcode_counts` merged with the rescued-barcode counts.
    pub corrected_barcode_counts: PerLibrarySortedBarcodeCounts,
    /// Barcode-correction + diversity metrics: the `valid_read_metrics` seed
    /// combined with the invalid-read (post-correction) contributions, plus
    /// `BarcodeDiversityMetrics` over the final barcode universe. Mirrors
    /// sort-first's `BARCODE_CORRECTION.summary`; consumed by `MERGE_METRICS`.
    pub summary: MetricsFile,
    /// BAM files created by `ALIGN_FIRST_PROCESS_READS` and this stage.
    pub alignments: Vec<BamFile>,
}

/// Maximum number of `RESCUE_SHUNTED_READS` chunks. Each ambiguous file holds
/// <= `MAX_READS_PER_RESCUE_CHUNK` reads (capped at write time in
/// `ALIGN_FIRST_PROCESS_READS`), so the file count is a proxy for read volume
/// and grouping files bounds the per-chunk read volume. Intentionally larger
/// than `BARCODE_CORRECTION`'s `MAX_BC_CORRECT_CHUNKS_PER_GG` (100): the split
/// cap only raises the maximum fan-out, so a higher value lets large ambiguous
/// streams spread across more chunks without affecting behaviour or
/// byte-identity.
const MAX_RESCUE_CHUNKS: usize = 500;

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct RescueShuntedReadsChunkInputs {
    /// Index of the first ambiguous file (into `ambiguous_reads`) for this chunk.
    pub start: usize,
    /// Number of contiguous ambiguous files this chunk processes.
    pub len: usize,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct RescueShuntedReadsChunkOutputs {
    /// Rescued `AlignedRead` shard (sorted by `BarcodeSortKey`).
    pub rescue_shard: AlignedShardFile,
    /// Read-free shed-read shard (sorted by `BarcodeSortKey`).
    pub discarded_shard: DiscardedShardFile,
    /// Partial per-library `NO_BARCODE` metrics.
    pub invalid_barcode_metrics_shard: BarcodeMetricsShardFile,
    /// Corrected-valid barcode counts per library.
    pub rescued_counts: PerLibrarySortedBarcodeCounts,
    /// Barcode-correction metrics over this chunk's shunted (invalid) reads,
    /// post-correction. The valid-read seed is added once in `join`.
    pub chunk_bc_metrics: BarcodeCorrectionMetricsFormat,
    /// BAM files for this chunk.
    pub alignments_chunk: Option<BamFile>,
}

/// RESCUE_SHUNTED_READS stage.
pub struct RescueShuntedReads;

#[make_mro(volatile = strict)]
impl MartianStage for RescueShuntedReads {
    type StageInputs = RescueShuntedReadsStageInputs;
    type StageOutputs = RescueShuntedReadsStageOutputs;
    type ChunkInputs = RescueShuntedReadsChunkInputs;
    type ChunkOutputs = RescueShuntedReadsChunkOutputs;

    /// Group the ambiguous files into up to `MAX_RESCUE_CHUNKS` chunks, each a
    /// contiguous run of files. Because every file holds <=
    /// `MAX_READS_PER_RESCUE_CHUNK` reads, grouping by file count bounds each
    /// chunk's read volume.
    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        let n_files = args.ambiguous_reads.len();
        let num_chunks = n_files.clamp(1, MAX_RESCUE_CHUNKS);
        let files_per_chunk = n_files.div_ceil(num_chunks).max(1);
        let mut chunks: Vec<(RescueShuntedReadsChunkInputs, Resource)> = (0..num_chunks)
            .map(|k| k * files_per_chunk)
            .take_while(|&start| start < n_files)
            .map(|start| {
                let len = files_per_chunk.min(n_files - start);
                (
                    RescueShuntedReadsChunkInputs { start, len },
                    Resource::with_mem_gb(4),
                )
            })
            .collect();
        // Always emit at least one chunk, even when there are no ambiguous files.
        if chunks.is_empty() {
            chunks.push((
                RescueShuntedReadsChunkInputs { start: 0, len: 0 },
                Resource::with_mem_gb(4),
            ));
        }
        Ok(chunks
            .into_iter()
            .collect::<StageDef<_>>()
            .join_resource(Resource::with_mem_gb(4)))
    }

    fn main(
        &self,
        args: Self::StageInputs,
        chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        let canonical_spaces = build_union_canonical_spaces(&args.chemistry_defs)?;

        // Build the feature-correction extractor with the abundance-weighted
        // `feature_dist` prior (from the global exact feature counts), exactly as
        // sort-first's ALIGN_AND_COUNT does. `None` for pure GEX runs, where no
        // shunted feature is `Pending`.
        let feature_reference: Option<FeatureReference> = args
            .feature_reference_binary
            .as_ref()
            .map(FileTypeRead::read)
            .transpose()?;
        let target_genes = feature_reference
            .as_ref()
            .and_then(FeatureReference::target_genes);

        // The feature reference derives its gene names from the same probe set CSV and
        // transcriptome GTF that `ProbeSetReference` would re-read, so reusing its map
        // yields identical `Gene` values without parsing the GTF again in every chunk.
        let gene_id_to_name: Option<TxHashMap<String, String>> =
            feature_reference.as_ref().map(|fref| {
                fref.gene_to_index
                    .keys()
                    .map(|gene| (gene.id.clone(), gene.name.clone()))
                    .collect()
            });
        let feature_extractor = match feature_reference {
            Some(fref) => {
                let feature_dist = compute_feature_dist(args.feature_counts.read()?, &fref)?;
                Some(FeatureExtractor::new(Arc::new(fref), Some(feature_dist))?)
            }
            None => None,
        };
        let feature_extractor = feature_extractor.as_ref();
        let target_set = &args.target_set.unwrap();
        let ref_path = args
            .reference_info
            .as_ref()
            .and_then(ReferenceInfo::get_reference_path);
        let probe_set_reference = match &gene_id_to_name {
            Some(gene_id_to_name) => ProbeSetReference::from_path_with_gene_names(
                target_set,
                ref_path,
                /* transcriptome_min_score = */ 30,
                gene_id_to_name,
            )?,
            None => ProbeSetReference::from_path(
                target_set, ref_path, /* transcriptome_min_score = */ 30,
            )?,
        };
        let sorted_probes: Vec<&Probe> = probe_set_reference.sorted_probes();

        // Build per-library extractor + corrector, exactly as sort-first's
        // BARCODE_CORRECTION does, using the pre-correction per-segment prior.
        let bc_segment_counts = args.barcode_segment_counts.read()?;
        let mut per_lib_correction_map = args
            .correction_map
            .map(|f| f.read())
            .transpose()?
            .unwrap_or_default();
        let extractors_and_correctors: TxHashMap<_, _> = bc_segment_counts
            .into_iter()
            .map(|(library_type, counts)| {
                let chem = &args.chemistry_defs[&library_type];
                let extractor = chem.barcode_extraction();
                let whitelist_spec = chem.barcode_whitelist_spec();
                let whitelist = chem.barcode_whitelist()?;
                anyhow::Ok((
                    library_type,
                    (
                        extractor,
                        select_barcode_corrector(
                            whitelist_spec.zip(whitelist).zip(counts),
                            extractor,
                            per_lib_correction_map.remove(&library_type),
                        ),
                    ),
                ))
            })
            .try_collect()?;

        // Rescued AlignedRead shard (sorted by BarcodeSortKey like AFPR's main shard).
        let rescue_shard: AlignedShardFile = rover.make_path("rescue_shard");
        let mut writer: ShardWriter<AlignedRead, BarcodeSortKey> = ShardWriter::with_compressor(
            &rescue_shard,
            ALN_BC_SEND_BUFFER_SZ,
            ALN_BC_DISK_CHUNK_SZ,
            ALN_BC_ITEM_BUFFER_SZ,
            Compressor::Lz4,
        )?;
        let mut sender = writer.get_sender();

        // Read-free shed-read shard for reads that resolve a valid barcode here but
        // then fail the UMI or feature gate (sorted by the same `BarcodeSortKey`).
        let discarded_shard: DiscardedShardFile = rover.make_path("discarded_shard");
        let mut discarded_writer: ShardWriter<DiscardedRead, BarcodeSortKey> =
            ShardWriter::with_compressor(
                &discarded_shard,
                ALN_BC_SEND_BUFFER_SZ,
                ALN_BC_DISK_CHUNK_SZ,
                ALN_BC_ITEM_BUFFER_SZ,
                Compressor::Lz4,
            )?;
        let mut discarded_sender = discarded_writer.get_sender();

        let read_chunks = args.read_chunks.read()?;

        // Create the BAM file.
        let (alignments_chunk, mut alignments_writer) = if args.no_bam {
            (None, None)
        } else {
            let alignments_chunk: BamFile = rover.make_path("alignments");
            let mut writer =
                bam::Writer::from_path(&alignments_chunk, &Header::new(), bam::Format::Bam)?;
            writer.set_threads(BAM_WRITER_THREADS)?;
            (Some(alignments_chunk), Some(writer))
        };

        // Corrected-valid barcode counts to add to the matrix universe, per library.
        let mut corrected_counts: TxHashMap<LibraryType, OrderedHistogram<Barcode>> =
            TxHashMap::default();

        // Barcode-correction metrics over this chunk's shunted (invalid) reads,
        // post-correction — the invalid half of sort-first's `BARCODE_CORRECTION`
        // split. The valid-read seed (`valid_read_metrics`) is added once in join.
        let mut bc_correct_metrics = BarcodeCorrectionMetrics::default();
        let mut invalid_metrics: TxHashMap<LibraryType, VisitorMetrics> = TxHashMap::default();

        for stream in &args.ambiguous_reads[chunk_args.start..chunk_args.start + chunk_args.len] {
            // Every record in this stream belongs to one library and one GEM group.
            let &ShuntedReadStream {
                library_id,
                library_type,
                gem_group,
                ..
            } = stream;
            for rec in stream.reads.lazy_reader()? {
                // The barcode correction itself is read-free: it is either already
                // resolved (counted + metricked in AFPR) or reproduced from the
                // per-segment candidate lists / probe offset window + count prior;
                // the feature is a verbatim index or count-free captures decided
                // against the frozen `feature_dist`.
                let ShuntedRead {
                    rna_read,
                    umi_2bit,
                    umi_valid,
                    feature,
                    decided_mapping,
                    barcode,
                    resolved_barcode,
                    alignment_score,
                } = rec?;
                let resolved_feature = resolve_shunted_feature(&feature, feature_extractor);
                let decided_mapping = decided_mapping.finalize_feature(&feature, resolved_feature);

                let ((primary_bc_idx, secondary_bc_idx), corrected_barcode, corrected_bc_range) =
                    if let Some(idxs) = resolved_barcode {
                        // Barcode was exact-valid and already counted + metricked in
                        // AFPR: emit against the carried canonical indices without
                        // re-processing it.
                        (idxs, None, CorrectedBcRange::Unchanged)
                    } else {
                        let (_extractor, corrector) = &extractors_and_correctors[&library_type];

                        // Reproduce the count-based correction on the deferred
                        // candidate sets, in the inline VMB order (gel-bead first,
                        // then the variable-offset probe).
                        let (segmented_barcode, corrected_bc_range) =
                            decide_shunted_barcode(gem_group, &barcode, corrector.as_ref());

                        // Correction metrics over this shunted read (invalid half of
                        // the BARCODE_CORRECTION split), computed from segment states
                        // alone — identical to `visit_processed_read` on the read.
                        bc_correct_metrics
                            .visit_corrected_barcode(library_type, &segmented_barcode);

                        if !segmented_barcode.is_valid() {
                            let metrics = invalid_metrics.entry(library_type).or_default();
                            match decided_mapping {
                                DecidedMapping::Gex(MapClass::Mapped {
                                    probes,
                                    mapq,
                                    fallback,
                                }) => {
                                    metrics.observe_every_read(false);
                                    observe_probe_mapping(
                                        metrics,
                                        probes,
                                        mapq,
                                        fallback,
                                        &sorted_probes,
                                        target_genes.as_ref(),
                                        BarcodeValidity::Invalid,
                                    );
                                }
                                DecidedMapping::Gex(MapClass::Unmapped) => {
                                    metrics.observe_every_read(false);
                                    metrics.observe_unmapped_read();
                                }
                                DecidedMapping::Fb(outcome) => {
                                    observe_feature_barcode_metrics(
                                        metrics,
                                        outcome,
                                        FeatureBarcodeReadContext::InvalidBarcode,
                                    );
                                }
                            }
                            // The barcode never became valid, so there is no `CB`
                            // tag to correct — but the raw barcode's position may
                            // still have moved (an offset is set "whether or not
                            // it's a valid correction"), so `corrected_bc_range`
                            // still applies to keep `CR`/`CY` at the decided offset.
                            write_rescued_bam_record(
                                rna_read,
                                None,
                                corrected_bc_range,
                                decided_mapping,
                                alignment_score,
                                &sorted_probes,
                                feature_extractor,
                                &read_chunks,
                                alignments_writer.as_mut(),
                            )?;
                            continue;
                        }

                        // Count the corrected-valid barcode into the matrix universe
                        // BEFORE the UMI/mapping gates.
                        corrected_counts
                            .entry(library_type)
                            .or_default()
                            .observe_owned(segmented_barcode.into());

                        (
                            lookup_canonical(&segmented_barcode, &canonical_spaces)?,
                            Some(segmented_barcode),
                            corrected_bc_range,
                        )
                    };

                // UMI gate (precomputed in AFPR; correction never touches the UMI).
                // The barcode is valid, so a shed read here joins the full read
                // population as a read-free `DiscardedRead`.
                if !umi_valid {
                    write_rescued_bam_record(
                        rna_read,
                        corrected_barcode,
                        corrected_bc_range,
                        decided_mapping,
                        alignment_score,
                        &sorted_probes,
                        feature_extractor,
                        &read_chunks,
                        alignments_writer.as_mut(),
                    )?;
                    discarded_sender.send(DiscardedRead {
                        primary_bc_idx,
                        secondary_bc_idx,
                        library_id,
                        status: DiscardedStatus::from_decided(umi_valid, decided_mapping),
                    })?;
                    continue;
                }

                // Resolve the deferred feature. `None` means the read did not
                // confidently map — a barcode-universe entry (counted above when
                // unresolved) that emits no `AlignedRead` but is shed into the
                // full read population as a read-free `DiscardedRead`.
                let Some(feature_or_probe_idx) = resolved_feature else {
                    write_rescued_bam_record(
                        rna_read,
                        corrected_barcode,
                        corrected_bc_range,
                        decided_mapping,
                        alignment_score,
                        &sorted_probes,
                        feature_extractor,
                        &read_chunks,
                        alignments_writer.as_mut(),
                    )?;
                    discarded_sender.send(DiscardedRead {
                        primary_bc_idx,
                        secondary_bc_idx,
                        library_id,
                        status: DiscardedStatus::from_decided(umi_valid, decided_mapping),
                    })?;
                    continue;
                };

                write_rescued_bam_record(
                    rna_read,
                    corrected_barcode,
                    corrected_bc_range,
                    decided_mapping,
                    alignment_score,
                    &sorted_probes,
                    feature_extractor,
                    &read_chunks,
                    alignments_writer.as_mut(),
                )?;

                // `is_fallback_rescue` gates every mapped metric bucket in COUNT and
                // is not recoverable there, so carry it from the alignment AFPR
                // resolved. `decided_mapping` and `feature` were built from the same
                // `MappedProbe`, so the bit belongs to this probe index.
                let feature_or_probe_idx = PackedFeatureOrProbeIdx::new(feature_or_probe_idx);
                let feature_or_probe_idx = if matches!(
                    decided_mapping,
                    DecidedMapping::Gex(MapClass::Mapped { fallback: true, .. })
                ) {
                    feature_or_probe_idx.with_fallback_rescue()
                } else if matches!(
                    decided_mapping,
                    DecidedMapping::Fb(FbOutcome::Corrected { .. })
                ) {
                    feature_or_probe_idx.with_feature_corrected()
                } else {
                    feature_or_probe_idx
                };
                let aligned = AlignedRead {
                    primary_bc_idx,
                    secondary_bc_idx,
                    library_id,
                    feature_or_probe_idx,
                    umi_packed: umi_2bit,
                };
                sender.send(aligned)?;
            }
        }

        drop(sender);
        writer.finish()?;
        drop(discarded_sender);
        discarded_writer.finish()?;
        drop(alignments_writer.take());

        let invalid_barcode_metrics_shard: BarcodeMetricsShardFile =
            rover.make_path("invalid_barcode_metrics_shard");
        let mut invalid_metrics_writer =
            ShardWriter::<BarcodeMetrics, LibFeatThenBarcodeOrder>::with_compressor(
                &invalid_barcode_metrics_shard,
                /* send_buffer_size = */ 16,
                /* disk_chunk_size = */ 64,
                /* item_buffer_size = */ 256,
                Compressor::Lz4,
            )?;
        let mut invalid_metrics_sender = invalid_metrics_writer.get_sender();
        let mut invalid_metrics: Vec<_> = invalid_metrics.into_iter().collect();
        invalid_metrics.sort_unstable_by_key(|&(library_type, _)| library_type);
        for (library_type, metrics) in invalid_metrics {
            invalid_metrics_sender.send(BarcodeMetrics {
                barcode: BarcodeKind::Invalid,
                library_type,
                metrics,
            })?;
        }
        drop(invalid_metrics_sender);
        invalid_metrics_writer.finish()?;

        let rescued_counts =
            PerLibrarySortedBarcodeCounts::write_histograms(&corrected_counts, |lib_type| {
                rover.make_path(format!("{lib_type}_rescued_barcode_counts"))
            })?;

        let chunk_bc_metrics: BarcodeCorrectionMetricsFormat = rover.make_path("chunk_bc_metrics");
        chunk_bc_metrics.write(&bc_correct_metrics)?;

        Ok(RescueShuntedReadsChunkOutputs {
            rescue_shard,
            discarded_shard,
            invalid_barcode_metrics_shard,
            rescued_counts,
            chunk_bc_metrics,
            alignments_chunk,
        })
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        // Merge the exact-valid universe with every chunk's rescued-barcode counts.
        let corrected_barcode_counts = PerLibrarySortedBarcodeCounts::merge(
            chunk_outs
                .iter()
                .map(|x| x.rescued_counts.clone())
                .chain([args.corrected_barcode_counts]),
            |lib_type| rover.make_path(format!("{lib_type}_corrected_barcode_counts")),
        )?;

        // Barcode-correction metrics: seed with the exact-valid half from AFPR
        // (once), then fold in each chunk's invalid-read contributions — exactly
        // sort-first's `BARCODE_CORRECTION::join`.
        let mut bc_correct_metrics: BarcodeCorrectionMetrics = args.valid_read_metrics.read()?;
        for chunk_out in &chunk_outs {
            bc_correct_metrics.merge(chunk_out.chunk_bc_metrics.read()?);
        }

        // Summary JSON: correction fractions + barcode diversity over the final
        // barcode universe, shared with sort-first's `BARCODE_CORRECTION::join`.
        let summary =
            build_correction_summary(&rover, bc_correct_metrics, &corrected_barcode_counts)?;

        // Emit only this stage's rescued shards. AFPR's exact-valid shards are a
        // direct input to `COUNT_UMIS_BY_BARCODE`, so they need no pass-through.
        let rescued_reads: Vec<AlignedShardFile> = chunk_outs
            .iter()
            .map(|chunk_out| chunk_out.rescue_shard.clone())
            .collect();
        let discarded_reads: Vec<DiscardedShardFile> = chunk_outs
            .iter()
            .map(|chunk_out| chunk_out.discarded_shard.clone())
            .collect();
        let invalid_barcode_metrics: Vec<BarcodeMetricsShardFile> = chunk_outs
            .iter()
            .map(|chunk_out| chunk_out.invalid_barcode_metrics_shard.clone())
            .collect();

        // Combine the BAM files of `ALIGN_FIRST_PROCESS_READS` and this stage.
        let alignments: Vec<BamFile> = chain(
            args.alignments.into_iter().enumerate().map(|(i, path)| {
                let dest: BamFile = rover.make_path(format!("afpr_alignments_{i}"));
                hard_link_file(&path, &dest)?;
                anyhow::Ok(dest)
            }),
            chunk_outs
                .into_iter()
                .filter_map(|x| x.alignments_chunk)
                .map(Ok),
        )
        .try_collect()?;

        Ok(RescueShuntedReadsStageOutputs {
            rescued_reads,
            discarded_reads,
            invalid_barcode_metrics,
            corrected_barcode_counts,
            summary,
            alignments,
        })
    }
}

/// Build and write a BAM record.
#[expect(clippy::too_many_arguments)]
fn write_rescued_bam_record(
    rna_read: Option<Box<RnaRead>>,
    corrected_barcode: Option<SegmentedBarcode>,
    corrected_bc_range: CorrectedBcRange,
    decided_mapping: DecidedMapping,
    alignment_score: Option<AlignmentScore>,
    sorted_probes: &[&Probe],
    feature_extractor: Option<&FeatureExtractor>,
    read_chunks: &[RnaChunk],
    alignments_writer: Option<&mut bam::Writer>,
) -> Result<()> {
    if let (Some(rna_read), Some(writer)) = (rna_read, alignments_writer) {
        writer.write(&build_rescued_bam_record(
            *rna_read,
            corrected_barcode,
            corrected_bc_range,
            decided_mapping,
            alignment_score,
            sorted_probes,
            feature_extractor,
            read_chunks,
        ))?;
    }
    Ok(())
}

/// Reconstruct a [`MappedProbe`] from the already-decided [`ProbePair`], purely
/// to drive `attach_tags`'s gene/probe tag logic (`GX`/`GN`/`pr`/`fx`) —
/// `tid`/`mapq` are set directly from the authoritative decided values in
/// [`build_rescued_bam_record`], never recomputed from this reconstruction.
/// The LHS carries all of the `alignment_score`, which drives the `AS`/`NM`
/// tags, and the RHS none; the per-half split itself is not meaningful. Its
/// placeholder alignment-position fields are never read for tagging, except for
/// a `PairedGapAlign` probe, where the reconstructed (bogus)
/// `GAP_COORDINATES_TAG` is a known, narrow limitation — align-first has no
/// carried gap-alignment position to reconstruct it from.
fn build_mapped_probe(
    probes: ProbePair,
    alignment_score: AlignmentScore,
    sorted_probes: &[&Probe],
) -> MappedProbe {
    // The LHS takes all of the alignment score and edit distance, and the RHS none.
    let AlignmentScore {
        alignment_score: score,
        edit_distance,
    } = alignment_score;
    let new_probe_half = |idx: u32, score: i32, edit_distance: u32| {
        Some(MappedProbeHalf {
            probe: sorted_probes[idx as usize].clone(),
            score,
            edit_distance,
            start_pos: 0,
            end_pos: 0,
        })
    };
    match (probes.lhs(), probes.rhs()) {
        (Some(lhs), Some(rhs)) => MappedProbe::new(
            new_probe_half(lhs, score, edit_distance),
            new_probe_half(rhs, 0, 0),
        ),
        (Some(lhs), None) => MappedProbe::new(new_probe_half(lhs, score, edit_distance), None),
        (None, Some(rhs)) => MappedProbe::new(None, new_probe_half(rhs, score, edit_distance)),
        (None, None) => unreachable!(),
    }
}

/// Build the BAM record for a rescued or shed read, reusing the same
/// tag-attachment machinery `ALIGN_FIRST_PROCESS_READS::build_bam_record` uses
/// (`RnaRead::to_bam_record` + `tx_annotation::ReadAnnotations::attach_tags`), so
/// the tag vocabulary (`CB`/`CR`/`CY`/`UR`/`UY`/`GR`/`GY`/`2R`/`2Y`/`RG`, plus
/// `GX`/`GN`/`pr`/`fx` for a mapped GEX read or `fx`/`fr`/`fq` for a matched
/// feature barcode) is identical between the two stages.
///
/// `corrected_barcode`, when `Some`, replaces `rna_read.segmented_barcode` before
/// tagging, so the `CB` tag reflects the barcode this stage corrected (a barcode
/// that was already valid in AFPR passes `None`: `rna_read.segmented_barcode` is
/// already correct). `corrected_bc_range` likewise patches `rna_read.bc_range`
/// (see [`CorrectedBcRange`]), so `CR`/`CY` are sliced from the winning offset's
/// position rather than the pre-correction default.
///
/// [`build_mapped_probe`] reconstructs just enough of a `MappedProbe` from
/// `sorted_probes` to drive the gene/probe tags. It carries no gap, so the
/// record's MAPQ is set from the decided `mapq`, which alone distinguishes a
/// gap-align read whose gap is out of spec. A feature-barcode read's tags
/// come from re-running `FeatureExtractor::match_read` on the (still-carried)
/// read: unlike barcode correction, this is not redundant work introduced only
/// for tagging — `match_read` applies the same `feature_dist` prior
/// `resolve_shunted_feature` already used to decide `decided_mapping`, so it
/// reproduces the identical decision.
#[expect(clippy::too_many_arguments)]
fn build_rescued_bam_record(
    mut rna_read: RnaRead,
    corrected_barcode: Option<SegmentedBarcode>,
    corrected_bc_range: CorrectedBcRange,
    decided_mapping: DecidedMapping,
    alignment_score: Option<AlignmentScore>,
    sorted_probes: &[&Probe],
    feature_extractor: Option<&FeatureExtractor>,
    read_chunks: &[RnaChunk],
) -> Record {
    if let Some(corrected) = corrected_barcode {
        rna_read.segmented_barcode = corrected;
    }
    corrected_bc_range.apply(&mut rna_read.bc_range);
    let umi_info = UmiInfo::new(rna_read.raw_umi_seq(), rna_read.raw_umi_qual());
    let mut annotations = match decided_mapping {
        DecidedMapping::Gex(MapClass::Mapped { probes, mapq, .. }) => {
            let mapped_probe = build_mapped_probe(probes, alignment_score.unwrap(), sorted_probes);
            let mut ann = ReadAnnotations::from_mapped_probe(rna_read, mapped_probe, umi_info, 0);
            let RecordAnnotation::Probe(record, _mapped_probe) = &mut ann.primary else {
                unreachable!()
            };
            // The MAPQ of a gapfill probe may differ from that of the reconstructed `MappedProbe`.
            record.set_mapq(mapq);
            ann
        }
        DecidedMapping::Gex(MapClass::Unmapped) => {
            let rec = rna_read.to_bam_record();
            ReadAnnotations::from_record(
                rna_read,
                RecordAnnotation::Unmapped(rec, None, AlignerParam::Hurtle),
                umi_info,
                false,
                0,
            )
        }
        DecidedMapping::Fb(_) => {
            let rec = rna_read.to_bam_record();
            let matched = feature_extractor.unwrap().match_read(&rna_read);
            let annotation = match matched {
                Some(data) => RecordAnnotation::FeatureExtracted(rec, data, None),
                None => RecordAnnotation::Unmapped(rec, None, AlignerParam::Hurtle),
            };
            ReadAnnotations::from_record(rna_read, annotation, umi_info, false, 0)
        }
    };
    annotations
        .attach_tags_without_corrected_umi(&annotations.read.read_chunk(read_chunks).read_group);
    annotations.primary.into_record()
}

/// Resolve the feature index for a read-free [`ShuntedRead`].
///
/// The feature-axis analogue of [`decide_shunted_barcode`]: a resolved index
/// is returned verbatim; [`Resolution::Pending`] applies the `feature_dist` prior
/// to the carried count-free whitelist-hit candidates via
/// [`FeatureExtractor::decide_candidates_feature`], which confidently maps iff
/// exactly one capture group yields a whitelist hit — identical to the align-first
/// feature assignment `match_read` yields on the read.
fn resolve_shunted_feature(
    feature: &FeatureResolution,
    feature_extractor: Option<&FeatureExtractor>,
) -> Option<u32> {
    match feature {
        Resolution::Resolved(idx) => *idx,
        Resolution::Pending(candidates) => feature_extractor
            .unwrap()
            .decide_candidates_feature(candidates),
    }
}

/// A barcode-segment range change [`decide_shunted_barcode`] decided, mirroring
/// the inline path's `rna_read.bc_range` update
/// (`barcode_correction.rs`'s `GelBeadAndProbe`/`JointBc1Bc2` branches).
/// `attach_tags` slices `CR`/`CY` from `bc_range`, so a range change must be
/// applied to it before building a BAM record, or those tags report raw bytes
/// from the pre-correction position — see
/// <https://github.com/10XDev/cellranger/pull/21129#discussion_r4099513676>.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum CorrectedBcRange {
    /// No position changed: `GelBeadOnly` (gel-bead correction is always
    /// substitution-only, never offset-based), or `GelBeadAndProbe` with a
    /// `FixedOffset` probe, an already-valid probe, an unusual molecule, or no
    /// offset correcting.
    Unchanged,
    /// `GelBeadAndProbe`'s probe segment moved to this range; the gel-bead
    /// range is unaffected, so the caller merges it with the existing one.
    Probe(RpRange),
    /// `SpatialSegmented`'s two segment ranges (col, row), replacing `bc_range`
    /// wholesale — `decide_joint_bc1_bc2` always returns both, defaulting to
    /// the observed ranges when neither segment corrects.
    Spatial([RpRange; 2]),
}

impl CorrectedBcRange {
    /// Apply this correction to `bc_range`, mirroring the inline path's
    /// `rna_read.bc_range` update.
    fn apply(self, bc_range: &mut BarcodeConstruct<RpRange>) {
        match self {
            CorrectedBcRange::Unchanged => {}
            CorrectedBcRange::Probe(range) => {
                *bc_range = BarcodeConstruct::new_gel_bead_and_probe(bc_range.gel_bead(), range);
            }
            CorrectedBcRange::Spatial(ranges) => {
                *bc_range = BarcodeConstruct::SpatialSegmented(ranges);
            }
        }
    }
}

/// Reproduce the count-based barcode correction for a read-free [`ShuntedBarcode`],
/// in the inline VMB order: the gel-bead segment first, then the variable-offset
/// probe. Each axis calls the *same* `decide` kernel the inline path uses, so the
/// corrected [`SegmentedBarcode`] is identical whether or not the read is present.
/// Also returns any winning-offset range change the caller must apply to
/// `bc_range` — see [`CorrectedBcRange`].
fn decide_shunted_barcode(
    gem_group: u16,
    barcode: &ShuntedBarcode,
    corrector: BarcodeConstruct<&(BarcodeCorrector, Option<Range<usize>>)>,
) -> (SegmentedBarcode, CorrectedBcRange) {
    match barcode {
        ShuntedBarcode::GelBeadOnly(gel_bead) => {
            let (gel_corrector, _) = corrector.gel_bead();
            (
                SegmentedBarcode::new(
                    gem_group,
                    BarcodeConstruct::GelBeadOnly(decide_segment(gel_bead, gel_corrector)),
                ),
                CorrectedBcRange::Unchanged,
            )
        }
        ShuntedBarcode::GelBeadAndProbe { gel_bead, probe } => {
            let ((gel_corrector, _), (probe_corrector, _)) = corrector.gel_bead_and_probe();
            let (probe_segment, corrected_range) = match probe {
                ProbeShunt::FixedOffset(segment) => (
                    decide_segment(segment, probe_corrector),
                    CorrectedBcRange::Unchanged,
                ),
                ProbeShunt::VariableOffset(offsets) => decide_probe(offsets, probe_corrector),
            };
            let segmented_barcode = SegmentedBarcode::new(
                gem_group,
                BarcodeConstruct::new_gel_bead_and_probe(
                    decide_segment(gel_bead, gel_corrector),
                    probe_segment,
                ),
            );
            (segmented_barcode, corrected_range)
        }
        ShuntedBarcode::SpatialSegmented(shunt) => {
            // Replay the count-based `JointBc1Bc2` min-edit-distance search on the
            // enumerated candidates, using the count-built `CorrectionMap` correctors
            // (segment1 = col, segment2 = row).
            let correctors = corrector.segments().map(|(corrector, _range)| corrector);
            let (barcode, ranges) = decide_joint_bc1_bc2(gem_group, shunt, correctors);
            (barcode, CorrectedBcRange::Spatial(ranges))
        }
    }
}

/// Decide one deferred barcode segment against the count prior.
///
/// A `Resolved` segment is returned verbatim; a `Pending` segment applies
/// [`CorrectSubNotIndel::decide`] to its candidate list, falling back to the
/// observed (still-invalid) segment when no whitelist neighbour wins.
fn decide_segment(segment: &SegmentResolution, corrector: &BarcodeCorrector) -> BarcodeSegment {
    match segment {
        Resolution::Resolved(seg) => *seg,
        // Dispatch to the corrector strategy the chemistry used inline, reproducing
        // its count-based decision on the carried candidates. On no whitelist
        // neighbour the segment stays the observed (invalid) segment.
        Resolution::Pending(p) => match &p.candidates {
            SegmentCandidates::SubNotIndel(candidates) => {
                CorrectSubNotIndel::decide(p.observed, candidates, corrector.bc_counts())
                    .map_or(p.observed, |(seg, _)| seg)
            }
            // Align-first only ever defers the default `Posterior` (the only
            // configuration `select_barcode_corrector` builds for a non-flex-v2
            // gel-bead), so the deferred decision uses `Posterior::default()`.
            SegmentCandidates::Posterior(candidates) => Posterior::default()
                .decide(candidates, corrector.bc_counts())
                .map_or(p.observed, |(seg, _)| seg),
        },
    }
}

/// Decide the deferred variable-offset probe segment, replaying the inline VMB
/// control flow read-free: a `Resolved` probe is verbatim; an unusual molecule is
/// flagged `InvalidStructure` before any offset is decided; otherwise the carried
/// per-offset candidates are decided via [`decide_offsets`] and finalized via
/// [`finalize_probe_segment`], falling back to the observed (invalid) probe when no
/// offset corrects. Also returns the winning offset's range when one was decided
/// — "whether or not it's a valid correction", matching the inline path's
/// unconditional `rna_read.bc_range` update — so the caller can apply it via
/// [`CorrectedBcRange`].
fn decide_probe(
    probe: &ProbeResolution,
    corrector: &BarcodeCorrector,
) -> (BarcodeSegment, CorrectedBcRange) {
    match probe {
        Resolution::Resolved(seg) => (*seg, CorrectedBcRange::Unchanged),
        Resolution::Pending(ProbeOffsetCandidates {
            observed,
            offsets,
            unusual,
        }) => {
            if *unusual {
                return (
                    BarcodeSegment {
                        content: observed.content,
                        state: BarcodeSegmentState::InvalidStructure,
                    },
                    CorrectedBcRange::Unchanged,
                );
            }
            match decide_offsets(offsets, corrector.bc_counts()) {
                Some((range, seg)) => (
                    finalize_probe_segment(offsets, range, seg),
                    CorrectedBcRange::Probe(range),
                ),
                None => (*observed, CorrectedBcRange::Unchanged),
            }
        }
    }
}

/// Resolve the canonical primary + secondary indices for a corrected barcode.
///
/// GelBeadOnly (singleplex) uses the reserved secondary index zero; GelBeadAndProbe
/// looks up both segments, from the corrected segments the count-based `decide`
/// produced.
fn lookup_canonical(
    segmented_barcode: &SegmentedBarcode,
    canonical_spaces: &CanonicalBarcodeSpacePair,
) -> Result<(CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx)> {
    Ok(match segmented_barcode.segments() {
        BarcodeConstruct::GelBeadOnly(gel_bead) => {
            let primary = canonical_spaces
                .lookup_primary(gel_bead.sequence())
                .unwrap();
            (
                CanonicalPrimaryBcIdx::new(
                    primary.canonical_index(),
                    gel_bead.is_valid_after_correction(),
                ),
                CanonicalSecondaryBcIdx::valid(0),
            )
        }
        BarcodeConstruct::GelBeadAndProbe(gp) => {
            let Some(primary) = canonical_spaces.lookup_primary(gp.gel_bead.sequence()) else {
                panic!("corrected gel-bead segment not in canonical space: {gp:?}");
            };
            let Some(secondary) = canonical_spaces.lookup_secondary(gp.probe.sequence()) else {
                panic!("corrected sample segment not in canonical space: {gp:?}");
            };
            (
                CanonicalPrimaryBcIdx::new(
                    primary.canonical_index(),
                    gp.gel_bead.is_valid_after_correction(),
                ),
                CanonicalSecondaryBcIdx::new(
                    secondary.canonical_index(),
                    gp.probe.is_valid_after_correction(),
                ),
            )
        }
        BarcodeConstruct::SpatialSegmented(segs) => {
            // Spatial (Visium HD): each corrected segment's canonical idx is its slide
            // axis index — segment1 = col (gel-bead slot), segment2 = row (sample slot).
            let vec = segs;
            let primary = canonical_spaces.lookup_primary(vec[0].sequence()).unwrap();
            let secondary = canonical_spaces
                .lookup_secondary(vec[1].sequence())
                .unwrap();
            (
                CanonicalPrimaryBcIdx::new(
                    primary.canonical_index(),
                    vec[0].is_valid_after_correction(),
                ),
                CanonicalSecondaryBcIdx::new(
                    secondary.canonical_index(),
                    vec[1].is_valid_after_correction(),
                ),
            )
        }
        other @ BarcodeConstruct::SegmentedGelBeadAndSample(_) => {
            bail!("align-first does not support barcode construct {other:?}")
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use barcode::{BcSegSeq, EditType, Whitelist};
    use cr_types::{MAPQ_CONF_MAPPED, MAPQ_GAP_MAPPED_NOT_WITHIN_MAX_ERR, OffsetCandidates};
    use fastq_set::WhichRead;
    use metric::{SimpleHistogram, TxHashSet};
    use rust_htslib::bam::record::Aux;

    /// A `CorrectSubNotIndel` corrector over a single whitelist barcode with an
    /// empty count prior — sufficient for the single-substitution decisions these
    /// tests exercise (empty counts still resolve a lone whitelist neighbour).
    fn corrector() -> BarcodeCorrector {
        let mut wl = TxHashSet::default();
        wl.insert(BcSegSeq::from_bytes(b"ACGTACGT"));
        BarcodeCorrector::new(
            Whitelist::Plain(wl),
            SimpleHistogram::default(),
            CorrectSubNotIndel,
        )
    }

    fn seg(seq: &[u8], state: BarcodeSegmentState) -> BarcodeSegment {
        BarcodeSegment::with_sequence(seq, state)
    }

    /// A `Resolved` probe (valid on entry) is returned verbatim, with no range
    /// change — a valid probe short-circuits the VMB search.
    #[test]
    fn decide_probe_resolved_is_verbatim() {
        let s = seg(b"ACGTACGT", BarcodeSegmentState::ValidBeforeCorrection);
        assert_eq!(
            decide_probe(&Resolution::Resolved(s), &corrector()),
            (s, CorrectedBcRange::Unchanged)
        );
    }

    /// An unusual molecule is flagged `InvalidStructure` before any offset is
    /// decided, keeping the observed sequence and no range change.
    #[test]
    fn decide_probe_unusual_is_invalid_structure() {
        let observed = seg(b"ACGTACGA", BarcodeSegmentState::Invalid);
        let probe = Resolution::Pending(ProbeOffsetCandidates {
            observed,
            offsets: vec![],
            unusual: true,
        });
        let (out, corrected_range) = decide_probe(&probe, &corrector());
        assert_eq!(out.state, BarcodeSegmentState::InvalidStructure);
        assert_eq!(out.sequence(), observed.sequence());
        assert_eq!(corrected_range, CorrectedBcRange::Unchanged);
    }

    /// No correcting offset leaves the probe as the observed (still-invalid)
    /// segment, with no range change.
    #[test]
    fn decide_probe_no_offset_keeps_observed() {
        let observed = seg(b"TTTTTTTT", BarcodeSegmentState::Invalid);
        let probe = Resolution::Pending(ProbeOffsetCandidates {
            observed,
            offsets: vec![OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 0, Some(8)),
                observed,
                candidates: vec![],
            }],
            unusual: false,
        });
        assert_eq!(
            decide_probe(&probe, &corrector()),
            (observed, CorrectedBcRange::Unchanged)
        );
    }

    /// A single-substitution offset corrects the probe to its whitelist
    /// neighbour AND reports the winning offset's range, so the caller can
    /// apply it to `bc_range` (see `CorrectedBcRange`).
    #[test]
    fn decide_probe_substitution_corrects() {
        let observed = seg(b"ACGTACGA", BarcodeSegmentState::Invalid);
        let x = BcSegSeq::from_bytes(b"ACGTACGT");
        let range = RpRange::new(WhichRead::R1, 0, Some(8));
        let probe = Resolution::Pending(ProbeOffsetCandidates {
            observed,
            offsets: vec![OffsetCandidates {
                range,
                observed,
                candidates: vec![(x, EditType::Substitution)],
            }],
            unusual: false,
        });
        let (out, corrected_range) = decide_probe(&probe, &corrector());
        assert_eq!(out.state, BarcodeSegmentState::ValidAfterCorrection);
        assert_eq!(out.sequence(), &x);
        assert_eq!(corrected_range, CorrectedBcRange::Probe(range));
    }

    // ─── `build_rescued_bam_record` record-level tests ──────────────────────
    //
    // Added in response to
    // https://github.com/10XDev/cellranger/pull/21129#discussion_r4099513707:
    // the rescued-BAM path had no record-level coverage. Several of these
    // assertions currently FAIL, demonstrating two known data-loss regressions
    // (https://github.com/10XDev/cellranger/pull/21129#discussion_r4099513676
    // and the missing GEX/feature-barcode mapping tags noted in the same
    // review) — they are intentionally left failing; fixing `build_bam_record`
    // is tracked separately.

    fn rescue_test_read_chunks() -> Vec<RnaChunk> {
        use cr_types::{ChemistryDef, ChemistryName, FastqMode, SampleDefBuilder};
        use fastq_set::FastqSet;
        use universal_io::UniversalPath;

        let chem = ChemistryDef::named(ChemistryName::ThreePrimeV1);
        let sample_def = SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
            .library_type(LibraryType::GeneExpression)
            .build();
        let fastqs = FastqSet {
            r1: UniversalPath::default(),
            r2: None,
            i1: None,
            i2: None,
            r1_interleaved: false,
        };
        vec![
            RnaChunk::new(
                &chem,
                &sample_def,
                None,
                LibraryType::GeneExpression,
                fastqs,
                "",
                0,
                0,
            )
            .unwrap(),
        ]
    }

    /// A single-R1, single-segment (`GelBeadOnly`) `RnaRead` fixture with four
    /// distinct, non-overlapping 8bp blocks: barcode, UMI, and cDNA (`r1_range`)
    /// each read from a different block, so a test can tell exactly which raw
    /// bytes a tag was sliced from.
    fn build_rescue_test_rna_read(
        segmented_barcode: SegmentedBarcode,
        library_type: LibraryType,
    ) -> RnaRead {
        use barcode::BarcodeConstruct::GelBeadOnly;
        use cr_types::UmiPart;
        use fastq::Record;
        use fastq_set::ReadHeader;
        use umi::Umi;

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
            fn write<W: std::io::Write>(&self, _: &mut W) -> std::io::Result<usize> {
                unimplemented!()
            }
        }
        // block0 [0,8) = barcode as `bc_range` sees it ("AAAAAAAA"); block1
        // [8,16) = "CCCCCCCC" (the true, corrected-offset bytes — never sliced
        // by `bc_range`, only referenced as the corrected segment's content);
        // block2 [16,24) = UMI ("GGGGGGGG"); block3 [24,32) = cDNA ("TTTTTTTT").
        let seq = b"AAAAAAAACCCCCCCCGGGGGGGGTTTTTTTT";
        let qual = b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
        let bc_range = RpRange::new(WhichRead::R1, 0, Some(8));
        let umi_range = RpRange::new(WhichRead::R1, 16, Some(8));
        let r1_range = RpRange::new(WhichRead::R1, 24, Some(8));
        RnaRead {
            read: fastq_set::ReadPair::new(
                [Some(Rec { seq, qual }), None, None, None],
                ReadHeader::KeepId,
            ),
            segmented_barcode,
            bc_range: GelBeadOnly(bc_range),
            umi: Umi::new(b"GGGGGGGG"),
            umi_parts: [UmiPart { range: umi_range }].into_iter().collect(),
            r1_range,
            r2_range: None,
            library_type,
            chunk_id: 0,
        }
    }

    /// Read a `String`-valued aux tag, panicking with a clear message if the
    /// record's tag isn't a string (rather than the opaque panic a bad
    /// `match` would give).
    fn aux_string(record: &Record, tag: &[u8]) -> Option<String> {
        match record.aux(tag) {
            Ok(Aux::String(s)) => Some(s.to_string()),
            Ok(other) => panic!("tag {tag:?} is not a string: {other:?}"),
            Err(_) => None,
        }
    }

    /// A minimal `Probe` fixture for `sorted_probes`, distinguished only by its
    /// id and gene — enough for `build_mapped_probe`'s `GX`/`GN`/`pr` tags.
    fn test_probe(id: &str, gene_id: &str, gene_name: &str) -> Probe {
        use transcriptome::Gene;

        Probe {
            probe_id: id.to_string(),
            probe_seq: String::new(),
            gene: Gene {
                id: gene_id.to_string(),
                name: gene_name.to_string(),
            },
            included: true,
            region: None,
            probe_type: cr_types::ProbeType::default(),
            ref_sequence_name: String::new(),
            ref_sequence_pos: None,
            cigar_string: String::new(),
            genome: cr_types::GenomeName::default(),
        }
    }

    /// A confidently-mapped GEX record should carry `tid`/`mapq` from the
    /// already-decided `MapClass`, the unmapped flag cleared, no `xf` extra-flags
    /// tag, a gene/probe mapping tag (`GX`) reconstructed via
    /// `build_mapped_probe` from `sorted_probes`, AND the carried `AS`/`NM` tags.
    #[test]
    fn rescued_bam_record_gex_mapped_reflects_mapping_and_tags() {
        use cr_types::ProbePair;
        let barcode = SegmentedBarcode::gel_bead_only(
            0,
            b"AAAAAAAA",
            BarcodeSegmentState::ValidBeforeCorrection,
        );
        let rna_read = build_rescue_test_rna_read(barcode, LibraryType::GeneExpression);
        let decided_mapping = DecidedMapping::Gex(MapClass::Mapped {
            probes: ProbePair::new(Some(3), None),
            mapq: 1,
            fallback: false,
        });
        let probes = [
            test_probe("PROBE0", "GENE0", "Gene0"),
            test_probe("PROBE1", "GENE1", "Gene1"),
            test_probe("PROBE2", "GENE2", "Gene2"),
            test_probe("PROBE3", "GENE3", "Gene3"),
        ];
        let sorted_probes: Vec<&Probe> = probes.iter().collect();
        let alignment_score = Some(AlignmentScore {
            alignment_score: 23,
            edit_distance: 1,
        });
        let read_chunks = rescue_test_read_chunks();
        let record = build_rescued_bam_record(
            rna_read,
            None,
            CorrectedBcRange::Unchanged,
            decided_mapping,
            alignment_score,
            &sorted_probes,
            None,
            &read_chunks,
        );

        assert_eq!(record.flags(), 0);
        assert_eq!(record.tid(), -1);
        assert_eq!(record.pos(), -1);
        assert_eq!(record.mapq(), 1);
        assert_eq!(record.cigar().iter().count(), 0);
        assert!(record.aux(b"xf").is_err());
        assert_eq!(aux_string(&record, b"GX").as_deref(), Some("GENE3"));
        // The carried alignment tags are the first aux tags, AS then NM.
        let aux: Vec<_> = record.aux_iter().map(Result::unwrap).take(2).collect();
        assert_eq!(aux[0], (&b"AS"[..], Aux::I32(23)));
        assert_eq!(aux[1], (&b"NM"[..], Aux::I32(1)));
    }

    /// A gap-align read whose LHS and RHS map to the same probe carries the
    /// decided MAPQ: 5 when its gap is out of spec, which the reconstructed
    /// `MappedProbe` cannot represent because it carries no gap, and 255 when
    /// confidently mapped.
    #[test]
    fn rescued_bam_record_gap_align_carries_mapq() {
        use cr_types::ProbePair;
        let probe = Probe {
            probe_type: cr_types::ProbeType::PairedGapAlign,
            ..test_probe("PROBE0", "GENE0", "Gene0")
        };
        let sorted_probes = [&probe];
        let read_chunks = rescue_test_read_chunks();
        for mapq in [MAPQ_GAP_MAPPED_NOT_WITHIN_MAX_ERR, MAPQ_CONF_MAPPED] {
            let barcode = SegmentedBarcode::gel_bead_only(
                0,
                b"AAAAAAAA",
                BarcodeSegmentState::ValidBeforeCorrection,
            );
            let record = build_rescued_bam_record(
                build_rescue_test_rna_read(barcode, LibraryType::GeneExpression),
                None,
                CorrectedBcRange::Unchanged,
                DecidedMapping::Gex(MapClass::Mapped {
                    probes: ProbePair::new(Some(0), Some(0)),
                    mapq,
                    fallback: false,
                }),
                Some(AlignmentScore {
                    alignment_score: 50,
                    edit_distance: 0,
                }),
                &sorted_probes,
                None,
                &read_chunks,
            );
            assert_eq!(record.mapq(), mapq);
            assert_eq!(aux_string(&record, b"GX").as_deref(), Some("GENE0"));
        }
    }

    /// Without duplicate information, a record has the raw UMI but neither the
    /// corrected UMI `UB` nor the extra flags `xf`, which `attach_tags` writes
    /// for sort-first reads.
    #[test]
    fn attach_tags_without_corrected_umi_omits_corrected_umi_and_extra_flags() {
        use cr_types::ProbePair;

        let barcode = SegmentedBarcode::gel_bead_only(
            0,
            b"AAAAAAAA",
            BarcodeSegmentState::ValidBeforeCorrection,
        );
        let probes = [test_probe("PROBE0", "GENE0", "Gene0")];
        let sorted_probes: Vec<&Probe> = probes.iter().collect();
        let read_chunks = rescue_test_read_chunks();

        let rna_read = build_rescue_test_rna_read(barcode, LibraryType::GeneExpression);
        // The fixture's UMI is a homopolymer, which is invalid and never gets `UB`.
        let umi_info = UmiInfo::new(
            umi::UmiSeq::from_bytes(b"ACGTACGT"),
            umi::UmiQual::from_bytes(b"IIIIIIII"),
        );
        assert!(umi_info.is_valid);
        let mapped_probe = build_mapped_probe(
            ProbePair::new(Some(0), None),
            AlignmentScore {
                alignment_score: 23,
                edit_distance: 1,
            },
            &sorted_probes,
        );
        let mut annotations =
            ReadAnnotations::from_mapped_probe(rna_read, mapped_probe, umi_info, 0);
        let read_group = &annotations.read.read_chunk(&read_chunks).read_group;
        annotations.attach_tags_without_corrected_umi(read_group);
        let record = annotations.primary.into_record();

        assert_eq!(aux_string(&record, b"UR").as_deref(), Some("ACGTACGT"));
        assert!(record.aux(b"UB").is_err());
        assert!(record.aux(b"xf").is_err());
    }

    /// A probe-mapped record without STAR carries the probe alignment's `AS` and
    /// `NM` as its first aux tags, ahead of the tags added by `attach_tags`,
    /// and an unmapped record carries neither.
    #[test]
    fn from_mapped_probe_emits_alignment_score_first() {
        let barcode = SegmentedBarcode::gel_bead_only(
            0,
            b"AAAAAAAA",
            BarcodeSegmentState::ValidBeforeCorrection,
        );
        let read_chunks = rescue_test_read_chunks();
        let probe = test_probe("PROBE0", "GENE0", "Gene0");
        let build_record = |mapped_probe: MappedProbe| {
            let rna_read = build_rescue_test_rna_read(barcode, LibraryType::GeneExpression);
            let umi_info = UmiInfo::new(rna_read.raw_umi_seq(), rna_read.raw_umi_qual());
            let mut annotations =
                ReadAnnotations::from_mapped_probe(rna_read, mapped_probe, umi_info, 0);
            annotations.attach_tags_without_corrected_umi(
                &annotations.read.read_chunk(&read_chunks).read_group,
            );
            annotations.primary.into_record()
        };

        // An exact LHS and a RHS with one mismatch.
        let record = build_record(MappedProbe::new(
            Some(MappedProbeHalf::new(probe.clone(), 25, 0, 0, 25)),
            Some(MappedProbeHalf::new(probe, 23, 1, 25, 50)),
        ));
        let aux: Vec<_> = record.aux_iter().map(Result::unwrap).collect();
        assert_eq!(aux[0], (&b"AS"[..], Aux::I32(48)));
        assert_eq!(aux[1], (&b"NM"[..], Aux::I32(1)));
        assert_eq!(aux.iter().filter(|(tag, _)| *tag == b"AS").count(), 1);
        assert_eq!(aux.iter().filter(|(tag, _)| *tag == b"NM").count(), 1);

        let record = build_record(MappedProbe::new(None, None));
        assert!(record.aux(b"AS").is_err());
        assert!(record.aux(b"NM").is_err());
    }

    /// A confidently-mapped feature-barcode record should carry its feature
    /// annotation tags (`fx`/`fr`/`fq`, mirroring
    /// `ALIGN_FIRST_PROCESS_READS::build_bam_record`'s
    /// `RecordAnnotation::FeatureExtracted` path). `build_rescued_bam_record`
    /// gets these by re-running `FeatureExtractor::match_read` on the carried
    /// read — see its doc comment for why that reproduces the same decision
    /// `decided_mapping` already made, rather than duplicating it.
    #[test]
    fn rescued_bam_record_feature_barcode_reflects_feature_tags() {
        use cr_types::{FeatureBarcodeType, FeatureReference, compute_feature_dist};
        use std::io::Cursor;
        use std::sync::Arc;

        let barcode = SegmentedBarcode::gel_bead_only(
            0,
            b"AAAAAAAA",
            BarcodeSegmentState::ValidBeforeCorrection,
        );
        let rna_read = build_rescue_test_rna_read(
            barcode,
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody),
        );
        // `build_rescue_test_rna_read`'s R1 is "AAAAAAAA...": a bare "(BC)"
        // pattern with sequence "AAAAAAAA" exactly matches block0.
        let fdf_csv = "id,name,read,pattern,sequence,feature_type\n\
             FB1,FeatureOne,R1,(BC),AAAAAAAA,Antibody Capture\n";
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
        let feature_extractor = FeatureExtractor::new(Arc::new(fref), Some(fdist)).unwrap();
        let decided_mapping = DecidedMapping::Fb(FbOutcome::ConfMapped { feature_idx: 0 });
        let read_chunks = rescue_test_read_chunks();
        let record = build_rescued_bam_record(
            rna_read,
            None,
            CorrectedBcRange::Unchanged,
            decided_mapping,
            None,
            &[],
            Some(&feature_extractor),
            &read_chunks,
        );

        assert!(record.aux(b"xf").is_err());
        assert_eq!(aux_string(&record, b"fx").as_deref(), Some("FB1"));
    }

    /// `corrected_barcode` overwrites `rna_read.segmented_barcode`, and
    /// `corrected_bc_range` (from `decide_shunted_barcode`/`decide_probe`)
    /// overwrites `rna_read.bc_range` — so `CR`/`CY` (sliced from `bc_range`)
    /// reflect the count-based corrector's *winning* VMB offset, not the
    /// pre-correction default offset `bc_range` was built from. This is the
    /// exact "variable-offset probe" scenario from
    /// https://github.com/10XDev/cellranger/pull/21129#discussion_r4099513676.
    #[test]
    fn rescued_bam_record_corrected_barcode_reflects_in_cr_cy() {
        use cr_types::UmiPart;
        use fastq::Record;
        use fastq_set::ReadHeader;
        use umi::Umi;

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
            fn write<W: std::io::Write>(&self, _: &mut W) -> std::io::Result<usize> {
                unimplemented!()
            }
        }

        // RTL-style addressing (`attach_rtl_tags` requires it, gated by
        // `has_probe_barcode()` on a `GelBeadAndProbe` `bc_range`): barcode +
        // UMI are addressed on the `R1` slot, the insert (`r1_range`) on `R2` —
        // regardless of physical file layout.
        //
        // R1 [0,8)   = gel-bead                                   ("AAAAAAAA")
        // R1 [8,16)  = probe, the *default* offset `bc_range` used ("TTTTTTTT")
        // R1 [16,24) = probe, the corrector's *winning* offset     ("CCCCCCCC")
        // R1 [24,32) = UMI                                        ("GGGGGGGG")
        // R2 [0,8)   = cDNA (`r1_range`)                          ("ACGTACGT")
        let r1_seq = b"AAAAAAAATTTTTTTTCCCCCCCCGGGGGGGG";
        let r1_qual = &[b'I'; 32];
        let r2_seq = b"ACGTACGT";
        let r2_qual = &[b'I'; 8];
        let gel_bead_range = RpRange::new(WhichRead::R1, 0, Some(8));
        let default_probe_range = RpRange::new(WhichRead::R1, 8, Some(8));
        let winning_probe_range = RpRange::new(WhichRead::R1, 16, Some(8));
        let umi_range = RpRange::new(WhichRead::R1, 24, Some(8));
        let r1_range = RpRange::new(WhichRead::R2, 0, Some(8));

        let observed_barcode = SegmentedBarcode::new(
            0,
            BarcodeConstruct::new_gel_bead_and_probe(
                seg(b"AAAAAAAA", BarcodeSegmentState::ValidBeforeCorrection),
                seg(b"TTTTTTTT", BarcodeSegmentState::Invalid),
            ),
        );
        let rna_read = RnaRead {
            read: fastq_set::ReadPair::new(
                [
                    Some(Rec {
                        seq: r1_seq,
                        qual: r1_qual,
                    }),
                    Some(Rec {
                        seq: r2_seq,
                        qual: r2_qual,
                    }),
                    None,
                    None,
                ],
                ReadHeader::KeepId,
            ),
            segmented_barcode: observed_barcode,
            bc_range: BarcodeConstruct::new_gel_bead_and_probe(gel_bead_range, default_probe_range),
            umi: Umi::new(b"GGGGGGGG"),
            umi_parts: [UmiPart { range: umi_range }].into_iter().collect(),
            r1_range,
            r2_range: None,
            library_type: LibraryType::GeneExpression,
            chunk_id: 0,
        };

        // The count-based corrector decided the probe segment at a different
        // offset than the fixture's default `bc_range` — exactly the VMB
        // scenario the review comment describes.
        let corrected_barcode = SegmentedBarcode::new(
            0,
            BarcodeConstruct::new_gel_bead_and_probe(
                seg(b"AAAAAAAA", BarcodeSegmentState::ValidBeforeCorrection),
                seg(b"CCCCCCCC", BarcodeSegmentState::ValidAfterCorrection),
            ),
        );
        let corrected_bc_range = CorrectedBcRange::Probe(winning_probe_range);
        let decided_mapping = DecidedMapping::Gex(MapClass::Unmapped);
        let read_chunks = rescue_test_read_chunks();
        let record = build_rescued_bam_record(
            rna_read,
            Some(corrected_barcode),
            corrected_bc_range,
            decided_mapping,
            None,
            &[],
            None,
            &read_chunks,
        );

        let cr = aux_string(&record, b"CR").unwrap();
        assert_eq!(
            cr, "AAAAAAAACCCCCCCC",
            "CR must reflect the gel-bead range plus the corrector's winning \
             probe offset, not the stale default bc_range \
             (see PR 21129 review comment about bc_range not being updated)"
        );
    }
}
