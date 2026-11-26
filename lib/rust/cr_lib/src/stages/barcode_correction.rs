//! Martian stage BARCODE_CORRECTION

use crate::barcode_correction_metrics::{
    BarcodeCorrectionMetrics, BarcodeCorrectionMetricsFormat, build_correction_summary,
};
use crate::barcode_sort::BarcodeOrder;
use crate::stages::make_correction_map::CorrectionMapFormat;
use crate::types::ReadShardFile;
use anyhow::Result;
use barcode::{
    Barcode, BarcodeConstruct, BarcodeCorrector, BarcodeSegment, BarcodeSegmentState, BcSegSeq,
    CorrectSubNotIndel, SegmentedBarcode, Whitelist, enumerate_one_edit_candidates,
};
use barcode_extensions::select_barcode_corrector;
use cr_bam::{ALN_BC_DISK_CHUNK_SZ, ALN_BC_ITEM_BUFFER_SZ, ALN_BC_SEND_BUFFER_SZ};
use cr_types::{
    BarcodeExtraction, BcSegmentCountFormat, ChemistryDefs, LibraryType, MergeSortedCounts,
    MetricsFile, OffsetCandidates, PerLibrarySortedBarcodeCounts, RnaRead, SortedBarcodeCountFile,
    SpatialCandidate, SpatialSearch, SpatialShunt, find_with_one_mismatch,
    write_sorted_counts_from_ordered_histogram,
};
use fastq_set::{ReadPair, ReadPart, RpRange, WhichRead, X12_CAPTURE_SEQ};
use itertools::{Itertools, izip};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::{FileTypeRead, FileTypeWrite, LazyFileTypeIO, LazyWrite};
use metric::{Histogram, Metric, OrderedHistogram, SimpleHistogram, TxHashMap};
use serde::{Deserialize, Serialize};
use shardio::{ShardWriter, UnsortedShardReader};
use std::ops::RangeInclusive;
use std::path::PathBuf;

#[derive(Deserialize, Clone, MartianStruct)]
pub struct BarcodeCorrectionStageInputs {
    pub invalid_uncorrected: Vec<ReadShardFile>,
    pub chemistry_defs: ChemistryDefs,
    pub barcode_segment_counts: BcSegmentCountFormat,
    pub barcode_counts: PerLibrarySortedBarcodeCounts,
    pub valid_read_metrics: BarcodeCorrectionMetricsFormat,
    pub correction_map: Option<CorrectionMapFormat>,
}

#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct BarcodeCorrectionChunkInputs {
    index: usize,
    count: usize,
}

#[derive(Serialize, Deserialize, MartianStruct)]
pub struct BarcodeCorrectionChunkOutputs {
    valid_shard: ReadShardFile,
    invalid_shard: ReadShardFile,
    corrected_barcode_counts: PerLibrarySortedBarcodeCounts,
    invalid_barcode_counts: SortedBarcodeCountFile,
    chunk_summary: BarcodeCorrectionMetricsFormat,
}

#[derive(Serialize, MartianStruct)]
pub struct BarcodeCorrectionStageOutputs {
    pub valid_corrected: Vec<ReadShardFile>,
    pub invalid: Vec<ReadShardFile>,
    pub summary: MetricsFile,
    pub corrected_barcode_counts: PerLibrarySortedBarcodeCounts,
    pub invalid_barcode_counts: SortedBarcodeCountFile,
}

pub const MAX_BC_CORRECT_CHUNKS_PER_GG: usize = 100;
pub const MIN_BC_CORRECT_READ_PAIRS_PER_CHUNK: usize = 500_000;

/// Return the position of a perfect match of a prefix of `query` to a suffix of `target`.
/// The match has no minimum length. One matching character is sufficient.
fn find_suffix_overlap_match(target: &[u8], query: &[u8]) -> Option<usize> {
    (1..=query.len()).rev().find_map(|query_len| {
        target
            .ends_with(&query[..query_len])
            .then_some(target.len() - query_len)
    })
}

/// The absolute probe-barcode offset search window: the chemistry's relative
/// `(min_offset, max_offset)` bounds shifted by the probe segment's default offset.
pub(crate) fn probe_offset_range(
    default_offset: i64,
    min_offset: i64,
    max_offset: i64,
) -> RangeInclusive<usize> {
    usize::try_from(default_offset + min_offset).unwrap()
        ..=usize::try_from(default_offset + max_offset).unwrap()
}

/// Return whether the molecule is unusual for Flex chemistry.
/// Return true if either the capture sequence is found in an unusual position
/// or the read contains two complete capture sequences
/// or the read contains a partial capture sequence at its end.
pub(crate) fn is_unusual_flex_molecule(
    r1_seq: &[u8],
    probe_barcode_offset_range: &RangeInclusive<usize>,
) -> bool {
    const MINIMUM_SUFFIX_MATCH: usize = 4;
    if find_suffix_overlap_match(r1_seq, X12_CAPTURE_SEQ.as_bytes())
        .is_some_and(|pos| r1_seq.len() - pos >= MINIMUM_SUFFIX_MATCH)
    {
        return true;
    }

    let Some(x12_pos) = find_with_one_mismatch(r1_seq, X12_CAPTURE_SEQ.as_bytes()) else {
        return false;
    };

    let barcode_pos = x12_pos + X12_CAPTURE_SEQ.len();
    !probe_barcode_offset_range.contains(&barcode_pos)
        || find_with_one_mismatch(&r1_seq[barcode_pos..], X12_CAPTURE_SEQ.as_bytes()).is_some()
}

/// Martian stage BARCODE_CORRECTION
/// Correct sequencing errors in barcodes, up to one mismatch.
pub struct BarcodeCorrection;

/// function to correct barcode in read
pub fn correct_barcode_in_read(
    rna_read: &mut RnaRead,
    extractor: Option<&BarcodeExtraction>,
    corrector_and_length_range: BarcodeConstruct<&(
        BarcodeCorrector,
        Option<std::ops::Range<usize>>,
    )>,
) {
    #[allow(clippy::enum_glob_use)]
    use BarcodeSegmentState::*;

    match extractor {
        None => {
            let bc_qual = rna_read.raw_bc_construct_qual();
            let corrector = corrector_and_length_range.map(|(corrector, _range)| corrector);

            for (segment, qual, corrector) in izip!(
                rna_read.segmented_barcode.segments_mut(),
                bc_qual,
                corrector
            ) {
                if !segment.is_valid() {
                    corrector.correct_barcode(segment, Some(qual));
                }
            }
        }

        Some(&BarcodeExtraction::VariableMultiplexingBarcode {
            min_offset,
            max_offset,
        }) => {
            // We should only ever have GelBeadAndProbe constructs in this case.
            let (corrector_gelbead, corrector_probe) = corrector_and_length_range
                .map(|(corrector, _range)| corrector)
                .gel_bead_and_probe();

            // Correct the gel-bead barcode.
            if !rna_read.segmented_barcode.segments().gel_bead().is_valid() {
                let gelbead_qual = rna_read.raw_bc_construct_qual().gel_bead();
                corrector_gelbead.correct_barcode(
                    rna_read.segmented_barcode.segments_mut().gel_bead(),
                    Some(gelbead_qual),
                );
            }

            // Nothing to do for the probe barcode if it is already valid.
            if rna_read.segmented_barcode.segments().probe().is_valid() {
                return;
            }

            // Correct the probe barcode.
            let default_bc_range = rna_read.bc_range().probe();
            let default_bc_range_offset = default_bc_range.offset() as i64;
            let probe_barcode_offset_range =
                probe_offset_range(default_bc_range_offset, min_offset, max_offset);

            if default_bc_range.read() == WhichRead::R1
                && is_unusual_flex_molecule(
                    rna_read.raw_illumina_read1_seq(),
                    &probe_barcode_offset_range,
                )
            {
                // Discard the read because the molecule has unusual structure.
                rna_read.segmented_barcode.segments_mut().probe().state = InvalidStructure;
                return;
            }

            // Correct the probe barcode, taking variable position into account.
            // Enumeration of the per-offset one-edit candidates is count-free and
            // separate from the count-based decision, so the same decision can be
            // taken later on a serialized candidate set without the read.
            let offset_candidates = enumerate_offsets(
                rna_read.readpair(),
                default_bc_range.read(),
                default_bc_range.len(),
                probe_barcode_offset_range,
                corrector_probe.whitelist(),
            );
            let Some((corrected_range, corrected_seg)) =
                decide_offsets(&offset_candidates, corrector_probe.bc_counts())
            else {
                return;
            };

            // Set the position of the raw barcode, whether or not it's a valid correction.
            rna_read.bc_range = BarcodeConstruct::new_gel_bead_and_probe(
                rna_read.bc_range.gel_bead(),
                corrected_range,
            );

            // The winning offset's `observed` segment is exactly the read's raw
            // bytes at `corrected_range`, so `finalize_probe_segment` reproduces the
            // raw-sequence override for indel/ambiguous corrections without the read
            // — the same call RESCUE_SHUNTED_READS makes on the serialized offsets.
            *rna_read.segmented_barcode.segments_mut().probe() =
                finalize_probe_segment(&offset_candidates, corrected_range, corrected_seg);
        }

        Some(BarcodeExtraction::JointBc1Bc2 {
            min_offset,
            max_offset,
        }) => {
            let valid = rna_read.segmented_barcode.segments_valid().array_vec();
            assert_eq!(valid.len(), 2);
            // Both segments already valid — nothing to correct.
            if valid[0] && valid[1] {
                return;
            }
            let length_ranges =
                corrector_and_length_range
                    .segments()
                    .map(|(_corrector, length)| {
                        length
                            .clone()
                            .expect("JointBc1Bc2 corrector has a whitelist length range")
                    });
            let correctors = corrector_and_length_range
                .segments()
                .map(|(corrector, _length)| corrector);
            let shunt = enumerate_joint_bc1_bc2(
                rna_read.readpair(),
                rna_read.bc_range(),
                (valid[0], valid[1]),
                length_ranges,
                *min_offset,
                *max_offset,
                rna_read.segmented_barcode.segments(),
            );
            let (barcode, bc_range) =
                decide_joint_bc1_bc2(rna_read.segmented_barcode.gem_group(), &shunt, correctors);
            rna_read.segmented_barcode = barcode;
            rna_read.bc_range = BarcodeConstruct::SpatialSegmented(bc_range);
        }
    }
}

/// Count-free enumeration of the `JointBc1Bc2` (Visium HD) correction search
/// candidates. The searched sub-ranges depend only on the read length, the offset
/// window, and the per-segment whitelist length ranges — not on the count prior — so
/// the winning correction is decided later against the count-built corrector via
/// [`decide_joint_bc1_bc2`], whether inline or (read-free) in `RESCUE_SHUNTED_READS`.
///
/// `length_ranges` and `default_segments` are `segment1` = col, `segment2` = row.
/// `valid` is `(segment1_valid, segment2_valid)`; the both-valid case is not searched
/// (nothing to correct).
pub fn enumerate_joint_bc1_bc2(
    read: &ReadPair,
    bc_range: BarcodeConstruct<RpRange>,
    valid: (bool, bool),
    length_ranges: [std::ops::Range<usize>; 2],
    min_offset: usize,
    max_offset: usize,
    default_segments: BarcodeConstruct<BarcodeSegment>,
) -> SpatialShunt {
    let default_segments = default_segments.segments();
    let default_ranges = bc_range.segments();
    let range_vec = default_ranges;
    let which_read = range_vec[0].read();
    let read_len = read.len(which_read).unwrap();

    const SEARCH_PADDING: usize = 1;
    let search_range = |length_range: std::ops::Range<usize>| -> std::ops::Range<usize> {
        length_range.start.saturating_sub(SEARCH_PADDING)
            ..(length_range.end + SEARCH_PADDING).min(read_len)
    };
    let extract = |range: RpRange| -> Option<SpatialCandidate> {
        read.get_range(range, ReadPart::Seq)
            .map(|seq| SpatialCandidate {
                range,
                observed: BcSegSeq::from_bytes(seq),
            })
    };
    let lengths = length_ranges;

    let search = match valid {
        (true, false) => {
            // segment1 (col) valid; search segment2 (row) from the end of segment1.
            let bc1_end = range_vec[0].offset() + range_vec[0].len().unwrap();
            let candidates = search_range(lengths[1].clone())
                .filter_map(|len2| extract(RpRange::new(which_read, bc1_end, Some(len2))))
                .collect();
            SpatialSearch::Segment2 { candidates }
        }
        (false, true) => {
            // segment2 (row) valid; search segment1 (col) ending right before it.
            let bc2_start = range_vec[1].offset();
            let max_bc1_length = lengths[0].end + SEARCH_PADDING - 1;
            let candidates = (min_offset..=max_offset)
                .filter_map(|offset| {
                    extract(RpRange::new(
                        which_read,
                        offset,
                        Some((bc2_start - offset).min(max_bc1_length)),
                    ))
                })
                .collect();
            SpatialSearch::Segment1 { candidates }
        }
        (false, false) => {
            // Joint search over (offset, len1, len2), padding both lengths by 1. Every
            // candidate whose combined span fits the read is readable, so `extract`
            // succeeds; the count-based decision scores each against the corrector.
            let len1_range = lengths[0].clone();
            let len2_range = lengths[1].clone();
            let candidates = (min_offset..=max_offset)
                .flat_map(|offset| {
                    search_range(len1_range.clone())
                        .cartesian_product(search_range(len2_range.clone()))
                        .filter(move |&(len1, len2)| offset + len1 + len2 <= read_len)
                        .map(move |(len1, len2)| {
                            (
                                RpRange::new(which_read, offset, Some(len1)),
                                RpRange::new(which_read, offset + len1, Some(len2)),
                            )
                        })
                })
                .map(|(r1, r2)| {
                    (
                        extract(r1).expect("joint bc1 range within read is readable"),
                        extract(r2).expect("joint bc2 range within read is readable"),
                    )
                })
                .collect();
            SpatialSearch::Both { candidates }
        }
        (true, true) => SpatialSearch::Both {
            candidates: Vec::new(),
        },
    };

    SpatialShunt {
        default_ranges,
        default_segments,
        search,
    }
}

/// Reproduce the count-based `JointBc1Bc2` (Visium HD) correction on the enumerated
/// candidates, using the count-built per-segment correctors (`segment1` = col,
/// `segment2` = row). Returns the corrected segments and their ranges; a segment with
/// no correcting candidate keeps its extracted default (leaving the barcode invalid).
pub fn decide_joint_bc1_bc2(
    gem_group: u16,
    shunt: &SpatialShunt,
    correctors: [&BarcodeCorrector; 2],
) -> (SegmentedBarcode, [RpRange; 2]) {
    const LARGE_DISTANCE: u16 = 1_000;
    let corr = correctors;
    let mut segments = shunt.default_segments;
    let mut ranges = shunt.default_ranges;
    match &shunt.search {
        SpatialSearch::Segment2 { candidates } => {
            if let Some((range, segment, _)) = candidates
                .iter()
                .filter_map(|c| try_correct_observed(c, corr[1]))
                .min_by_key(|(_, _, dist)| *dist)
            {
                ranges[1] = range;
                segments[1] = segment;
            }
        }
        SpatialSearch::Segment1 { candidates } => {
            if let Some((range, segment, _)) = candidates
                .iter()
                .filter_map(|c| try_correct_observed(c, corr[0]))
                .min_by_key(|(_, _, dist)| *dist)
            {
                ranges[0] = range;
                segments[0] = segment;
            }
        }
        SpatialSearch::Both { candidates } => {
            if let Some((r1, r2)) = candidates
                .iter()
                .map(|(c1, c2)| {
                    (
                        try_correct_observed(c1, corr[0]),
                        try_correct_observed(c2, corr[1]),
                    )
                })
                .min_by_key(|(o1, o2)| {
                    o1.as_ref().map_or(LARGE_DISTANCE, |(_, _, d)| *d)
                        + o2.as_ref().map_or(LARGE_DISTANCE, |(_, _, d)| *d)
                })
            {
                if let Some((range, segment, _)) = r1 {
                    ranges[0] = range;
                    segments[0] = segment;
                }
                if let Some((range, segment, _)) = r2 {
                    ranges[1] = range;
                    segments[1] = segment;
                }
            }
        }
    }
    (
        SegmentedBarcode::new(gem_group, BarcodeConstruct::SpatialSegmented(segments)),
        ranges,
    )
}

/// Correct one observed spatial segment against the count-built corrector
/// (`CorrectionMap`), mirroring the inline read-driven correction without the read.
/// Quality is ignored by the spatial corrector, so `None` is passed.
fn try_correct_observed(
    candidate: &SpatialCandidate,
    corrector: &BarcodeCorrector,
) -> Option<(RpRange, BarcodeSegment, u16)> {
    let mut bc =
        BarcodeSegment::with_sequence(candidate.observed.seq(), BarcodeSegmentState::Invalid);
    corrector
        .correct_barcode(&mut bc, None)
        .map(|dist| (candidate.range, bc, dist))
}

/// Enumerate, count-free, the probe-barcode one-edit candidates at every offset
/// in the VMB search window.
///
/// An offset whose sub-range cannot be read is skipped; every readable offset
/// carries its raw candidate list (possibly empty) for [`decide_offsets`] to
/// weigh. The probe corrector is [`CorrectSubNotIndel`], whose count-based
/// decision is exactly [`enumerate_one_edit_candidates`] followed by
/// [`CorrectSubNotIndel::decide`]. The [`OffsetCandidates`] output is a read-free
/// value, serialized onto the shunt record for `RESCUE_SHUNTED_READS`.
pub(crate) fn enumerate_offsets(
    read: &ReadPair,
    which_read: WhichRead,
    len: Option<usize>,
    offset_range: RangeInclusive<usize>,
    whitelist: &Whitelist,
) -> Vec<OffsetCandidates> {
    offset_range
        .filter_map(|offset| {
            let range = RpRange::new(which_read, offset, len);
            let seq = read.get_range(range, ReadPart::Seq)?;
            let observed = BarcodeSegment::with_sequence(seq, BarcodeSegmentState::Invalid);
            let candidates = enumerate_one_edit_candidates(whitelist, observed.sequence());
            Some(OffsetCandidates {
                range,
                observed,
                candidates,
            })
        })
        .collect()
}

/// Apply the count prior to a [`enumerate_offsets`] candidate set and select the
/// corrected probe segment — the *decide* half of the VMB probe correction.
///
/// Decides each offset via [`CorrectSubNotIndel::decide`] (dropping offsets with
/// no whitelist neighbour), coalesces consecutive surviving corrections that
/// resolve to the same sequence (preferring the substitution over the indel
/// correction), and takes at most one — flagging the first as `InvalidAmbiguous`
/// when several survive. Returns `None` when no offset corrects.
pub(crate) fn decide_offsets(
    offsets: &[OffsetCandidates],
    bc_counts: &SimpleHistogram<BcSegSeq>,
) -> Option<(RpRange, BarcodeSegment)> {
    #[allow(clippy::enum_glob_use)]
    use BarcodeSegmentState::*;

    let corrections = offsets
        .iter()
        .filter_map(|oc| {
            let (segment, dist) =
                CorrectSubNotIndel::decide(oc.observed, &oc.candidates, bc_counts)?;
            assert_eq!(dist, 1);
            Some((oc.range, segment))
        })
        .coalesce(|x, y| {
            // Merge consecutive surviving corrections that resolve to the same
            // barcode sequence, preferring the substitution over the indel correction.
            if x.1.content != y.1.content {
                return Err((x, y));
            }
            Ok(match (x.1.state, y.1.state) {
                (InvalidAmbiguous, InvalidAmbiguous)
                | (ValidAfterCorrection, ValidAfterCorrection | InvalidIndel)
                | (InvalidIndel, InvalidIndel) => x,
                (InvalidIndel, ValidAfterCorrection) => y,
                (
                    NotChecked
                    | ValidBeforeCorrection
                    | Invalid
                    | InvalidAmbiguous
                    | InvalidStructure,
                    _,
                )
                | (
                    _,
                    NotChecked
                    | ValidBeforeCorrection
                    | Invalid
                    | InvalidAmbiguous
                    | InvalidStructure,
                ) => {
                    unreachable!("Unexpected barcode state: {x:?} {y:?}")
                }
            })
        });

    match corrections.at_most_one() {
        // No matches
        Ok(None) => None,
        // One match
        Ok(Some(correction)) => Some(correction),
        // Multiple matches: return the position of the first, but flag ambiguous.
        Err(mut iter) => {
            let (corrected_range, corrected_seg) = iter.next().unwrap();
            Some((
                corrected_range,
                BarcodeSegment {
                    content: corrected_seg.content,
                    state: InvalidAmbiguous,
                },
            ))
        }
    }
}

/// Produce the final probe segment from a [`decide_offsets`] result.
///
/// A `ValidAfterCorrection` correction carries the corrected whitelist sequence
/// verbatim. An `InvalidIndel`/`InvalidAmbiguous` correction keeps the raw
/// observed sequence at the winning offset — recovered from that offset's
/// `observed` segment, which is exactly the read's bytes at `range`. So the inline
/// path (which has the read) and `RESCUE_SHUNTED_READS` (which has only the
/// serialized offsets) produce an identical segment.
pub(crate) fn finalize_probe_segment(
    offsets: &[OffsetCandidates],
    range: RpRange,
    seg: BarcodeSegment,
) -> BarcodeSegment {
    #[allow(clippy::enum_glob_use)]
    use BarcodeSegmentState::*;
    match seg.state {
        ValidAfterCorrection => seg,
        InvalidIndel | InvalidAmbiguous => {
            let content = offsets
                .iter()
                .find(|oc| oc.range == range)
                .expect("winning offset is one of the enumerated offsets")
                .observed
                .content;
            BarcodeSegment {
                content,
                state: seg.state,
            }
        }
        NotChecked | ValidBeforeCorrection | Invalid | InvalidStructure => {
            unreachable!("Unexpected barcode state: {:?}", seg.state)
        }
    }
}

#[make_mro(volatile = strict)]
impl MartianStage for BarcodeCorrection {
    type StageInputs = BarcodeCorrectionStageInputs;
    type StageOutputs = BarcodeCorrectionStageOutputs;
    type ChunkInputs = BarcodeCorrectionChunkInputs;
    type ChunkOutputs = BarcodeCorrectionChunkOutputs;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        // Figure out how many chunks to create.
        let n = UnsortedShardReader::<RnaRead, BarcodeOrder>::len(&args.invalid_uncorrected)?;
        let num_chunks =
            (n / MIN_BC_CORRECT_READ_PAIRS_PER_CHUNK).clamp(1, MAX_BC_CORRECT_CHUNKS_PER_GG);
        let chunk_size = n.div_ceil(num_chunks);
        Ok((0..num_chunks)
            .map(|n| {
                (
                    BarcodeCorrectionChunkInputs {
                        index: n,
                        count: chunk_size,
                    },
                    Resource::with_mem_gb(5),
                )
            })
            .collect::<StageDef<_>>()
            .join_resource(Resource::with_mem_gb(4)))
    }

    fn main(
        &self,
        args: Self::StageInputs,
        chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        let valid_shard: ReadShardFile = rover.make_path("valid_shard");
        let invalid_shard: ReadShardFile = rover.make_path("invalid_shard");

        let mut reader =
            UnsortedShardReader::<RnaRead, BarcodeOrder>::open_set(&args.invalid_uncorrected);

        // Seek to the start of this chunk.
        reader.skip_lazy(chunk_args.index * chunk_args.count)?;

        let mut valid_writer: ShardWriter<RnaRead, BarcodeOrder> = ShardWriter::with_compressor(
            &valid_shard,
            ALN_BC_SEND_BUFFER_SZ,
            ALN_BC_DISK_CHUNK_SZ,
            ALN_BC_ITEM_BUFFER_SZ,
            shardio::Compressor::Lz4,
        )?;
        let mut valid_sender = valid_writer.get_sender();

        let mut invalid_writer: ShardWriter<RnaRead, BarcodeOrder> = ShardWriter::with_compressor(
            &invalid_shard,
            ALN_BC_SEND_BUFFER_SZ,
            ALN_BC_DISK_CHUNK_SZ,
            ALN_BC_ITEM_BUFFER_SZ,
            shardio::Compressor::Lz4,
        )?;
        let mut invalid_sender = invalid_writer.get_sender();

        let mut bc_counts_corrected: TxHashMap<LibraryType, OrderedHistogram<Barcode>> =
            TxHashMap::default();
        let mut bc_counts_invalid = OrderedHistogram::default();

        let mut metrics = BarcodeCorrectionMetrics::default();

        let bc_segment_counts = args.barcode_segment_counts.read()?;

        let mut per_lib_correction_map = args
            .correction_map
            .map(|f| f.read())
            .transpose()?
            .unwrap_or_default();

        let extractors_and_correctors: TxHashMap<_, _> = bc_segment_counts
            .into_iter()
            .map(|(library_type, counts)| {
                let chemistry_def = &args.chemistry_defs[&library_type];
                let extractor = chemistry_def.barcode_extraction();
                let whitelist_spec = chemistry_def.barcode_whitelist_spec();
                let whitelist = chemistry_def.barcode_whitelist()?;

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

        for rna_read in reader.take(chunk_args.count) {
            let mut rna_read = rna_read?;
            let (extractor, corrector) = &extractors_and_correctors[&rna_read.library_type];
            correct_barcode_in_read(&mut rna_read, *extractor, corrector.as_ref());

            metrics.visit_processed_read(&mut rna_read);
            let bc = rna_read.barcode();
            if bc.is_valid() {
                bc_counts_corrected
                    .entry(rna_read.library_type)
                    .or_default()
                    .observe(&bc);
                valid_sender.send(rna_read)?;
            } else {
                bc_counts_invalid.observe_owned(bc);
                invalid_sender.send(rna_read)?;
            }
        }
        valid_sender.finished()?;
        valid_writer.finish()?;
        invalid_sender.finished()?;
        invalid_writer.finish()?;

        let chunk_summary: BarcodeCorrectionMetricsFormat = rover.make_path("chunk_summary");
        chunk_summary.write(&metrics)?;

        let corrected_barcode_counts =
            PerLibrarySortedBarcodeCounts::write_histograms(&bc_counts_corrected, |lib_type| {
                rover.make_path(format!("{lib_type}_sorted_barcode_counts"))
            })?;

        let invalid_barcode_counts = write_sorted_counts_from_ordered_histogram(
            &bc_counts_invalid,
            &rover.make_path::<PathBuf>("invalid_barcode_counts"),
        )?;

        Ok(BarcodeCorrectionChunkOutputs {
            valid_shard,
            invalid_shard,
            corrected_barcode_counts,
            invalid_barcode_counts,
            chunk_summary,
        })
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        // Merge the original valid and corrected barcode counts.
        let corrected_barcode_counts = PerLibrarySortedBarcodeCounts::merge(
            chunk_outs
                .iter()
                .map(|c| c.corrected_barcode_counts.clone())
                .chain(std::iter::once(args.barcode_counts)),
            |lib_type| rover.make_path(format!("{lib_type}_corrected_barcode_counts")),
        )?;

        let mut metrics = args.valid_read_metrics.read()?;
        for chunk_out in &chunk_outs {
            metrics.merge(chunk_out.chunk_summary.read()?);
        }

        let summary = build_correction_summary(&rover, metrics, &corrected_barcode_counts)?;

        let invalid_barcode_counts = merge_invalid_barcode_counts(&chunk_outs, &rover)?;

        let (valid_corrected, invalid) = chunk_outs
            .into_iter()
            .map(|x| (x.valid_shard, x.invalid_shard))
            .unzip();
        Ok(BarcodeCorrectionStageOutputs {
            valid_corrected,
            invalid,
            summary,
            corrected_barcode_counts,
            invalid_barcode_counts,
        })
    }
}

/// Merge all invalid barcode counts from all chunks.
///
/// The barcode counts must have been written in sorted order for this merge
/// to work properly.
fn merge_invalid_barcode_counts(
    chunks: &[BarcodeCorrectionChunkOutputs],
    rover: &MartianRover,
) -> Result<SortedBarcodeCountFile> {
    let f: SortedBarcodeCountFile = rover.make_path("invalid_barcode_counts");
    let mut writer = f.lazy_writer()?;
    // Merge all invalid barcode counts.
    // These were written in sorted order, so we can group their merged iterators
    // without extra allocations.
    for result in MergeSortedCounts::from_readers(
        chunks
            .iter()
            .map(|c| c.invalid_barcode_counts.lazy_reader())
            .try_collect()?,
    ) {
        writer.write_item(&result?)?;
    }
    writer.finish()?;
    Ok(f)
}

#[cfg(test)]
mod tests {
    use super::*;
    use barcode::EditType;
    use fastq::Record;
    use fastq_set::{ReadHeader, ReadPair};
    use metric::TxHashSet;

    fn plain_whitelist(seqs: &[&[u8]]) -> Whitelist {
        let mut wl = TxHashSet::default();
        for s in seqs {
            wl.insert(BcSegSeq::from_bytes(s));
        }
        Whitelist::Plain(wl)
    }

    /// Build a single-end `ReadPair` whose R1 carries `r1`.
    fn read_with_r1(r1: &[u8]) -> ReadPair {
        struct Rec<'a> {
            seq: &'a [u8],
        }
        impl Record for Rec<'_> {
            fn seq(&self) -> &[u8] {
                self.seq
            }
            fn head(&self) -> &[u8] {
                &b"h"[..]
            }
            fn qual(&self) -> &[u8] {
                // Uniform high quality; enumerate_offsets reads only the sequence.
                self.seq
            }
            fn write<W: std::io::Write>(&self, _: &mut W) -> std::io::Result<usize> {
                unimplemented!()
            }
        }
        ReadPair::new(
            [Some(Rec { seq: r1 }), None, None, None],
            ReadHeader::KeepId,
        )
    }

    fn seg(seq: &[u8], state: BarcodeSegmentState) -> BarcodeSegment {
        BarcodeSegment::with_sequence(seq, state)
    }

    /// enumerate_offsets + decide_offsets compose to the count-based correction:
    /// a probe one substitution off a whitelist entry corrects to it, and offsets
    /// whose window runs off the read are skipped.
    #[test]
    fn enumerate_then_decide_corrects_single_offset() {
        let wl = plain_whitelist(&[b"ACGTACGT"]);
        // R1: "ACGTACGA" (last base A instead of T) → one substitution off.
        let read = read_with_r1(b"ACGTACGA");
        let counts = SimpleHistogram::default();

        // Window [0, 1]: offset 0 is readable (len 8), offset 1 overruns → skipped.
        let offsets = enumerate_offsets(&read, WhichRead::R1, Some(8), 0..=1, &wl);
        assert_eq!(offsets.len(), 1, "offset 1 (len 8) overruns the read");
        assert!(
            offsets[0]
                .candidates
                .iter()
                .any(|&(seq, edit)| seq == BcSegSeq::from_bytes(b"ACGTACGT")
                    && edit == EditType::Substitution),
            "the whitelist neighbour must be enumerated as a substitution",
        );

        let (range, segment) = decide_offsets(&offsets, &counts).expect("a correction");
        assert_eq!(range, RpRange::new(WhichRead::R1, 0, Some(8)));
        assert_eq!(segment.state, BarcodeSegmentState::ValidAfterCorrection);
        assert_eq!(segment.sequence(), &BcSegSeq::from_bytes(b"ACGTACGT"));
    }

    /// Consecutive corrections resolving to the *same* sequence coalesce into
    /// one, keeping the substitution correction over the indel correction.
    #[test]
    fn decide_offsets_coalesces_substitution_over_indel() {
        let counts = SimpleHistogram::default();
        let x = BcSegSeq::from_bytes(b"ACGTACGT");
        let observed = seg(b"ACGTACGA", BarcodeSegmentState::Invalid);
        let offsets = vec![
            OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 0, Some(8)),
                observed,
                candidates: vec![(x, EditType::Substitution)],
            },
            OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 1, Some(8)),
                observed,
                candidates: vec![(x, EditType::Deletion)],
            },
        ];
        let (range, segment) = decide_offsets(&offsets, &counts).expect("a correction");
        // The substitution offset (0) wins the coalesce.
        assert_eq!(range, RpRange::new(WhichRead::R1, 0, Some(8)));
        assert_eq!(segment.state, BarcodeSegmentState::ValidAfterCorrection);
        assert_eq!(segment.sequence(), &BcSegSeq::from_bytes(b"ACGTACGT"));
    }

    /// The substitution-over-indel preference is order-independent: when the
    /// indel correction comes first, the later substitution still wins the
    /// coalesce (the non-symmetric `(InvalidIndel, ValidAfterCorrection) => y`
    /// arm), and the result carries the substitution offset's range.
    #[test]
    fn decide_offsets_coalesce_prefers_substitution_when_indel_comes_first() {
        let counts = SimpleHistogram::default();
        let x = BcSegSeq::from_bytes(b"ACGTACGT");
        let observed = seg(b"ACGTACGA", BarcodeSegmentState::Invalid);
        let offsets = vec![
            OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 0, Some(8)),
                observed,
                candidates: vec![(x, EditType::Deletion)],
            },
            OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 1, Some(8)),
                observed,
                candidates: vec![(x, EditType::Substitution)],
            },
        ];
        let (range, segment) = decide_offsets(&offsets, &counts).expect("a correction");
        // The substitution offset (1) wins even though the indel offset (0) is first.
        assert_eq!(range, RpRange::new(WhichRead::R1, 1, Some(8)));
        assert_eq!(segment.state, BarcodeSegmentState::ValidAfterCorrection);
        assert_eq!(segment.sequence(), &BcSegSeq::from_bytes(b"ACGTACGT"));
    }

    /// When distinct-sequence corrections survive at more than one offset, the
    /// result is flagged `InvalidAmbiguous` at the first offset's position.
    #[test]
    fn decide_offsets_flags_ambiguous_when_multiple_survive() {
        let counts = SimpleHistogram::default();
        let observed = seg(b"ACGTACGA", BarcodeSegmentState::Invalid);
        let offsets = vec![
            OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 0, Some(8)),
                observed,
                candidates: vec![(BcSegSeq::from_bytes(b"ACGTACGT"), EditType::Substitution)],
            },
            OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 1, Some(8)),
                observed,
                candidates: vec![(BcSegSeq::from_bytes(b"TTTTTTTT"), EditType::Substitution)],
            },
        ];
        let (range, segment) = decide_offsets(&offsets, &counts).expect("an ambiguous correction");
        assert_eq!(range, RpRange::new(WhichRead::R1, 0, Some(8)));
        assert_eq!(segment.state, BarcodeSegmentState::InvalidAmbiguous);
    }

    /// No whitelist neighbour at any offset ⇒ no correction.
    #[test]
    fn decide_offsets_returns_none_without_candidates() {
        let counts = SimpleHistogram::default();
        let offsets = vec![OffsetCandidates {
            range: RpRange::new(WhichRead::R1, 0, Some(8)),
            observed: seg(b"ACGTACGA", BarcodeSegmentState::Invalid),
            candidates: vec![],
        }];
        assert!(decide_offsets(&offsets, &counts).is_none());
    }

    /// `finalize_probe_segment` passes a substitution correction through verbatim,
    /// and rebuilds an indel/ambiguous correction from the winning offset's raw
    /// observed sequence — so RESCUE_SHUNTED_READS (which has only the serialized
    /// offsets) reconstructs the exact segment the inline path (which has the read)
    /// produces.
    #[test]
    fn finalize_probe_segment_overrides_indel_ambiguous_with_raw_observed() {
        let x = BcSegSeq::from_bytes(b"ACGTACGT");
        let raw0 = seg(b"ACGTACGA", BarcodeSegmentState::Invalid);
        let raw1 = seg(b"ACGTACGC", BarcodeSegmentState::Invalid);
        let offsets = vec![
            OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 0, Some(8)),
                observed: raw0,
                candidates: vec![(x, EditType::Substitution)],
            },
            OffsetCandidates {
                range: RpRange::new(WhichRead::R1, 1, Some(8)),
                observed: raw1,
                candidates: vec![(x, EditType::Deletion)],
            },
        ];

        // ValidAfterCorrection carries the corrected whitelist sequence verbatim.
        let valid = seg(b"ACGTACGT", BarcodeSegmentState::ValidAfterCorrection);
        assert_eq!(
            finalize_probe_segment(&offsets, RpRange::new(WhichRead::R1, 0, Some(8)), valid),
            valid,
        );

        // An indel correction keeps the raw observed sequence at the winning offset.
        let indel = seg(b"ACGTACGT", BarcodeSegmentState::InvalidIndel);
        let out = finalize_probe_segment(&offsets, RpRange::new(WhichRead::R1, 1, Some(8)), indel);
        assert_eq!(out.state, BarcodeSegmentState::InvalidIndel);
        assert_eq!(out.sequence(), &BcSegSeq::from_bytes(b"ACGTACGC"));

        // An ambiguous correction is overridden the same way, from its offset.
        let amb = seg(b"ACGTACGT", BarcodeSegmentState::InvalidAmbiguous);
        let out = finalize_probe_segment(&offsets, RpRange::new(WhichRead::R1, 0, Some(8)), amb);
        assert_eq!(out.state, BarcodeSegmentState::InvalidAmbiguous);
        assert_eq!(out.sequence(), &BcSegSeq::from_bytes(b"ACGTACGA"));
    }
}
