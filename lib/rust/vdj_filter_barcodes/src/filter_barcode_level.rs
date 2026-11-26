use crate::filter_log::{AsmCellFilter, FilterLogEntry, FilterLogger, LowConfidenceReason};
use crate::pack_dna::pack_bases_80;
use anyhow::Result;
use barcode::{BarcodeId, BcSegSeq};
use bio::alignment::distance::simd::hamming;
use cr_lib::map_multiplexing_seq_to_id;
use debruijn::dna_string::DnaString;
use metric::{TxHashMap, TxHashSet};
use serde::{Deserialize, Serialize};
use std::borrow::Borrow;
use std::cmp::{max, min};
use std::collections::{HashMap, HashSet};
use std::iter::zip;
use std::ops::Range;
use vdj_ann::ContigAnnotation;
use vdj_asm_utils::{BarcodeDataBrief, ContigChimeraData, ContigJunctionData};
use vdj_types::{VdjChain, VdjRegion};

const MIN_PREFIX_MATCH: usize = 25;

/// Chain group for chimeric pair detection and source-map construction.
/// Heavy chains carry a D segment; all others are light.
#[derive(PartialEq, Eq)]
enum ChainGroup {
    Heavy,
    Light,
}

impl ChainGroup {
    fn from_chain(chain: VdjChain) -> Self {
        match chain {
            VdjChain::IGH | VdjChain::TRB | VdjChain::TRD => ChainGroup::Heavy,
            VdjChain::IGK | VdjChain::IGL | VdjChain::TRA | VdjChain::TRG => ChainGroup::Light,
        }
    }
}
/// Maximum allowed ratio of non-dominant to dominant UMI count within a chimeric group for a
/// contig to be filtered. Contigs with a ratio at or above this threshold are kept even when a
/// cross-barcode source is confirmed, as a high ratio is inconsistent with insert-priming chimerism
/// and more consistent with a true cell multiplet.
const MAX_NON_DOMINANT_UMI_RATIO: f64 = 0.5;

/// Count how many bases match in the common prefix while allowing a bounded number of mismatches.
/// Return the number of characters before the first mismatch exceeds `allowed_mismatches`.
fn count_prefix_matches_allowing_mismatches(
    seq1: &[u8],
    seq2: &[u8],
    allowed_mismatches: usize,
) -> usize {
    let mut mismatch_count = 0;
    let mut score = 0;
    for (a, b) in zip(seq1, seq2) {
        if a != b {
            mismatch_count += 1;
            if mismatch_count > allowed_mismatches {
                return score;
            }
        }
        score += 1;
    }
    score
}

/// Compute the length of the matching prefix between two contig annotations.
pub fn compute_prefix_matches(ann_i: &ContigAnnotation, ann_j: &ContigAnnotation) -> usize {
    const ALLOWED_MISMATCHES: usize = 1;

    match (
        ann_i.get_region(VdjRegion::V),
        ann_j.get_region(VdjRegion::V),
    ) {
        // Check if both the contigs contain the starting reference base of the V region.
        // is the V region fully assembled?
        (Some(region_i), Some(region_j))
            if region_i.annotation_match_start == 0 && region_j.annotation_match_start == 0 =>
        {
            let min_v_start = region_i.contig_match_start.min(region_j.contig_match_start);
            // Define the start position to include the common stretch of 5P UTR
            let ann_i_start = region_i.contig_match_start - min_v_start;
            let ann_j_start = region_j.contig_match_start - min_v_start;

            count_prefix_matches_allowing_mismatches(
                &ann_i.sequence.as_bytes()[ann_i_start..],
                &ann_j.sequence.as_bytes()[ann_j_start..],
                ALLOWED_MISMATCHES,
            )
        }
        _ => {
            let seq_i = &ann_i.sequence;
            let seq_j = &ann_j.sequence;

            (0..seq_i.len())
                .map(|i| {
                    count_prefix_matches_allowing_mismatches(
                        &seq_i.as_bytes()[i..],
                        seq_j.as_bytes(),
                        ALLOWED_MISMATCHES,
                    )
                })
                .chain((0..seq_j.len()).map(|j| {
                    count_prefix_matches_allowing_mismatches(
                        seq_i.as_bytes(),
                        &seq_j.as_bytes()[j..],
                        ALLOWED_MISMATCHES,
                    )
                }))
                .max()
                .unwrap_or_default()
        }
    }
}

/// Return true if the barcode's contigs appear to be chimeric, formed by insert priming
pub fn barcode_has_chimeric_contig(
    all_annotations: &[ContigAnnotation],
    barcode: String,
    mut filter_logger: Option<&mut FilterLogger>,
) -> bool {
    let mut has_chimeric_contigs = false;
    // for each barcode, go through the list of contigs associated with that barcode.
    // Look for contigs whose CDR3 sequences are different, i.e. more than 1 hamming distance apart.
    // If those contigs have the same prefix, then these are likely chimeric contigs formed by insert priming.
    // Note that these could also be cell multiplets if multiple cells have the same V region and different CDR3.

    // only include annotations with a defined CDR3
    let annotations: Vec<&ContigAnnotation> = all_annotations
        .iter()
        .filter(|&ann| ann.cdr3_seq.is_some())
        .collect();

    for (i, ann_i) in annotations.iter().enumerate() {
        let cdr3_i = ann_i.cdr3_seq.as_ref().unwrap();
        let contig_i_name = &ann_i.contig_name;
        for ann_j in annotations.iter().skip(i + 1) {
            let cdr3_j = ann_j.cdr3_seq.as_ref().unwrap();
            let contig_j_name = &ann_j.contig_name;
            if (cdr3_i.len() == cdr3_j.len()) && (hamming(cdr3_i.as_bytes(), cdr3_j.as_bytes()) < 2)
            {
                continue;
            }
            let common_prefix_length = compute_prefix_matches(ann_i, ann_j);
            if common_prefix_length >= MIN_PREFIX_MATCH {
                has_chimeric_contigs = true;
                if let Some(ref mut logger) = filter_logger {
                    logger.log(&FilterLogEntry::cell_calling(
                        barcode.clone(),
                        AsmCellFilter::InsertPriming {
                            common_prefix_length,
                            contig1_name: contig_i_name.clone(),
                            contig2_name: contig_j_name.clone(),
                        },
                    ));
                }
            }
        }
    }
    has_chimeric_contigs
}

/// Return true when junction support is below `min_junction_umis`.
fn is_junction_support_below(support: i32, min_junction_umis: usize) -> bool {
    assert!(support >= 0);
    (support as usize) < min_junction_umis
}

/// Return true when a recorded junction-UMI count is below `min_junction_umis`.
///
/// Zero is the count stored before any junction is seen, so it does not match.
fn recorded_junction_support_is_below(support: i32, min_junction_umis: usize) -> bool {
    assert!(support >= 0);
    support > 0 && is_junction_support_below(support, min_junction_umis)
}

/// Return true when `count` is below `minimum`.
fn umi_count_is_below(count: i32, minimum: usize) -> bool {
    assert!(count >= 0);
    (count as usize) < minimum
}

/// Return true if the barcode's contigs are high confidence, recording any low-confidence reasons.
///
/// Junction support < `min_junction_umis` is recorded when the UMI-count or contig-count clause matches.
/// `min_nu3` is the minimum number of surviving nonsolo UMIs with ≥ 3 reads when
/// `n50_n50_rpu` is greater than 2. BCR, TCR, and denovo pass min-assembled-umis.
pub fn confidence_filter(
    filter_params: &BarcodeFilteringParams,
    n50_n50_rpu: i32,
    min_junction_umis: usize,
    min_assembled_umis: usize,
    low_confidence_reasons: &mut Vec<LowConfidenceReason>,
) -> bool {
    // Define confidence.
    // ◼ This is not carefully thought out.
    // ◼ Note that we could presumably improve by making calls after all
    // ◼ barcodes have been assembled.

    let mut ugly = false;
    if filter_params.num_productive_tra > 2
        || filter_params.num_productive_trb > 2
        || filter_params.num_good_contigs > 4
    {
        low_confidence_reasons.push(LowConfidenceReason::PutativeCellMultiplet {
            total_contigs: filter_params.num_good_contigs as usize,
            tra_trg_igh_contigs: filter_params.num_productive_tra as usize,
            trb_trd_igkl_contigs: filter_params.num_productive_trb as usize,
        });
        ugly = true;
    }
    if umi_count_is_below(filter_params.nu3, min_assembled_umis) && n50_n50_rpu > 2 {
        low_confidence_reasons.push(LowConfidenceReason::LowUmiSupport {
            n50_n50_rpu: n50_n50_rpu as usize,
            num_umis_min_3_reads: filter_params.nu3 as usize,
            min_num_umis_min_3_reads: min_assembled_umis,
        });
        ugly = true;
    }

    if (is_junction_support_below(filter_params.max_junct_supp, min_junction_umis)
        && (filter_params.nu3 < 4 || filter_params.num_good_contigs > 2))
        || (is_junction_support_below(filter_params.min_junct_supp, min_junction_umis)
            && filter_params.numn < 3)
    {
        low_confidence_reasons.push(LowConfidenceReason::LowJunctionSupport {
            min_junction_support_umis: filter_params.min_junct_supp as usize,
            max_junction_support_umis: filter_params.max_junct_supp as usize,
            n50_n50_rpu: n50_n50_rpu as usize,
            num_umis_min_3_reads: filter_params.nu3 as usize,
            num_umis_min_rpu_frac_reads: filter_params.numn as usize,
            total_contigs: filter_params.num_good_contigs as usize,
        });
        ugly = true;
    }
    !ugly
}

// Definition of cell.  There are separate conditions for TCR and BCR.
// The reason for having a second restriction for BCR is
// complicated.  On the dataset 90103_400_26_98, but presumably not restricted
// to that, we observed that a large set of barcodes were called cells, but had
// tiny UMI counts in the matched GEX run 90139, and therefore probably arose
// from GEMs having no cell.  Moreover, these barcodes seemed to correlate
// with ubiquitous sequences, possibly originating in plasma cells.  The second
// restriction on BCR is designed to address this.

/// Return true if the barcode should be called a cell, logging the filter if not.
///
/// When there is exactly one good contig, the barcode is not a cell if its junction
/// support is < `min_junction_umis`.
#[expect(clippy::too_many_arguments)]
pub fn cell_filter(
    filter_params: &BarcodeFilteringParams,
    bc: &BarcodeCellInfo,
    denovo: bool,
    is_tcr: bool,
    is_bcr: bool,
    min_junction_umis: usize,
    min_assembled_umis: usize,
    n50_n50_rpu: i32,
    mut filter_logger: Option<&mut FilterLogger>,
    low_confidence_reasons: Vec<LowConfidenceReason>,
) -> bool {
    // BCR also requires this many total UMIs. TCR and denovo do not.
    const MIN_BCR_TOTAL_UCOUNTS: usize = 10;

    let mut is_cell = false;

    if is_tcr || denovo {
        is_cell = bc.xucounts.len() >= min_assembled_umis;
        if !is_cell && let Some(ref mut logger) = filter_logger {
            logger.log(&FilterLogEntry::cell_calling(
                bc.barcode.clone(),
                AsmCellFilter::NotEnoughUmisTcrOrDenovo {
                    num_surviving_umis: bc.xucounts.len(),
                    param_min_num_surviving_umis: min_assembled_umis,
                },
            ));
        }
    }
    if is_bcr && !denovo {
        is_cell =
            bc.xucounts.len() >= min_assembled_umis && bc.total_ucounts >= MIN_BCR_TOTAL_UCOUNTS;
        if !is_cell && let Some(ref mut logger) = filter_logger {
            logger.log(&FilterLogEntry::cell_calling(
                bc.barcode.clone(),
                AsmCellFilter::NotEnoughUmisBcr {
                    num_surviving_umis: bc.xucounts.len(),
                    param_min_num_surviving_umis: min_assembled_umis,
                    total_umis: bc.total_ucounts,
                    param_min_total_umis: MIN_BCR_TOTAL_UCOUNTS,
                },
            ));
        }
    }

    // Added condition.  To be a cell, there must be a contig having a V annotation.
    if filter_params.num_good_contigs + filter_params.num_reject_contigs == 0
        || (!denovo && !filter_params.have_v)
    {
        is_cell = false;
        if let Some(ref mut logger) = filter_logger {
            logger.log(&FilterLogEntry::cell_calling(
                bc.barcode.clone(),
                AsmCellFilter::NoContigWithVRegion {},
            ));
        }
    }

    // Exactly one good contig is not a cell when its junction support is < min_junction_umis.
    if filter_params.num_good_contigs == 1
        && is_junction_support_below(filter_params.max_junct_supp, min_junction_umis)
    {
        is_cell = false;
        if let Some(ref mut logger) = filter_logger {
            logger.log(&FilterLogEntry::cell_calling(
                bc.barcode.clone(),
                AsmCellFilter::NotEnoughJunctionSupport {},
            ));
        }
    }

    // Added condition.  Have to see at least one good confident contig to call a cell.
    if !bc.high_confidence || filter_params.num_good_contigs == 0 {
        is_cell = false;
        if let Some(ref mut logger) = filter_logger {
            logger.log(&FilterLogEntry::cell_calling(
                bc.barcode.clone(),
                AsmCellFilter::NoConfidentContig {
                    reasons: low_confidence_reasons,
                },
            ));
        }
    }

    // Added condition.
    let nun = bc.xucounts.len();
    if nun == 0 || (bc.xucounts[nun - 1] as f64) < 0.03 * n50_n50_rpu as f64 {
        is_cell = false;
        if let Some(ref mut logger) = filter_logger {
            logger.log(&FilterLogEntry::cell_calling(
                bc.barcode.clone(),
                AsmCellFilter::NotEnoughReadsPerUmi {
                    max_umi_reads: *bc.xucounts.last().unwrap_or(&0) as usize,
                    n50_n50_rpu: n50_n50_rpu as usize,
                },
            ));
        }
    }
    is_cell
}

/// Return the barcodes of the specified sample barcode IDs, logging the others.
pub fn sample_barcode_demux_filter(
    barcodes: impl Iterator<Item = String>,
    sample_barcode_ids: &TxHashSet<BarcodeId>,
    sample_barcode_range: &Range<usize>,
    sample_barcode_seq_to_id: &TxHashMap<BcSegSeq, BarcodeId>,
    filter_logger: &mut FilterLogger,
) -> impl Iterator<Item = String> {
    barcodes.filter(move |barcode| {
        let sample_barcode_id = map_multiplexing_seq_to_id(
            barcode.as_bytes(),
            sample_barcode_seq_to_id,
            sample_barcode_range,
        );
        if sample_barcode_ids.contains(&sample_barcode_id) {
            true
        } else {
            filter_logger.log(&FilterLogEntry::cell_calling(
                barcode.clone(),
                AsmCellFilter::DifferentSampleBarcode { sample_barcode_id },
            ));
            false
        }
    })
}

/// The contigs assembled for a single barcode
#[derive(Default, Clone)]
pub struct Contigs {
    /// Contigs that were not filtered out
    pub good_contigs: Vec<ContigAnnotation>,
    /// Contigs that were filtered out
    pub reject_contigs: Vec<ContigAnnotation>,
}

impl Contigs {
    /// Build the chimera-detection data for this barcode's contigs
    pub fn build_chimdata(&self, is_cell: bool, denovo: bool) -> Result<Vec<ContigChimeraData>> {
        let mut chimdata = Vec::<ContigChimeraData>::new();
        let mut all_contigs = self.good_contigs.clone();
        all_contigs.extend(self.reject_contigs.clone());
        if !denovo {
            for contig in &all_contigs {
                if let Some(cdr3_seq) = &contig.cdr3_seq {
                    let v = if let Some(v_region) = contig.get_region(VdjRegion::V) {
                        v_region.feature.feature_id as i32
                    } else {
                        -1_i32
                    };
                    if v >= 0 {
                        chimdata.push(ContigChimeraData {
                            barcode: contig.barcode.clone(),
                            cdr3: DnaString::from_acgt_bytes(cdr3_seq.as_bytes())
                                .clone()
                                .to_bytes(),
                            v_ref_id: v as usize,
                            umi_count: contig.umi_count,
                            is_cell_and_productive: contig.productive.unwrap() && is_cell,
                        });
                    }
                }
            }
        }
        Ok(chimdata)
    }

    /// Build the junction data for this barcode's good contigs
    pub fn build_jundata(&self, high_confidence: bool) -> Result<Vec<ContigJunctionData>> {
        let mut jundata = Vec::<ContigJunctionData>::new();
        for contig in &self.good_contigs {
            const JREGION: usize = 80;
            let (j_stop, is_igh) = if let Some(j_region) = contig.get_region(VdjRegion::J) {
                let contig_match_len = j_region.contig_match_end - j_region.contig_match_start;
                let full_match = j_region.annotation_match_start + contig_match_len
                    == j_region.annotation_length;
                let min_length = j_region.contig_match_start + contig_match_len >= JREGION;
                match (full_match, min_length) {
                    (true, true) => (
                        Some(j_region.contig_match_end),
                        Some(j_region.feature.chain == VdjChain::IGH),
                    ),
                    (_, _) => (None, None),
                }
            } else {
                (None, None)
            };
            if let Some(j_stop) = j_stop {
                let tig = DnaString::from_acgt_bytes(contig.sequence.as_bytes()).to_ascii_vec();
                let p = j_stop - JREGION;
                let mut jxn_seq = [0_u8; 20];
                pack_bases_80(&tig[p..p + 80].try_into().unwrap(), &mut jxn_seq);
                let supp = min(65535, contig.junction_support.as_ref().unwrap().umis) as u16;
                jundata.push(ContigJunctionData {
                    jxn_seq,
                    umis: supp,
                    high_confidence,
                    is_igh: is_igh.unwrap(),
                });
            }
        }
        Ok(jundata)
    }
}

/// Key annotation fields for a contig, bundled for the chimeric contig filter output.
#[derive(Serialize, Deserialize, Clone)]
pub struct ContigInfo {
    /// Name of the contig as assigned during assembly (pre-renumber).
    pub contig_name: String,
    /// The post-renumber name of this contig in the output files. `None` if the contig was
    /// filtered out (and therefore does not appear in the outputs).
    pub output_name: Option<String>,
    /// Number of UMIs assigned to the contig.
    pub umi_count: usize,
    /// V gene name, e.g. "TRAV1-2".
    pub v_gene: Option<String>,
    /// CDR3 amino acid sequence.
    pub cdr3_aa: Option<String>,
    /// CDR3 nucleotide sequence.
    pub cdr3_nt: Option<String>,
}

/// A confirmed cross-barcode source for a chimeric contig.
#[derive(Serialize, Deserialize, Clone)]
pub struct SourceBarcode {
    /// Barcode where the chimeric contig's (v_ref_id, cdr3_seq) is dominant.
    pub barcode: String,
    /// UMI count of that dominant contig in the source barcode.
    pub umi_count: usize,
}

/// A record of a putative chimeric contig identified by the insert priming chimera filter.
#[derive(Serialize, Deserialize)]
pub struct ChimericContigRecord {
    /// The barcode this contig belongs to.
    pub barcode: String,
    /// The non-dominant contig flagged as putatively chimeric.
    pub putative_chimeric_contig: ContigInfo,
    /// The highest-UMI contig(s) in the chimeric group, retained as the primary origin. Can be
    /// multiple when two or more contigs tie for the highest UMI count in the group.
    pub primary_origin_contigs: Vec<ContigInfo>,
    /// Number of V-region prefix bases shared between putative_chimeric_contig and each
    /// primary-origin contig, in the same order as primary_origin_contigs. May be less than
    /// MIN_PREFIX_MATCH for transitively grouped pairs.
    pub common_prefix_lengths: Vec<usize>,
    /// Barcodes where putative_chimeric_contig's (v_ref_id, cdr3_seq) is dominant,
    /// confirming the insert priming source exists elsewhere in the library. Each entry
    /// includes the UMI count of that identity in the source barcode. Empty when no source
    /// was confirmed (in which case the contig is kept, i.e. `filtered` is false).
    pub source_barcodes: Vec<SourceBarcode>,
    /// True if the contig was removed from the outputs (source confirmed); false if it was kept
    /// (chimeric signal present but no cross-barcode source confirmed).
    pub filtered: bool,
}

/// Library-wide diagnostic record of the insert priming chimera filter, written as a retained
/// JSON output of the ASSEMBLE_VDJ join. Aggregates the per-barcode `ChimericFilterResult`s.
#[derive(Serialize, Deserialize, Default)]
pub struct InsertPrimingDiagnostics {
    /// Every putative chimeric contig found across all barcodes. Each record's `filtered` flag
    /// distinguishes contigs removed from the outputs (cross-barcode source confirmed) from
    /// those kept (no source confirmed).
    pub putative_chimeric_records: Vec<ChimericContigRecord>,
    /// All primary-origin contigs across every chimeric group in the library (retained). Guarantees
    /// that groups where all contigs tie — producing no non-dominant records — are still
    /// represented in the diagnostic.
    pub primary_origin_contigs: Vec<ContigInfo>,
}

/// Builds a library-wide map of dominant contigs per barcode, used by the insert priming filter.
///
/// Within a barcode, only keyable contigs are considered: junction-supported (good) contigs that
/// have both a V region and a CDR3. Contigs that cannot be keyed do not affect which contig is
/// dominant. The highest-UMI keyable contig per chain group (heavy vs light) is dominant, and
/// ties at the maximum are all dominant. Paired chains are tracked in separate groups so both
/// chains of a receptor can be independently dominant:
/// - Heavy (chains with a D segment): IGH, TRB, TRD.
/// - Light (chains without a D segment): IGK, IGL, TRA, TRG.
///
/// Only a dominant contig is registered as a source. A lower-UMI contig in the same chain group,
/// such as the second TRA of a dual-TRA cell, is never registered.
///
/// A registered contig is always a primary-origin contig in its own barcode, so it cannot be
/// filtered there: it is junction-supported and therefore outranks any reject contig, its UMI
/// count is at least that of every other keyable good contig in its chain group, and chimeric
/// groups never span chain groups.
///
/// This is the library-wide source sense of "dominant". It differs from the primary-origin contig
/// that `identify_chimeric_contigs_to_filter` selects within one chimeric group of a barcode.
///
/// The map is keyed by (v_ref_id, cdr3_seq) — the identity of the contig — and maps to an inner
/// map of (barcode → umi_count), where umi_count is the UMI count of that dominant contig in the
/// source barcode. This lets the filter confirm that a chimeric non-dominant contig within a
/// barcode has a real source elsewhere in the library, and report how strongly supported it is.
pub fn build_chain_max_per_bc(
    contigs_by_bc: &HashMap<String, Contigs>,
) -> HashMap<(usize, String), HashMap<String, usize>> {
    let mut chain_max_per_bc: HashMap<(usize, String), HashMap<String, usize>> = HashMap::new();
    for (barcode, contigs) in contigs_by_bc {
        // First pass: find the highest UMI count in each chain group for this barcode,
        // considering only contigs with a CDR3 and V annotation (the same set eligible
        // for registration in the second pass).
        let mut max_umi_heavy: usize = 0;
        let mut max_umi_light: usize = 0;
        for contig in &contigs.good_contigs {
            // chain_type() uses the V-region annotation; contigs without a V are skipped.
            let Some(chain) = contig.chain_type() else {
                continue;
            };
            if contig.cdr3_seq.is_none() {
                continue;
            }
            match ChainGroup::from_chain(chain) {
                ChainGroup::Heavy => max_umi_heavy = max_umi_heavy.max(contig.umi_count),
                ChainGroup::Light => max_umi_light = max_umi_light.max(contig.umi_count),
            }
        }
        // Second pass: record all contigs that tie for the group maximum.
        // Ties are included so that neither contig is asymmetrically treated as non-dominant.
        for contig in &contigs.good_contigs {
            let Some(chain) = contig.chain_type() else {
                continue;
            };
            let group_max = match ChainGroup::from_chain(chain) {
                ChainGroup::Heavy => max_umi_heavy,
                ChainGroup::Light => max_umi_light,
            };
            if contig.umi_count < group_max {
                continue;
            }
            // Only contigs with a CDR3 and V annotation can be keyed.
            let Some(cdr3_seq) = contig.cdr3_seq.clone() else {
                continue;
            };
            let Some(v_region) = contig.get_region(VdjRegion::V) else {
                continue;
            };
            chain_max_per_bc
                .entry((v_region.feature.feature_id, cdr3_seq))
                .or_default()
                .insert(barcode.clone(), contig.umi_count);
        }
    }
    chain_max_per_bc
}

/// Result of the per-barcode chimeric contig filter.
pub struct ChimericFilterResult {
    /// All putative chimeric contigs found in this barcode. Each record's `filtered` flag
    /// distinguishes contigs removed from the outputs (cross-barcode source confirmed) from
    /// those kept (no source confirmed).
    pub putative_chimera_records: Vec<ChimericContigRecord>,
    /// Primary-origin contigs across all chimeric groups in this barcode — the max-UMI contig(s)
    /// in each connected component of chimeric pairs. Always retained in the outputs.
    pub primary_origin_contigs: Vec<ContigInfo>,
    /// Map from old contig name → new (renumbered) contig name for this barcode's surviving
    /// contigs. Survivors are renumbered `_1.._N` in their original order; filtered contigs are
    /// absent from this map.
    pub rename_map: HashMap<String, String>,
}

/// Find all chimeric pairs among `vcdr3_contigs`, returning their index pairs.
///
/// Compares every pair of contigs, so the cost is quadratic in the number of contigs of a single
/// barcode, which is small (typically a handful).
///
/// Two contigs form a chimeric pair when their V-region prefix match is >= MIN_PREFIX_MATCH
/// and their CDR3 nucleotide sequences differ by more than 1 base (hamming >= 2 or different
/// lengths). Indices are into `vcdr3_contigs`.
fn find_chimeric_pairs(vcdr3_contigs: &[&ContigAnnotation]) -> Vec<(usize, usize)> {
    // vcdr3_contigs are pre-filtered to have a V region, so chain_type() is always Some.
    let chain_groups: Vec<ChainGroup> = vcdr3_contigs
        .iter()
        .map(|c| ChainGroup::from_chain(c.chain_type().unwrap()))
        .collect();
    let n = vcdr3_contigs.len();
    let mut pairs = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            // A heavy-chain and a light-chain contig cannot be chimeric with each other —
            // they originate from different loci. Keeping them in separate groups also
            // ensures the chain_max_per_bc source check is never cross-group.
            if chain_groups[i] != chain_groups[j] {
                continue;
            }
            let cdr3_i = vcdr3_contigs[i].cdr3_seq.as_ref().unwrap();
            let cdr3_j = vcdr3_contigs[j].cdr3_seq.as_ref().unwrap();
            // CDR3s that are identical or differ by only 1 base (hamming < 2, same length)
            // are not considered a chimeric pair — they likely represent the same clonotype.
            if cdr3_i.len() == cdr3_j.len() && hamming(cdr3_i.as_bytes(), cdr3_j.as_bytes()) < 2 {
                continue;
            }
            if compute_prefix_matches(vcdr3_contigs[i], vcdr3_contigs[j]) < MIN_PREFIX_MATCH {
                continue;
            }
            pairs.push((i, j));
        }
    }
    pairs
}

/// Group indices into connected components via group-label merging on the given pairs.
///
/// Returns components with >= 2 members (singletons are not chimeric), sorted by minimum
/// index for deterministic output.
fn build_chimeric_groups(n: usize, pairs: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let mut group: Vec<usize> = (0..n).collect();

    for &(i, j) in pairs {
        // Chimeric pair: merge their groups by relabelling all of group[j] as group[i].
        //
        // The full scan (not just group[j] = group[i]) is necessary because chimeric
        // detection is not transitive. The 1-mismatch allowance means A-B and B-C can
        // each pass the prefix threshold while A-C does not — if their mismatches are
        // at different positions, A-C accumulates 2 mismatches and falls below the
        // threshold:
        //   A = XBBBBBBBBBBBBBBBBBBBBBBBB  (mismatch vs B at pos 0)
        //   B = YBBBBBBBBBBBBBBBBBBBBBBBBB
        //   C = YBBBBBBBBBBBBZBBBBBBBBBBB  (mismatch vs B at pos 14)
        //   A-B: 1 mismatch → prefix ≥ 25 ✓
        //   B-C: 1 mismatch → prefix ≥ 25 ✓
        //   A-C: 2 mismatches → prefix = 14 < 25 ✗
        // After pair (A, B) runs, both A and B carry the same label. When pair (B, C)
        // fires, that label is held by both A and B — so all holders must be relabelled.
        let gi = group[i];
        let gj = group[j];
        if gi != gj {
            // Relabel every contig in group gj to gi.
            // e.g. group = [0, 0, 2, 2, 4] with gi=0, gj=2 → group = [0, 0, 0, 0, 4]
            for g in &mut group {
                if *g == gj {
                    *g = gi;
                }
            }
        }
    }

    // Invert group (contig_index → label) into components (label → [contig_indices]).
    let mut components: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, &g) in group.iter().enumerate() {
        components.entry(g).or_default().push(i);
    }

    let mut chimeric_groups: Vec<Vec<usize>> =
        components.into_values().filter(|g| g.len() >= 2).collect();
    chimeric_groups.sort_by_key(|g| *g.iter().min().unwrap());
    chimeric_groups
}

/// Returns chimeric filter results for all contigs in a barcode.
///
/// Both good and reject contigs are checked so that chimeric reject contigs paired with good
/// contigs are also caught — otherwise the old barcode-level filter would still see them. Only
/// contigs with both a V region and a CDR3 take part.
///
/// Uses a two-pass algorithm:
/// - Pass 1: find all chimeric pairs (prefix >= MIN_PREFIX_MATCH, CDR3 differs) and use
///   group-label merging to assemble connected components (chimeric groups). One primary-origin
///   contig per group, not per pair.
/// - Pass 2: for each chimeric group, select the primary-origin contig(s) and cross-barcode
///   source-check each other contig independently.
///
/// The primary-origin contig of a group is the one ranked highest by (junction support, UMI
/// count), so a junction-supported contig always outranks a reject contig, and ties at the top
/// rank are all primary. This differs from the dominant contig of `build_chain_max_per_bc`, which
/// is the top keyable good contig of a chain group across the whole barcode.
///
/// A contig that is not primary is filtered if its (v_ref_id, cdr3_seq) is registered as dominant
/// in at least one OTHER barcode in `chain_max_per_bc` AND its UMI count is less than
/// MAX_NON_DOMINANT_UMI_RATIO of the primary-origin UMI count. Contigs with a confirmed source
/// but a high UMI ratio are kept, as near-equal UMI counts are inconsistent with insert-priming
/// chimerism. This includes a reject contig with more UMIs than a junction-supported primary,
/// which is never filtered. Contigs with no confirmed source are always kept but still recorded.
pub fn identify_chimeric_contigs_to_filter<C: Borrow<ContigAnnotation>>(
    barcode_contigs: &[C],
    barcode: &str,
    chain_max_per_bc: &HashMap<(usize, String), HashMap<String, usize>>,
) -> ChimericFilterResult {
    let barcode_contigs: Vec<&ContigAnnotation> =
        barcode_contigs.iter().map(Borrow::borrow).collect();
    let mut putative_chimera_records = Vec::new();
    let mut primary_origin_contigs: Vec<ContigInfo> = Vec::new();

    // Build a compact ContigInfo projection of an annotation. output_name is left None here and
    // populated later (in the join) once the rename map is known for retained contigs.
    let make_contig_info = |c: &ContigAnnotation| ContigInfo {
        contig_name: c.contig_name.clone(),
        output_name: None,
        umi_count: c.umi_count,
        v_gene: c
            .get_region(VdjRegion::V)
            .map(|r| r.feature.gene_name.clone()),
        cdr3_aa: c.cdr3.clone(),
        cdr3_nt: c.cdr3_seq.clone(),
    };

    // Only consider contigs with both a CDR3 and a V region.
    // The V region is required to form the (v_ref_id, cdr3_seq) key used in the
    // cross-barcode source check, and compute_prefix_matches uses V gene start
    // coordinates for the primary (anchored) comparison.
    let vcdr3_contigs: Vec<&ContigAnnotation> = barcode_contigs
        .iter()
        .copied()
        .filter(|c| c.cdr3_seq.is_some() && c.get_region(VdjRegion::V).is_some())
        .collect();
    let chimeric_pairs = find_chimeric_pairs(&vcdr3_contigs);
    let chimeric_groups = build_chimeric_groups(vcdr3_contigs.len(), &chimeric_pairs);
    for group_indices in chimeric_groups {
        let group_contigs: Vec<&ContigAnnotation> =
            group_indices.iter().map(|&i| vcdr3_contigs[i]).collect();

        // Rank by (good, UMIs): a junction-supported contig outranks any reject contig
        // regardless of UMI count. This prevents a reject contig from becoming the primary
        // origin and causing a good contig to be filtered.
        let rank = |c: &ContigAnnotation| (c.junction_support.is_some(), c.umi_count);
        let max_rank = group_contigs.iter().map(|c| rank(c)).max().unwrap();
        let group_primary_origin_contigs: Vec<&ContigAnnotation> = group_contigs
            .iter()
            .copied()
            .filter(|c| rank(c) == max_rank)
            .collect();

        // Project the dominant contigs once; reuse for each record and the top-level list.
        let primary_origin_contig_infos: Vec<ContigInfo> = group_primary_origin_contigs
            .iter()
            .map(|d| make_contig_info(d))
            .collect();
        primary_origin_contigs.extend(primary_origin_contig_infos.iter().cloned());

        for contig in &group_contigs {
            if rank(contig) == max_rank {
                // Primary origin: retained by definition, no source check needed.
                continue;
            }

            // Non-dominant: cross-barcode source check. A source is confirmed if this contig's
            // (v_ref_id, cdr3_seq) is dominant in some OTHER barcode. A contig is filtered only
            // when a source is confirmed AND its UMI count is below MAX_NON_DOMINANT_UMI_RATIO
            // of the group dominant. Contigs with a high ratio are kept even with a confirmed
            // source, as a near-equal UMI count is inconsistent with insert-priming chimerism.
            // Contigs with no confirmed source are always kept but still recorded (filtered = false).
            let cdr3_seq = contig.cdr3_seq.clone().unwrap();
            let v_region = contig.get_region(VdjRegion::V).unwrap();
            let key = (v_region.feature.feature_id, cdr3_seq);
            let other_sources: Vec<SourceBarcode> = chain_max_per_bc
                .get(&key)
                .map(|sources| {
                    let mut v: Vec<SourceBarcode> = sources
                        .iter()
                        .filter(|(bc, _)| bc.as_str() != barcode)
                        .map(|(bc, &umi)| SourceBarcode {
                            barcode: bc.clone(),
                            umi_count: umi,
                        })
                        .collect();
                    v.sort_by(|a, b| a.barcode.cmp(&b.barcode));
                    v
                })
                .unwrap_or_default();
            // The ratio is undefined when the primary has no UMIs; such a contig is kept.
            let below_ratio = max_rank.1 > 0
                && (contig.umi_count as f64 / max_rank.1 as f64) < MAX_NON_DOMINANT_UMI_RATIO;
            let filtered = !other_sources.is_empty() && below_ratio;

            putative_chimera_records.push(ChimericContigRecord {
                barcode: barcode.to_string(),
                putative_chimeric_contig: make_contig_info(contig),
                primary_origin_contigs: primary_origin_contig_infos.clone(),
                common_prefix_lengths: group_primary_origin_contigs
                    .iter()
                    .map(|d| compute_prefix_matches(contig, d))
                    .collect(),
                source_barcodes: other_sources,
                filtered,
            });
        }
    }

    // Build the rename map for this barcode: surviving contigs (all_contigs minus the ones
    // actually filtered) are renumbered sequentially from 1. Only records with filtered = true
    // are removed; no-source records are kept and must remain in the survivor numbering.
    // Renumbering is purely local to this barcode, so it can be computed here rather than in the
    // join.
    let filtered_names: HashSet<&str> = putative_chimera_records
        .iter()
        .filter(|r| r.filtered)
        .map(|r| r.putative_chimeric_contig.contig_name.as_str())
        .collect();
    let rename_map = build_rename_map(barcode_contigs.iter().copied(), barcode, &filtered_names);

    ChimericFilterResult {
        putative_chimera_records,
        primary_origin_contigs,
        rename_map,
    }
}

/// The assembly index of a contig, parsed from the trailing integer of its name
/// (`{barcode}_contig_{n}`). `None` if the name does not end in an integer.
pub fn contig_name_index(name: &str) -> Option<usize> {
    name.rsplit('_').next().and_then(|n| n.parse().ok())
}

/// Renumber a barcode's surviving contigs sequentially from 1, preserving their original
/// relative order (by the index parsed from the name, see `contig_name_index`). Returns a map from
/// old contig name to new (renumbered) contig name. Contigs whose names are in `filtered_names`
/// are excluded from the survivors and absent from the returned map.
///
/// Assembly always names contigs `{barcode}_contig_{n}`; a name without an index sorts first, in
/// input order.
pub(crate) fn build_rename_map<'a>(
    barcode_contigs: impl IntoIterator<Item = &'a ContigAnnotation>,
    barcode: &str,
    filtered_names: &HashSet<&str>,
) -> HashMap<String, String> {
    let mut survivors: Vec<&str> = barcode_contigs
        .into_iter()
        .map(|c| c.contig_name.as_str())
        .filter(|name| !filtered_names.contains(name))
        .collect();
    survivors.sort_by_key(|name| contig_name_index(name).unwrap_or(0));
    let mut rename_map = HashMap::new();
    for (new_idx, old_name) in survivors.into_iter().enumerate() {
        rename_map.insert(
            old_name.to_string(),
            format!("{barcode}_contig_{}", new_idx + 1),
        );
    }
    rename_map
}

/// Per-barcode data used for VDJ cell calling
#[derive(PartialEq, Eq, PartialOrd, Ord, Clone, Serialize)]
pub struct BarcodeCellInfo {
    /// The barcode
    pub barcode: String,

    /// Total number of UMIs
    pub total_ucounts: usize,

    /// Surviving nonsolo UMI counts
    pub xucounts: Vec<i32>,

    /// Do we have a pairing?
    pub paired: bool,

    /// High confidence?
    pub high_confidence: bool,

    /// Is it a cell?
    pub now_a_cell: bool,

    /// Junction data for this barcode's good contigs
    pub jundata: Vec<ContigJunctionData>,

    /// Chimera-detection data for this barcode's contigs
    pub chimdata: Vec<ContigChimeraData>,
}

impl From<BarcodeDataBrief> for BarcodeCellInfo {
    fn from(src: BarcodeDataBrief) -> Self {
        BarcodeCellInfo {
            barcode: src.barcode,
            total_ucounts: src.total_ucounts,
            xucounts: src.xucounts,
            paired: false,
            high_confidence: false,
            now_a_cell: false,
            jundata: Vec::<ContigJunctionData>::new(),
            chimdata: Vec::<ContigChimeraData>::new(),
        }
    }
}

/// Parameters derived from a barcode's contigs, used by the cell-calling filters
#[derive(Default)]
pub struct BarcodeFilteringParams {
    /// The barcode
    pub barcode: String,

    /// Num nonsolo surviving UMIs with >= 3 reads
    pub nu3: i32,

    /// Maximum reads supporting a nonsolo surviving UMI
    pub nmax: i32,

    /// Num nonsolo surviving UMIs with reads >= 0.5x n50_n50_rpu
    pub numn: i32,

    /// Lowest num of UMIs supporting the junction region of a good contig
    pub min_junct_supp: i32,

    /// Highest num of UMIs supporting the junction region of a good contig
    pub max_junct_supp: i32,

    /// Num good contigs
    pub num_good_contigs: i32,

    /// Num reject contigs
    pub num_reject_contigs: i32,

    /// Num productive TRA contigs. Always 0 in denovo mode
    pub num_productive_tra: i32,

    /// Num productive TRB contigs. Always 0 in denovo mode
    pub num_productive_trb: i32,

    /// Any contig with V annotation. Always false in denovo mode
    pub have_v: bool,

    /// Is paired? Always false in denovo mode
    pub paired: bool,
}

impl BarcodeFilteringParams {
    /// Compute the filtering parameters for a barcode from its contigs
    pub fn build(
        contigs: &Contigs,
        bc: &BarcodeCellInfo,
        denovo: bool,
        n50_n50_rpu: i32,
        gd_mode: bool,
        min_junction_umis: usize,
        min_assembled_umis: usize,
    ) -> Result<BarcodeFilteringParams> {
        // Reads per UMI related parameters
        let (mut nu3, mut nmax, mut numn) = (0, 0, 0);
        for x in &bc.xucounts {
            if *x >= 3 {
                nu3 += 1;
            }
            nmax = max(nmax, *x);
        }
        for x in &bc.xucounts {
            if *x as f64 >= 0.05_f64 * n50_n50_rpu as f64 {
                numn += 1;
            }
        }
        // Junction support related parameters
        let jsupp_umis = &contigs
            .good_contigs
            .iter()
            .map(|c| c.junction_support.as_ref().unwrap().umis)
            .collect::<Vec<i32>>();
        let (mut max_junct_supp, mut min_junct_supp) = (0, 1000000000);
        for umi in jsupp_umis {
            min_junct_supp = min(min_junct_supp, *umi);
            max_junct_supp = max(max_junct_supp, *umi);
        }
        // Num contigs
        let num_good_contigs = contigs.good_contigs.len();
        let num_reject_contigs = contigs.reject_contigs.len();

        // Num TRA/TRB and check for V-region
        let mut is_tra = Vec::new();
        let mut have_v = false;
        if !denovo {
            for contig in &contigs.good_contigs {
                let this_is_tra = match (
                    contig.get_region(VdjRegion::J).unwrap().feature.chain,
                    gd_mode,
                ) {
                    (VdjChain::IGH | VdjChain::TRA, _) => true,
                    (VdjChain::TRG, true) => true,
                    (_, _) => false,
                };
                is_tra.push(this_is_tra);
                if contig.get_region(VdjRegion::V).is_some() {
                    have_v = true;
                }
            }
            for contig in &contigs.reject_contigs {
                if contig.get_region(VdjRegion::V).is_some() {
                    have_v = true;
                }
            }
        }
        let num_productive_tra = is_tra.iter().filter(|&&b| b).count() as i32;
        let num_productive_trb = is_tra.iter().filter(|&&b| !b).count() as i32;

        // Pairing determination
        let mut paired = false;
        if num_productive_tra == 1 && num_productive_trb == 1 {
            paired = true;
            if n50_n50_rpu > 2
                && recorded_junction_support_is_below(max_junct_supp, min_junction_umis)
                && nu3 < 4
            {
                paired = false;
            }
            if recorded_junction_support_is_below(min_junct_supp, min_junction_umis) && numn < 3 {
                paired = false;
            }
            if n50_n50_rpu > 2 && umi_count_is_below(nu3, min_assembled_umis) {
                paired = false;
            }
        }
        Ok(BarcodeFilteringParams {
            barcode: bc.barcode.clone(),
            nu3,
            nmax,
            numn,
            min_junct_supp,
            max_junct_supp,
            num_good_contigs: num_good_contigs as i32,
            num_reject_contigs: num_reject_contigs as i32,
            num_productive_tra,
            num_productive_trb,
            have_v,
            paired,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use itertools::Itertools;
    use martian_filetypes::FileTypeRead;
    use martian_filetypes::json_file::JsonFile; //, LazyFileTypeIO};
    use vdj_ann::{AnnotationFeature, AnnotationUnit, ClonotypeInfo, JunctionSupport};

    /// Return filtering parameters for one good contig with the given junction support.
    fn create_single_contig_params(junction_support: i32) -> BarcodeFilteringParams {
        BarcodeFilteringParams {
            num_good_contigs: 1,
            have_v: true,
            max_junct_supp: junction_support,
            min_junct_supp: junction_support,
            ..BarcodeFilteringParams::default()
        }
    }

    /// Return filtering parameters that pass every cell-calling gate except the UMI counts.
    fn create_passing_filter_params() -> BarcodeFilteringParams {
        BarcodeFilteringParams {
            num_good_contigs: 2,
            have_v: true,
            max_junct_supp: 2,
            ..BarcodeFilteringParams::default()
        }
    }

    /// Return a high-confidence barcode that passes the UMI-count and reads-per-UMI gates.
    fn create_confident_barcode() -> BarcodeCellInfo {
        BarcodeCellInfo {
            barcode: "BC".to_string(),
            total_ucounts: 30,
            xucounts: vec![10, 10, 10],
            paired: false,
            high_confidence: true,
            now_a_cell: false,
            jundata: Vec::new(),
            chimdata: Vec::new(),
        }
    }

    /// Return a high-confidence barcode with the given surviving-UMI read counts.
    fn create_cell_info(xucounts: Vec<i32>, total_ucounts: usize) -> BarcodeCellInfo {
        BarcodeCellInfo {
            barcode: "BC".to_string(),
            total_ucounts,
            xucounts,
            paired: false,
            high_confidence: true,
            now_a_cell: false,
            jundata: Vec::new(),
            chimdata: Vec::new(),
        }
    }

    /// Call a TCR cell with the given junction threshold.
    fn call_tcr_cell(params: &BarcodeFilteringParams, min_junction_umis: usize) -> bool {
        cell_filter(
            params,
            &create_confident_barcode(),
            false,
            true,
            false,
            min_junction_umis,
            3,
            10,
            None,
            Vec::new(),
        )
    }

    #[test]
    fn reject_single_contig_below_min_junction_umis() {
        let support_one = create_single_contig_params(1);
        assert!(!call_tcr_cell(&support_one, 2));
        assert!(call_tcr_cell(&support_one, 1));
        assert!(call_tcr_cell(&create_single_contig_params(2), 2));
        assert!(call_tcr_cell(&create_single_contig_params(0), 0));
    }

    #[test]
    fn keep_i32_max_junction_support_at_that_minimum() {
        let minimum = usize::try_from(i32::MAX).unwrap();
        assert!(call_tcr_cell(
            &create_single_contig_params(i32::MAX),
            minimum,
        ));
    }

    #[test]
    fn reject_nonnegative_junction_support_above_i32_max() {
        let minimum = usize::try_from(i32::MAX).unwrap() + 1;
        assert!(!call_tcr_cell(&create_single_contig_params(1), minimum));
        assert!(!call_tcr_cell(
            &create_single_contig_params(i32::MAX),
            minimum,
        ));
    }

    /// Return true when a low-junction-support reason was recorded.
    fn contains_low_junction_support(reasons: &[LowConfidenceReason]) -> bool {
        reasons
            .iter()
            .any(|reason| matches!(reason, LowConfidenceReason::LowJunctionSupport { .. }))
    }

    #[test]
    fn confidence_max_junction_support_follows_min_junction_umis() {
        // nu3 < 4 matches the companion clause. min junction support stays ≥ the threshold
        // so only the max-support comparison can fire.
        let matching = BarcodeFilteringParams {
            max_junct_supp: 1,
            min_junct_supp: 2,
            nu3: 3,
            numn: 3,
            num_good_contigs: 1,
            ..BarcodeFilteringParams::default()
        };
        let mut reasons_at_one = Vec::new();
        assert!(confidence_filter(&matching, 10, 1, 3, &mut reasons_at_one));
        assert!(!contains_low_junction_support(&reasons_at_one));

        let mut reasons_at_two = Vec::new();
        assert!(!confidence_filter(&matching, 10, 2, 3, &mut reasons_at_two));
        assert!(contains_low_junction_support(&reasons_at_two));

        let companion_misses = BarcodeFilteringParams { nu3: 4, ..matching };
        let mut reasons_without_companion = Vec::new();
        assert!(confidence_filter(
            &companion_misses,
            10,
            2,
            3,
            &mut reasons_without_companion,
        ));
        assert!(!contains_low_junction_support(&reasons_without_companion));
    }

    #[test]
    fn confidence_min_junction_support_follows_min_junction_umis() {
        // The max-support companion clause does not match. numn < 3 lets the min-support
        // comparison fire on its own.
        let params = BarcodeFilteringParams {
            max_junct_supp: 4,
            min_junct_supp: 1,
            nu3: 4,
            numn: 2,
            num_good_contigs: 1,
            ..BarcodeFilteringParams::default()
        };
        let mut reasons_at_one = Vec::new();
        assert!(confidence_filter(&params, 10, 1, 3, &mut reasons_at_one));
        assert!(!contains_low_junction_support(&reasons_at_one));

        let mut reasons_at_two = Vec::new();
        assert!(!confidence_filter(&params, 10, 2, 3, &mut reasons_at_two));
        assert!(contains_low_junction_support(&reasons_at_two));
    }

    #[test]
    fn confidence_junction_bounds_follow_usize_minimum() {
        let at_i32_max = BarcodeFilteringParams {
            max_junct_supp: i32::MAX,
            min_junct_supp: i32::MAX,
            nu3: 3,
            numn: 2,
            num_good_contigs: 1,
            ..BarcodeFilteringParams::default()
        };
        let i32_max = usize::try_from(i32::MAX).unwrap();
        let mut reasons_at_max = Vec::new();
        assert!(confidence_filter(
            &at_i32_max,
            10,
            i32_max,
            3,
            &mut reasons_at_max,
        ));
        assert!(!contains_low_junction_support(&reasons_at_max));

        let above_i32 = i32_max + 1;
        let one_max_umi = BarcodeFilteringParams {
            max_junct_supp: 1,
            min_junct_supp: i32::MAX,
            nu3: 3,
            numn: 3,
            num_good_contigs: 1,
            ..BarcodeFilteringParams::default()
        };
        let mut reasons_for_max_support = Vec::new();
        assert!(!confidence_filter(
            &one_max_umi,
            10,
            above_i32,
            3,
            &mut reasons_for_max_support,
        ));
        assert!(contains_low_junction_support(&reasons_for_max_support));

        let one_min_umi = BarcodeFilteringParams {
            max_junct_supp: i32::MAX,
            min_junct_supp: 1,
            nu3: 4,
            numn: 2,
            num_good_contigs: 1,
            ..BarcodeFilteringParams::default()
        };
        let mut reasons_for_min_support = Vec::new();
        assert!(!confidence_filter(
            &one_min_umi,
            10,
            above_i32,
            3,
            &mut reasons_for_min_support,
        ));
        assert!(contains_low_junction_support(&reasons_for_min_support));
    }

    /// Return filtering parameters whose only variable confidence gate is the nu3 count.
    fn create_confident_umi_params(nu3: i32) -> BarcodeFilteringParams {
        BarcodeFilteringParams {
            nu3,
            numn: 2,
            min_junct_supp: 2,
            ..create_passing_filter_params()
        }
    }

    /// Call a cell at `min_assembled_umis`. Junction support stays at the passing default.
    fn call_at_min_assembled_umis(
        params: &BarcodeFilteringParams,
        bc: &BarcodeCellInfo,
        denovo: bool,
        is_tcr: bool,
        is_bcr: bool,
        min_assembled_umis: usize,
    ) -> bool {
        cell_filter(
            params,
            bc,
            denovo,
            is_tcr,
            is_bcr,
            2,
            min_assembled_umis,
            10,
            None,
            Vec::new(),
        )
    }

    #[test]
    fn call_cell_at_min_assembled_umis() {
        let params = create_passing_filter_params();
        let two_umis = create_cell_info(vec![10, 10], 20);
        assert!(!call_at_min_assembled_umis(
            &params, &two_umis, false, true, false, 3
        ));
        assert!(call_at_min_assembled_umis(
            &params, &two_umis, false, true, false, 2
        ));

        // BCR also requires 10 total UMIs. Two surviving UMIs pass at minimum 1 and fail at 3.
        let low_total = create_cell_info(vec![10, 10, 10], 9);
        let enough_total = create_cell_info(vec![10, 10, 10], 10);
        assert!(!call_at_min_assembled_umis(
            &params, &low_total, false, false, true, 1
        ));
        assert!(call_at_min_assembled_umis(
            &params,
            &enough_total,
            false,
            false,
            true,
            1
        ));
        assert!(call_at_min_assembled_umis(
            &params, &two_umis, false, false, true, 1
        ));
        assert!(!call_at_min_assembled_umis(
            &params, &two_umis, false, false, true, 3
        ));

        // Denovo skips the V annotation and the BCR total-UMI floor, and still applies the count.
        let denovo = BarcodeFilteringParams {
            have_v: false,
            ..create_passing_filter_params()
        };
        let denovo_bc = create_cell_info(vec![10, 10], 9);
        assert!(call_at_min_assembled_umis(
            &denovo, &denovo_bc, true, false, true, 1
        ));
        assert!(!call_at_min_assembled_umis(
            &denovo, &denovo_bc, true, false, true, 3
        ));
        assert!(!call_at_min_assembled_umis(
            &denovo, &denovo_bc, false, false, true, 1
        ));
    }

    #[test]
    fn confidence_follows_min_assembled_umis() {
        let zero = create_confident_umi_params(0);
        let mut reasons = Vec::new();
        assert!(confidence_filter(&zero, 10, 2, 0, &mut reasons));
        let mut reasons = Vec::new();
        assert!(!confidence_filter(&zero, 10, 2, 1, &mut reasons));

        let at_max = create_confident_umi_params(i32::MAX);
        let mut reasons = Vec::new();
        assert!(!confidence_filter(
            &at_max,
            10,
            2,
            (i32::MAX as usize) + 1,
            &mut reasons,
        ));
        let mut reasons = Vec::new();
        assert!(confidence_filter(
            &at_max,
            10,
            2,
            i32::MAX as usize,
            &mut reasons,
        ));
    }

    #[test]
    fn pair_by_junction_and_assembled_umis() {
        let bc = create_cell_info(vec![10, 10], 20);
        let two_junction_umis = Contigs {
            good_contigs: vec![
                chain_contig(VdjChain::TRA, 2),
                chain_contig(VdjChain::TRB, 2),
            ],
            ..Contigs::default()
        };
        assert!(
            BarcodeFilteringParams::build(&two_junction_umis, &bc, false, 10, false, 2, 1)
                .unwrap()
                .paired
        );
        assert!(
            !BarcodeFilteringParams::build(&two_junction_umis, &bc, false, 10, false, 2, 3)
                .unwrap()
                .paired
        );

        let one_junction_umi = Contigs {
            good_contigs: vec![
                chain_contig(VdjChain::TRA, 1),
                chain_contig(VdjChain::TRB, 1),
            ],
            ..Contigs::default()
        };
        assert!(
            BarcodeFilteringParams::build(&one_junction_umi, &bc, false, 10, false, 0, 1)
                .unwrap()
                .paired
        );
        assert!(
            BarcodeFilteringParams::build(&one_junction_umi, &bc, false, 10, false, 1, 1)
                .unwrap()
                .paired
        );
        assert!(
            !BarcodeFilteringParams::build(&one_junction_umi, &bc, false, 10, false, 2, 1)
                .unwrap()
                .paired
        );
    }

    // 30-char shared prefix, long enough to exceed MIN_PREFIX_MATCH.
    const SHARED: &str = "ATCCTGCCCTGACCCTGCCATGGGCACCAG";
    // Suffixes that diverge immediately after SHARED.
    const SUFFIX_A: &str = "TTTCCCAAAGGGTTTTTTAAAACCCCGGGG";
    const SUFFIX_B: &str = "AAAGGGCCCAAATTTGGGAAACCCTTTAAA";
    const SUFFIX_C: &str = "GGGCCCAAATTTGGGAAACCCTTTGGGCCC";
    // CDR3 nucleotide sequences that differ from each other by many bases.
    const CDR3_A: &str = "TGTGCCAGCAGCCTAGACGTT";
    const CDR3_B: &str = "TGTGCCAGCAAAGGGCCCAAA";
    const CDR3_C: &str = "TGTGCCAGCTTTAAACCCGGG";

    /// Build a minimal ContigAnnotation with a single V-region annotation.
    #[allow(clippy::too_many_arguments)]
    fn make_contig(
        barcode: &str,
        contig_name: &str,
        sequence: &str,
        cdr3_seq: Option<&str>,
        cdr3_aa: Option<&str>,
        umi_count: usize,
        v_feature_id: usize,
        v_chain: VdjChain,
    ) -> ContigAnnotation {
        ContigAnnotation {
            barcode: barcode.to_string(),
            contig_name: contig_name.to_string(),
            sequence: sequence.to_string(),
            quals: "I".repeat(sequence.len()),
            fraction_of_reads_for_this_barcode_provided_as_input_to_assembly: None,
            read_count: 10,
            umi_count,
            start_codon_pos: None,
            stop_codon_pos: None,
            aa_sequence: None,
            frame: None,
            cdr3: cdr3_aa.map(ToString::to_string),
            cdr3_seq: cdr3_seq.map(ToString::to_string),
            cdr3_start: None,
            cdr3_stop: None,
            fwr1: None,
            cdr1: None,
            fwr2: None,
            cdr2: None,
            fwr3: None,
            fwr4: None,
            annotations: vec![AnnotationUnit {
                contig_match_start: 0,
                contig_match_end: sequence.len(),
                annotation_match_start: 0,
                annotation_match_end: 300,
                annotation_length: 300,
                cigar: format!("{}M", sequence.len()),
                score: 600,
                feature: AnnotationFeature {
                    chain: v_chain,
                    display_name: "TRAV1".to_string(),
                    feature_id: v_feature_id,
                    gene_name: "TRAV1".to_string(),
                    region_type: VdjRegion::V,
                },
            }],
            clonotype: None,
            info: ClonotypeInfo::default(),
            high_confidence: true,
            is_cell: true,
            productive: Some(true),
            filtered: true,
            productive_criteria: None,
            is_gex_cell: None,
            is_asm_cell: None,
            full_length: Some(true),
            junction_support: None,
            sample: None,
        }
    }

    fn chain_contig(chain: VdjChain, junction_umis: i32) -> ContigAnnotation {
        let mut contig = make_contig("BC", "contig", "ACGT", None, None, 5, 1, chain);
        contig.junction_support = Some(JunctionSupport {
            reads: 4,
            umis: junction_umis,
        });
        contig.annotations.push(AnnotationUnit {
            contig_match_start: 0,
            contig_match_end: 4,
            annotation_match_start: 0,
            annotation_match_end: 10,
            annotation_length: 10,
            cigar: "4M".to_string(),
            score: 10,
            feature: AnnotationFeature {
                chain,
                display_name: "J".to_string(),
                feature_id: 2,
                gene_name: "J".to_string(),
                region_type: VdjRegion::J,
            },
        });
        contig
    }

    /// Build a ContigAnnotation with no V-region annotation.
    fn make_contig_no_v(barcode: &str, contig_name: &str, umi_count: usize) -> ContigAnnotation {
        ContigAnnotation {
            barcode: barcode.to_string(),
            contig_name: contig_name.to_string(),
            sequence: "AAAAAAAAAAAAAAAAAAAA".to_string(),
            quals: "IIIIIIIIIIIIIIIIIIII".to_string(),
            fraction_of_reads_for_this_barcode_provided_as_input_to_assembly: None,
            read_count: 1,
            umi_count,
            start_codon_pos: None,
            stop_codon_pos: None,
            aa_sequence: None,
            frame: None,
            cdr3: None,
            cdr3_seq: Some(CDR3_A.to_string()),
            cdr3_start: None,
            cdr3_stop: None,
            fwr1: None,
            cdr1: None,
            fwr2: None,
            cdr2: None,
            fwr3: None,
            fwr4: None,
            annotations: vec![],
            clonotype: None,
            info: ClonotypeInfo::default(),
            high_confidence: true,
            is_cell: false,
            productive: None,
            filtered: true,
            productive_criteria: None,
            is_gex_cell: None,
            is_asm_cell: None,
            full_length: None,
            junction_support: None,
            sample: None,
        }
    }

    /// Build a `chain_max_per_bc` map with a single entry: the contig identified by
    /// `(v_feature_id, cdr3_seq)` is dominant in each of the given barcodes, with a
    /// default umi_count of 1.
    fn dominant_map(
        key: (usize, &str),
        barcodes: &[&str],
    ) -> HashMap<(usize, String), HashMap<String, usize>> {
        let mut map = HashMap::new();
        map.insert(
            (key.0, key.1.to_string()),
            barcodes.iter().map(|bc| (bc.to_string(), 1usize)).collect(),
        );
        map
    }

    // ---- build_chain_max_per_bc ----

    #[test]
    fn test_dominant_basic() {
        let hi = make_contig(
            "A",
            "hi",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let lo = make_contig(
            "A",
            "lo",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            5,
            2,
            VdjChain::TRA,
        );
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![hi, lo],
                reject_contigs: vec![],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        assert!(map.contains_key(&(1, CDR3_A.to_string())));
        assert!(!map.contains_key(&(2, CDR3_B.to_string())));
    }

    #[test]
    fn test_dominant_ties() {
        let c1 = make_contig(
            "A",
            "c1",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let c2 = make_contig(
            "A",
            "c2",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            10,
            2,
            VdjChain::TRA,
        );
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![c1, c2],
                reject_contigs: vec![],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        assert!(map.contains_key(&(1, CDR3_A.to_string())));
        assert!(map.contains_key(&(2, CDR3_B.to_string())));
    }

    #[test]
    fn test_dominant_heavy_light_independent() {
        let light = make_contig(
            "A",
            "light",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let heavy = make_contig(
            "A",
            "heavy",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            5,
            2,
            VdjChain::TRB,
        );
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![light, heavy],
                reject_contigs: vec![],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        assert!(
            map.contains_key(&(1, CDR3_A.to_string())),
            "light is dominant in its group"
        );
        assert!(
            map.contains_key(&(2, CDR3_B.to_string())),
            "heavy is dominant in its own group"
        );
    }

    #[test]
    fn test_dominant_no_cdr3_or_v_skipped() {
        let no_cdr3 = make_contig(
            "A",
            "no_cdr3",
            &(SHARED.to_string() + SUFFIX_A),
            None,
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let no_v = make_contig_no_v("A", "no_v", 10);
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![no_cdr3, no_v],
                reject_contigs: vec![],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        assert!(map.is_empty());
    }

    #[test]
    fn test_dominant_no_cdr3_does_not_mask_keyable_contig() {
        // A higher-UMI good contig with no CDR3 cannot be keyed, so it must not set the group
        // maximum and hide the keyable contig in the same chain group.
        let no_cdr3 = make_contig(
            "A",
            "no_cdr3",
            &(SHARED.to_string() + SUFFIX_A),
            None,
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let keyable = make_contig(
            "A",
            "keyable",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            5,
            2,
            VdjChain::TRA,
        );
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![no_cdr3, keyable],
                reject_contigs: vec![],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        assert_eq!(map.len(), 1);
        assert_eq!(map[&(2, CDR3_B.to_string())]["A"], 5);
    }

    #[test]
    fn test_dominant_no_v_does_not_mask_keyable_contig() {
        // A contig with no V region is skipped and does not affect the maximum of any group.
        let no_v = make_contig_no_v("A", "no_v", 20);
        let light = make_contig(
            "A",
            "light",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            5,
            1,
            VdjChain::TRA,
        );
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![no_v, light],
                reject_contigs: vec![],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        assert_eq!(map.len(), 1);
        assert!(map.contains_key(&(1, CDR3_A.to_string())));
    }

    #[test]
    fn test_dominant_registers_only_top_contig_per_group() {
        // Two keyable TRA contigs in one barcode: only the higher-UMI one is a source. A TRB
        // contig in the same barcode is in the other chain group and is registered on its own.
        let top_light = make_contig(
            "A",
            "top_light",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let second_light = make_contig(
            "A",
            "second_light",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            5,
            2,
            VdjChain::TRA,
        );
        let heavy = make_contig(
            "A",
            "heavy",
            &(SHARED.to_string() + SUFFIX_C),
            Some(CDR3_C),
            None,
            3,
            3,
            VdjChain::TRB,
        );
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![top_light, second_light, heavy],
                reject_contigs: vec![],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        assert!(map.contains_key(&(1, CDR3_A.to_string())));
        assert!(
            !map.contains_key(&(2, CDR3_B.to_string())),
            "a lower-UMI contig in the same chain group is not a source"
        );
        assert!(map.contains_key(&(3, CDR3_C.to_string())));
    }

    #[test]
    fn test_dominant_cross_barcode_aggregation() {
        let ca = make_contig(
            "A",
            "A_c",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let cb = make_contig(
            "B",
            "B_c",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![ca],
                reject_contigs: vec![],
            },
        );
        by_bc.insert(
            "B".to_string(),
            Contigs {
                good_contigs: vec![cb],
                reject_contigs: vec![],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        let bcs = map.get(&(1, CDR3_A.to_string())).expect("key should exist");
        assert!(bcs.contains_key("A") && bcs.contains_key("B"));
    }

    // ---- identify_chimeric_contigs_to_filter ----

    #[test]
    fn test_chimeric_happy_path() {
        let dom = make_contig(
            "A",
            "dom",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let ndom = make_contig(
            "A",
            "ndom",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            3,
            2,
            VdjChain::TRA,
        );
        let map = dominant_map((2, CDR3_B), &["B"]);
        let result = identify_chimeric_contigs_to_filter(&[dom, ndom], "A", &map);
        assert_eq!(result.putative_chimera_records.len(), 1);
        assert_eq!(
            result.putative_chimera_records[0]
                .putative_chimeric_contig
                .contig_name,
            "ndom"
        );
    }

    #[test]
    fn test_chimeric_no_source_in_map() {
        let dom = make_contig(
            "A",
            "dom",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let ndom = make_contig(
            "A",
            "ndom",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            3,
            2,
            VdjChain::TRA,
        );
        let result = identify_chimeric_contigs_to_filter(&[dom, ndom], "A", &HashMap::new());
        // No cross-barcode source: the contig is kept but still recorded with filtered = false.
        assert_eq!(result.putative_chimera_records.len(), 1);
        assert_eq!(
            result.putative_chimera_records[0]
                .putative_chimeric_contig
                .contig_name,
            "ndom"
        );
        assert!(!result.putative_chimera_records[0].filtered);
        assert!(
            result.putative_chimera_records[0]
                .source_barcodes
                .is_empty()
        );
    }

    #[test]
    fn test_chimeric_source_only_same_barcode() {
        let dom = make_contig(
            "A",
            "dom",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let ndom = make_contig(
            "A",
            "ndom",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            3,
            2,
            VdjChain::TRA,
        );
        let map = dominant_map((2, CDR3_B), &["A"]);
        let result = identify_chimeric_contigs_to_filter(&[dom, ndom], "A", &map);
        // Source only in the same barcode: after excluding self, no cross-barcode source, so the
        // contig is kept but still recorded with filtered = false.
        assert_eq!(result.putative_chimera_records.len(), 1);
        assert_eq!(
            result.putative_chimera_records[0]
                .putative_chimeric_contig
                .contig_name,
            "ndom"
        );
        assert!(!result.putative_chimera_records[0].filtered);
        assert!(
            result.putative_chimera_records[0]
                .source_barcodes
                .is_empty()
        );
    }

    #[test]
    fn test_chimeric_equal_umis_not_filtered() {
        let c1 = make_contig(
            "A",
            "c1",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            5,
            1,
            VdjChain::TRA,
        );
        let c2 = make_contig(
            "A",
            "c2",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            5,
            2,
            VdjChain::TRA,
        );
        let map = dominant_map((2, CDR3_B), &["B"]);
        let result = identify_chimeric_contigs_to_filter(&[c1, c2], "A", &map);
        assert!(result.putative_chimera_records.is_empty());
    }

    #[test]
    fn test_chimeric_short_prefix_not_filtered() {
        let short_a = "ATCCTGCCCTTTTTTTTTTTTTTTTTTTTTT".to_string();
        let short_b = "ATCCTGCCCTCCCCCCCCCCCCCCCCCCCCC".to_string();
        let c1 = make_contig(
            "A",
            "c1",
            &short_a,
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let c2 = make_contig("A", "c2", &short_b, Some(CDR3_B), None, 3, 2, VdjChain::TRA);
        let map = dominant_map((2, CDR3_B), &["B"]);
        let result = identify_chimeric_contigs_to_filter(&[c1, c2], "A", &map);
        assert!(result.putative_chimera_records.is_empty());
    }

    #[test]
    fn test_chimeric_same_cdr3_not_filtered() {
        let cdr3_close = "TGTGCCAGCAGCCTAGACGTA";
        let c1 = make_contig(
            "A",
            "c1",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let c2 = make_contig(
            "A",
            "c2",
            &(SHARED.to_string() + SUFFIX_B),
            Some(cdr3_close),
            None,
            3,
            2,
            VdjChain::TRA,
        );
        let map = dominant_map((2, cdr3_close), &["B"]);
        let result = identify_chimeric_contigs_to_filter(&[c1, c2], "A", &map);
        assert!(result.putative_chimera_records.is_empty());
    }

    #[test]
    fn test_chimeric_transitive_group_partial_source() {
        let b = make_contig(
            "X",
            "B",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            4,
            2,
            VdjChain::TRA,
        );
        let a = make_contig(
            "X",
            "A",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let c = make_contig(
            "X",
            "C",
            &(SHARED.to_string() + SUFFIX_C),
            Some(CDR3_C),
            None,
            8,
            3,
            VdjChain::TRA,
        );
        let map = dominant_map((2, CDR3_B), &["other"]);
        let result = identify_chimeric_contigs_to_filter(&[b, a, c], "X", &map);
        // A is dominant (highest UMI). B has a confirmed cross-barcode source and is filtered.
        // C has no confirmed source and is kept, but both are recorded.
        assert_eq!(result.putative_chimera_records.len(), 2);
        let b_record = result
            .putative_chimera_records
            .iter()
            .find(|r| r.putative_chimeric_contig.contig_name == "B")
            .unwrap();
        assert!(b_record.filtered);
        let c_record = result
            .putative_chimera_records
            .iter()
            .find(|r| r.putative_chimeric_contig.contig_name == "C")
            .unwrap();
        assert!(!c_record.filtered);
    }

    #[test]
    fn test_chimeric_source_barcodes_sorted() {
        let dom = make_contig(
            "A",
            "dom",
            &(SHARED.to_string() + SUFFIX_A),
            Some(CDR3_A),
            None,
            10,
            1,
            VdjChain::TRA,
        );
        let ndom = make_contig(
            "A",
            "ndom",
            &(SHARED.to_string() + SUFFIX_B),
            Some(CDR3_B),
            None,
            3,
            2,
            VdjChain::TRA,
        );
        let sources: HashMap<String, usize> = [("CGAT", 3), ("AAGT", 7), ("TTAC", 5)]
            .iter()
            .map(|(bc, umi)| (bc.to_string(), *umi))
            .collect();
        let mut map = HashMap::new();
        map.insert((2usize, CDR3_B.to_string()), sources);
        let result = identify_chimeric_contigs_to_filter(&[dom, ndom], "A", &map);
        assert_eq!(result.putative_chimera_records.len(), 1);
        let source_barcodes = &result.putative_chimera_records[0].source_barcodes;
        assert_eq!(
            source_barcodes
                .iter()
                .map(|s| s.barcode.as_str())
                .collect::<Vec<_>>(),
            vec!["AAGT", "CGAT", "TTAC"]
        );
        assert_eq!(
            source_barcodes
                .iter()
                .map(|s| s.umi_count)
                .collect::<Vec<_>>(),
            vec![7, 3, 5]
        );
    }

    // ---- build_rename_map ----

    #[test]
    fn test_rename_map_no_filtering() {
        let contigs = vec![
            make_contig(
                "A",
                "A_contig_1",
                &(SHARED.to_string() + SUFFIX_A),
                None,
                None,
                5,
                1,
                VdjChain::TRA,
            ),
            make_contig(
                "A",
                "A_contig_2",
                &(SHARED.to_string() + SUFFIX_B),
                None,
                None,
                3,
                2,
                VdjChain::TRA,
            ),
            make_contig(
                "A",
                "A_contig_3",
                &(SHARED.to_string() + SUFFIX_C),
                None,
                None,
                2,
                3,
                VdjChain::TRA,
            ),
        ];
        let map = build_rename_map(&contigs, "A", &HashSet::new());
        assert_eq!(map["A_contig_1"], "A_contig_1");
        assert_eq!(map["A_contig_2"], "A_contig_2");
        assert_eq!(map["A_contig_3"], "A_contig_3");
    }

    #[test]
    fn test_contig_name_index() {
        assert_eq!(contig_name_index("ACGT-1_contig_12"), Some(12));
        assert_eq!(contig_name_index("ACGT-1_contig_x"), None);
        assert_eq!(contig_name_index("dom"), None);
    }

    #[test]
    fn test_rename_map_middle_filtered() {
        // _2 filtered: _1 stays _1, _3 shifts down to _2.
        let contigs = vec![
            make_contig(
                "A",
                "A_contig_1",
                &(SHARED.to_string() + SUFFIX_A),
                None,
                None,
                5,
                1,
                VdjChain::TRA,
            ),
            make_contig(
                "A",
                "A_contig_2",
                &(SHARED.to_string() + SUFFIX_B),
                None,
                None,
                3,
                2,
                VdjChain::TRA,
            ),
            make_contig(
                "A",
                "A_contig_3",
                &(SHARED.to_string() + SUFFIX_C),
                None,
                None,
                2,
                3,
                VdjChain::TRA,
            ),
        ];
        let filtered: HashSet<&str> = ["A_contig_2"].into();
        let map = build_rename_map(&contigs, "A", &filtered);
        assert_eq!(map["A_contig_1"], "A_contig_1");
        assert!(!map.contains_key("A_contig_2"));
        assert_eq!(map["A_contig_3"], "A_contig_2");
    }

    #[test]
    fn test_rename_map_first_filtered() {
        // _1 filtered: _2 becomes _1, _3 becomes _2.
        let contigs = vec![
            make_contig(
                "A",
                "A_contig_1",
                &(SHARED.to_string() + SUFFIX_A),
                None,
                None,
                5,
                1,
                VdjChain::TRA,
            ),
            make_contig(
                "A",
                "A_contig_2",
                &(SHARED.to_string() + SUFFIX_B),
                None,
                None,
                3,
                2,
                VdjChain::TRA,
            ),
            make_contig(
                "A",
                "A_contig_3",
                &(SHARED.to_string() + SUFFIX_C),
                None,
                None,
                2,
                3,
                VdjChain::TRA,
            ),
        ];
        let filtered: HashSet<&str> = ["A_contig_1"].into();
        let map = build_rename_map(&contigs, "A", &filtered);
        assert!(!map.contains_key("A_contig_1"));
        assert_eq!(map["A_contig_2"], "A_contig_1");
        assert_eq!(map["A_contig_3"], "A_contig_2");
    }

    #[test]
    fn test_barcode_has_chimeric_contig() {
        // contig_annotations_test defines 6 barcodes.
        // Barcode 1 has two identical contigs --> Not a chimera
        // Barcode 2 has two contigs with identical V regions and different CDR3 --> chimera
        // Barcode 3 has two contigs, the V regions are identical with one mismatch, different CDR3s --> chimera
        // Barcode 4 has two contigs, the V regions are identical with two mismatches, different CDR3s --> Not a chimera
        // Barcode 5 has two contigs, the V regions have one mismatch, one of the CDR3 sequences is Null -> Not a chimera
        // Barcode 6 has two contigs, identical V regions but the second contig is missing the first 20 bases,
        // different CDR3s --> chimera
        let contig_annotations_json = JsonFile::from("test/contig_annotations_test.json");
        let annotations: Vec<ContigAnnotation> = contig_annotations_json.read().unwrap();
        let grouped_annotations = annotations
            .into_iter()
            .into_group_map_by(|ann| ann.barcode.clone());
        let results_is_cell = [true, false, false, true, true, false];
        for (c, bc) in [
            "Barcode 1",
            "Barcode 2",
            "Barcode 3",
            "Barcode 4",
            "Barcode 5",
            "Barcode 6",
        ]
        .into_iter()
        .enumerate()
        {
            let has_chimeric_contig =
                barcode_has_chimeric_contig(&grouped_annotations[bc], bc.to_string(), None);
            assert!(has_chimeric_contig != results_is_cell[c]);
        }
    }
    #[test]
    fn test_good_contig_outranks_reject_primary() {
        // Group: reject (highest UMI, no junction support) + two good contigs (lower UMI,
        // junction-supported). The good contigs must be the primary origins regardless of
        // UMI count.
        let reject = make_contig(
            "A",                              // barcode
            "reject",                         // contig_name
            &(SHARED.to_string() + SUFFIX_A), // sequence
            Some(CDR3_A),                     // cdr3_seq
            None,                             // cdr3_aa (not needed)
            11,                               // umi_count — highest in group
            1,                                // v_feature_id
            VdjChain::TRA,                    // v_chain
        );
        // junction_support is None by default in make_contig, so reject has no junction support.
        let mut good1 = make_contig(
            "A",                              // barcode
            "good1",                          // contig_name
            &(SHARED.to_string() + SUFFIX_B), // sequence
            Some(CDR3_B),                     // cdr3_seq
            None,                             // cdr3_aa (not needed)
            5,                                // umi_count
            2,                                // v_feature_id
            VdjChain::TRA,                    // v_chain
        );
        good1.junction_support = Some(JunctionSupport { reads: 10, umis: 5 });
        let mut good2 = make_contig(
            "A",                              // barcode
            "good2",                          // contig_name
            &(SHARED.to_string() + SUFFIX_C), // sequence
            Some(CDR3_C),                     // cdr3_seq
            None,                             // cdr3_aa (not needed)
            5,                                // umi_count
            3,                                // v_feature_id
            VdjChain::TRA,                    // v_chain
        );
        good2.junction_support = Some(JunctionSupport { reads: 10, umis: 5 });
        let result =
            identify_chimeric_contigs_to_filter(&[reject, good1, good2], "A", &HashMap::new());
        assert_eq!(result.putative_chimera_records.len(), 1);
        assert_eq!(
            result.putative_chimera_records[0]
                .putative_chimeric_contig
                .contig_name,
            "reject"
        );
        let primary_names: Vec<&str> = result.putative_chimera_records[0]
            .primary_origin_contigs
            .iter()
            .map(|c| c.contig_name.as_str())
            .collect();
        assert!(primary_names.contains(&"good1"));
        assert!(primary_names.contains(&"good2"));
    }

    /// A junction-supported contig, as produced for good contigs by assembly.
    fn good_contig(
        contig_name: &str,
        suffix: &str,
        cdr3: &str,
        umi_count: usize,
        v_feature_id: usize,
    ) -> ContigAnnotation {
        let mut contig = make_contig(
            "A",
            contig_name,
            &(SHARED.to_string() + suffix),
            Some(cdr3),
            None,
            umi_count,
            v_feature_id,
            VdjChain::TRA,
        );
        contig.junction_support = Some(JunctionSupport { reads: 10, umis: 5 });
        contig
    }

    /// A contig without junction support (a reject contig).
    fn reject_contig(
        contig_name: &str,
        suffix: &str,
        cdr3: &str,
        umi_count: usize,
        v_feature_id: usize,
    ) -> ContigAnnotation {
        make_contig(
            "A",
            contig_name,
            &(SHARED.to_string() + suffix),
            Some(cdr3),
            None,
            umi_count,
            v_feature_id,
            VdjChain::TRA,
        )
    }

    #[test]
    fn test_reject_contig_filtered_when_source_confirmed_and_below_ratio() {
        // A reject contig with a confirmed source in another barcode and a UMI count below the
        // ratio threshold is filtered, while the junction-supported primary is kept.
        let good = good_contig("good", SUFFIX_A, CDR3_A, 10, 1);
        let reject = reject_contig("reject", SUFFIX_B, CDR3_B, 2, 2);
        let map = dominant_map((2, CDR3_B), &["B"]);
        let result = identify_chimeric_contigs_to_filter(&[good, reject], "A", &map);
        assert_eq!(result.putative_chimera_records.len(), 1);
        let record = &result.putative_chimera_records[0];
        assert_eq!(record.putative_chimeric_contig.contig_name, "reject");
        assert!(record.filtered);
        assert!(result.rename_map.contains_key("good"));
        assert!(!result.rename_map.contains_key("reject"));
    }

    #[test]
    fn test_reject_contig_with_more_umis_than_good_primary_is_kept() {
        // A reject contig with more UMIs than the junction-supported primary has a ratio of at
        // least 1, so it is kept even when a source is confirmed. The good contig is the primary.
        let good = good_contig("good", SUFFIX_A, CDR3_A, 5, 1);
        let reject = reject_contig("reject", SUFFIX_B, CDR3_B, 11, 2);
        let map = dominant_map((2, CDR3_B), &["B"]);
        let result = identify_chimeric_contigs_to_filter(&[good, reject], "A", &map);
        assert_eq!(result.putative_chimera_records.len(), 1);
        let record = &result.putative_chimera_records[0];
        assert_eq!(record.putative_chimeric_contig.contig_name, "reject");
        assert!(!record.filtered);
        assert!(result.rename_map.contains_key("good"));
        assert!(result.rename_map.contains_key("reject"));
        let primary_names: Vec<&str> = record
            .primary_origin_contigs
            .iter()
            .map(|c| c.contig_name.as_str())
            .collect();
        assert_eq!(primary_names, ["good"]);
    }

    #[test]
    fn test_contig_with_zero_umi_primary_is_kept_even_with_source() {
        // With a zero-UMI primary the UMI ratio is undefined, so a contig with a confirmed source
        // is kept rather than filtered.
        let good = good_contig("good", SUFFIX_A, CDR3_A, 0, 1);
        let reject = reject_contig("reject", SUFFIX_B, CDR3_B, 0, 2);
        let map = dominant_map((2, CDR3_B), &["B"]);
        let result = identify_chimeric_contigs_to_filter(&[good, reject], "A", &map);
        assert_eq!(result.putative_chimera_records.len(), 1);
        assert!(!result.putative_chimera_records[0].filtered);
        assert!(result.rename_map.contains_key("reject"));
    }

    #[test]
    fn test_registered_source_is_never_filtered_in_its_own_barcode() {
        // Every contig registered in `chain_max_per_bc` for a barcode is a primary-origin contig
        // of its chimeric group there, so it is never recorded as chimeric or filtered, even when
        // a reject contig in the same group has more UMIs.
        let top = good_contig("top", SUFFIX_A, CDR3_A, 5, 1);
        let lower = good_contig("lower", SUFFIX_C, CDR3_C, 3, 3);
        let reject = reject_contig("reject", SUFFIX_B, CDR3_B, 11, 2);
        let mut by_bc = HashMap::new();
        by_bc.insert(
            "A".to_string(),
            Contigs {
                good_contigs: vec![top.clone(), lower.clone()],
                reject_contigs: vec![reject.clone()],
            },
        );
        let map = build_chain_max_per_bc(&by_bc);
        let result = identify_chimeric_contigs_to_filter(&[top, lower, reject], "A", &map);

        let chimeric_names: Vec<&str> = result
            .putative_chimera_records
            .iter()
            .map(|r| r.putative_chimeric_contig.contig_name.as_str())
            .collect();
        let mut registered = 0;
        for contig in &by_bc["A"].good_contigs {
            let v_feature_id = contig.get_region(VdjRegion::V).unwrap().feature.feature_id;
            let key = (v_feature_id, contig.cdr3_seq.clone().unwrap());
            if map.get(&key).is_some_and(|m| m.contains_key("A")) {
                registered += 1;
                assert!(
                    !chimeric_names.contains(&contig.contig_name.as_str()),
                    "registered source {} was recorded as chimeric",
                    contig.contig_name
                );
                assert!(result.rename_map.contains_key(&contig.contig_name));
            }
        }
        assert_eq!(registered, 1, "only the top contig is registered");
        // The other two contigs in the group are non-primary, so the checks above are not vacuous.
        assert!(chimeric_names.contains(&"lower"));
        assert!(chimeric_names.contains(&"reject"));
    }

    #[test]
    fn test_all_reject_group_highest_umi_is_primary() {
        // Group: three reject contigs (no junction support). The highest-UMI reject must be
        // the primary origin, falling back to pure UMI comparison.
        let reject1 = make_contig(
            "A",                              // barcode
            "reject1",                        // contig_name
            &(SHARED.to_string() + SUFFIX_A), // sequence
            Some(CDR3_A),                     // cdr3_seq
            None,                             // cdr3_aa (not needed)
            11,                               // umi_count — highest in group
            1,                                // v_feature_id
            VdjChain::TRA,                    // v_chain
        );
        let reject2 = make_contig(
            "A",                              // barcode
            "reject2",                        // contig_name
            &(SHARED.to_string() + SUFFIX_B), // sequence
            Some(CDR3_B),                     // cdr3_seq
            None,                             // cdr3_aa (not needed)
            5,                                // umi_count
            2,                                // v_feature_id
            VdjChain::TRA,                    // v_chain
        );
        let reject3 = make_contig(
            "A",                              // barcode
            "reject3",                        // contig_name
            &(SHARED.to_string() + SUFFIX_C), // sequence
            Some(CDR3_C),                     // cdr3_seq
            None,                             // cdr3_aa (not needed)
            3,                                // umi_count
            3,                                // v_feature_id
            VdjChain::TRA,                    // v_chain
        );
        let result =
            identify_chimeric_contigs_to_filter(&[reject1, reject2, reject3], "A", &HashMap::new());
        assert_eq!(result.putative_chimera_records.len(), 2);
        assert!(result.putative_chimera_records.iter().all(|r| {
            r.primary_origin_contigs.len() == 1
                && r.primary_origin_contigs[0].contig_name == "reject1"
        }));
    }

    #[test]
    fn test_cross_chain_group_not_flagged_as_chimeric() {
        // A heavy-chain and a light-chain contig sharing a long prefix and different CDR3s
        // must not be flagged as a chimeric pair — they originate from different loci.
        let heavy = make_contig(
            "A",                              // barcode
            "heavy",                          // contig_name
            &(SHARED.to_string() + SUFFIX_A), // sequence
            Some(CDR3_A),                     // cdr3_seq
            None,                             // cdr3_aa (not needed)
            10,                               // umi_count
            1,                                // v_feature_id
            VdjChain::IGH,                    // v_chain
        );
        let light = make_contig(
            "A",                              // barcode
            "light",                          // contig_name
            &(SHARED.to_string() + SUFFIX_B), // sequence
            Some(CDR3_B),                     // cdr3_seq
            None,                             // cdr3_aa (not needed)
            3,                                // umi_count
            2,                                // v_feature_id
            VdjChain::IGK,                    // v_chain
        );
        let result = identify_chimeric_contigs_to_filter(&[heavy, light], "A", &HashMap::new());
        assert!(result.putative_chimera_records.is_empty());
    }

    #[test]
    fn test_count_prefix_matches_allowing_mismatches() {
        // AGACTTCAGCTATG sequence 1
        // || ||||||||
        // AGTCTTCAGCTGAT sequence 2
        // max matching prefix allowing 1 mismatch should be 11
        let mut res =
            count_prefix_matches_allowing_mismatches(b"AGACTTCAGCTATG", b"AGTCTTCAGCTGAT", 1);
        assert!(res == 11);
        // max matching prefix allowing 3 mismatches should be 13
        res = count_prefix_matches_allowing_mismatches(b"AGACTTCAGCTATG", b"AGTCTTCAGCTGAT", 3);
        assert!(res == 13);
    }
    #[test]
    fn test_compute_prefix_matches() {
        let contig_annotations = JsonFile::from("test/contig_annotations_test.json");
        let annotations: Vec<ContigAnnotation> = contig_annotations.read().unwrap();
        let ann_i = annotations[0].clone();
        let mut res = compute_prefix_matches(&ann_i, &ann_i);
        assert!(
            res == ann_i.sequence.len(),
            "Comparing the same sequence. Prefix match length should equal sequence length"
        );
        let mut ann_j = ann_i.clone();
        let pos = 5;
        ann_j.sequence.insert_str(pos, "XXX");
        res = compute_prefix_matches(&ann_i, &ann_j);
        assert!(res == (pos + 1)); // allowing for one mismatch
    }
}
