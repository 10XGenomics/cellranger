use anyhow::{Context, Result};
use barcode::ReqStrand;
use cr_types::{
    AlignerParam, BisectDirection, GenomeName, bisect, genome_of_chrom, intersect_vecs, load_txt,
};
use fastq_set::WhichEnd;
use martian_filetypes::FileTypeRead;
use martian_filetypes::tabular_file::TsvFileNoHeader;
use metric::AsMetricPrefix;
use rust_htslib::bam::ext::BamRecordExtensions;
use rust_htslib::bam::record::{Cigar, CigarString, Record};
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use std::fmt::Write;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::{cmp, str};
use strum::{Display, IntoStaticStr};
use transcriptome::{Gene, GeneIdx, Transcriptome};

/// Annotation data for a pair of alignments.
#[derive(Eq, PartialEq, Debug, Serialize, Deserialize)]
pub struct PairAnnotationData {
    /// The genes the pair maps to.
    pub genes: Vec<Gene>,
}

impl PairAnnotationData {
    /// Annotate a pair of alignments.
    /// Take the intersection of the non-empty gene sets of the mates.
    pub fn from_pair(anno1: &AnnotationData, anno2: &AnnotationData) -> PairAnnotationData {
        let genes = match (!anno1.genes.is_empty(), !anno2.genes.is_empty()) {
            (true, false) => anno1.genes.clone(),
            (false, true) => anno2.genes.clone(),
            _ if anno1.genome == anno2.genome => intersect_vecs(&anno1.genes, &anno2.genes),
            _ => vec![],
        };
        PairAnnotationData { genes }
    }

    /// Make the GX and GN tags.
    pub fn make_gx_gn_tags(&self) -> Option<(String, String)> {
        format_gx_gn_tags(&self.genes)
    }
}

/// Annotation data for a single alignment.
#[derive(Eq, PartialEq, Debug, Serialize, Deserialize)]
pub struct AnnotationData {
    /// Transcript alignments.
    pub transcripts: Vec<TranscriptAlignment>,
    /// Antisense transcript alignments.
    pub antisense: Vec<TranscriptAlignment>,
    /// Genes the alignment maps to.
    pub genes: Vec<Gene>,
    /// The annotation region.
    pub region: AnnotationRegion,
    /// Whether the alignment was rescued.
    pub rescued: bool,
    /// Name of the genome this annotation corresponds to.
    pub genome: GenomeName,
}

impl AnnotationData {
    fn new(genome: GenomeName) -> AnnotationData {
        AnnotationData {
            transcripts: Vec::new(),
            antisense: Vec::new(),
            genes: Vec::new(),
            region: AnnotationRegion::Intergenic,
            rescued: false,
            genome,
        }
    }

    /// Return whether this annotation is antisense.
    pub fn is_antisense(&self) -> bool {
        self.transcripts.is_empty() && !self.antisense.is_empty()
    }

    /// Return whether this annotation is sense.
    pub fn is_sense(&self) -> bool {
        !self.transcripts.is_empty() && self.antisense.is_empty()
    }

    /// Make the TX tag from the transcript alignments.
    pub fn make_tx_tag(&self) -> Option<String> {
        format_alignment_tag(&self.transcripts)
    }

    /// Make the AN tag from the antisense alignments.
    pub fn make_an_tag(&self) -> Option<String> {
        format_alignment_tag(&self.antisense)
    }

    /// Make the RE tag from the annotation region.
    pub fn make_re_tag(&self) -> &'static str {
        self.region.to_tag()
    }

    /// Make the GX and GN tags.
    pub fn make_gx_gn_tags(&self) -> Option<(String, String)> {
        format_gx_gn_tags(&self.genes)
    }

    /// Make the MM tag for rescued alignments.
    pub fn make_mm_tag(&self) -> Option<i32> {
        if self.rescued { Some(1) } else { None }
    }
}

/// Typical rendered length of one entry in a TX/AN tag: a transcript ID, a strand
/// character, a position and a CIGAR. Used only to size the tag buffer up front.
const ALIGNMENT_TAG_ENTRY_LEN: usize = 32;

/// Typical rendered length of one gene ID or gene name in a GX/GN tag.
const GENE_TAG_ENTRY_LEN: usize = 20;

/// Render `alignments` as a semicolon-separated BAM tag value, or `None` if empty.
fn format_alignment_tag(alignments: &[TranscriptAlignment]) -> Option<String> {
    if alignments.is_empty() {
        return None;
    }
    let mut tag = String::with_capacity(alignments.len() * ALIGNMENT_TAG_ENTRY_LEN);
    for (i, alignment) in alignments.iter().enumerate() {
        if i > 0 {
            tag.push(';');
        }
        alignment.write_tag(&mut tag);
    }
    Some(tag)
}

/// Render the gene IDs and gene names of `genes` as a pair of semicolon-separated
/// BAM tag values, or `None` if empty.
fn format_gx_gn_tags(genes: &[Gene]) -> Option<(String, String)> {
    if genes.is_empty() {
        return None;
    }
    let mut gx = String::with_capacity(genes.len() * GENE_TAG_ENTRY_LEN);
    let mut gn = String::with_capacity(genes.len() * GENE_TAG_ENTRY_LEN);
    for (i, gene) in genes.iter().enumerate() {
        if i > 0 {
            gx.push(';');
            gn.push(';');
        }
        gx.push_str(&gene.id);
        gn.push_str(&gene.name);
    }
    Some((gx, gn))
}

/// Properties of a transcriptomic alignment.
#[derive(Eq, PartialEq, Ord, PartialOrd, Debug, Serialize, Deserialize)]
pub struct TxAlignProperties {
    /// Transcript ID.
    pub id: String,
    /// Position in transcript.
    pub pos: i64,
    /// CIGAR string.
    pub cigar: String,
    /// Alignment length.
    pub alen: i64,
    /// Single-end insert size.
    pub se_insert_size: u32,
}

/// Describes the transcript alignment of a non-intergenic genomic alignment.
/// * gene: gene that is associated with the transcript
/// * strand:
///   whether the genomic alignment is in the same orientation as the
///   transcript or in reverse
/// * tx_align:
///   defined when the alignment is compatible with the transcript splicing
///   pattern. An alignment is not compatible if it is:
///   (1) intronic
///   (2) exonic but does not agree with annotated isoforms
#[derive(Eq, PartialEq, Ord, PartialOrd, Debug, Serialize, Deserialize)]
pub struct TranscriptAlignment {
    /// The gene.
    pub gene: Gene,
    /// The strand.
    pub strand: ReqStrand,
    /// Transcript alignment properties.
    pub tx_align: Option<TxAlignProperties>,
}

impl TranscriptAlignment {
    /// Append this alignment's TX/AN tag entry to `out`.
    ///
    /// Note: when intron counting mode is enabled the TX (and AN) tags for an intronic alignment
    /// consist of the gene ID and the strand. While for transcriptomic alignments they are in the
    /// usual format of transcript ID, strand, position, cigar
    fn write_tag(&self, out: &mut String) {
        let strand = if self.strand == ReqStrand::Forward {
            '+'
        } else {
            '-'
        };
        match &self.tx_align {
            Some(tal) => {
                out.push_str(&tal.id);
                out.push(',');
                out.push(strand);
                // Writing to a String is infallible.
                let _ = write!(out, "{}", tal.pos);
                out.push(',');
                out.push_str(&tal.cigar);
            }
            None => {
                out.push_str(&self.gene.id);
                out.push(',');
                out.push(strand);
            }
        }
    }
    // in intron mode, identifies alignments that are still transcript compatible, from those
    // that are intronic/exonic
    /// Return whether this alignment is transcriptomic.
    pub fn is_txomic(&self) -> bool {
        self.tx_align.is_some()
    }
}

/// Mirrors `TranscriptAlignment`, but carries a `GeneIdx` instead of a `Gene`. Used internally
/// while collecting and deduping candidate transcripts for a read (a `Copy` index costs nothing
/// per candidate, unlike cloning a `Gene`'s two `String`s); converted to a `TranscriptAlignment`
/// (resolving the gene's id/name via `TranscriptAnnotator::transcriptome`) only for the final,
/// already-deduped set that actually gets returned.
struct PendingAlignment {
    gene: GeneIdx,
    strand: ReqStrand,
    tx_align: Option<TxAlignProperties>,
}

/// Region of annotation for an alignment.
#[derive(
    Eq,
    PartialEq,
    Ord,
    PartialOrd,
    Debug,
    Clone,
    Copy,
    Hash,
    Display,
    IntoStaticStr,
    Serialize,
    Deserialize,
)]
#[strum(serialize_all = "snake_case")]
pub enum AnnotationRegion {
    /// Exonic region.
    Exonic,
    /// Intronic region.
    Intronic,
    /// Intergenic region.
    Intergenic,
}

impl AsMetricPrefix for AnnotationRegion {
    fn as_metric_prefix(&self) -> Option<&'static str> {
        Some(self.into())
    }
}

impl AnnotationRegion {
    fn to_tag(self) -> &'static str {
        match self {
            AnnotationRegion::Exonic => "E",
            AnnotationRegion::Intronic => "N",
            AnnotationRegion::Intergenic => "I",
        }
    }
}

/// A STAR transcript.
/// The order of these fields must match the order of the columns in the file
/// transcriptInfo.tab produced by STAR, which has no header.
#[derive(Deserialize, Serialize)]
pub struct StarTranscript {
    pub(super) id: String,
    pub(super) start: i64,
    pub(super) end: i64, // inclusive
    pub(super) max_end: i64,
    pub(super) strand: u8,
    pub(super) num_exons: usize,
    pub(super) break_idx: usize, // TODO rename
}

/// A STAR exon.
/// The order of these fields must match the order of the columns in the file
/// exonInfo.tab produced by STAR, which has no header.
#[derive(Deserialize, Serialize)]
struct StarExon {
    start: i64,
    end: i64,     // inclusive
    cum_len: i64, // cumulative length of previous exons, not including this one
}

impl StarExon {
    fn len(&self) -> i64 {
        self.end - self.start + 1
    }
}

/// Parameters for transcript annotation.
#[derive(Clone)]
pub struct AnnotationParams {
    /// Chemistry strandedness.
    pub chemistry_strandedness: ReqStrand,
    /// Chemistry endedness.
    pub chemistry_endedness: WhichEnd,
    /// Intergenic trim bases.
    pub intergenic_trim_bases: i64,
    /// Intronic trim bases.
    pub intronic_trim_bases: i64,
    /// Junction trim bases.
    pub junction_trim_bases: i64,
    /// Region minimum overlap.
    pub region_min_overlap: f64,
    /// Whether to include exons.
    pub include_exons: bool,
    /// Whether to include introns.
    pub include_introns: bool,
    /// The aligner parameter.
    pub aligner: AlignerParam,
}

#[derive(Debug)]
struct SpliceSegment {
    start: i64,
    end: i64,
    cigar: Vec<Cigar>,
}

/// A read's genomic alignment and cigar segmentation, computed once per read and reused
/// across every candidate transcript it's checked against.
struct ReadAlignmentContext<'a> {
    read: &'a Record,
    star_genomic_start: i64,
    star_genomic_end: i64,
    left_clip: &'a [Cigar],
    right_clip: &'a [Cigar],
    splice_segments: &'a [SpliceSegment],
}

/// Transcript annotator for annotating read alignments with transcript information.
pub struct TranscriptAnnotator {
    /// Parameters for annotation.
    pub params: AnnotationParams,
    transcript_info: Vec<StarTranscript>,
    exon_info: Vec<StarExon>,
    chrom_starts: Vec<i64>,
    /// Genomic start of the transcript at the same index in `transcript_info`. Keeping the
    /// search key in its own array lets the per-read search over the transcriptome touch 8
    /// bytes per probe rather than a whole `StarTranscript`.
    tx_starts: Vec<i64>,
    /// Index of the first transcript of each chromosome, with a trailing entry equal to the
    /// total transcript count: the transcripts of chromosome `tid` occupy
    /// `tx_bounds_of_tid[tid]..tx_bounds_of_tid[tid + 1]`.
    tx_bounds_of_tid: Vec<usize>,
    /// Gene index for the transcript at the same index in `transcript_info`. Resolve to an
    /// actual `Gene`/id/name only when needed, via `transcriptome`.
    tx_gene_idx: Vec<GeneIdx>,
    /// Length of the transcript at the same index in `transcript_info`.
    tx_lengths: Vec<i64>,
    /// The genome corresponding to each chromosome. Given a read alignment, we can readily
    /// find the genome by using the `read.tid()` index into this vector
    genome_of_tid: Vec<GenomeName>,
    /// Retained so `GeneIdx` values can be resolved to an id/name only where actually needed
    /// (e.g. BAM tags), instead of cloning a `Gene` for every candidate transcript checked.
    transcriptome: Transcriptome,
}

/// Index of the first transcript of each chromosome, with a trailing entry equal to the total
/// transcript count.
///
/// `tx_starts` is sorted, and expressed in the concatenated-genome coordinate space STAR uses,
/// so the transcripts of a single chromosome occupy a contiguous range. The trailing entry lets
/// `tid + 1` be indexed for the final chromosome whether or not `chrom_starts` carries STAR's
/// end-of-genome sentinel.
fn transcript_bounds_of_tid(tx_starts: &[i64], chrom_starts: &[i64]) -> Vec<usize> {
    chrom_starts
        .iter()
        .map(|&chrom_start| tx_starts.partition_point(|&start| start < chrom_start))
        .chain(std::iter::once(tx_starts.len()))
        .collect()
}

/// Read a STAR tab TSV file with no header. Skip the first line, which is the number of records.
fn read_star_tab<T: DeserializeOwned + Serialize>(path: &Path) -> Result<Vec<T>> {
    let mut reader = BufReader::new(File::open(path).with_context(|| path.display().to_string())?);
    let mut line = String::new();
    reader.read_line(&mut line)?;
    TsvFileNoHeader::read_from(reader)
}

impl TranscriptAnnotator {
    /// Create a new transcript annotator.
    pub fn new(reference_path: &Path, params: AnnotationParams) -> Result<TranscriptAnnotator> {
        let transcript_info: Vec<StarTranscript> =
            read_star_tab(&reference_path.join("star/transcriptInfo.tab"))?;
        let exon_info: Vec<StarExon> = read_star_tab(&reference_path.join("star/exonInfo.tab"))?;
        let chrom_starts = load_txt(&reference_path.join("star/chrStart.txt"))?;
        let genome_of_tid = genome_of_chrom(reference_path)?;
        let transcriptome = Transcriptome::from_reference_path(reference_path)?;
        // `transcript_info` (STAR's transcriptInfo.tab, sorted by genomic position) and
        // `transcriptome.transcripts` (parsed from the GTF) are independently ordered, so these
        // must be built by an explicit per-transcript lookup, not assumed index-aligned.
        let tx_gene_idx: Vec<GeneIdx> = transcript_info
            .iter()
            .map(|tx| {
                let idx = transcriptome.transcript_id_to_idx[&tx.id];
                transcriptome.transcripts[idx.0 as usize].gene_idx
            })
            .collect();
        let tx_lengths: Vec<i64> = transcript_info
            .iter()
            .map(|tx| {
                let idx = transcriptome.transcript_id_to_idx[&tx.id];
                transcriptome.transcripts[idx.0 as usize].len() as i64
            })
            .collect();

        let tx_starts: Vec<i64> = transcript_info.iter().map(|tx| tx.start).collect();
        let tx_bounds_of_tid = transcript_bounds_of_tid(&tx_starts, &chrom_starts);

        Ok(TranscriptAnnotator {
            params,
            transcript_info,
            exon_info,
            chrom_starts,
            tx_starts,
            tx_bounds_of_tid,
            tx_gene_idx,
            tx_lengths,
            genome_of_tid,
            transcriptome,
        })
    }

    /// Get a reference to the transcriptome.
    pub fn transcriptome(&self) -> &Transcriptome {
        &self.transcriptome
    }

    fn resolve_alignment(&self, pending: PendingAlignment) -> TranscriptAlignment {
        TranscriptAlignment {
            gene: self.transcriptome.genes[pending.gene.0 as usize].to_gene(),
            strand: pending.strand,
            tx_align: pending.tx_align,
        }
    }

    /// Annotate a read alignment.
    pub fn annotate_alignment(&self, read: &Record) -> AnnotationData {
        assert!(
            !read.is_unmapped(),
            "Unmapped alignments cannot be annotated"
        );
        let tid = read.tid() as usize;
        let genome = self.genome_of_tid[tid].clone();
        let mut annotation_data = AnnotationData::new(genome);

        let ref_offset = self.chrom_starts[tid];
        let clipped_read_start = ref_offset + read.reference_start();
        let clipped_read_end = ref_offset + read.reference_end() - 1;

        // Find maximum index of transcripts that could possibly overlap the read. Only the
        // read's own chromosome is searched: every transcript on an earlier chromosome starts
        // before `clipped_read_end` and so is unconditionally counted, which is exactly the
        // range offset added back here.
        let chrom_txs = self.tx_bounds_of_tid[tid]..self.tx_bounds_of_tid[tid + 1];
        let chrom_first_tx = chrom_txs.start;
        let mut tx_idx = chrom_first_tx
            + bisect(
                &self.tx_starts[chrom_txs],
                clipped_read_end,
                &|start: &i64| *start,
                BisectDirection::Right,
            );

        if tx_idx == 0 {
            // read ends before the first transcript start
            return annotation_data;
        }
        // first transcript on the left
        tx_idx -= 1;

        // Segmenting the read's cigar only depends on the read's own genomic alignment, not on
        // which candidate transcript it's being checked against (a transcript only shifts the
        // segment coordinates by a constant, `tx_start`), so it's computed once here rather than
        // once per candidate transcript in the loop below.
        let (left_clip, right_clip, splice_segments) = get_cigar_segments(read, clipped_read_start);
        let read_ctx = ReadAlignmentContext {
            read,
            star_genomic_start: clipped_read_start,
            star_genomic_end: clipped_read_end,
            left_clip: &left_clip,
            right_clip: &right_clip,
            splice_segments: &splice_segments,
        };

        // cycle back through overlapping transcripts
        let mut curr_transcript = &self.transcript_info[tx_idx];
        let mut any_exonic = false;
        let mut any_intronic = false;
        let mut alignments = Vec::new();
        while clipped_read_start <= cmp::max(curr_transcript.end, curr_transcript.max_end) {
            if clipped_read_start <= curr_transcript.end {
                // transcript overlaps the read
                // if we found a transcript alignment, then skip processing of intronic alignments
                let (curr_aln, curr_region) =
                    self.align_to_transcript(&read_ctx, tx_idx, curr_transcript);
                match curr_region {
                    AnnotationRegion::Exonic => {
                        any_exonic = true;
                        if self.params.include_exons {
                            alignments.push(curr_aln.unwrap());
                        }
                    }
                    AnnotationRegion::Intronic => {
                        any_intronic = true;
                        if self.params.include_introns {
                            alignments.push(curr_aln.unwrap());
                        };
                    }
                    AnnotationRegion::Intergenic => (),
                };
            }

            if tx_idx == 0 {
                break;
            }
            tx_idx -= 1;
            curr_transcript = &self.transcript_info[tx_idx];
        }
        let mut seen_genes: HashSet<GeneIdx> = HashSet::new();
        // Order is not meaningful here (and not guaranteed downstream in the TX/AN BAM tags), so
        // a plain Vec avoids the BTreeMap node-allocation overhead and the String key clone a map
        // would require. A transcript-ID-keyed entry is always unique per read (each candidate
        // transcript is visited at most once) so it's pushed directly with no dedup check; a
        // gene-ID-keyed entry (only used when no candidate transcript was transcriptome-compatible)
        // goes through `push_gene_deduped` since multiple candidate transcripts can share a gene.
        let mut transcripts: Vec<PendingAlignment> = Vec::new();
        let mut antisense: Vec<PendingAlignment> = Vec::new();
        if any_exonic {
            annotation_data.region = AnnotationRegion::Exonic;
            // Check if there are transcriptome compatible alignments

            let txome_exists = alignments.iter().any(|x| x.tx_align.is_some());
            let count_intronic = !txome_exists && self.params.include_introns;
            for aln in alignments.into_iter().rev() {
                match (aln.strand, &aln.tx_align, count_intronic) {
                    (ReqStrand::Forward, Some(_), _) => {
                        // Transcript sense alignment
                        seen_genes.insert(aln.gene);
                        transcripts.push(aln);
                    }
                    (ReqStrand::Reverse, Some(_), _) => {
                        // Transcript anti-sense alignment
                        antisense.push(aln);
                    }
                    // Exonic but not transcriptomic, only count if no transcriptomic alignment
                    // exists and we are in include_introns mode
                    (ReqStrand::Forward, None, true) => {
                        seen_genes.insert(aln.gene);
                        push_gene_deduped(&mut transcripts, aln);
                    }
                    (ReqStrand::Reverse, None, true) => {
                        push_gene_deduped(&mut antisense, aln);
                    }
                    _ => (),
                }
            }
        } else if any_intronic {
            annotation_data.region = AnnotationRegion::Intronic;
            if self.params.include_introns {
                for aln in alignments.into_iter().rev() {
                    assert!(
                        aln.tx_align.is_none(),
                        "any_exonic was False, but encountered tx alignment"
                    );
                    match aln.strand {
                        ReqStrand::Forward => {
                            seen_genes.insert(aln.gene);
                            push_gene_deduped(&mut transcripts, aln);
                        }
                        ReqStrand::Reverse => {
                            push_gene_deduped(&mut antisense, aln);
                        }
                    }
                }
            }
        } else {
            annotation_data.region = AnnotationRegion::Intergenic;
        };
        // Resolve `GeneIdx` -> `Gene` only now, for the small, already-deduped final set.
        annotation_data.transcripts = transcripts
            .into_iter()
            .map(|pa| self.resolve_alignment(pa))
            .collect();
        annotation_data.antisense = antisense
            .into_iter()
            .map(|pa| self.resolve_alignment(pa))
            .collect();
        annotation_data.genes = seen_genes
            .into_iter()
            .map(|idx| self.transcriptome.genes[idx.0 as usize].to_gene())
            .collect();
        // Sorting this makes life easier later.
        annotation_data.genes.sort_unstable();

        annotation_data
    }

    fn align_to_transcript(
        &self,
        ctx: &ReadAlignmentContext<'_>,
        tx_idx: usize,
        transcript_info: &StarTranscript,
    ) -> (Option<PendingAlignment>, AnnotationRegion) {
        let ReadAlignmentContext {
            read,
            star_genomic_start,
            star_genomic_end,
            left_clip,
            right_clip,
            splice_segments,
        } = *ctx;
        // figure out coordinates
        let tx_start = transcript_info.start;
        let tx_end = transcript_info.end;
        let tx_first_exon = transcript_info.break_idx;
        let tx_num_exons = transcript_info.num_exons;
        let tx_last_exon = tx_first_exon + tx_num_exons - 1; // inclusive
        let clipped_read_start = star_genomic_start - tx_start; // convert to transcript coordinates
        let clipped_read_end = star_genomic_end - tx_start;

        // compute region. `left_clip`/`right_clip`/`splice_segments` were computed once for this
        // read in genomic coordinates; `tx_start` shifts them into this transcript's coordinates.
        let is_exonic = is_read_exonic(
            splice_segments,
            &self.exon_info,
            tx_first_exon,
            tx_last_exon,
            self.params.region_min_overlap,
            tx_start,
        );
        // An overlap fraction of 1.0 (of the read interval) means the read interval is
        // entirely contained within the transcript interval.
        let is_intronic =
            !is_exonic && tx_start <= star_genomic_start && star_genomic_end <= tx_end;
        let region = if is_exonic {
            AnnotationRegion::Exonic
        } else if is_intronic {
            AnnotationRegion::Intronic
        } else {
            // If neither exonic nor intronic => intergenic.
            return (None, AnnotationRegion::Intergenic);
        };
        // compute strand
        let tx_reverse_strand = transcript_info.strand == 2;
        let mut read_reverse_strand = read.is_reverse();
        if read.is_paired() && read.is_last_in_template() {
            read_reverse_strand = !read_reverse_strand;
        };
        let is_antisense = match self.params.chemistry_strandedness {
            ReqStrand::Forward => tx_reverse_strand != read_reverse_strand,
            ReqStrand::Reverse => tx_reverse_strand == read_reverse_strand,
        };

        let tx_strand = if is_antisense {
            ReqStrand::Reverse
        } else {
            ReqStrand::Forward
        };

        // Prior to aligning to the transcript we have a gene alignment
        let gene = self.tx_gene_idx[tx_idx];
        // if intronic return region and strand
        if is_intronic {
            return (
                Some(PendingAlignment {
                    gene,
                    strand: tx_strand,
                    tx_align: None,
                }),
                region,
            );
        };

        // must be exonic to continue
        assert!(is_exonic);

        // find the beginning / ending exons
        let Some((ex_start, ex_end)) = find_exons(
            &self.exon_info,
            clipped_read_start,
            clipped_read_end,
            tx_first_exon,
            tx_last_exon,
            self.params.intergenic_trim_bases,
            self.params.intronic_trim_bases,
        ) else {
            return (
                Some(PendingAlignment {
                    gene,
                    strand: tx_strand,
                    tx_align: None,
                }),
                region,
            );
        };

        // compute offsets
        let ex_offset = cmp::max(clipped_read_start - self.exon_info[ex_start].start, 0);
        let mut tx_offset = self.exon_info[ex_start].cum_len + ex_offset;
        let tx_length = self.exon_info[tx_last_exon].cum_len + self.exon_info[tx_last_exon].len();

        // align the read to the exons
        let tx_alignment = align_junctions(
            left_clip,
            right_clip,
            splice_segments,
            &self.exon_info[ex_start..ex_end + 1],
            self.params.junction_trim_bases,
            tx_start,
        );

        // discard misaligned reads
        let Some((mut tx_cigar, tx_aligned_bases)) = tx_alignment else {
            return (
                Some(PendingAlignment {
                    gene,
                    strand: tx_strand,
                    tx_align: None,
                }),
                region,
            );
        };

        // flip reverse strand
        if tx_reverse_strand {
            tx_offset = tx_length - (tx_offset + tx_aligned_bases);
            tx_cigar.reverse();
        };

        // Apparent insert size, assuming a SE read coming from this transcript
        let se_insert_size = match self.params.chemistry_endedness {
            WhichEnd::FivePrime => tx_offset + tx_aligned_bases,
            WhichEnd::ThreePrime => {
                let tx_len = self.tx_lengths[tx_idx];
                tx_len - tx_offset
            }
        } as u32;

        let alignment = PendingAlignment {
            gene,
            strand: tx_strand,
            tx_align: Some(TxAlignProperties {
                id: transcript_info.id.clone(),
                pos: tx_offset,
                cigar: CigarString(tx_cigar).to_string(),
                alen: tx_aligned_bases,
                se_insert_size,
            }),
        };

        (Some(alignment), region)
    }
}

fn is_read_exonic(
    splice_segments: &[SpliceSegment],
    exon_info: &[StarExon],
    first_exon: usize,
    last_exon: usize,
    min_overlap_frac: f64,
    tx_shift: i64,
) -> bool {
    let exon_window = &exon_info[first_exon..last_exon + 1];
    for segment in splice_segments {
        let (start, end) = (segment.start - tx_shift, segment.end - tx_shift);
        // find first exon that ends to the right of the segment start
        let ex_idx = bisect(exon_window, start, &|ex| ex.end, BisectDirection::Right) + first_exon;
        //let ex_idx = exon_info.binary_search_by_key(&segment.start, |ex| ex.end - 1).unwrap() as u64;
        if ex_idx > last_exon {
            // read is out of bounds
            return false;
        }
        let exon = &exon_info[ex_idx];
        if !overlap_at_least(start, end, exon.start, exon.end, min_overlap_frac) {
            return false;
        }
    }
    true
}

fn find_exons(
    exon_info: &[StarExon],
    read_start: i64,
    read_end: i64,
    first_exon: usize,
    last_exon: usize,
    intergenic_trim_bases: i64,
    intronic_trim_bases: i64,
) -> Option<(usize, usize)> {
    let ex_start = bisect(
        &exon_info[first_exon..last_exon + 1],
        read_start,
        &|ex| ex.end,
        BisectDirection::Right,
    ) + first_exon; // find first exon that ends to the right of the read start
    let ex_end = bisect(
        &exon_info[first_exon..last_exon + 1],
        read_end,
        &|ex| ex.start,
        BisectDirection::Left,
    ) - 1
        + first_exon; // find first exon that starts to the left of the read end
    //let ex_start = exon_info.binary_search_by_key(&read_start, |ex| ex.end - 1).unwrap() as u64; // find first exon that ends to the right of the read start
    //let ex_end = exon_info.binary_search_by_key(&read_end, |ex| ex.start - 1).unwrap() as u64 - 1; // find first exon that starts to the left of the read end

    if (ex_start > last_exon) || (ex_end < first_exon) {
        // read is out of bounds
        return None;
    }

    let starting_exon = &exon_info[ex_start];
    let ending_exon = &exon_info[ex_end];

    if read_start < starting_exon.start {
        // read overhangs exon on the left
        let overhang = starting_exon.start - read_start;
        let trim_bases = if ex_start < first_exon {
            intergenic_trim_bases
        } else {
            intronic_trim_bases
        };
        if overhang > trim_bases {
            // too much overhang
            return None;
        };
    }

    if read_end > ending_exon.end {
        // read overhangs exon on the right
        let overhang = read_end - ending_exon.end;
        let trim_bases = if ex_end > last_exon {
            intergenic_trim_bases
        } else {
            intronic_trim_bases
        };
        if overhang > trim_bases {
            // too much overhang
            return None;
        };
    }

    Some((ex_start, ex_end))
}

/// Push a non-transcriptome-compatible `aln` (`tx_align: None`) into `dest`, collapsing multiple
/// candidate transcripts of the same gene into one entry. Every `tx_align: None` alignment for a
/// given gene carries identical content (same gene, same strand, no per-transcript fields), so
/// which one is kept when duplicates collapse is immaterial — this only needs to keep the first
/// and skip the rest, unlike a transcript-ID-keyed entry (which is always unique per read and
/// never needs a dedup check at all).
fn push_gene_deduped(dest: &mut Vec<PendingAlignment>, aln: PendingAlignment) {
    if !dest.iter().any(|existing| existing.gene == aln.gene) {
        dest.push(aln);
    }
}

/// Whether the fraction of the read interval covered by the ref interval is at least `min_frac`.
/// Avoids computing the overlap fraction itself, since only the threshold comparison is needed:
/// `overlap_bases / read_len >= min_frac` iff `overlap_bases >= min_frac * read_len` (`read_len`
/// is always positive here), which trades a per-call floating-point division for a multiplication.
fn overlap_at_least(
    read_start: i64,
    read_end: i64,
    ref_start: i64,
    ref_end: i64,
    min_frac: f64,
) -> bool {
    let mut overlap_bases = cmp::min(ref_end, read_end) - cmp::max(ref_start, read_start);
    if overlap_bases < 0 {
        overlap_bases = 0;
    }
    (overlap_bases as f64) >= min_frac * ((read_end - read_start) as f64)
}

/// Segment the cigar string into the three segments: the initial clipping, the spliced alignment, and the final clipping.
/// The spliced alignment is returned as `Vec<SpliceSegment>`. Each `SpliceSegment` represents a block of cigar operations
/// not containing any RefSkip sections, and is annotated with the reference start/end position of the block.
fn get_cigar_segments(
    read: &Record,
    alignment_start: i64,
) -> (Vec<Cigar>, Vec<Cigar>, Vec<SpliceSegment>) {
    // No individual cigar Vec below (left_clip, right_clip, or a single segment's `cigar`) can
    // ever hold more elements than the read's total op count, since every op contributes to at
    // most one of them (a RefSkip op contributes to none, just starting a new segment) — so
    // `cigar_len` is a safe capacity bound for each, exact in the common no-clip/no-splice case.
    let cigar_len = read.cigar_len();
    let mut left_clip: Vec<Cigar> = Vec::new();
    let mut right_clip: Vec<Cigar> = Vec::new();
    let mut splice_segments: Vec<SpliceSegment> = Vec::new();
    let mut seen_nonclips = false; // whether we've seen non-clip bases yet
    let mut curr_segment = SpliceSegment {
        start: alignment_start,
        end: alignment_start,
        cigar: Vec::with_capacity(cigar_len),
    };

    // Decode the raw (u32-packed) cigar ops directly instead of calling `read.cigar()`, which
    // would allocate and fully decode its own `Vec<Cigar>` that we'd only immediately re-walk
    // and discard.
    // See https://docs.rs/rust-htslib/latest/src/rust_htslib/bam/record.rs.html#593 for reference on the raw cigar encoding.
    for (i, &raw) in read.raw_cigar().iter().enumerate() {
        let len = raw >> 4;
        let c = match raw & 0b1111 {
            0 => Cigar::Match(len),
            1 => Cigar::Ins(len),
            2 => Cigar::Del(len),
            3 => Cigar::RefSkip(len),
            4 => Cigar::SoftClip(len),
            5 => Cigar::HardClip(len),
            6 => Cigar::Pad(len),
            7 => Cigar::Equal(len),
            8 => Cigar::Diff(len),
            op => panic!("Unexpected cigar operation: {op} (raw={raw:#x})"),
        };
        match c {
            Cigar::HardClip(_) | Cigar::SoftClip(_) => {
                if seen_nonclips {
                    right_clip.push(c);
                } else {
                    left_clip.push(c);
                }
            }
            Cigar::RefSkip(_) => {
                seen_nonclips = true;
                let next_start = curr_segment.end + c.len() as i64;
                splice_segments.push(curr_segment);
                curr_segment = SpliceSegment {
                    start: next_start,
                    end: next_start,
                    // Ops remaining after this one, from the loop position — a tighter bound
                    // than `cigar_len` alone, without re-summing prior segments' cigar Vecs.
                    cigar: Vec::with_capacity(cigar_len - i - 1),
                };
            }
            Cigar::Ins(_) => {
                seen_nonclips = true;
                curr_segment.cigar.push(c);
            }
            Cigar::Match(_) | Cigar::Del(_) | Cigar::Equal(_) | Cigar::Diff(_) => {
                seen_nonclips = true;
                curr_segment.end += c.len() as i64;
                curr_segment.cigar.push(c);
            }
            Cigar::Pad(_) => unreachable!(),
        }
    }

    splice_segments.push(curr_segment);
    (left_clip, right_clip, splice_segments)
}

fn align_junctions(
    left_clip: &[Cigar],
    right_clip: &[Cigar],
    splice_segments: &[SpliceSegment],
    exon_info: &[StarExon],
    tolerance: i64,
    tx_shift: i64,
) -> Option<(Vec<Cigar>, i64)> {
    if splice_segments.len() != exon_info.len() {
        return None;
    }
    let mut full_cigar = Vec::new();
    let mut aligned_bases = 0;
    full_cigar.extend_from_slice(left_clip);
    for i in 0..splice_segments.len() {
        let curr_segment = &splice_segments[i];
        let (segment_start, segment_end) =
            (curr_segment.start - tx_shift, curr_segment.end - tx_shift);
        let curr_exon = &exon_info[i];
        aligned_bases += curr_exon.len();
        let mut tmp_cigar = Vec::new();
        tmp_cigar.extend_from_slice(&curr_segment.cigar);

        // align the start
        let start_diff = curr_exon.start - segment_start;
        if i == 0 {
            // first segment
            if start_diff > 0 {
                // overhang -> softclip
                tmp_cigar =
                    mask_read_bases(&mut tmp_cigar, Cigar::SoftClip(start_diff as u32), false);
            } else if start_diff < 0 {
                // underhang -> decrement aligned bases
                aligned_bases -= start_diff.abs();
            }
        } else if start_diff.abs() > tolerance {
            return None; // can't align properly
        } else if start_diff > 0 {
            // overhang -> mark as insertion
            tmp_cigar = mask_read_bases(&mut tmp_cigar, Cigar::Ins(start_diff as u32), false);
        } else if start_diff < 0 {
            // underhang -> mark as deletion
            tmp_cigar = mark_deleted_ref_bases(
                &mut tmp_cigar,
                start_diff.unsigned_abs().try_into().unwrap(),
                false,
            );
        }

        // align the end
        let end_diff = segment_end - curr_exon.end - 1;
        if i == splice_segments.len() - 1 {
            // last segment
            if end_diff > 0 {
                // overhang -> softclip
                tmp_cigar = mask_read_bases(&mut tmp_cigar, Cigar::SoftClip(end_diff as u32), true);
            } else if end_diff < 0 {
                // underhang -> decrement aligned bases
                aligned_bases -= end_diff.abs();
            }
        } else if end_diff.abs() > tolerance {
            return None; // can't align properly
        } else if end_diff > 0 {
            // overhang -> mark as insertion
            tmp_cigar = mask_read_bases(&mut tmp_cigar, Cigar::Ins(end_diff as u32), true);
        } else if end_diff < 0 {
            // underhang -> mark as deletion
            tmp_cigar = mark_deleted_ref_bases(
                &mut tmp_cigar,
                end_diff.unsigned_abs().try_into().unwrap(),
                true,
            );
        }

        // extend
        extend_cigar(&mut full_cigar, &tmp_cigar);
    }
    extend_cigar(&mut full_cigar, right_clip);

    Some((full_cigar, aligned_bases))
}

/// Append `new_cigar` to `cigar`, merging the ops on either side of the join if they are the
/// same kind.
fn extend_cigar(cigar: &mut Vec<Cigar>, new_cigar: &[Cigar]) {
    if let (Some(&old_tail), Some(&new_head)) = (cigar.last(), new_cigar.first())
        && old_tail.char() == new_head.char()
    {
        let tail = cigar.len() - 1;
        cigar[tail] = set_cigar_len(&new_head, old_tail.len() + new_head.len());
        cigar.extend_from_slice(&new_cigar[1..]);
        return;
    }
    cigar.extend_from_slice(new_cigar);
}

fn mark_deleted_ref_bases(cigar: &mut [Cigar], del_len: u32, reverse: bool) -> Vec<Cigar> {
    let mut new_cigar = Vec::new();
    let del = Cigar::Del(del_len);
    if reverse {
        new_cigar.push(del);
        new_cigar.extend_from_slice(cigar);
    } else {
        new_cigar.extend_from_slice(cigar);
        new_cigar.push(del);
    };
    new_cigar
}

fn set_cigar_len(cig: &Cigar, len: u32) -> Cigar {
    use rust_htslib::bam::record::Cigar::{
        Del, Diff, Equal, HardClip, Ins, Match, Pad, RefSkip, SoftClip,
    };

    match cig {
        Match(_) => Match(len),
        Ins(_) => Ins(len),
        Del(_) => Del(len),
        RefSkip(_) => RefSkip(len),
        SoftClip(_) => SoftClip(len),
        HardClip(_) => HardClip(len),
        Pad(_) => Pad(len),
        Equal(_) => Equal(len),
        Diff(_) => Diff(len),
    }
}

fn mask_read_bases(cigar: &mut [Cigar], mask: Cigar, reverse: bool) -> Vec<Cigar> {
    // NOTE: this assumes that refskips have been removed
    let mut new_cigar = Vec::new();
    let mask_len = mask.len();
    let mut consumed_bases = 0;
    new_cigar.push(mask);
    if reverse {
        cigar.reverse();
    }
    for c in cigar {
        if consumed_bases < mask_len {
            // this op should be masked
            let read_bases = match c {
                Cigar::Del(_) => 0, // deletions don't consume read bases
                _ => c.len(),
            };
            if consumed_bases + read_bases >= mask_len {
                let truncated = set_cigar_len(c, read_bases + consumed_bases - mask_len);
                new_cigar.push(truncated);
            };
            consumed_bases += read_bases;
        } else {
            // just copy the op
            new_cigar.push(*c);
        };
    }
    if reverse {
        new_cigar.reverse();
    }
    new_cigar
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;
    use std::collections::{BTreeMap, HashMap};
    use transcriptome::{Transcript, TranscriptIdx, TranscriptomeGene};

    fn test_gene(n: u32) -> Gene {
        Gene {
            id: format!("ENSG{n:011}"),
            name: format!("GENE{n}"),
        }
    }

    fn txomic_alignment(n: u32, strand: ReqStrand, pos: i64, cigar: &str) -> TranscriptAlignment {
        TranscriptAlignment {
            gene: test_gene(n),
            strand,
            tx_align: Some(TxAlignProperties {
                id: format!("ENST{n:011}"),
                pos,
                cigar: cigar.to_string(),
                alen: 0,
                se_insert_size: 0,
            }),
        }
    }

    fn intronic_alignment(n: u32, strand: ReqStrand) -> TranscriptAlignment {
        TranscriptAlignment {
            gene: test_gene(n),
            strand,
            tx_align: None,
        }
    }

    #[test]
    fn test_format_alignment_tag() {
        assert_eq!(format_alignment_tag(&[]), None);

        // A transcriptomic alignment renders as transcript ID, strand, position, CIGAR.
        // Note there is no separator between the strand and the position.
        assert_eq!(
            format_alignment_tag(&[txomic_alignment(1, ReqStrand::Forward, 1234, "90M")]),
            Some("ENST00000000001,+1234,90M".to_string())
        );
        assert_eq!(
            format_alignment_tag(&[txomic_alignment(2, ReqStrand::Reverse, 0, "5S85M")]),
            Some("ENST00000000002,-0,5S85M".to_string())
        );

        // In intron counting mode an intronic alignment renders as gene ID and strand only.
        assert_eq!(
            format_alignment_tag(&[intronic_alignment(3, ReqStrand::Forward)]),
            Some("ENSG00000000003,+".to_string())
        );

        // Multiple entries are semicolon-separated, and the two forms may be mixed.
        assert_eq!(
            format_alignment_tag(&[
                txomic_alignment(1, ReqStrand::Forward, 1234, "90M"),
                intronic_alignment(2, ReqStrand::Reverse),
                txomic_alignment(3, ReqStrand::Reverse, 77, "30M100N60M"),
            ]),
            Some(
                "ENST00000000001,+1234,90M;ENSG00000000002,-;ENST00000000003,-77,30M100N60M"
                    .to_string()
            )
        );
    }

    #[test]
    fn test_format_gx_gn_tags() {
        assert_eq!(format_gx_gn_tags(&[]), None);
        assert_eq!(
            format_gx_gn_tags(&[test_gene(1)]),
            Some(("ENSG00000000001".to_string(), "GENE1".to_string()))
        );
        assert_eq!(
            format_gx_gn_tags(&[test_gene(1), test_gene(2), test_gene(3)]),
            Some((
                "ENSG00000000001;ENSG00000000002;ENSG00000000003".to_string(),
                "GENE1;GENE2;GENE3".to_string()
            ))
        );
    }

    #[test]
    fn test_transcript_bounds_of_tid() {
        // Two chromosomes starting at 0 and 100, plus an empty one at 200.
        let chrom_starts = [0_i64, 100, 200];
        let tx_starts = [0_i64, 10, 10, 99, 100, 150];
        let bounds = transcript_bounds_of_tid(&tx_starts, &chrom_starts);
        // One entry per chromosome, plus the trailing transcript count.
        assert_eq!(bounds, vec![0, 4, 6, 6]);
        // chr0 holds transcripts 0..4, chr1 holds 4..6, chr2 is empty.
        assert_eq!(&tx_starts[bounds[0]..bounds[1]], &[0, 10, 10, 99]);
        assert_eq!(&tx_starts[bounds[1]..bounds[2]], &[100, 150]);
        assert!(tx_starts[bounds[2]..bounds[3]].is_empty());

        // The trailing entry must also make the last chromosome indexable when `chrom_starts`
        // carries STAR's end-of-genome sentinel.
        let with_sentinel = [0_i64, 100, 200, 300];
        let bounds = transcript_bounds_of_tid(&tx_starts, &with_sentinel);
        assert_eq!(bounds, vec![0, 4, 6, 6, 6]);
        assert_eq!(&tx_starts[bounds[1]..bounds[2]], &[100, 150]);

        assert_eq!(
            transcript_bounds_of_tid(&[], &chrom_starts),
            vec![0, 0, 0, 0]
        );
    }

    #[test]
    fn test_chromosome_restricted_bisect_matches_whole_genome() {
        // `annotate_alignment` searches only the read's own chromosome and adds the chromosome's
        // first transcript index back. That is exact because every transcript on an earlier
        // chromosome starts before any coordinate on this one, so all of them are counted.
        let chrom_starts = [0_i64, 100, 200];
        let tx_starts = [0_i64, 10, 10, 99, 100, 150, 150, 199];
        let bounds = transcript_bounds_of_tid(&tx_starts, &chrom_starts);
        let id = |x: &i64| *x;

        for (tid, &chrom_start) in chrom_starts.iter().enumerate() {
            let chrom_txs = bounds[tid]..bounds[tid + 1];
            let first = chrom_txs.start;
            for offset in 0..100 {
                let needle = chrom_start + offset;
                let restricted = first
                    + bisect(
                        &tx_starts[chrom_txs.clone()],
                        needle,
                        &id,
                        BisectDirection::Right,
                    );
                let whole_genome = bisect(&tx_starts, needle, &id, BisectDirection::Right);
                assert_eq!(restricted, whole_genome, "tid={tid} needle={needle}");
            }
        }
    }

    #[test]
    fn test_extend_cigar() {
        fn extended(old: &[Cigar], new: &[Cigar]) -> Vec<Cigar> {
            let mut cigar = old.to_vec();
            extend_cigar(&mut cigar, new);
            cigar
        }

        // Ops of the same kind on either side of the join are merged into one.
        assert_eq!(
            extended(&[Cigar::SoftClip(2), Cigar::Match(5)], &[Cigar::Match(7)]),
            vec![Cigar::SoftClip(2), Cigar::Match(12)]
        );
        // Ops of different kinds are simply concatenated.
        assert_eq!(
            extended(&[Cigar::Match(5)], &[Cigar::Ins(3), Cigar::Match(2)]),
            vec![Cigar::Match(5), Cigar::Ins(3), Cigar::Match(2)]
        );
        // Merging applies only at the join, not to like ops elsewhere.
        assert_eq!(
            extended(
                &[Cigar::Match(5), Cigar::Del(1)],
                &[Cigar::Match(2), Cigar::Match(3)]
            ),
            vec![
                Cigar::Match(5),
                Cigar::Del(1),
                Cigar::Match(2),
                Cigar::Match(3)
            ]
        );
        // An empty side leaves the other unchanged.
        assert_eq!(extended(&[], &[Cigar::Match(4)]), vec![Cigar::Match(4)]);
        assert_eq!(extended(&[Cigar::Match(4)], &[]), vec![Cigar::Match(4)]);
        assert_eq!(extended(&[], &[]), vec![]);
    }

    fn make_test_annotator(params: AnnotationParams) -> TranscriptAnnotator {
        /*
        Build a transcriptome. Things to test:
        - transcripts w/ single or multiple exons
        - transcripts that start / end at same pos
        - transcript that where max_end > end
        - pos / neg strand

        Transcript layout:
            00...05...10...15...20...25...30...35...40...45...50...55
        tx0 >>>>>>>>>>
        tx1 >>>>>>>>>>------------------------->>>>>>>>>>>>>>>
        tx2                          <<<<<-----<<<<<<<<<<

        NOTE: that STAR uses closed intervals (so transcript / exon ends are inclusive)
        */
        let transcript_info = vec![
            StarTranscript {
                id: "tx0".into(),
                start: 0,
                end: 9,
                max_end: 9,
                strand: 1,
                num_exons: 1,
                break_idx: 0,
            },
            StarTranscript {
                id: "tx1".into(),
                start: 0,
                end: 49,
                max_end: 49,
                strand: 1,
                num_exons: 2,
                break_idx: 1,
            },
            StarTranscript {
                id: "tx2".into(),
                start: 25,
                end: 44,
                max_end: 49,
                strand: 2,
                num_exons: 2,
                break_idx: 3,
            },
        ];

        let exon_info = vec![
            // tx0
            StarExon {
                start: 0,
                end: 9,
                cum_len: 0,
            },
            // tx1
            StarExon {
                start: 0,
                end: 9,
                cum_len: 0,
            },
            StarExon {
                start: 35,
                end: 49,
                cum_len: 10,
            },
            // tx2
            StarExon {
                start: 0,
                end: 4,
                cum_len: 0,
            },
            StarExon {
                start: 10,
                end: 19,
                cum_len: 5,
            },
        ];

        let chrom_starts = vec![0];
        let genome_of_tid = vec!["GRCh38".into()];

        let tx_gene_idx = vec![GeneIdx(0), GeneIdx(1), GeneIdx(2)];
        let tx_lengths = vec![1000, 2000, 2500];

        let genes = vec![
            TranscriptomeGene {
                idx: GeneIdx(0),
                id: "gx0".into(),
                name: "gene0".into(),
                properties: Vec::new(),
            },
            TranscriptomeGene {
                idx: GeneIdx(1),
                id: "gx1".into(),
                name: "gene1".into(),
                properties: Vec::new(),
            },
            TranscriptomeGene {
                idx: GeneIdx(2),
                id: "gx2".into(),
                name: "gene2".into(),
                properties: Vec::new(),
            },
        ];
        let gene_id_to_idx: HashMap<String, GeneIdx> =
            genes.iter().map(|g| (g.id.clone(), g.idx)).collect();
        let transcripts: Vec<Transcript> = ["tx0", "tx1", "tx2"]
            .into_iter()
            .enumerate()
            .map(|(i, id)| Transcript {
                idx: TranscriptIdx(i as u32),
                gene_idx: GeneIdx(i as u32),
                id: id.into(),
                chrom: "chr1".into(),
                strand: bio_types::strand::ReqStrand::Forward,
                exons: Vec::new(),
                properties: Vec::new(),
                cds: Vec::new(),
            })
            .collect();
        let transcript_id_to_idx: HashMap<String, TranscriptIdx> = transcripts
            .iter()
            .map(|tx| (tx.id.clone(), tx.idx))
            .collect();
        let gene_to_transcripts: BTreeMap<GeneIdx, Vec<TranscriptIdx>> = transcripts
            .iter()
            .map(|tx| (tx.gene_idx, vec![tx.idx]))
            .collect();
        let transcriptome = Transcriptome {
            genes,
            gene_id_to_idx,
            transcripts,
            transcript_id_to_idx,
            gene_to_transcripts,
        };

        let tx_starts: Vec<i64> = transcript_info.iter().map(|tx| tx.start).collect();
        let tx_bounds_of_tid = transcript_bounds_of_tid(&tx_starts, &chrom_starts);

        TranscriptAnnotator {
            chrom_starts,
            transcript_info,
            exon_info,
            tx_starts,
            tx_bounds_of_tid,
            tx_gene_idx,
            tx_lengths,
            params,
            genome_of_tid,
            transcriptome,
        }
    }

    fn check_annotation(
        rec: &Record,
        annotator: &TranscriptAnnotator,
        expected_transcripts: usize,
        expected_antisense: usize,
        expected_genes: Option<Vec<&str>>,
        expected_region: AnnotationRegion,
    ) {
        let result = annotator.annotate_alignment(rec);
        println!("{result:?}");
        assert_eq!(result.transcripts.len(), expected_transcripts);
        assert_eq!(result.antisense.len(), expected_antisense);
        if let Some(exp_genes) = expected_genes {
            assert_eq!(result.genes.len(), exp_genes.len());
            for (i, gene) in result.genes.iter().enumerate() {
                assert_eq!(gene.id, exp_genes[i]);
            }
        }
        assert_eq!(result.region, expected_region);
    }

    fn default_params() -> AnnotationParams {
        AnnotationParams {
            chemistry_strandedness: ReqStrand::Forward,
            chemistry_endedness: WhichEnd::ThreePrime,
            intergenic_trim_bases: 0,
            intronic_trim_bases: 0,
            junction_trim_bases: 0,
            region_min_overlap: 0.5,
            include_exons: true,
            include_introns: false,
            aligner: AlignerParam::Star,
        }
    }

    fn include_introns_params() -> AnnotationParams {
        AnnotationParams {
            chemistry_strandedness: ReqStrand::Forward,
            chemistry_endedness: WhichEnd::ThreePrime,
            intergenic_trim_bases: 0,
            intronic_trim_bases: 0,
            junction_trim_bases: 0,
            region_min_overlap: 0.5,
            include_exons: true,
            include_introns: true,
            aligner: AlignerParam::Star,
        }
    }

    #[test]
    fn test_include_introns() {
        // annotator without introns
        let tx_def = make_test_annotator(default_params());
        // annotator with introns
        let tx_int = make_test_annotator(include_introns_params());
        /*
        Transcript layout:
                    00...05...10...15...20...25...30...35...40...45...50...55
                tx0 >>>>>>>>>>
                tx1 >>>>>>>>>>------------------------->>>>>>>>>>>>>>>
                tx2                          <<<<<-----<<<<<<<<<<
        */
        let mut read = Record::new();
        let qname = "ClippedRead".as_bytes();
        let cigar = CigarString(vec![
            Cigar::SoftClip(2),
            Cigar::Match(5),
            Cigar::SoftClip(2),
        ]);
        let seq = "AAAAAAAAA".as_bytes();
        let qual = "IIIIIIIII".as_bytes();
        read.unset_flags();
        read.set_mapq(255);
        read.set_tid(0);
        read.set(qname, Some(&cigar), seq, qual);

        let gx1 = Some(vec!["gx1"]);
        let gx2 = Some(vec!["gx2"]);
        let no_gene = Some(Vec::new());
        // Intron sense alignment
        read.set_pos(15);
        read.unset_reverse();
        check_annotation(&read, &tx_def, 0, 0, None, AnnotationRegion::Intronic);
        check_annotation(
            &read,
            &tx_int,
            1,
            0,
            gx1.clone(),
            AnnotationRegion::Intronic,
        );

        // Intron antisense
        read.set_pos(15);
        read.set_reverse();
        check_annotation(&read, &tx_def, 0, 0, None, AnnotationRegion::Intronic);
        check_annotation(
            &read,
            &tx_int,
            0,
            1,
            no_gene.clone(),
            AnnotationRegion::Intronic,
        );

        // Exon sense of tx2 vs intron antisense of tx1: choose exon
        read.set_pos(25);
        read.set_reverse();
        check_annotation(&read, &tx_def, 1, 0, None, AnnotationRegion::Exonic);
        check_annotation(&read, &tx_int, 1, 0, gx2.clone(), AnnotationRegion::Exonic);

        // Exon anti-sense of tx2 vs intron sense of tx1: choose exon
        read.unset_reverse();
        check_annotation(&read, &tx_def, 0, 1, None, AnnotationRegion::Exonic);
        check_annotation(
            &read,
            &tx_int,
            0,
            1,
            no_gene.clone(),
            AnnotationRegion::Exonic,
        );

        // Intron sense (tx1) vs intron anti-sense (tx2)
        read.set_pos(30);
        read.unset_reverse();
        check_annotation(&read, &tx_def, 0, 0, None, AnnotationRegion::Intronic);
        check_annotation(
            &read,
            &tx_int,
            1,
            1,
            gx1.clone(),
            AnnotationRegion::Intronic,
        );

        // 2 exons sense
        read.set_pos(0);
        read.unset_reverse();
        check_annotation(&read, &tx_def, 2, 0, None, AnnotationRegion::Exonic);
        check_annotation(
            &read,
            &tx_int,
            2,
            0,
            Some(vec!["gx0", "gx1"]),
            AnnotationRegion::Exonic,
        );

        read.set_pos(35);
        read.unset_reverse();
        check_annotation(&read, &tx_def, 1, 1, None, AnnotationRegion::Exonic);
        check_annotation(&read, &tx_int, 1, 1, gx1.clone(), AnnotationRegion::Exonic);
    }

    #[test]
    fn test_push_gene_deduped() {
        let make_gene_only_aln = |gene_idx: u32| PendingAlignment {
            gene: GeneIdx(gene_idx),
            strand: ReqStrand::Forward,
            tx_align: None,
        };

        // Two different candidate transcripts of the same gene, both without a
        // transcriptome-compatible alignment, collapse to a single entry.
        let mut dest = Vec::new();
        push_gene_deduped(&mut dest, make_gene_only_aln(0));
        push_gene_deduped(&mut dest, make_gene_only_aln(0));
        assert_eq!(dest.len(), 1);

        // A different gene is kept as a separate entry.
        push_gene_deduped(&mut dest, make_gene_only_aln(1));
        assert_eq!(dest.len(), 2);
    }

    #[test]
    fn test_transcriptome_basic() {
        let mut txome = make_test_annotator(default_params());

        let mut read = Record::new();
        let qname = "ClippedRead".as_bytes();
        let cigar = CigarString(vec![
            Cigar::SoftClip(2),
            Cigar::Match(8),
            Cigar::SoftClip(2),
        ]);
        let seq = "AAAAAAAAAAAA".as_bytes();
        let qual = "IIIIIIIIIIII".as_bytes();
        read.unset_flags();
        read.set_mapq(255);
        read.set_tid(0);
        read.set(qname, Some(&cigar), seq, qual);

        // test different positions
        read.set_pos(0); // non-clipped portion entirely exonic (tx0/tx1)
        check_annotation(&read, &txome, 2, 0, None, AnnotationRegion::Exonic);
        read.set_pos(5); // non-clipped portion mostly exonic, but is not consistent with exon boundaries
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Exonic);
        read.set_pos(8); // mostly intronic (overlap exon on left)
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intronic);
        read.set_pos(10); // entirely intronic
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intronic);
        read.set_pos(20); // mostly intronic (overlap exon on right)
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intronic);
        read.set_pos(23); // overlaps intron / intergenic on either side, but mostly exonic
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Exonic);
        read.set_pos(25); // mostly exonic, antisense to tx2
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Exonic);
        read.set_pos(28); // overlaps exons on either side, but mostly intronic
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intronic);
        read.set_pos(35); // entirely exonic (tx1/tx2, tx2 is antisense)
        check_annotation(&read, &txome, 1, 1, None, AnnotationRegion::Exonic);
        read.set_pos(45); // mostly exonic (hanging off end)
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Exonic);
        read.set_pos(48); // mostly intergenic
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intergenic);
        read.set_pos(50); // totally intergenic
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intergenic);

        // test different overlap threshold
        read.set_pos(5);
        txome.params.region_min_overlap = 0.8;
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intronic);

        // test unmapped
    }

    #[test]
    fn test_transcriptome_strand() {
        let mut txome = make_test_annotator(default_params());

        let mut read = Record::new();
        let qname = "ClippedRead".as_bytes();
        let cigar = CigarString(vec![
            Cigar::SoftClip(2),
            Cigar::Match(8),
            Cigar::SoftClip(2),
        ]);
        let seq = "AAAAAAAAAAAA".as_bytes();
        let qual = "IIIIIIIIIIII".as_bytes();
        read.unset_flags();
        read.set_mapq(255);
        read.set_tid(0);
        read.set(qname, Some(&cigar), seq, qual);
        read.set_pos(0);
        read.set_paired();

        // positive chemistry, R2 forward strand
        read.set_last_in_template();
        check_annotation(&read, &txome, 0, 2, None, AnnotationRegion::Exonic);

        // positive chemistry, R2 negative strand
        read.set_reverse();
        check_annotation(&read, &txome, 2, 0, None, AnnotationRegion::Exonic);

        // negative chemistry, R2 negative strand
        txome.params.chemistry_strandedness = ReqStrand::Reverse;
        check_annotation(&read, &txome, 0, 2, None, AnnotationRegion::Exonic);
    }

    #[test]
    fn test_transcriptome_splice() {
        let txome = make_test_annotator(default_params());

        let mut read = Record::new();
        let qname = "SplicedRead".as_bytes();
        let cigar = CigarString(vec![Cigar::Match(5), Cigar::RefSkip(25), Cigar::Match(7)]);
        let seq = "AAAAAAAAAAAA".as_bytes();
        let qual = "IIIIIIIIIIII".as_bytes();
        read.unset_flags();
        read.set_mapq(255);
        read.set_tid(0);
        read.set(qname, Some(&cigar), seq, qual);

        read.set_pos(0); // first segment is exonic, but second segment is intronic -> intronic
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intronic);

        read.set_pos(5); // exonic w/ correct splice junctions for tx1
        check_annotation(&read, &txome, 1, 0, None, AnnotationRegion::Exonic);

        read.set_pos(6); // misaligned splice junction, but each segment is exonic
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Exonic);

        read.set_pos(25); // one segment intronic, other intergenic -> intergenic
        check_annotation(&read, &txome, 0, 0, None, AnnotationRegion::Intergenic);
    }
}
