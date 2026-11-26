use crate::mark_dups::DupInfo;
use crate::transcript::{
    AnnotationData, AnnotationParams, AnnotationRegion, PairAnnotationData, TranscriptAnnotator,
};
use anyhow::Result;
use barcode::{BcSeq, ReqStrand};
use cr_bam::bam_tags::{
    ALIGNMENT_SCORE_TAG, ANTISENSE_TAG, EDIT_DISTANCE_TAG, EXTRA_FLAGS_TAG, ExtraFlags,
    FEATURE_IDS_TAG, FEATURE_QUAL_TAG, FEATURE_RAW_TAG, FEATURE_SEQ_TAG, GAP_COORDINATES_TAG,
    GENE_ID_TAG, GENE_NAME_TAG, MULTIMAPPER_TAG, PROBE_TAG, PROC_BC_SEQ_TAG, PROC_UMI_SEQ_TAG,
    RAW_BARCODE_QUAL_TAG, RAW_BARCODE_SEQ_TAG, RAW_GEL_BEAD_BARCODE_QUAL_TAG,
    RAW_GEL_BEAD_BARCODE_SEQ_TAG, RAW_UMI_QUAL_TAG, RAW_UMI_SEQ_TAG, READ_GROUP_TAG, REGION_TAG,
    REST_R1_QUAL_TAG, REST_R1_SEQ_TAG, REST_R2_QUAL_TAG, REST_R2_SEQ_TAG, SPATIAL_BC_TAG,
    TRANSCRIPT_TAG, UNPAIRED_GENE_ID_TAG, UNPAIRED_GENE_NAME_TAG,
};
use cr_types::{
    AlignerParam, ChemistryDef, FeatureData, FeatureReference, GapInfo, GenomeName, MappedProbe,
    RnaRead, UmiCount, UmiPart,
};
use fastq_set::WhichEnd;
use itertools::Itertools;
use martian_derive::{MartianStruct, martian_filetype};
use martian_filetypes::bin_file::BinaryFormat;
use martian_filetypes::lz4_file::Lz4;
use rust_htslib::bam::record::{Aux, AuxArray, Record};
use serde::{Deserialize, Serialize};
use stats::calculate_median_of_unsorted;
use std::cmp::min;
use std::collections::HashSet;
use std::iter::zip;
use std::path::Path;
use std::slice::Chunks;
use transcriptome::Gene;
use umi::UmiInfo;

pub const MAX_INSERT_SIZE: i64 = 1000;

fn attach_umi_tags(umi: &UmiInfo, record: &mut Record) {
    record
        .push_aux_unchecked(RAW_UMI_SEQ_TAG, Aux::String(umi.seq.as_str()))
        .unwrap();
    record
        .push_aux_unchecked(RAW_UMI_QUAL_TAG, Aux::String(umi.qual.as_str()))
        .unwrap();
}

/// Split the alignments of a read into its single primary alignment and its supplementary
/// alignments, preserving order. Secondary alignments are dropped, as are supplementary
/// alignments from any aligner other than minimap2. Panics unless exactly one primary exists.
fn split_primary_and_supplementary(
    recs: Vec<RecordAnnotation>,
) -> (RecordAnnotation, Vec<RecordAnnotation>) {
    let (primary, mut supplementary): (Vec<_>, Vec<_>) = recs
        .into_iter()
        .filter(|x| !x.as_record().is_secondary())
        .partition(|x| !x.as_record().is_supplementary());
    supplementary.retain(|x| x.aligner() == Some(&AlignerParam::Minimap2));
    (primary.into_iter().exactly_one().unwrap(), supplementary)
}

/// Apply `f` to every BAM record of a read: those of the primary alignment, then those of
/// each supplementary alignment.
fn for_each_output_rec<F: Fn(&mut Record)>(
    primary: &mut RecordAnnotation,
    supplementary: &mut [RecordAnnotation],
    f: F,
) {
    primary.for_each_rec(&f);
    for supp in supplementary {
        supp.for_each_rec(&f);
    }
}

/// TranscriptAnnotator handles annotating individual alignment records.  ReadAnnotator handle additional details
/// relating to paired-end reads and reads that generate multiple alignment records.
pub struct ReadAnnotator {
    annotator: TranscriptAnnotator,
}

impl ReadAnnotator {
    /// Create a new read annotator.
    pub fn new(
        reference_path: &Path,
        chemistry_def: &ChemistryDef,
        include_exons: bool,
        include_introns: bool,
        aligner: AlignerParam,
    ) -> Result<ReadAnnotator> {
        let params = AnnotationParams {
            chemistry_strandedness: chemistry_def.strandedness,
            chemistry_endedness: chemistry_def.endedness.unwrap_or(WhichEnd::ThreePrime),
            intergenic_trim_bases: 0,
            intronic_trim_bases: 0,
            junction_trim_bases: 0,
            region_min_overlap: 0.5,
            include_exons,
            include_introns,
            aligner,
        };
        let annotator = TranscriptAnnotator::new(reference_path, params)?;
        Ok(ReadAnnotator { annotator })
    }

    /// Annotate a single-end read.
    pub fn annotate_read_se(
        &self,
        read: RnaRead,
        alignments: Vec<Record>,
        umi_info: UmiInfo,
        index: usize,
    ) -> ReadAnnotations {
        let mut data: Vec<_> = alignments
            .into_iter()
            .map(|aln| {
                RecordAnnotation::new_se(&self.annotator, aln, self.annotator.params.aligner)
            })
            .collect();
        // Minimap2 does not include query sequence and quals for secondary alignments
        if self.annotator.params.aligner != AlignerParam::Minimap2 {
            rescue_alignments_se(&mut data);
        }
        ReadAnnotations::from_records(read, data, umi_info, false, index)
    }

    /// Annotate a paired-end read.
    pub fn annotate_read_pe(
        &self,
        read: RnaRead,
        r1_data: Vec<Record>,
        r2_data: Vec<Record>,
        umi_info: UmiInfo,
        index: usize,
    ) -> ReadAnnotations {
        // There should be at least one paired-end alignment
        assert!(!r2_data.is_empty());
        let pair_improper = r1_data.len() != r2_data.len();
        // Annotate pairs
        let mut data: Vec<_> = zip(r1_data, r2_data)
            .map(|(r1, r2)| {
                RecordAnnotation::new_pe(&self.annotator, r1, r2, self.annotator.params.aligner)
            })
            .collect();
        rescue_alignments_pe(data.as_mut_slice());
        ReadAnnotations::from_records(read, data, umi_info, pair_improper, index)
    }
}

/// Use transcriptome alignments to promote a single genome alignment
/// when none are confidently mapped to the genome.
/// Returns true if rescue took place.
pub fn rescue_alignments_se(recs: &mut [RecordAnnotation]) -> bool {
    // Check if rescue is appropriate and determine which record to promote
    let mut seen_genes = HashSet::new();
    let mut promote_index: Option<usize> = None;

    for (i, r1) in recs.iter().enumerate() {
        // Abort if any of the records mapped uniquely to the genome
        if is_conf_mapped(r1.as_record(), r1.aligner().unwrap()) {
            return false;
        }

        if let Some(anno) = r1.annotation().0 {
            // Only consider transcriptomic alignments for rescue
            if !anno.transcripts.iter().any(|x| x.tx_align.is_some()) {
                continue;
            }
            let genes = &anno.genes;
            // Track which record/record-pair we should promote;
            // Take the first record/pair with 1 gene
            if genes.len() == 1 {
                promote_index = promote_index.or(Some(i));
            }

            // Track number of distinct genes we're aligned to
            seen_genes.extend(genes);
        };
    }
    // There are >1 candidate genes to align to
    // or there are no candidate genes to align to.
    if seen_genes.len() > 1 || promote_index.is_none() {
        return false;
    }

    // Promote a single alignment
    for (i, r1) in recs.iter_mut().enumerate() {
        if promote_index.unwrap() == i {
            // Promote one alignment
            r1.set_rescued();
            let aligner = *r1.aligner().unwrap();
            let (rec, _) = r1.mut_rec();
            rec.set_mapq(aligner.high_conf_mapq());
            rec.unset_secondary();
        } else {
            let (rec, _) = r1.mut_rec();
            // Demote the rest
            rec.set_mapq(0);
            rec.set_secondary();
        }
    }

    true
}

/// in PeMapped, either read could be mapped, the other unmapped, so
/// is_conf_mapped must test !is_unmapped
fn is_conf_mapped(rec: &Record, aligner: &AlignerParam) -> bool {
    !rec.is_unmapped() && rec.mapq() == aligner.high_conf_mapq()
}

/// Use transcriptome alignments to promote a single genome alignment
/// when none are confidently mapped to the genome.
/// Returns true if rescue took place.
fn rescue_alignments_pe(pairs: &mut [RecordAnnotation]) -> bool {
    // Check if rescue is appropriate and determine which record to promote
    let mut seen_genes = HashSet::new();
    let mut promote_index: Option<usize> = None;

    for (i, pair) in pairs.iter().enumerate() {
        match pair {
            RecordAnnotation::PeMapped(rec1, _, rec2, _, anno, aligner) => {
                // Abort if any of the records mapped uniquely to the genome
                if is_conf_mapped(rec1, aligner) || is_conf_mapped(rec2, aligner) {
                    return false;
                }

                let genes = &anno.genes;

                // Track which record/record-pair we should promote;
                // Take the first record/pair with 1 gene
                if genes.len() == 1 {
                    promote_index = promote_index.or(Some(i));
                }

                // Track number of distinct genes we're aligned to
                seen_genes.extend(genes);
            }
            // A primary pair with a single mapped mate is classified as unmapped and has no
            // gene annotation, so rescue cannot establish a unique gene for the read.
            RecordAnnotation::Unmapped(rec1, _, _) => {
                if !rec1.is_secondary() && !rec1.is_supplementary() {
                    return false;
                }
            }
            _ => unimplemented!(),
        }
    }
    // There are >1 candidate genes to align to
    // or there are no candidate genes to align to.
    if seen_genes.len() > 1 || promote_index.is_none() {
        return false;
    }

    // Promote a single alignment
    for (i, pair) in pairs.iter_mut().enumerate() {
        match pair {
            RecordAnnotation::PeMapped(rec1, anno1, rec2, anno2, _, aligner) => {
                if promote_index.unwrap() == i {
                    anno1.rescued = true;
                    rec1.set_mapq(aligner.high_conf_mapq());
                    rec1.unset_secondary();
                    anno2.rescued = true;
                    rec2.set_mapq(aligner.high_conf_mapq());
                    rec2.unset_secondary();
                } else {
                    rec1.set_mapq(0);
                    rec1.set_secondary();
                    rec2.set_mapq(0);
                    rec2.set_secondary();
                }
            }
            _ => {
                assert!(
                    promote_index.unwrap() != i,
                    "attempted to promote invalid records!"
                );
            }
        }
    }

    true
}

/// Trait for annotation information.
pub trait AnnotationInfo {
    /// Return whether the read is mapped.
    fn is_mapped(&self) -> bool;

    /// Return whether the read is confidently mapped.
    fn is_conf_mapped(&self) -> bool;

    /// Return the mapping quality.
    fn mapq(&self) -> u8;

    /// Return whether the read is mapped antisense.
    fn is_mapped_antisense(&self) -> bool;

    /// Return whether the read is confidently mapped antisense.
    fn is_conf_mapped_antisense(&self) -> bool;

    /// Return whether the read pair has discordant gene mappings.
    fn is_gene_discordant(&self) -> bool;

    /// Is a read pair "improper", AKA an imbalanced number of R1/R2 pairs from STAR
    /// this should not happen.
    fn is_pair_improper(&self) -> bool;

    /// Is the alignment mapped uniquely to the
    /// genome and compatible with a single gene.
    fn is_conf_mapped_to_transcriptome(&self) -> bool;

    /// In intron mode on/off is the alignment high mapq, uniquely mapped to one
    /// gene and has a TX tag associated with a transcript, i.e.,
    /// TX:i:<transcript id>,<strand><pos>,<cigar>
    fn is_conf_mapped_unique_txomic(&self) -> bool;

    /// Does the read correspond uniquely to a single gene or feature.
    fn is_conf_mapped_to_feature(&self) -> bool;

    /// The unique genome this annotation confidently maps to if any.
    fn conf_mapped_genome(&self) -> Option<&GenomeName>;

    /// If we confidently mapped to a unique gene, which is it.
    fn conf_mapped_gene(&self) -> Option<(&GenomeName, &Gene)>;

    /// If we confidently mapped to a unique feature, which is it.
    fn conf_mapped_feature(&self, _: &FeatureReference) -> Option<usize>;

    /// The unique region in a genome this annotation confidently maps to if any.
    fn conf_mapped_region(&self) -> Option<(&GenomeName, AnnotationRegion)>;

    /// Return the alignment records.
    fn records(self) -> Vec<Record>;

    /// The set of genomes this annotation maps to. The set will
    /// be empty for an unmapped alignment and guaranteed to have at least
    /// one element for a mapped alignment.
    fn mapped_genomes(&self) -> HashSet<&GenomeName>;

    /// The set of (genome, gene) pairs this annotation maps to.
    fn mapped_genes(&self) -> HashSet<(&GenomeName, &Gene)>;

    /// The set of (genome, region) pairs this annotation maps to. The set will
    /// be empty for an unmapped alignment and guaranteed to have at least
    /// one element for a mapped alignment.
    fn mapped_regions(&self) -> HashSet<(&GenomeName, AnnotationRegion)>;

    /// If the read was a feature-barcode read.
    fn is_feature_read(&self) -> bool;

    /// If the feature data was extracted.
    fn is_feature_extracted(&self) -> bool;

    /// If the feature data was corrected.
    fn is_feature_corrected(&self) -> bool;

    /// If extracted features weren't found.
    fn is_feature_invalid(&self) -> bool;
}

martian_filetype! { ReadAnnotationsFile, "ann" }
/// Format for read annotations.
pub type ReadAnnotationsFormat = Lz4<BinaryFormat<ReadAnnotationsFile, Vec<ReadAnnotations>>>;

/// Annotation files with read count and file paths.
#[expect(missing_docs)]
#[derive(Clone, Debug, Serialize, Deserialize, MartianStruct)]
pub struct AnnotationFiles {
    pub num_reads: usize,
    pub files: Vec<ReadAnnotationsFormat>,
}

impl AnnotationFiles {
    /// Split files into chunks.
    pub fn make_chunks(&self, max_chunks: usize) -> Chunks<'_, ReadAnnotationsFormat> {
        let files_per_chunk = self.files.len().div_ceil(max_chunks).max(1);
        self.files.chunks(files_per_chunk)
    }
}

/// Read annotations with alignment and UMI info.
/// All data associated with a qname (single-end read or read pair)
/// The desired order of SAM tags is
/// NH:i HI:i AS:i nM:i TX:Z GX:Z GN:Z fr:Z fq:Z fb:Z fx:Z
/// RE:A MM:i xf:i ts:i li:i CR:Z CY:Z CB:Z UR:Z UY:Z UB:Z RG:Z
#[derive(Serialize, Deserialize)]
pub struct ReadAnnotations {
    /// Original read data.
    pub read: RnaRead,

    /// Locally-unique numeric index for this read.
    pub index: usize,

    /// Matched TSO sequence.
    pub matched_tso: bool,

    /// When paired-end, if there were imbalanced number of R1/R2 alignments.
    pub pair_improper: bool,

    /// Primary alignment.
    pub primary: RecordAnnotation,

    /// Supplementary alignments of the read, written to the BAM after the primary record. Only
    /// minimap2 produces them; they never contribute to metrics, UMI counting or duplicate marking.
    pub supplementary: Vec<RecordAnnotation>,

    /// UMI information.
    pub umi_info: UmiInfo,

    /// Filled in by mark_dups.
    pub dup_info: Option<DupInfo>,

    /// Alignment for PD purposes, generally for aligning FB reads to the reference.
    pub pd_alignment: Option<RecordAnnotation>,
}

impl ReadAnnotations {
    /// Create a `ReadAnnotations` from a `RecordAnnotation`.
    pub fn from_record(
        read: RnaRead,
        primary: RecordAnnotation,
        umi_info: UmiInfo,
        pair_improper: bool,
        read_index: usize,
    ) -> ReadAnnotations {
        ReadAnnotations {
            read,
            index: read_index,
            matched_tso: false,
            pair_improper,
            primary,
            supplementary: Vec::new(),
            umi_info,
            dup_info: None,
            pd_alignment: None,
        }
    }

    /// Create annotations from records.
    ///
    /// A primary record is neither secondary nor supplementary, and exactly one must exist.
    /// Minimap2 marks chimeric/split alignments as supplementary rather than secondary;
    /// those are kept, in order, as `supplementary`. Secondary records, and supplementary
    /// records from any other aligner, are dropped.
    pub fn from_records(
        read: RnaRead,
        recs: Vec<RecordAnnotation>,
        umi_info: UmiInfo,
        pair_improper: bool,
        read_index: usize,
    ) -> ReadAnnotations {
        let (primary, supplementary) = split_primary_and_supplementary(recs);
        ReadAnnotations {
            read,
            index: read_index,
            matched_tso: false,
            pair_improper,
            primary,
            supplementary,
            umi_info,
            dup_info: None,
            pd_alignment: None,
        }
    }

    /// Construct a new ReadAnnotations from a MappedProbe and SAM Record.
    pub fn from_mapped_probe_with_record(
        read: RnaRead,
        mut rec: Record,
        mut mapped_probe: MappedProbe,
        umi_info: UmiInfo,
        read_index: usize,
    ) -> ReadAnnotations {
        let star_multimapped =
            !rec.is_unmapped() && rec.mapq() < AlignerParam::Hurtle.high_conf_mapq();

        // Clear the UNMAPPED flag if the read maps to a probe.
        if mapped_probe.is_mapped() {
            rec.unset_unmapped();
        }

        // Set the mapping quality.
        rec.set_mapq(mapped_probe.mapq());

        // Set the multimapper tag MM:i:1 if the read maps confidently to a probe but multimapped with STAR.
        mapped_probe.set_rescued(star_multimapped && mapped_probe.is_conf_mapped());

        ReadAnnotations {
            read,
            index: read_index,
            matched_tso: false,
            pair_improper: false,
            primary: RecordAnnotation::new_probe(rec, mapped_probe),
            supplementary: Vec::new(),
            umi_info,
            dup_info: None,
            pd_alignment: None,
        }
    }

    /// Construct a new ReadAnnotations from a MappedProbe, without a STAR record.
    /// A mapped read is given the alignment score `AS:i` and edit distance `NM:i`
    /// of its probe alignment.
    pub fn from_mapped_probe(
        read: RnaRead,
        mapped_probe: MappedProbe,
        umi_info: UmiInfo,
        read_index: usize,
    ) -> ReadAnnotations {
        let mut record = read.to_bam_record();
        // Push the aligner tags first, so that they precede the tags added by
        // `attach_tags`, matching the tag order of a STAR record.
        if let Some(alignment_score) = mapped_probe.alignment_score() {
            record
                .push_aux_unchecked(
                    ALIGNMENT_SCORE_TAG,
                    Aux::I32(alignment_score.alignment_score),
                )
                .unwrap();
            record
                .push_aux_unchecked(
                    EDIT_DISTANCE_TAG,
                    Aux::I32(alignment_score.edit_distance as i32),
                )
                .unwrap();
        }
        Self::from_mapped_probe_with_record(read, record, mapped_probe, umi_info, read_index)
    }

    fn for_each_rec<F: Fn(&mut RecordAnnotation)>(&mut self, f: F) {
        f(&mut self.primary);
    }

    /// Attach tags needed for visium HD libraries
    fn attach_hd_tags(&mut self) -> Result<()> {
        assert!(!self.read.r2_exists());

        let rec = self.primary.mut_rec().0;

        // For HD libraries, the illumina read1 looks like
        // UMI-xx-BC1-xx-BC2-xx
        // where `xx` denotes an unknown (possibly zero length) sequence.
        // For simplicity, we attach the entire read1 sequence in the 1R/1Y tag
        // instead of having 5 additional tags (one each for `xx` and BC1/BC2).
        rec.push_aux_unchecked(
            REST_R1_SEQ_TAG,
            Aux::String(std::str::from_utf8(self.read.raw_illumina_read1_seq()).unwrap()),
        )?;
        rec.push_aux_unchecked(
            REST_R1_QUAL_TAG,
            Aux::String(std::str::from_utf8(self.read.raw_illumina_read1_qual()).unwrap()),
        )?;

        let bc_vec = self.read.barcode().to_string();
        rec.push_aux_unchecked(SPATIAL_BC_TAG, Aux::String(&bc_vec))?;

        // Attach the rest of R2, which follows the probe if the chemistry has an R2.
        if self.read.r1_range().read() != fastq_set::WhichRead::R2 {
            println!("Not attaching HD tags as the chemistry is R1 only!");
            return Ok(());
        }
        assert_eq!(self.read.r1_range().offset(), 0);
        if let Some(len) = self.read.r1_range().len() {
            let read2_end = self.read.r1_range().offset() + len;
            let read2_seq = self.read.raw_illumina_read2_seq();
            if read2_seq.len() > read2_end {
                let rest_r2_seq = std::str::from_utf8(&read2_seq[read2_end..]).unwrap();
                let rest_r2_qual =
                    std::str::from_utf8(&self.read.raw_illumina_read2_qual()[read2_end..]).unwrap();
                rec.push_aux_unchecked(REST_R2_SEQ_TAG, Aux::String(rest_r2_seq))?;
                rec.push_aux_unchecked(REST_R2_QUAL_TAG, Aux::String(rest_r2_qual))?;
            }
        }
        Ok(())
    }

    /// Attach tags needed by bamtofastq for RTL libraries.
    fn attach_rtl_tags(&mut self) {
        assert!(!self.read.r2_exists());
        let rec = self.primary.mut_rec().0;

        // Attach the gel-bead barcode.
        rec.push_aux_unchecked(
            RAW_GEL_BEAD_BARCODE_SEQ_TAG,
            Aux::String(self.read.raw_bc_construct_seq().gel_bead().as_str()),
        )
        .unwrap();
        rec.push_aux_unchecked(
            RAW_GEL_BEAD_BARCODE_QUAL_TAG,
            Aux::String(self.read.raw_bc_construct_qual().gel_bead().as_str()),
        )
        .unwrap();

        // Attach the rest of R1, which follows the UMI.
        let [UmiPart { range: umi }] = self.read.umi_parts.as_slice() else {
            unreachable!()
        };
        assert_eq!(umi.read(), fastq_set::WhichRead::R1);
        let umi_end = umi.offset() + umi.len().unwrap();
        let rest_r1_seq =
            std::str::from_utf8(&self.read.raw_illumina_read1_seq()[umi_end..]).unwrap();
        if !rest_r1_seq.is_empty() {
            let rest_r1_qual =
                std::str::from_utf8(&self.read.raw_illumina_read1_qual()[umi_end..]).unwrap();
            rec.push_aux_unchecked(REST_R1_SEQ_TAG, Aux::String(rest_r1_seq))
                .unwrap();
            rec.push_aux_unchecked(REST_R1_QUAL_TAG, Aux::String(rest_r1_qual))
                .unwrap();
        }

        // Attach the rest of R2, which follows the probe.
        assert_eq!(self.read.r1_range().read(), fastq_set::WhichRead::R2);
        assert_eq!(self.read.r1_range().offset(), 0);
        if let Some(len) = self.read.r1_range().len() {
            let read2_end = self.read.r1_range().offset() + len;
            let rest_r2_seq =
                std::str::from_utf8(&self.read.raw_illumina_read2_seq()[read2_end..]).unwrap();
            if !rest_r2_seq.is_empty() {
                let rest_r2_qual =
                    std::str::from_utf8(&self.read.raw_illumina_read2_qual()[read2_end..]).unwrap();
                rec.push_aux_unchecked(REST_R2_SEQ_TAG, Aux::String(rest_r2_seq))
                    .unwrap();
                rec.push_aux_unchecked(REST_R2_QUAL_TAG, Aux::String(rest_r2_qual))
                    .unwrap();
            }
        }
    }

    /// Attach the barcode tags to the SAM records.
    fn attach_barcode_tags(&mut self) {
        let bc_seq = self.read.raw_bc_seq();
        for_each_output_rec(&mut self.primary, &mut self.supplementary, |rec| {
            rec.push_aux_unchecked(RAW_BARCODE_SEQ_TAG, Aux::String(bc_seq.as_str()))
                .unwrap();
        });

        let bc_qual = self.read.raw_bc_qual();
        for_each_output_rec(&mut self.primary, &mut self.supplementary, |rec| {
            rec.push_aux_unchecked(RAW_BARCODE_QUAL_TAG, Aux::String(bc_qual.as_str()))
                .unwrap();
        });

        if self.read.barcode_is_valid() {
            let bc_vec = if self.read.barcode_is_spatial() {
                let mut sequence = BcSeq::new();
                let src = self.read.segmented_barcode;
                for s in src.sequence() {
                    sequence.push_unchecked(s);
                }
                sequence.to_string()
            } else {
                self.read.barcode().to_string()
            };
            for_each_output_rec(&mut self.primary, &mut self.supplementary, |rec| {
                rec.push_aux_unchecked(PROC_BC_SEQ_TAG, Aux::String(&bc_vec))
                    .unwrap();
            });
        }

        if self.read.has_probe_barcode() {
            self.attach_rtl_tags();
        }

        if self.read.is_spatial_segmented() {
            self.attach_hd_tags().unwrap();
        }
    }

    /// Attach the UMI tags to the SAM records.
    ///
    /// The corrected UMI tag `UB` is attached only when `include_corrected_umi` is true.
    fn attach_umi_tags(&mut self, include_corrected_umi: bool) {
        // Attach the raw UMI tags to the SAM records.
        // have to do this the hard way b/c borrowck
        let (rec1, rec2) = self.primary.mut_rec();
        attach_umi_tags(&self.umi_info, rec1);
        if let Some(rec2) = rec2 {
            attach_umi_tags(&self.umi_info, rec2);
        }
        for supp in &mut self.supplementary {
            supp.for_each_rec(|rec| attach_umi_tags(&self.umi_info, rec));
        }

        // Attach the corrected UMI tag to the SAM records.
        if include_corrected_umi && self.umi_info.is_valid {
            let umi = if let Some(dup_info) = &self.dup_info {
                dup_info.processed_umi.as_str()
            } else {
                self.umi_info.seq.as_str()
            };
            for_each_output_rec(&mut self.primary, &mut self.supplementary, |rec| {
                rec.push_aux_unchecked(PROC_UMI_SEQ_TAG, Aux::String(umi))
                    .unwrap();
            });
        }
    }

    /// Attach tags to the records of a read with a corrected UMI.
    pub fn attach_tags_with_corrected_umi(&mut self, read_group: &str) {
        self.attach_tags(read_group, true);
    }

    /// Attach tags to the records of a read without a corrected UMI.
    /// Omits the corrected UMI tag `UB` and the extra flags tag `xf`,
    /// because UMI correction and duplicate marking have not been performed.
    pub fn attach_tags_without_corrected_umi(&mut self, read_group: &str) {
        self.attach_tags(read_group, false);
    }

    /// Attach tags to the records, including `UB` and `xf` only if `include_corrected_umi_tag`.
    fn attach_tags(&mut self, read_group: &str, include_corrected_umi_tag: bool) {
        if let Some(dup_info) = self.dup_info.as_ref() {
            // Set dup
            if !dup_info.is_umi_count() && !dup_info.is_low_support_umi {
                self.primary.for_each_rec(Record::set_duplicate);
            }
        }

        let is_low_support_umi = if let Some(dup_info) = self.dup_info.as_ref() {
            dup_info.is_low_support_umi
        } else {
            false
        };

        let is_valid_umi = self.umi_info.is_valid;
        let is_valid_bc = self.read.barcode_is_valid();
        self.for_each_rec(|ann| {
            ann.attach_tags(
                is_valid_umi,
                is_low_support_umi,
                is_valid_bc,
                read_group,
                include_corrected_umi_tag,
            );
        });
        // Supplementary records get their own per-alignment annotation tags but carry no
        // counting semantics: their `xf` flags are all clear and they are never marked duplicate.
        for supp in &mut self.supplementary {
            supp.attach_tags(
                is_valid_umi,
                is_low_support_umi,
                is_valid_bc,
                read_group,
                false,
            );
            if include_corrected_umi_tag {
                supp.for_each_rec(|rec| {
                    attach_extra_flags(rec, false, false, false, false, false, false);
                });
            }
        }
        self.attach_barcode_tags();
        self.attach_umi_tags(include_corrected_umi_tag);
    }

    /// Return the insert size if available.
    pub fn insert_size(&self) -> Option<i64> {
        match &self.primary {
            RecordAnnotation::SeMapped(_, anno, _) => {
                calculate_median_of_unsorted(anno.transcripts.iter().filter_map(|tx| {
                    tx.tx_align.as_ref().and_then(|aln| {
                        let insert_size = aln.se_insert_size as i64;
                        if insert_size <= MAX_INSERT_SIZE && tx.strand == ReqStrand::Forward {
                            Some(insert_size)
                        } else {
                            None
                        }
                    })
                }))
            }
            RecordAnnotation::PeMapped(_, anno1, _, anno2, annop, _) => {
                calculate_median_of_unsorted(annop.genes.iter().filter_map(|gene| {
                    let tx1 = anno1.transcripts.iter().find(|x| &x.gene == gene);
                    let tx2 = anno2.transcripts.iter().find(|x| &x.gene == gene);
                    match (tx1, tx2) {
                        (Some(tx1), Some(tx2)) => {
                            if let Some(aln1) = tx1.tx_align.as_ref()
                                && let Some(aln2) = tx2.tx_align.as_ref()
                            {
                                let start = aln1.pos.min(aln2.pos);
                                let end = (aln1.pos + aln1.alen).max(aln2.pos + aln2.alen);
                                let insert_size = end - start;
                                if insert_size <= MAX_INSERT_SIZE {
                                    return Some(insert_size);
                                }
                            }
                            None
                        }
                        _ => None,
                    }
                }))
            }
            _ => None,
        }
    }
}

impl ReadAnnotations {
    fn iter_ann_info(&self) -> impl Iterator<Item = &RecordAnnotation> {
        std::iter::once(&self.primary)
    }

    /// Return the UMI count if available.
    pub fn umi_count(&self) -> Option<UmiCount> {
        self.dup_info.and_then(|info| info.umi_count())
    }

    /// Return whether this probe-read primary alignment was rescued by the
    /// Smith-Waterman fallback path. False for non-probe alignments.
    pub fn is_fallback_rescue(&self) -> bool {
        match &self.primary {
            RecordAnnotation::Probe(_, data) => data.is_fallback_rescue(),
            _ => false,
        }
    }
}

impl AnnotationInfo for ReadAnnotations {
    /// Return whether the read is mapped.
    fn is_mapped(&self) -> bool {
        self.primary.is_mapped()
    }

    /// Return whether the read is confidently mapped.
    fn is_conf_mapped(&self) -> bool {
        self.primary.is_conf_mapped()
    }

    /// Return the mapping quality.
    fn mapq(&self) -> u8 {
        self.primary.mapq()
    }

    fn is_mapped_antisense(&self) -> bool {
        self.iter_ann_info()
            .any(AnnotationInfo::is_mapped_antisense)
    }

    fn is_conf_mapped_antisense(&self) -> bool {
        self.primary.is_conf_mapped_antisense()
    }

    fn is_gene_discordant(&self) -> bool {
        self.primary.is_gene_discordant()
    }

    fn is_pair_improper(&self) -> bool {
        self.pair_improper
    }

    fn is_conf_mapped_to_transcriptome(&self) -> bool {
        self.primary.is_conf_mapped_to_transcriptome()
    }

    fn is_conf_mapped_unique_txomic(&self) -> bool {
        self.primary.is_conf_mapped_unique_txomic()
    }

    fn is_conf_mapped_to_feature(&self) -> bool {
        self.primary.is_conf_mapped_to_feature()
    }

    fn conf_mapped_genome(&self) -> Option<&GenomeName> {
        self.primary.conf_mapped_genome()
    }

    fn conf_mapped_gene(&self) -> Option<(&GenomeName, &Gene)> {
        self.primary.conf_mapped_gene()
    }

    fn conf_mapped_feature(&self, feature_reference: &FeatureReference) -> Option<usize> {
        self.primary.conf_mapped_feature(feature_reference)
    }

    fn conf_mapped_region(&self) -> Option<(&GenomeName, AnnotationRegion)> {
        self.primary.conf_mapped_region()
    }

    fn records(self) -> Vec<Record> {
        let mut records = self.primary.records();
        records.extend(
            self.supplementary
                .into_iter()
                .flat_map(AnnotationInfo::records),
        );
        records
    }

    /// Returns a set of genomes that the read's primary mapping maps to.
    /// This can return more than one genome if the read is a probe where each half maps to a different genome.
    /// Note: For paired-end reads, this will always be a set of size 0 or 1 because of explicit filtering in
    /// `PairAnnotationData::from_pair`.
    fn mapped_genomes(&self) -> HashSet<&GenomeName> {
        self.primary.mapped_genomes()
    }

    fn mapped_genes(&self) -> HashSet<(&GenomeName, &Gene)> {
        self.iter_ann_info()
            .flat_map(AnnotationInfo::mapped_genes)
            .collect()
    }

    fn mapped_regions(&self) -> HashSet<(&GenomeName, AnnotationRegion)> {
        self.primary.mapped_regions()
    }

    fn is_feature_read(&self) -> bool {
        self.read.library_type.is_fb()
    }

    fn is_feature_extracted(&self) -> bool {
        self.primary.is_feature_extracted()
    }

    fn is_feature_corrected(&self) -> bool {
        self.primary.is_feature_corrected()
    }

    fn is_feature_invalid(&self) -> bool {
        self.primary.is_feature_invalid()
    }
}

/// All data associated with a single BAM record.
#[derive(Debug, Serialize, Deserialize)]
pub enum RecordAnnotation {
    /// Unmapped record.
    Unmapped(Record, Option<Record>, AlignerParam),
    /// Single-end mapped record.
    SeMapped(Record, AnnotationData, AlignerParam),
    /// Paired-end mapped record.
    PeMapped(
        Record,
        AnnotationData,
        Record,
        AnnotationData,
        PairAnnotationData,
        AlignerParam,
    ),
    /// Probe record.
    Probe(Record, MappedProbe),
    /// Feature extracted record.
    FeatureExtracted(Record, FeatureData, Option<Record>),
}

impl AnnotationInfo for RecordAnnotation {
    fn is_mapped(&self) -> bool {
        match self {
            RecordAnnotation::SeMapped(_, _, _) => true,
            RecordAnnotation::PeMapped(_, _, _, _, _, _) => true,
            RecordAnnotation::Probe(_, data) => data.is_mapped(),
            RecordAnnotation::FeatureExtracted(_, _, _) => false,
            RecordAnnotation::Unmapped(_, _, _) => false,
        }
    }

    fn is_conf_mapped(&self) -> bool {
        match self {
            RecordAnnotation::SeMapped(rec, _, aligner) => is_conf_mapped(rec, aligner),
            RecordAnnotation::PeMapped(rec1, _, rec2, _, _, aligner) => {
                is_conf_mapped(rec1, aligner) || is_conf_mapped(rec2, aligner)
            }
            RecordAnnotation::Probe(_, data) => data.is_conf_mapped(),
            RecordAnnotation::FeatureExtracted(_, _, _) => false,
            RecordAnnotation::Unmapped(_, _, _) => false,
        }
    }

    /// Return the mapping quality of a read mapped to the transcriptome.
    /// Return the minimum mapping quality of paired-end reads.
    /// Return 0 for feature barcoding reads.
    /// Return 0 for unmapped reads.
    fn mapq(&self) -> u8 {
        match self {
            RecordAnnotation::SeMapped(rec, _, _) => rec.mapq(),
            RecordAnnotation::PeMapped(rec1, _, rec2, _, _, _) => min(rec1.mapq(), rec2.mapq()),
            RecordAnnotation::Probe(_rec, data) => data.mapq(),
            RecordAnnotation::FeatureExtracted(_, _, _) => 0,
            RecordAnnotation::Unmapped(_, _, _) => 0,
        }
    }

    fn is_mapped_antisense(&self) -> bool {
        match self {
            RecordAnnotation::SeMapped(_, anno, _) => anno.is_antisense(),
            RecordAnnotation::PeMapped(_, anno1, _, anno2, _, _) => {
                anno1.is_antisense() && anno2.is_antisense()
            }
            RecordAnnotation::Probe(_, _) => false,
            RecordAnnotation::FeatureExtracted(_, _, _) => false,
            RecordAnnotation::Unmapped(_, _, _) => false,
        }
    }

    fn is_conf_mapped_antisense(&self) -> bool {
        match self {
            RecordAnnotation::SeMapped(rec, anno, aligner) => {
                is_conf_mapped(rec, aligner) && anno.is_antisense()
            }
            RecordAnnotation::PeMapped(rec1, anno1, rec2, anno2, _, aligner) => {
                let rec1_is_conf_mapped = is_conf_mapped(rec1, aligner);
                let rec2_is_conf_mapped = is_conf_mapped(rec2, aligner);
                if rec1_is_conf_mapped && rec2_is_conf_mapped {
                    return anno1.is_antisense() && anno2.is_antisense();
                } else if rec1_is_conf_mapped {
                    return anno1.is_antisense();
                } else if rec2_is_conf_mapped {
                    return anno2.is_antisense();
                }
                false
            }
            RecordAnnotation::Probe(_, _) => false,
            RecordAnnotation::FeatureExtracted(_, _, _) => false,
            RecordAnnotation::Unmapped(_, _, _) => false,
        }
    }

    fn is_gene_discordant(&self) -> bool {
        match self {
            RecordAnnotation::SeMapped(_, _, _) => false,
            RecordAnnotation::PeMapped(rec1, _, rec2, _, annop, aligner) => {
                is_conf_mapped(rec1, aligner)
                    && is_conf_mapped(rec2, aligner)
                    && annop.genes.is_empty()
            }
            RecordAnnotation::Probe(_, _) => false,
            RecordAnnotation::FeatureExtracted(_, _, _) => false,
            RecordAnnotation::Unmapped(_, _, _) => false,
        }
    }

    // not implemented here, carried by the ReadAnnotations
    fn is_pair_improper(&self) -> bool {
        unimplemented!()
    }

    fn is_conf_mapped_to_feature(&self) -> bool {
        match self {
            RecordAnnotation::FeatureExtracted(_, data, _) => data.ids.len() == 1,
            _ => self.is_conf_mapped_to_transcriptome(),
        }
    }

    /// Is the alignment mapped uniquely to the
    /// genome and compatible with a single gene
    fn is_conf_mapped_to_transcriptome(&self) -> bool {
        self.conf_mapped_gene().is_some()
    }

    // In intron mode on/off is the alignment high mapq, uniquely mapped to one
    // gene and has a TX tag associated with a transcript, i.e.,
    // TX:i:<transcipt id>,<strand><pos>,<cigar>
    fn is_conf_mapped_unique_txomic(&self) -> bool {
        match self {
            RecordAnnotation::SeMapped(rec, anno, aligner) => {
                if is_conf_mapped(rec, aligner) && anno.genes.len() == 1 {
                    return anno
                        .transcripts
                        .iter()
                        .any(super::transcript::TranscriptAlignment::is_txomic);
                }
                false
            }
            RecordAnnotation::PeMapped(rec1, anno1, rec2, anno2, _, aligner) => {
                let rec1_is_conf_mapped = is_conf_mapped(rec1, aligner);
                let rec2_is_conf_mapped = is_conf_mapped(rec2, aligner);
                if rec1_is_conf_mapped && rec2_is_conf_mapped {
                    return anno1
                        .transcripts
                        .iter()
                        .any(super::transcript::TranscriptAlignment::is_txomic)
                        || anno2
                            .transcripts
                            .iter()
                            .any(super::transcript::TranscriptAlignment::is_txomic);
                } else if rec1_is_conf_mapped {
                    return anno1
                        .transcripts
                        .iter()
                        .any(super::transcript::TranscriptAlignment::is_txomic);
                } else if rec2_is_conf_mapped {
                    return anno2
                        .transcripts
                        .iter()
                        .any(super::transcript::TranscriptAlignment::is_txomic);
                }
                false
            }
            RecordAnnotation::Probe(_, data) => data.is_conf_mapped(),
            RecordAnnotation::FeatureExtracted(_, _, _) => false,
            RecordAnnotation::Unmapped(_, _, _) => false,
        }
    }

    fn conf_mapped_genome(&self) -> Option<&GenomeName> {
        match self {
            RecordAnnotation::SeMapped(rec, anno, aligner) => {
                if is_conf_mapped(rec, aligner) {
                    Some(&anno.genome)
                } else {
                    None
                }
            }
            RecordAnnotation::PeMapped(rec1, anno1, rec2, anno2, _, aligner) => {
                let rec1_is_conf_mapped = is_conf_mapped(rec1, aligner);
                let rec2_is_conf_mapped = is_conf_mapped(rec2, aligner);
                if rec1_is_conf_mapped && rec2_is_conf_mapped {
                    if anno1.genome == anno2.genome {
                        return Some(&anno1.genome);
                    }
                } else if rec1_is_conf_mapped {
                    return Some(&anno1.genome);
                } else if rec2_is_conf_mapped {
                    return Some(&anno2.genome);
                }
                None
            }
            RecordAnnotation::Probe(_, data) => {
                if data.is_conf_mapped() {
                    Some(data.genomes().exactly_one().unwrap_or_else(|it| {
                        panic!(
                            "A confidently mapped probe must have exactly one genome; found: {it}"
                        );
                    }))
                } else {
                    None
                }
            }
            RecordAnnotation::FeatureExtracted(_, _, _) => None,
            RecordAnnotation::Unmapped(_, _, _) => None,
        }
    }

    fn conf_mapped_gene(&self) -> Option<(&GenomeName, &Gene)> {
        match self {
            RecordAnnotation::SeMapped(rec, anno, aligner) => {
                if is_conf_mapped(rec, aligner) && anno.genes.len() == 1 {
                    Some((&anno.genome, &anno.genes[0]))
                } else {
                    None
                }
            }
            RecordAnnotation::PeMapped(rec1, anno1, rec2, anno2, annop, aligner) => {
                let rec1_is_conf_mapped = is_conf_mapped(rec1, aligner);
                let rec2_is_conf_mapped = is_conf_mapped(rec2, aligner);
                if rec1_is_conf_mapped && rec2_is_conf_mapped {
                    if annop.genes.len() == 1 {
                        return Some((&anno1.genome, &annop.genes[0]));
                    }
                } else if rec1_is_conf_mapped {
                    if anno1.genes.len() == 1 {
                        return Some((&anno1.genome, &anno1.genes[0]));
                    }
                } else if rec2_is_conf_mapped && anno2.genes.len() == 1 {
                    return Some((&anno2.genome, &anno2.genes[0]));
                }
                None
            }
            RecordAnnotation::Probe(_, data) => {
                if let Some(gene) = data.conf_gene() {
                    let genome = data.genomes().exactly_one().unwrap_or_else(|it| {
                        panic!(
                            "A probe with confidently mapped gene must have exactly one genome; found: {it}"
                        );
                    });
                    Some((genome, gene))
                } else {
                    None
                }
            }
            RecordAnnotation::FeatureExtracted(_, _, _) => None,
            RecordAnnotation::Unmapped(_, _, _) => None,
        }
    }

    fn conf_mapped_feature(&self, feature_reference: &FeatureReference) -> Option<usize> {
        match self {
            RecordAnnotation::FeatureExtracted(_, data, _) => {
                if data.ids.len() == 1 {
                    Some(data.ids[0].0)
                } else {
                    None
                }
            }
            _ => self
                .conf_mapped_gene()
                .map(|(_, gene)| feature_reference.gene_index(gene)),
        }
    }

    fn conf_mapped_region(&self) -> Option<(&GenomeName, AnnotationRegion)> {
        match self {
            RecordAnnotation::SeMapped(rec, anno, aligner) => {
                if is_conf_mapped(rec, aligner) {
                    Some((&anno.genome, anno.region))
                } else {
                    None
                }
            }
            RecordAnnotation::PeMapped(rec1, anno1, rec2, anno2, _, aligner) => {
                let rec1_is_conf_mapped = is_conf_mapped(rec1, aligner);
                let rec2_is_conf_mapped = is_conf_mapped(rec2, aligner);
                if rec1_is_conf_mapped && rec2_is_conf_mapped {
                    if anno1.genome == anno2.genome {
                        // doing this to ensure paired-end reads spanning intron-exon get counted
                        // if one of the reads is exonic -> pair is exonic
                        if anno1.region == AnnotationRegion::Exonic
                            || anno2.region == AnnotationRegion::Exonic
                        {
                            return Some((&anno1.genome, AnnotationRegion::Exonic));
                        }
                        // default the region of anno1
                        return Some((&anno1.genome, anno1.region));
                        // this function returns None if read1 read2 genomes don't match
                        // possibility of None must be handled downstream!
                        // ideally is_conf_mapped would take an annotation and ensure genomes are same
                    }
                } else if rec1_is_conf_mapped {
                    return Some((&anno1.genome, anno1.region));
                } else if rec2_is_conf_mapped {
                    return Some((&anno2.genome, anno2.region));
                }
                None
            }
            RecordAnnotation::Probe(_, data) => {
                if data.is_conf_mapped() {
                    Some((
                        data.genomes().exactly_one().unwrap_or_else(|it| {
                            panic!(
                                "A confidently mapped probe must have exactly one genome; found: {it}"
                            );
                        }),
                        AnnotationRegion::Exonic,
                    ))
                } else {
                    None
                }
            }
            RecordAnnotation::FeatureExtracted(_, _, _) => None,
            RecordAnnotation::Unmapped(_, _, _) => None,
        }
    }

    fn records(self) -> Vec<Record> {
        match self {
            RecordAnnotation::Unmapped(rec1, rec2, _)
            | RecordAnnotation::FeatureExtracted(rec1, _, rec2) => {
                if let Some(rec2) = rec2 {
                    vec![rec1, rec2]
                } else {
                    vec![rec1]
                }
            }
            RecordAnnotation::SeMapped(rec, _, _) => vec![rec],
            RecordAnnotation::PeMapped(rec1, _, rec2, _, _, _) => vec![rec1, rec2],
            RecordAnnotation::Probe(rec, _) => vec![rec],
        }
    }

    fn mapped_genomes(&self) -> HashSet<&GenomeName> {
        if let RecordAnnotation::Probe(_, data) = self {
            return data.genomes().collect();
        }

        let (ann1, ann2) = self.annotation();
        [ann1, ann2]
            .iter()
            .flatten()
            .map(|ann| &ann.genome)
            .collect()
    }

    fn mapped_genes(&self) -> HashSet<(&GenomeName, &Gene)> {
        if let RecordAnnotation::Probe(_, data) = self {
            return data.mapped_genes().collect();
        }

        let (ann1, ann2) = self.annotation();
        [ann1, ann2]
            .iter()
            .flatten()
            .flat_map(|ann| ann.genes.iter().map(move |gene| (&ann.genome, gene)))
            .collect()
    }

    fn mapped_regions(&self) -> HashSet<(&GenomeName, AnnotationRegion)> {
        if let RecordAnnotation::Probe(_, data) = self {
            return data
                .genomes()
                .map(|x| (x, AnnotationRegion::Exonic))
                .collect();
        }

        let (ann1, ann2) = self.annotation();
        [ann1, ann2]
            .into_iter()
            .flatten()
            .map(|ann| (&ann.genome, ann.region))
            .collect()
    }

    fn is_feature_read(&self) -> bool {
        unreachable!()
    }

    fn is_feature_extracted(&self) -> bool {
        match self {
            RecordAnnotation::FeatureExtracted(_, _, _) => true,
            RecordAnnotation::Unmapped(_, _, _) => false,
            _ => unreachable!(),
        }
    }

    fn is_feature_corrected(&self) -> bool {
        match self {
            RecordAnnotation::FeatureExtracted(_, data, _) => {
                if let Some(corrected) = &data.corrected_barcode {
                    corrected != &data.barcode
                } else {
                    false
                }
            }
            _ => unreachable!(),
        }
    }

    fn is_feature_invalid(&self) -> bool {
        match self {
            RecordAnnotation::FeatureExtracted(_, data, _) => data.corrected_barcode.is_none(),
            _ => unreachable!(),
        }
    }
}

impl RecordAnnotation {
    /// Create a new single-end record annotation.
    pub fn new_se(annotator: &TranscriptAnnotator, rec: Record, aligner: AlignerParam) -> Self {
        if rec.is_unmapped() {
            RecordAnnotation::Unmapped(rec, None, aligner)
        } else {
            let anno = annotator.annotate_alignment(&rec);
            RecordAnnotation::SeMapped(rec, anno, aligner)
        }
    }

    fn new_pe(
        annotator: &TranscriptAnnotator,
        rec1: Record,
        rec2: Record,
        aligner: AlignerParam,
    ) -> Self {
        // STAR _shouldn't_ return pairs where only a single end is mapped,
        //   but if it does, consider the pair unmapped
        if rec1.is_unmapped() || rec2.is_unmapped() {
            RecordAnnotation::Unmapped(rec1, Some(rec2), aligner)
        } else {
            let anno1 = annotator.annotate_alignment(&rec1);
            let anno2 = annotator.annotate_alignment(&rec2);
            let annop = PairAnnotationData::from_pair(&anno1, &anno2);
            RecordAnnotation::PeMapped(rec1, anno1, rec2, anno2, annop, aligner)
        }
    }

    /// Construct a new RecordAnnotation from a SAM Record and MappedProbe.
    /// Return a new Probe if either Record or MappedProbe is mapped.
    /// Return an new Unmapped if both Record and MappedProbe are unmapped.
    fn new_probe(rec: Record, mapped_probe: MappedProbe) -> Self {
        if rec.is_unmapped() && !mapped_probe.is_mapped() {
            RecordAnnotation::Unmapped(rec, None, AlignerParam::Hurtle)
        } else {
            RecordAnnotation::Probe(rec, mapped_probe)
        }
    }

    /// Return the BAM record of R1.
    pub fn as_record(&self) -> &Record {
        match self {
            RecordAnnotation::Unmapped(rec, _rec2, _) => rec,
            RecordAnnotation::SeMapped(rec, _, _) => rec,
            RecordAnnotation::PeMapped(rec1, _, _rec2, _, _, _) => rec1,
            RecordAnnotation::FeatureExtracted(rec1, _, _rec2) => rec1,
            RecordAnnotation::Probe(rec, _) => rec,
        }
    }

    /// Return the BAM record of R1.
    pub fn into_record(self) -> Record {
        match self {
            RecordAnnotation::Unmapped(rec, _rec2, _) => rec,
            RecordAnnotation::SeMapped(rec, _, _) => rec,
            RecordAnnotation::PeMapped(rec1, _, _rec2, _, _, _) => rec1,
            RecordAnnotation::FeatureExtracted(rec1, _, _rec2) => rec1,
            RecordAnnotation::Probe(rec, _) => rec,
        }
    }

    fn for_each_rec<F: Fn(&mut Record)>(&mut self, f: F) {
        let (rec1, rec2) = self.mut_rec();
        f(rec1);
        rec2.map(f);
    }

    fn mut_rec(&mut self) -> (&mut Record, Option<&mut Record>) {
        match self {
            RecordAnnotation::Unmapped(rec1, rec2, _) => (rec1, rec2.as_mut()),
            RecordAnnotation::SeMapped(rec, _, _) => (rec, None),
            RecordAnnotation::PeMapped(rec1, _, rec2, _, _, _) => (rec1, Some(rec2)),
            RecordAnnotation::FeatureExtracted(rec1, _, rec2) => (rec1, rec2.as_mut()),
            RecordAnnotation::Probe(rec, _) => (rec, None),
        }
    }

    fn annotation(&self) -> (Option<&AnnotationData>, Option<&AnnotationData>) {
        match self {
            RecordAnnotation::SeMapped(_, anno, _) => (Some(anno), None),
            RecordAnnotation::PeMapped(_, anno1, _, anno2, _, _) => (Some(anno1), Some(anno2)),
            RecordAnnotation::Probe(_, _) => unreachable!(),
            RecordAnnotation::FeatureExtracted(_, _, _) => (None, None),
            RecordAnnotation::Unmapped(_, _, _) => (None, None),
        }
    }

    fn aligner(&self) -> Option<&AlignerParam> {
        match self {
            RecordAnnotation::SeMapped(_, _, aligner) => Some(aligner),
            RecordAnnotation::PeMapped(_, _, _, _, _, aligner) => Some(aligner),
            RecordAnnotation::Probe(_, _) => unreachable!(),
            RecordAnnotation::FeatureExtracted(_, _, _) => unreachable!(),
            RecordAnnotation::Unmapped(_, _, aligner) => Some(aligner),
        }
    }

    fn set_rescued(&mut self) {
        match self {
            RecordAnnotation::SeMapped(_, anno, _) => anno.rescued = true,
            RecordAnnotation::PeMapped(_, anno1, _, anno2, _, _) => {
                anno1.rescued = true;
                anno2.rescued = true;
            }
            RecordAnnotation::Probe(_, _) => unreachable!(),
            RecordAnnotation::FeatureExtracted(_, _, _) => unreachable!(),
            RecordAnnotation::Unmapped(_, _, _) => panic!("Unmapped annotations cannot be rescued"),
        }
    }

    /// Add transcript TX tag to a BAM record.
    fn attach_transcript_tag(&mut self) {
        let attach_transcript_tag = |rec: &mut Record, anno: &AnnotationData| {
            if let Some(tag) = anno.make_tx_tag() {
                rec.push_aux_unchecked(TRANSCRIPT_TAG, Aux::String(&tag))
                    .unwrap();
            }
        };
        match self {
            &mut RecordAnnotation::SeMapped(ref mut rec, ref anno, _) => {
                attach_transcript_tag(rec, anno);
            }
            &mut RecordAnnotation::PeMapped(
                ref mut rec1,
                ref anno1,
                ref mut rec2,
                ref anno2,
                _,
                _,
            ) => {
                attach_transcript_tag(rec1, anno1);
                attach_transcript_tag(rec2, anno2);
            }
            RecordAnnotation::Probe(_, _) => {} // TODO
            RecordAnnotation::FeatureExtracted(_, _, _) => {}
            RecordAnnotation::Unmapped(_, _, _) => {}
        }
    }

    /// Add tags to a BAM record.
    /// Set is_conf_mapped to true if the qname is confidently mapped to
    /// the transcriptome.
    fn attach_basic_tags(&mut self) {
        let attach_basic_tags = |record: &mut Record, anno: &AnnotationData| {
            record
                .push_aux_unchecked(REGION_TAG, Aux::Char(anno.make_re_tag().as_bytes()[0]))
                .unwrap();

            if let Some(tag) = anno.make_mm_tag() {
                record
                    .push_aux_unchecked(MULTIMAPPER_TAG, Aux::I32(tag))
                    .unwrap();
            }

            if let Some(tag) = anno.make_an_tag() {
                record
                    .push_aux_unchecked(ANTISENSE_TAG, Aux::String(&tag))
                    .unwrap();
            }
        };
        match self {
            &mut RecordAnnotation::SeMapped(ref mut rec, ref anno, _) => {
                attach_basic_tags(rec, anno);
            }
            &mut RecordAnnotation::PeMapped(
                ref mut rec1,
                ref anno1,
                ref mut rec2,
                ref anno2,
                _,
                _,
            ) => {
                attach_basic_tags(rec1, anno1);
                attach_basic_tags(rec2, anno2);
            }
            &mut RecordAnnotation::Probe(ref mut rec, ref data) => {
                if data.is_mapped() {
                    rec.push_aux_unchecked(REGION_TAG, Aux::Char(b'E')).unwrap();
                }
                if data.is_rescued() {
                    rec.push_aux_unchecked(MULTIMAPPER_TAG, Aux::I32(1))
                        .unwrap();
                }
            }
            RecordAnnotation::FeatureExtracted(_, _, _) => {}
            RecordAnnotation::Unmapped(_, _, _) => {}
        }
    }

    /// Add tags to a BAM record.
    /// Set is_conf_mapped to true if the qname is confidently mapped to
    /// the transcriptome.
    fn attach_tags(
        &mut self,
        is_valid_umi: bool,
        is_low_support_umi: bool,
        is_valid_bc: bool,
        read_group: &str,
        include_extra_flags: bool,
    ) {
        self.for_each_rec(|rec| {
            rec.push_aux_unchecked(READ_GROUP_TAG, Aux::String(read_group))
                .unwrap();
        });
        self.attach_transcript_tag();

        match self {
            &mut RecordAnnotation::SeMapped(ref mut rec, ref anno, _) => {
                if let Some((tag_gx, tag_gn)) = anno.make_gx_gn_tags() {
                    rec.push_aux_unchecked(GENE_ID_TAG, Aux::String(&tag_gx))
                        .unwrap();
                    rec.push_aux_unchecked(GENE_NAME_TAG, Aux::String(&tag_gn))
                        .unwrap();
                    rec.push_aux_unchecked(FEATURE_IDS_TAG, Aux::String(&tag_gx))
                        .unwrap();
                }
            }
            &mut RecordAnnotation::PeMapped(
                ref mut rec1,
                ref anno1,
                ref mut rec2,
                ref anno2,
                ref annop,
                _,
            ) => {
                if let Some((tag_gx, tag_gn)) = annop.make_gx_gn_tags() {
                    for (rec, anno) in &mut [(rec1, anno1), (rec2, anno2)] {
                        rec.push_aux_unchecked(GENE_ID_TAG, Aux::String(&tag_gx))
                            .unwrap();
                        rec.push_aux_unchecked(GENE_NAME_TAG, Aux::String(&tag_gn))
                            .unwrap();
                        rec.push_aux_unchecked(FEATURE_IDS_TAG, Aux::String(&tag_gx))
                            .unwrap();
                        if anno.genes != annop.genes
                            && let Some((tag_gx, tag_gn)) = anno.make_gx_gn_tags()
                        {
                            rec.push_aux_unchecked(UNPAIRED_GENE_ID_TAG, Aux::String(&tag_gx))
                                .unwrap();
                            rec.push_aux_unchecked(UNPAIRED_GENE_NAME_TAG, Aux::String(&tag_gn))
                                .unwrap();
                        }
                    }
                }
            }
            RecordAnnotation::Probe(rec, data) => {
                if data.is_mapped() {
                    let ids = data.genes().map(|x| &x.id).join(";");
                    let names = data.genes().map(|x| &x.name).join(";");
                    rec.push_aux_unchecked(GENE_ID_TAG, Aux::String(&ids))
                        .unwrap();
                    rec.push_aux_unchecked(GENE_NAME_TAG, Aux::String(&names))
                        .unwrap();
                    rec.push_aux_unchecked(FEATURE_IDS_TAG, Aux::String(&ids))
                        .unwrap();

                    let probes = data.probes().join(";");
                    rec.push_aux_unchecked(PROBE_TAG, Aux::String(&probes))
                        .unwrap();

                    if let Some(GapInfo {
                        lhs_end, rhs_start, ..
                    }) = data.gap_info()
                    {
                        rec.push_aux_unchecked(
                            GAP_COORDINATES_TAG,
                            Aux::ArrayU8(AuxArray::from(&vec![lhs_end as u8, rhs_start as u8])),
                        )
                        .unwrap();
                    }
                }
            }
            &mut RecordAnnotation::FeatureExtracted(ref mut rec1, ref data, ref mut rec2) => {
                for rec in std::iter::once(rec1).chain(rec2.iter_mut()) {
                    rec.push_aux_unchecked(
                        FEATURE_RAW_TAG,
                        Aux::String(std::str::from_utf8(&data.barcode).unwrap()),
                    )
                    .unwrap();
                    rec.push_aux_unchecked(
                        FEATURE_QUAL_TAG,
                        Aux::String(std::str::from_utf8(&data.qual).unwrap()),
                    )
                    .unwrap();
                    if let Some(fb) = data.corrected_barcode.as_ref() {
                        rec.push_aux_unchecked(
                            FEATURE_SEQ_TAG,
                            Aux::String(std::str::from_utf8(fb).unwrap()),
                        )
                        .unwrap();
                    }
                    if !data.ids.is_empty() {
                        let mut ids: Vec<_> = data.ids.iter().map(|x| x.1.as_bytes()).collect();
                        ids.sort();
                        let ids = ids.join(&b';');
                        rec.push_aux_unchecked(
                            FEATURE_IDS_TAG,
                            Aux::String(std::str::from_utf8(&ids).unwrap()),
                        )
                        .unwrap();
                    }
                }
            }
            RecordAnnotation::Unmapped(_, _, _) => {}
        }

        self.attach_basic_tags();
        if include_extra_flags {
            self.attach_extra_flags(is_valid_umi, is_low_support_umi, is_valid_bc);
        }
    }

    /// Add the extra flags `xf:i` SAM tag.
    fn attach_extra_flags(
        &mut self,
        is_valid_umi: bool,
        is_low_support_umi: bool,
        is_valid_bc: bool,
    ) {
        let is_conf_tx = self.is_conf_mapped_to_transcriptome();
        let is_conf_feat = self.is_conf_mapped_to_feature();
        let is_discordant = self.is_gene_discordant();
        self.for_each_rec(|rec| {
            attach_extra_flags(
                rec,
                is_conf_tx,
                is_conf_feat,
                is_discordant,
                is_valid_umi,
                is_low_support_umi,
                is_valid_bc,
            );
        });
    }
}

fn attach_extra_flags(
    rec: &mut Record,
    is_conf_mapped_to_transcriptome: bool,
    is_conf_mapped_to_feature: bool,
    is_gene_discordant: bool,
    is_valid_umi: bool,
    is_low_support_umi: bool,
    is_valid_bc: bool,
) {
    // Note: only attach these flags to primary alignment
    if !rec.is_secondary() {
        let mut flags: ExtraFlags = ExtraFlags::default();

        if is_conf_mapped_to_transcriptome {
            flags |= ExtraFlags::CONF_MAPPED;
        }

        if is_conf_mapped_to_feature {
            flags |= ExtraFlags::CONF_FEATURE;
        }

        if is_low_support_umi {
            flags |= ExtraFlags::LOW_SUPPORT_UMI;
        }

        if is_gene_discordant {
            flags |= ExtraFlags::GENE_DISCORDANT;
        }

        if is_conf_mapped_to_feature
            && is_valid_bc
            && is_valid_umi
            && !rec.is_duplicate()
            && !is_low_support_umi
        {
            flags |= ExtraFlags::UMI_COUNT;
        }

        rec.push_aux_unchecked(EXTRA_FLAGS_TAG, Aux::I32(flags.bits() as i32))
            .unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::{
        AnnotationInfo, ReadAnnotations, RecordAnnotation, for_each_output_rec,
        split_primary_and_supplementary,
    };
    use crate::mark_dups::DupInfo;
    use crate::read::{rescue_alignments_pe, rescue_alignments_se};
    use crate::transcript::{
        AnnotationData, AnnotationRegion, PairAnnotationData, TranscriptAlignment,
        TxAlignProperties,
    };
    use barcode::ReqStrand;
    use cr_bam::bam_tags::{
        EXTRA_FLAGS_TAG, ExtraFlags, PROC_BC_SEQ_TAG, PROC_UMI_SEQ_TAG, RAW_BARCODE_QUAL_TAG,
        RAW_BARCODE_SEQ_TAG, RAW_UMI_QUAL_TAG, RAW_UMI_SEQ_TAG, READ_GROUP_TAG,
    };
    use cr_types::{AlignerParam, GenomeName, RnaRead};
    use rust_htslib::bam::Record;
    use rust_htslib::bam::record::Aux;
    use transcriptome::Gene;
    use umi::UmiInfo;

    fn make_intergenic_ann() -> AnnotationData {
        AnnotationData {
            transcripts: vec![],
            antisense: vec![],
            genes: vec![],
            region: AnnotationRegion::Intergenic,
            rescued: false,
            genome: GenomeName::from("genome"),
        }
    }

    fn make_exonic_ann() -> AnnotationData {
        AnnotationData {
            transcripts: vec![TranscriptAlignment {
                gene: Gene {
                    id: "gx0".into(),
                    name: "gene0".into(),
                },
                strand: ReqStrand::Forward,
                tx_align: Some(TxAlignProperties {
                    id: "tx0".into(),
                    pos: 0,
                    cigar: "23S118M1D166M3S".to_string(),
                    alen: 10,
                    se_insert_size: 100,
                }),
            }],
            antisense: vec![],
            genes: vec![Gene {
                id: "gx0".into(),
                name: "gene0".into(),
            }],
            region: AnnotationRegion::Exonic,
            rescued: false,
            genome: GenomeName::from("genome"),
        }
    }

    fn make_record(name: &[u8], flags: u16) -> Record {
        let mut record = Record::new();
        record.set_qname(name);
        record.set_flags(flags);
        record
    }

    #[test]
    fn test_rescue_alignments_se_primary_exonic() {
        let primary = make_record("rec0".as_bytes(), 0);
        let secondary = make_record("rec1".as_bytes(), 256);

        // primary record with tx alignment
        let mut rec_data = vec![
            RecordAnnotation::SeMapped(primary, make_exonic_ann(), AlignerParam::Star),
            RecordAnnotation::SeMapped(secondary, make_intergenic_ann(), AlignerParam::Star),
        ];

        assert!(rescue_alignments_se(&mut rec_data));
    }

    const SECONDARY: u16 = 256;
    const DUPLICATE: u16 = 1024;
    const SUPPLEMENTARY: u16 = 2048;

    fn se_mapped(name: &str, flags: u16, aligner: AlignerParam) -> RecordAnnotation {
        RecordAnnotation::SeMapped(
            make_record(name.as_bytes(), flags),
            make_intergenic_ann(),
            aligner,
        )
    }

    fn names(recs: &[RecordAnnotation]) -> Vec<String> {
        recs.iter()
            .map(|x| String::from_utf8(x.as_record().qname().to_vec()).unwrap())
            .collect()
    }

    #[test]
    fn test_split_keeps_minimap2_supplementary_in_order() {
        let recs = vec![
            se_mapped("supp0", SUPPLEMENTARY, AlignerParam::Minimap2),
            se_mapped("primary", 0, AlignerParam::Minimap2),
            se_mapped("secondary", SECONDARY, AlignerParam::Minimap2),
            se_mapped("supp1", SUPPLEMENTARY, AlignerParam::Minimap2),
        ];
        let (primary, supplementary) = split_primary_and_supplementary(recs);
        assert_eq!(primary.as_record().qname(), b"primary");
        assert_eq!(names(&supplementary), ["supp0", "supp1"]);
    }

    #[test]
    fn test_split_drops_supplementary_from_other_aligners() {
        let recs = vec![
            se_mapped("primary", 0, AlignerParam::Star),
            se_mapped("supp", SUPPLEMENTARY, AlignerParam::Star),
        ];
        let (primary, supplementary) = split_primary_and_supplementary(recs);
        assert_eq!(primary.as_record().qname(), b"primary");
        assert!(supplementary.is_empty());
    }

    #[test]
    #[should_panic]
    fn test_split_requires_one_primary() {
        let recs = vec![
            se_mapped("supp", SUPPLEMENTARY, AlignerParam::Minimap2),
            se_mapped("secondary", SECONDARY, AlignerParam::Minimap2),
        ];
        split_primary_and_supplementary(recs);
    }

    #[test]
    fn test_for_each_output_rec_visits_primary_and_supplementary() {
        let mut primary = se_mapped("primary", 0, AlignerParam::Minimap2);
        let mut supplementary = vec![
            se_mapped("supp0", SUPPLEMENTARY, AlignerParam::Minimap2),
            se_mapped("supp1", SUPPLEMENTARY, AlignerParam::Minimap2),
        ];
        for_each_output_rec(&mut primary, &mut supplementary, |rec| rec.set_mapq(7));
        assert_eq!(primary.as_record().mapq(), 7);
        assert!(supplementary.iter().all(|x| x.as_record().mapq() == 7));
    }

    fn aux_string(rec: &Record, tag: &[u8]) -> Option<String> {
        match rec.aux(tag) {
            Ok(Aux::String(s)) => Some(s.to_string()),
            _ => None,
        }
    }

    fn aux_int(rec: &Record, tag: &[u8]) -> Option<i32> {
        match rec.aux(tag) {
            Ok(Aux::I32(x)) => Some(x),
            _ => None,
        }
    }

    /// A duplicate primary and a supplementary alignment of the same read: the supplementary
    /// record gets the same read-level tags as the primary, but no counting semantics (it is
    /// not marked duplicate and has no `xf` flags), and is written after the primary.
    #[test]
    fn test_supplementary_records_carry_no_counting_semantics() {
        let read = RnaRead::for_testing(b"ACGTACGT", b"IIIIIIII");
        let umi_seq = read.raw_umi_seq();
        let umi_info = UmiInfo::new(umi_seq, read.raw_umi_qual());
        let mut primary = make_record(b"read", 0);
        primary.set_mapq(AlignerParam::Minimap2.high_conf_mapq());
        let mut supplementary = make_record(b"read", SUPPLEMENTARY);
        supplementary.set_mapq(AlignerParam::Minimap2.high_conf_mapq());
        let recs = vec![
            RecordAnnotation::SeMapped(supplementary, make_exonic_ann(), AlignerParam::Minimap2),
            RecordAnnotation::SeMapped(primary, make_exonic_ann(), AlignerParam::Minimap2),
        ];
        let mut ann = ReadAnnotations::from_records(read, recs, umi_info, false, 0);
        // The primary is a duplicate: it is not the read representing its UMI.
        ann.dup_info = Some(DupInfo {
            processed_umi: umi_seq,
            is_corrected: false,
            umi_count: None,
            is_umi_count: false,
            is_low_support_umi: false,
        });
        ann.attach_tags_with_corrected_umi("rg0");

        // The primary is output first.
        let recs = ann.records();
        assert_eq!(recs.len(), 2);
        let (primary, supplementary) = (&recs[0], &recs[1]);

        // Only the primary is marked duplicate.
        assert_eq!(primary.flags(), DUPLICATE);
        assert_eq!(supplementary.flags(), SUPPLEMENTARY);

        // The read-level tags are present and identical on both records.
        for tag in [
            READ_GROUP_TAG,
            RAW_BARCODE_SEQ_TAG,
            RAW_BARCODE_QUAL_TAG,
            PROC_BC_SEQ_TAG,
            RAW_UMI_SEQ_TAG,
            RAW_UMI_QUAL_TAG,
            PROC_UMI_SEQ_TAG,
        ] {
            let tag_name = String::from_utf8_lossy(tag);
            assert!(aux_string(primary, tag).is_some(), "tag {tag_name}");
            assert_eq!(
                aux_string(primary, tag),
                aux_string(supplementary, tag),
                "tag {tag_name}"
            );
        }

        // Only the primary has counting flags. It is confidently mapped, but it is not
        // flagged UMI_COUNT because it is a duplicate. The supplementary record has none.
        let primary_flags = ExtraFlags::CONF_MAPPED | ExtraFlags::CONF_FEATURE;
        assert_eq!(
            aux_int(primary, EXTRA_FLAGS_TAG),
            Some(primary_flags.bits() as i32)
        );
        assert_eq!(aux_int(supplementary, EXTRA_FLAGS_TAG), Some(0));
    }

    #[test]
    fn test_rescue_alignments_se_secondary_exonic() {
        let primary = make_record("rec0".as_bytes(), 0);
        let secondary = make_record("rec1".as_bytes(), 256);

        // primary record with tx alignment
        let mut rec_data = vec![
            RecordAnnotation::SeMapped(primary, make_intergenic_ann(), AlignerParam::Star),
            RecordAnnotation::SeMapped(secondary, make_exonic_ann(), AlignerParam::Star),
        ];

        assert!(rescue_alignments_se(&mut rec_data));
    }

    const FLAG_UNMAPPED: u16 = 0x4;
    const FLAG_SECONDARY: u16 = 0x100;

    fn make_pe_mapped(flags: u16, mapq: u8, make_ann: fn() -> AnnotationData) -> RecordAnnotation {
        let mut rec1 = make_record(b"pair", flags);
        rec1.set_mapq(mapq);
        let mut rec2 = make_record(b"pair", flags);
        rec2.set_mapq(mapq);
        let (anno1, anno2) = (make_ann(), make_ann());
        let annop = PairAnnotationData::from_pair(&anno1, &anno2);
        RecordAnnotation::PeMapped(rec1, anno1, rec2, anno2, annop, AlignerParam::Star)
    }

    /// Return the number of records that are neither secondary nor supplementary.
    fn count_primary(recs: &[RecordAnnotation]) -> usize {
        recs.iter()
            .filter(|x| !x.as_record().is_secondary() && !x.as_record().is_supplementary())
            .count()
    }

    #[test]
    fn test_rescue_alignments_pe_multimapped() {
        let mut pairs = vec![
            make_pe_mapped(0, 3, make_intergenic_ann),
            make_pe_mapped(FLAG_SECONDARY, 3, make_exonic_ann),
        ];
        assert!(rescue_alignments_pe(&mut pairs));
        assert_eq!(count_primary(&pairs), 1);
        assert!(pairs[0].as_record().is_secondary());
        assert_eq!(pairs[0].as_record().mapq(), 0);
        assert!(!pairs[1].as_record().is_secondary());
        assert_eq!(
            pairs[1].as_record().mapq(),
            AlignerParam::Star.high_conf_mapq()
        );
    }

    /// A primary pair with only one mate mapped is not rescued.
    #[test]
    fn test_rescue_alignments_pe_half_mapped_primary() {
        for unmapped_mate in [1, 2] {
            let mut rec1 = make_record(b"pair", if unmapped_mate == 1 { FLAG_UNMAPPED } else { 0 });
            rec1.set_mapq(3);
            let mut rec2 = make_record(b"pair", if unmapped_mate == 2 { FLAG_UNMAPPED } else { 0 });
            rec2.set_mapq(3);
            let mut pairs = vec![
                RecordAnnotation::Unmapped(rec1, Some(rec2), AlignerParam::Star),
                make_pe_mapped(FLAG_SECONDARY, 3, make_exonic_ann),
            ];
            assert!(!rescue_alignments_pe(&mut pairs));
            assert_eq!(count_primary(&pairs), 1);
            assert!(matches!(pairs[0], RecordAnnotation::Unmapped(..)));
            assert!(pairs[1].as_record().is_secondary());
        }
    }
}
