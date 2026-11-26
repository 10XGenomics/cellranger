//! Martian stage WRITE_ANN_CSV produces the CS outputs `all_contig_annotations.csv` and
//! `filtered_contig_annotations.csv` from the contig annotations json file.

use anyhow::Result;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use martian_filetypes::{LazyFileTypeIO, LazyWrite};
use serde::{Deserialize, Serialize};
use vdj_ann::ContigAnnotation;
use vdj_types::VdjRegion;

/// A row in `all_contig_annotations.csv` or `filtered_contig_annotations.csv`
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct ContigAnnotationCsvRow {
    /// The sample name
    pub sample: String,
    /// The cell barcode
    pub barcode: String,
    /// Whether the barcode is a cell
    pub is_cell: bool,
    /// The contig name
    pub contig_id: String,
    /// Whether the contig is high confidence
    pub high_confidence: bool,
    /// The length of the contig sequence
    pub length: usize,
    /// The chain type
    pub chain: String,
    /// The V gene name
    pub v_gene: Option<String>,
    /// The D gene name
    pub d_gene: Option<String>,
    /// The J gene name
    pub j_gene: Option<String>,
    /// The C gene name
    pub c_gene: Option<String>,
    /// Whether the contig is full length
    pub full_length: bool,
    /// Whether the contig is productive
    pub productive: bool,
    /// The FWR1 amino acid sequence
    pub fwr1: Option<String>,
    /// The FWR1 nucleotide sequence
    pub fwr1_nt: Option<String>,
    /// The CDR1 amino acid sequence
    pub cdr1: Option<String>,
    /// The CDR1 nucleotide sequence
    pub cdr1_nt: Option<String>,
    /// The FWR2 amino acid sequence
    pub fwr2: Option<String>,
    /// The FWR2 nucleotide sequence
    pub fwr2_nt: Option<String>,
    /// The CDR2 amino acid sequence
    pub cdr2: Option<String>,
    /// The CDR2 nucleotide sequence
    pub cdr2_nt: Option<String>,
    /// The FWR3 amino acid sequence
    pub fwr3: Option<String>,
    /// The FWR3 nucleotide sequence
    pub fwr3_nt: Option<String>,
    /// The CDR3 amino acid sequence
    pub cdr3: Option<String>,
    /// The CDR3 nucleotide sequence
    pub cdr3_nt: Option<String>,
    /// The FWR4 amino acid sequence
    pub fwr4: Option<String>,
    /// The FWR4 nucleotide sequence
    pub fwr4_nt: Option<String>,
    /// The number of reads
    pub reads: usize,
    /// The number of UMIs
    pub umis: usize,
    /// The raw clonotype ID
    pub raw_clonotype_id: Option<String>,
    /// The raw consensus ID
    pub raw_consensus_id: Option<String>,
    /// The exact subclonotype ID
    pub exact_subclonotype_id: Option<String>,
}

impl From<&ContigAnnotation> for ContigAnnotationCsvRow {
    fn from(ann: &ContigAnnotation) -> Self {
        ContigAnnotationCsvRow {
            sample: ann.sample.clone().unwrap_or_default(),
            barcode: ann.barcode.clone(),
            is_cell: ann.is_cell,
            contig_id: ann.contig_name.clone(),
            high_confidence: ann.high_confidence,
            length: ann.sequence.len(),
            chain: ann
                .chain_type()
                .map_or_else(|| (*"None").to_string(), |c| c.to_string()),
            v_gene: ann.get_gene_name(VdjRegion::V).map(String::from),
            d_gene: ann.get_gene_name(VdjRegion::D).map(String::from),
            j_gene: ann.get_gene_name(VdjRegion::J).map(String::from),
            c_gene: ann.get_gene_name(VdjRegion::C).map(String::from),
            full_length: ann.is_full_length(),
            productive: ann.is_productive(),
            fwr1: ann.fwr1.as_ref().map(|r| r.aa_seq.clone()),
            fwr1_nt: ann.fwr1.as_ref().map(|r| r.nt_seq.clone()),
            cdr1: ann.cdr1.as_ref().map(|r| r.aa_seq.clone()),
            cdr1_nt: ann.cdr1.as_ref().map(|r| r.nt_seq.clone()),
            fwr2: ann.fwr2.as_ref().map(|r| r.aa_seq.clone()),
            fwr2_nt: ann.fwr2.as_ref().map(|r| r.nt_seq.clone()),
            cdr2: ann.cdr2.as_ref().map(|r| r.aa_seq.clone()),
            cdr2_nt: ann.cdr2.as_ref().map(|r| r.nt_seq.clone()),
            fwr3: ann.fwr3.as_ref().map(|r| r.aa_seq.clone()),
            fwr3_nt: ann.fwr3.as_ref().map(|r| r.nt_seq.clone()),
            cdr3: ann.cdr3.clone(),
            cdr3_nt: ann.cdr3_seq.clone(),
            fwr4: ann.fwr4.as_ref().map(|r| r.aa_seq.clone()),
            fwr4_nt: ann.fwr4.as_ref().map(|r| r.nt_seq.clone()),
            reads: ann.read_count,
            umis: ann.umi_count,
            raw_clonotype_id: ann.info.raw_clonotype_id.clone(),
            raw_consensus_id: ann.info.raw_consensus_id.clone(),
            exact_subclonotype_id: ann.info.exact_subclonotype_id.clone(),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
#[expect(missing_docs)]
pub struct WriteAnnCsvStageInputs {
    pub all_contig_annotations_json: JsonFile<Vec<ContigAnnotation>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct WriteAnnCsvStageOutputs {
    pub all_contig_annotations_csv: CsvFile<ContigAnnotationCsvRow>,
    pub filtered_contig_annotations_csv: CsvFile<ContigAnnotationCsvRow>,
}

/// Martian stage WRITE_ANN_CSV
pub struct WriteAnnCsv;

#[make_mro(volatile = strict)]
impl MartianMain for WriteAnnCsv {
    type StageInputs = WriteAnnCsvStageInputs;
    type StageOutputs = WriteAnnCsvStageOutputs;
    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        // Define contig_ann reader
        let contig_reader = args.all_contig_annotations_json.lazy_reader()?;

        let all_contig_annotations_csv: CsvFile<_> = rover.make_path("all_contig_annotations");
        let mut all_writer = all_contig_annotations_csv.lazy_writer()?;

        let filtered_contig_annotations_csv: CsvFile<_> =
            rover.make_path("filtered_contig_annotations");
        let mut filt_writer = filtered_contig_annotations_csv.lazy_writer()?;

        for ann in contig_reader {
            let ann: ContigAnnotation = ann?;
            let row = ContigAnnotationCsvRow::from(&ann);

            all_writer.write_item(&row)?;
            if row.productive && row.is_cell && row.high_confidence {
                filt_writer.write_item(&row)?;
            }
        }

        all_writer.finish()?;
        filt_writer.finish()?;

        Ok(WriteAnnCsvStageOutputs {
            all_contig_annotations_csv,
            filtered_contig_annotations_csv,
        })
    }
}
