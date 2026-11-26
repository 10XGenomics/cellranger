//! Shared types for the VDJ assembly stages

use anyhow::Result;
use barcode::{Barcode, barcode_string};
use cr_types::{ChemistryDefs, RnaRead};
use itertools::Itertools;
use martian_derive::MartianStruct;
use martian_filetypes::bin_file::BincodeFile;
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::lz4_file::Lz4;
use metric::SimpleHistogram;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;
use vdj_reference::VdjReceptor;

#[expect(missing_docs)]
mod filetypes {
    use martian_derive::martian_filetype;
    use serde::{Deserialize, Serialize};

    martian_filetype!(BamFile, "bam");
    martian_filetype!(BamBaiFile, "bam.bai");
    martian_filetype!(FastaFile, "fasta");
    martian_filetype!(FastqFile, "fastq");
}
pub use filetypes::{BamBaiFile, BamFile, FastaFile, FastqFile};

/// A list of UMI IDs, serialized as a comma-separated string
#[derive(Clone, Debug, Serialize, Deserialize, Default)]
#[serde(try_from = "UmiListString", into = "UmiListString")]
pub struct UmiList(pub Vec<i32>);

#[derive(Clone, Debug, Serialize, Deserialize, Default)]
struct UmiListString(Box<str>);

impl From<String> for UmiListString {
    fn from(value: String) -> Self {
        Self(Box::from(value))
    }
}

/// A row of the per-contig UMI/read count summary
#[derive(Clone, Debug, Serialize, Deserialize, Default)]
pub struct ContigSummaryRow {
    /// The cell barcode
    pub barcode: String,
    /// The contig name
    pub contig_name: String,
    /// The number of reads assigned to the contig
    pub num_reads: usize,
    /// The number of read pairs assigned to the contig
    pub num_pairs: usize,
    /// The number of UMIs assigned to the contig
    pub num_umis: usize,
    /// The IDs of the UMIs assigned to the contig
    pub umi_list: UmiList,
}

impl TryFrom<UmiListString> for UmiList {
    type Error = anyhow::Error;

    fn try_from(value: UmiListString) -> Result<Self> {
        let umi_list: Result<Vec<_>, _> = value.0.split(',').map(str::parse).collect();
        Ok(Self(umi_list?))
    }
}

impl From<UmiList> for UmiListString {
    fn from(value: UmiList) -> Self {
        UmiListString::from(value.0.iter().join(","))
    }
}

/// A row of the per-UMI summary
#[derive(Clone, Debug, Serialize, Deserialize, Default)]
pub struct UmiSummaryRow {
    /// The cell barcode
    pub barcode: String,
    /// The UMI ID
    pub umi_id: i32,
    /// The UMI sequence
    pub umi: String,
    /// The number of reads assigned to the UMI
    pub reads: usize,
    /// The minimum number of reads for a UMI to be considered real
    pub min_umi_reads: i32,
    /// Whether the UMI passed filtering
    pub good_umi: bool,
    /// The contig assigned to the UMI after chimeric filtering and renaming; empty if chimeric.
    pub contigs: String,
    /// The original contig name as assigned during assembly, before chimeric filtering or renaming.
    pub raw_contig_name: String,
    /// How this UMI was categorized during the two-pass assignment
    pub tie_category: Option<String>,
    /// Number of contigs that tied at the top kmer score; None for unique UMIs
    pub n_tied_contigs: Option<usize>,
    /// Winner's Laplace-smoothed prior weight / sum of tied weights; None for unique UMIs
    pub dominant_prior_fraction: Option<f64>,
    /// Laplace-smoothed prior weights for each tied contig as a comma-separated string; None for
    /// unique UMIs.
    pub tied_prior_weights: Option<String>,
    /// Whether the tie was resolved; None for unique UMIs
    pub tie_resolved: Option<bool>,
}

/// A row of the per-barcode UMI-assignment summary, tracking the overall number of
/// good UMIs for each barcode (and how many of those were unassigned to any contig).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct UmiAssignmentSummaryRow {
    /// The cell barcode
    #[serde(with = "barcode_string")]
    pub barcode: Barcode,
    /// Number of UMIs with more than 2 reads
    pub good_umi_count: usize,
    /// Of `good_umi_count`, the number with no contig assigned, including UMIs whose contig was
    /// removed by the chimeric contig filter.
    pub unassigned_good_umi_count: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
#[expect(missing_docs)]
pub struct AssemblyStageInputs {
    pub sample_id: String,
    pub chemistry_defs: ChemistryDefs,
    pub bc_sorted_rna_reads: Vec<Lz4<BincodeFile<Vec<RnaRead>>>>,
    pub vdj_reference_path: Option<PathBuf>,
    pub receptor: Option<VdjReceptor>,
    pub n50_n50_rpu: u32,
    pub npairs: u64,
    pub denovo: bool,
    /// Call a contig productive without requiring the start of V, as for Flex.
    pub allow_partial_v: bool,
    pub inner_enrichment_primers: Option<PathBuf>,
    pub total_read_pairs: i64,
    pub corrected_bc_counts: JsonFile<SimpleHistogram<String>>,
    pub min_contig_length: usize,
    pub max_reads_per_barcode: Option<usize>,
    /// Whether this is an internal (PD) pipeline run. Gates production of the
    /// full per-UMI `umi_summary_tsv`, which is not needed by any customer-facing
    /// (CS) output.
    pub is_pd: bool,
}
