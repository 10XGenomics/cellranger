//! This captures and analyzes data about vdj umis.

use barcode::Barcode;
use debruijn::dna_string::DnaString;
use serde::{Deserialize, Serialize};
use std::fmt;
use umi::Umi;
use vdj_types::VdjChain;

/// Strongly-typed foreign key index into a vector of contigs
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ContigID(pub usize);

impl ContigID {
    /// Return a string name for this contig in the context of the provided barcode
    pub fn tigname(self, barcode: &str) -> String {
        format!("{}_contig_{}", barcode, self.0)
    }
}

/// Classification of how a UMI was or was not uniquely assigned to a contig.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub enum UmiTieCategory {
    /// UMI uniquely assigned; no other contig had a distinct set of reads.
    #[default]
    UniqueSingleContig,
    /// UMI uniquely assigned; at least one other contig had a distinct set of matching reads
    /// (split evidence, but one contig dominated by kmer score).
    UniqueMultiContig,
    /// UMI tied because the same reads map equally to multiple contigs (shared sequence).
    TiedAmbiguous {
        /// Number of contigs that tied at the top kmer score.
        n_tied_contigs: usize,
        /// Winner's Laplace-smoothed prior weight divided by the sum of all tied weights.
        dominant_prior_fraction: f64,
        /// Laplace-smoothed prior weights for each tied contig.
        tied_prior_weights: Vec<f64>,
        /// True if the tie was resolved and the UMI assigned to the MAP contig; false if the
        /// prior was flat and the UMI was dropped.
        tie_resolved: bool,
    },
    /// UMI tied because different reads support different contigs with equal kmer score.
    /// The tie is unresolvable; `tie_resolved` is always `false`.
    TiedMultiContig {
        /// Number of contigs that tied at the top kmer score.
        n_tied_contigs: usize,
        /// Winner's Laplace-smoothed prior weight divided by the sum of all tied weights.
        dominant_prior_fraction: f64,
        /// Laplace-smoothed prior weights for each tied contig.
        tied_prior_weights: Vec<f64>,
        /// Always `false` — split read evidence makes TiedMultiContig UMIs unresolvable.
        tie_resolved: bool,
    },
}

impl fmt::Display for UmiTieCategory {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UniqueSingleContig => "unique_single_contig",
            Self::UniqueMultiContig => "unique_multi_contig",
            Self::TiedAmbiguous { .. } => "tied_ambiguous",
            Self::TiedMultiContig { .. } => "tied_multi_contig",
        })
    }
}

/// Data about a single UMI in a VDJ library
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct UmiInfo {
    /// The cell barcode
    pub barcode: Barcode,
    /// The UMI sequence
    pub umi: Umi,
    /// A numeric ID for the UMI, unique within the barcode
    pub umi_id: i32,
    /// The contig this UMI was assigned to, identified by its index in the barcode's assembly.
    /// This is the assembly-time index: it is not updated when ASSEMBLE_VDJ's join removes chimeric
    /// contigs and renumbers the survivors.
    pub contig: Option<ContigID>,
    /// The chain type of the contig this UMI was assigned to
    pub chain_type: Option<VdjChain>,
    /// Has more than 1 non-empty read
    pub nonsolo: bool,
    /// Survives assembly graph
    pub surviving: bool,
    /// Supports contig junction sequence
    pub junction_support: bool,
    /// The number of reads for this UMI
    pub reads: usize,
    /// The number of read pairs for this UMI
    pub read_pairs: usize,
    /// The number of non-empty reads for this UMI
    pub nonempty_reads: usize,
    /// How this UMI was categorized during the two-pass assignment.
    /// None if the UMI had no reads mapping to any contig.
    pub tie_category: Option<UmiTieCategory>,
}

impl UmiInfo {
    /// Create a new UmiInfo object.
    pub fn new(
        umi: &str,
        umi_id: i32,
        barcode: &str,
        reads: Vec<&DnaString>,
        single_end: bool,
    ) -> UmiInfo {
        let umi = Umi::new(umi.as_bytes());
        let barcode = Barcode::from_bytes(barcode.as_bytes()).unwrap();
        let num_reads = reads.len();
        let read_pairs = if single_end { num_reads } else { num_reads / 2 };
        let num_nonempty_reads = reads
            .into_iter()
            .filter(|read| !DnaString::is_empty(read))
            .count();

        UmiInfo {
            barcode,
            umi,
            umi_id,
            reads: num_reads,
            nonempty_reads: num_nonempty_reads,
            read_pairs,
            contig: None,
            chain_type: None,
            nonsolo: false,
            surviving: false,
            junction_support: false,
            tie_category: None,
        }
    }
}
