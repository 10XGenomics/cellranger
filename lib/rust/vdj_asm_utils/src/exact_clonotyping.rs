use anyhow::{Result, anyhow};
use barcode::Barcode;
use itertools::Itertools;
use martian_filetypes::LazyFileTypeIO;
use martian_filetypes::json_file::JsonFile;
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::{HashMap, HashSet};
use std::str::FromStr;
use vdj_ann::ContigAnnotation;
use vdj_types::{VdjChain, VdjRegion};

/// Represent an exact clonotype.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExactClonotype {
    /// A unique ID for this exact clonotype
    pub id: String,
    /// The sorted set of productive contigs shared by all barcodes in this exact clonotype
    pub identity: Vec<ProductiveContig>,
    /// The sorted barcodes belonging to this exact clonotype
    pub barcodes: Vec<String>,
}

/// A UMI supporting a productive contig in a particular barcode
#[derive(Hash, PartialEq, Eq, Debug)]
pub struct BarcodeContigUMI {
    /// The cell barcode
    pub barcode: Barcode,
    /// The UMI count for the contig in this barcode
    pub umi: usize,
}

/// Contig-level information for exact-clonotype grouping.
#[derive(Clone, Eq, PartialEq, Debug, Ord, PartialOrd, Serialize, Deserialize, Hash)]
pub struct ProductiveContig {
    /// The chain type
    pub chain: VdjChain,
    /// The nucleotide CDR3 sequence
    pub cdr3_nt: String,
    /// The nucleotide sequence spanning the V and J regions
    pub vdj_nt: String,
    /// The name of the C-region gene, if annotated
    pub c_ref_name: Option<String>,
    /// The gap between the end of the J-region and the start of the C-region annotation
    pub jc_delta: Option<i32>,
}

// TODO: lift these up to be inherent methods of ContigAnnotation.
pub trait XtraContigAnnotationMethods {
    fn get_jc_delta(&self) -> Option<i32>;
    fn get_vdj_seq(&self) -> Option<String>;
}

impl XtraContigAnnotationMethods for ContigAnnotation {
    fn get_vdj_seq(&self) -> Option<String> {
        if let (Some(v_gene), Some(j_gene)) =
            (self.get_region(VdjRegion::V), self.get_region(VdjRegion::J))
        {
            Some(self.sequence[v_gene.contig_match_start..j_gene.contig_match_end].to_string())
        } else {
            None
        }
    }

    /// Returns an i32 since J-region annotation end can overlap with C-region
    fn get_jc_delta(&self) -> Option<i32> {
        if let (Some(c_region), Some(j_region)) =
            (self.get_region(VdjRegion::C), self.get_region(VdjRegion::J))
        {
            Some(c_region.contig_match_start as i32 - j_region.contig_match_end as i32)
        } else {
            None
        }
    }
}

impl ProductiveContig {
    /// Build a `ProductiveContig` from a productive contig annotation
    pub fn new(ann: &ContigAnnotation) -> Result<ProductiveContig> {
        Ok(ProductiveContig {
            chain: ann
                .chain_type()
                .ok_or_else(|| anyhow!("required chain_type not found"))?,
            cdr3_nt: ann
                .cdr3_seq
                .as_ref()
                .ok_or_else(|| anyhow!("required cdr3_nt not found"))?
                .clone(),
            vdj_nt: ann
                .get_vdj_seq()
                .ok_or_else(|| anyhow!("required vdj_nt not found"))?,
            c_ref_name: ann.get_gene_name(VdjRegion::C).map(String::from),
            jc_delta: ann.get_jc_delta(),
        })
    }
}

/// Group the productive contigs of cell barcodes into exact clonotypes
pub fn generate_exact_clonotypes(
    all_contigs_json: JsonFile<Vec<ContigAnnotation>>,
) -> Result<Vec<ExactClonotype>> {
    let mut prod_contigs_per_bc = HashMap::<String, Vec<ProductiveContig>>::new();
    for ann in all_contigs_json.lazy_reader()? {
        let ann: ContigAnnotation = ann?;
        if ann.is_cell && ann.is_productive() {
            prod_contigs_per_bc
                .entry(ann.barcode.clone())
                .or_default()
                .push(ProductiveContig::new(&ann)?);
        }
    }
    let mut exact_clonotypes_map: HashMap<Vec<ProductiveContig>, Vec<String>> = HashMap::default();
    for (bc, mut contigs) in prod_contigs_per_bc {
        contigs.sort(); // sort contigs within each barcode
        exact_clonotypes_map.entry(contigs).or_default().push(bc);
    }
    // sort the barcodes associated with each exact clonotype
    for bcs in exact_clonotypes_map.values_mut() {
        bcs.sort();
    }

    let exact_clonotypes_vec = exact_clonotypes_map
        .into_iter()
        .sorted_by(|(c0, _), (c1, _)| c0.len().cmp(&c1.len()).then_with(|| c0.cmp(c1)))
        .enumerate()
        .map(|(i, (contigs, bcs))| ExactClonotype {
            id: format!("exact_clonotype_{i}"),
            barcodes: bcs,
            identity: contigs,
        })
        .collect();
    Ok(exact_clonotypes_vec)
}

/// Group the barcode/UMI pairs supporting each productive contig among the given cell barcodes
pub fn generate_exact_contigs(
    all_contigs_json: &JsonFile<Vec<ContigAnnotation>>,
    cell_bcs: HashSet<String>,
) -> Result<HashMap<ProductiveContig, Vec<BarcodeContigUMI>>> {
    let mut bcs_per_prodcontig = HashMap::<ProductiveContig, Vec<BarcodeContigUMI>>::new();
    for ann in all_contigs_json.lazy_reader()? {
        let ann: ContigAnnotation = ann?;
        if ann.is_productive() && cell_bcs.contains(&ann.barcode) {
            bcs_per_prodcontig
                .entry(ProductiveContig::new(&ann)?)
                .or_default()
                .push(BarcodeContigUMI {
                    barcode: Barcode::from_str(&ann.barcode)?,
                    umi: ann.umi_count,
                });
        }
    }

    // sort the barcodes associated with each exact contig in descending order of umi counts
    for bcs in bcs_per_prodcontig.values_mut() {
        bcs.sort_by_key(|a| Reverse(a.umi));
    }

    Ok(bcs_per_prodcontig)
}
