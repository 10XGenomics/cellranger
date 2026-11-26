//! vdj_asm_utils
#![deny(missing_docs)]
mod asm;
mod bam_utils;
mod barcode_data;
mod constants;
mod contigs;
mod exact_clonotyping;
mod fastq;
mod graph_read;
mod heuristics;
mod log_opts;
mod primers;
mod process;
mod ref_free;
mod sw;
mod umi_data;
mod utils;

pub use self::asm::write_sam_record_simple;
pub use self::bam_utils::{add_ref_to_bam_header, read_to_bam_record_opts};
pub use self::barcode_data::{
    BarcodeData, BarcodeDataBrief, BarcodeDataSum, ContigChimeraData, ContigJunctionData,
    metrics_json,
};
pub use self::constants::{
    CHAIN_TYPESX, CLIP, GAP_EXTEND, GAP_OPEN, KMER_LEN_BANDED_ALIGN, MATCH_SCORE, MISMATCH_SCORE,
    OR_CHAIN_TYPES, ReadType, WINDOW_SIZE_BANDED_ALIGN,
};
pub use self::exact_clonotyping::{
    BarcodeContigUMI, ExactClonotype, ProductiveContig, generate_exact_clonotypes,
    generate_exact_contigs,
};
pub use self::graph_read::Read;
pub use self::heuristics::Heuristics;
pub use self::log_opts::LogOpts;
pub use self::primers::{get_primer_exts, inner_primers, outer_primers};
pub use self::process::{ProcessBarcodeResult, process_barcode};
pub use self::sw::{AlignmentPacket, Scoring};
pub use self::umi_data::{ContigID, UmiInfo, UmiTieCategory};

fn reverse_complement(x: &mut [u8]) {
    x.reverse();
    for entry in x {
        *entry = match entry {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => *entry,
        }
    }
}
