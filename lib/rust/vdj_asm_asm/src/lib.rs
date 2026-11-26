//! vdj_asm_asm
#![deny(missing_docs)]
mod adapter;
mod airrfilter;
mod asm_call_cells;
mod asm_metrics;
mod assembly;
mod assembly_types;
mod contig_aligner;
mod filter_exact_clonotypes;
mod filter_sample_specific;
mod make_exact_clonotypes;
mod make_filter_switch;
mod merge_per_sample_annotations;
mod split_contig_bam;
mod subset_assembly_outs;
mod translator;
mod write_ann_csv;
mod write_contig_outs;

pub use self::airrfilter::AirrFilter;
pub use self::asm_call_cells::{AsmCallCells, AsmCallCellsStageInputs};
pub use self::asm_metrics::{AsmMetrics, AsmMetricsStageInputs};
pub use self::assembly::{Assembly, BarcodeDataBriefFile};
pub use self::assembly_types::{
    AssemblyStageInputs, BamBaiFile, BamFile, ContigSummaryRow, FastaFile, FastqFile, UmiSummaryRow,
};
pub use self::filter_exact_clonotypes::{FilterExactClonotypes, FilterExactClonotypesStageInputs};
pub use self::filter_sample_specific::{FilterSampleSpecific, FilterSampleSpecificStageInputs};
pub use self::make_exact_clonotypes::{MakeExactClonotypes, MakeExactClonotypesStageInputs};
pub use self::make_filter_switch::MakeFilterSwitch;
pub use self::merge_per_sample_annotations::MergePerSampleAnnotations;
pub use self::split_contig_bam::{SplitContigBam, SplitContigBamStageInputs};
pub use self::subset_assembly_outs::{SubsetAssemblyOuts, SubsetAssemblyOutsStageInputs};
pub use self::write_ann_csv::{ContigAnnotationCsvRow, WriteAnnCsv, WriteAnnCsvStageInputs};
pub use self::write_contig_outs::{
    BedFile, WriteContigOuts, WriteContigOutsStageInputs, extract_chain_category_from_contig,
    extract_chain_type_from_contig,
};

// initialize insta test harness
#[cfg(test)]
#[ctor::ctor(unsafe)]
fn init() {
    // this ensures insta knows where to find its snap tests
    let cwd = std::env::current_dir().unwrap();
    let workspace_root = cwd.parent().unwrap();
    unsafe { std::env::set_var("INSTA_WORKSPACE_ROOT", workspace_root) }
}
