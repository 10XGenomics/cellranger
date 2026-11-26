//! cr_lib
#![deny(missing_docs)]

use self::read_level_multiplexing::extract_sample_barcode;
use self::types::{
    AggregateBarcode, GexMatrices, MultiParams, PerLibrarySequencingMetrics, ReadAlignerOutputs,
    SampleMatrices, SampleProbeFiles, SequencingMetrics, SequencingMetricsFormat,
    index_schemes_to_custom_chemistry_defs,
};

mod align_and_count_metrics;
mod align_metrics;
mod io;

/// Align homopolymer sequences.
mod align_homopolymer;

/// Align reads, annotate, deduplicate UMI and count genes for
/// one group of reads from a single barcode
mod aligner;

/// BAM file, and BAI and CSI index file I/O operations.
mod bam;

/// Barcode correction stage (and metrics)
mod barcode_correction_metrics;

mod barcode_overlap;

/// Barcode sorting workflow used by MAKE_SHARD
mod barcode_sort;

/// Struct containing cell annotation metrics for all figures
mod cell_annotation_ws_parameters;

/// Streaming sufficient-statistics reducer for CRISPR perturbation DE (SPLIT_PERTURBATION_MATRIX).
mod crispr_perturbation_stats;

mod detect_chemistry;

/// Read environment variables.
mod env;

/// Functions to do piecewise linear fitting for gDNA
mod fit_piecewise_linear_model;

/// gDNA utils
mod gdna_utils;

/// Metrics for MAKE_SHARD
mod make_shard_metrics;

/// Minimap2 aligner
mod minimap2;

/// Parquet file IO
mod parquet_file;

/// Preflight checks and utilities
mod preflight;

/// Probe barcode matrix I/O
mod probe_barcode_matrix;

/// Shared code for handling read-level multiplexing.
mod read_level_multiplexing;

/// Martian stages.
pub mod stages;

/// Testing utilities
mod testing;

/// Datatypes and martian file declarations
mod types;

/// Utility code: should be refactored to other places gradually
mod utils;

pub use self::align_homopolymer::{
    count_homopolymer_matches, count_homopolymer_matches_threeprime,
};
pub use self::align_metrics::MULTI_GENOME;
/// Per-barcode alignment metrics, re-exported for the align-first vs sort-first
/// diff driver, which compares the raw `per_barcode_metrics` shard rows directly.
/// TODO: Remove these `pub use` once that comparison is retired.
pub use self::align_metrics::{BarcodeKind, BarcodeMetrics, LibFeatThenBarcodeOrder};
pub use self::aligner::BarcodeSummary;
pub use self::bam::BamFile;
pub use self::barcode_sort::ReadSubsampleFile;
pub use self::cell_annotation_ws_parameters::{
    WebSummaryCellTypeInputs, generate_cell_type_barchart_from_value,
    generate_cell_type_diffexp_from_value, generate_cell_type_metrics,
    generate_cell_type_umap_plot_from_value, generate_cell_type_violin_plot_from_value,
};
pub use self::make_shard_metrics::MakeShardHistograms;
pub use self::parquet_file::{
    ParquetFile, ParquetWriter, PerBarcodeFilter, PerReadGapAlignRow, PerUmiGapAlignRow,
};
pub use self::read_level_multiplexing::map_multiplexing_seq_to_id;
pub use self::stages::{load_dist, make_bam_header, write_web_summary_html};
pub use self::testing::tools::{ensure_no_diff, set_permissions};
pub use self::types::{BarcodeMetricsShardFile, BcUmiInfoShardFile, FastqFile, HtmlFile, Primer};

// initialize insta test harness
#[cfg(test)]
#[ctor::ctor(unsafe)]
fn init() {
    // when we need things like samtools or bgzip, put them on path
    dui_tests::set_env_vars(&[("PATH", "lib/bin")], &[]).unwrap_or_default();
    // this ensures insta knows where to find its snap tests
    let cwd = std::env::current_dir().unwrap();
    let workspace_root = cwd.parent().unwrap();
    unsafe { std::env::set_var("INSTA_WORKSPACE_ROOT", workspace_root) }
    // TODO: Remove this env variable upon OS upgrade requested in CICD-241
    // Tests may run on OS versions that are deprecated (e.g. CentOS 7 in CI).
    // Set TENX_IGNORE_DEPRECATED_OS=1 so the OS deprecation check performed
    // inside stage `main` functions does not interrupt snapshot assertions that
    // are testing other behaviour.
    unsafe { std::env::set_var("TENX_IGNORE_DEPRECATED_OS", "1") }
}
