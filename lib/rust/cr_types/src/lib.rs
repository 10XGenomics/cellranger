//! cr_types
#![deny(missing_docs)]

use self::types::{FeatureID, FeatureName, martian_universal_path_type};
use anyhow::{Context, Result, ensure};
use std::path::Path;
use universal_io::UniversalPath;

mod action_timer;
mod aggr;
mod aligned_read;
mod barcode_index;
mod cell_annotation;
mod chemistry;
mod clonotype;
mod constants;
mod csv_parser;
mod filtered_barcodes;
mod in_flight;
mod libraries;
mod localize;
mod mempool;
mod metrics_file;
mod probe_set;
#[cfg(all(test, feature = "tenx_internal"))]
mod probe_set_internal_tests;
mod reference;
mod rna_read;
mod sample_def;
mod serde_helpers;
mod sorted_counts;
mod spatial_libraries;
mod spill_vec;
mod target_panel_summary;
mod types;
mod utils;
mod websummary;

pub use self::aggr::{AggrLibraryInfo, CountAggrSampleDef};
pub use self::aligned_read::{
    AlignedRead, BarcodeSortKey, CanonicalBarcodeSpace, CanonicalBarcodeSpacePair,
    CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx, DecidedMapping, DiscardedRead, DiscardedStatus,
    FbOutcome, FeatureResolution, LocalAlignedRead, MAPQ_CONF_MAPPED, MapClass, OffsetCandidates,
    PackedFeatureOrProbeIdx, PendingSegment, ProbeOffsetCandidates, ProbePair, ProbeResolution,
    ProbeShunt, Resolution, SegmentCandidates, SegmentResolution, ShuntedBarcode, ShuntedRead,
    SpatialCandidate, SpatialSearch, SpatialShunt, encode_umi_2bit, fb_outcome_from,
    reconstruct_barcode,
};
pub use self::barcode_index::{
    BarcodeIndex, BarcodeIndexFormat, BarcodeIndexOutput, BarcodesFormat,
    PerLibrarySortedBarcodeCounts, SortedBarcodeCountFile, SpillingBarcodeHistogram,
};
pub use self::cell_annotation::CellAnnotationModel;
pub use self::chemistry::AutoOrRefinedChemistry::Refined;
pub use self::chemistry::adapter::{
    layouts, layouts_for_chemistry, trimmer_5p, trimmer_flex, trimmer_for_chemistry,
    trimmer_for_custom_chemistry, trimmer_spatial, validate_layout_for_chemistry,
};
pub use self::chemistry::chemistry_defs::{known_chemistry_defs, normalize_chemistry_def};
pub use self::chemistry::sbx_support::{SBX_SUPPORTED_CHEMS, is_supported_on_sbx};
pub use self::chemistry::{
    AutoChemistryName, AutoOrRefinedChemistry, BarcodeExtraction, BarcodeKind,
    BarcodeReadComponent, ChemistryDef, ChemistryDefs, ChemistryDefsExt, ChemistryName,
    ChemistrySpecs, IndexScheme,
};
pub use self::clonotype::ClonotypeId;
pub use self::constants::{
    COMMAND_LINE_ENV_DEFAULT_VALUE, COMMAND_LINE_ENV_VARIABLE_NAME,
    DEFAULT_MIN_CRISPR_READS_PER_UMI, DEFAULT_MIN_CRISPR_UMI_THRESHOLD,
};
pub use self::csv_parser::CsvParser;
pub use self::filtered_barcodes::{
    FilteredBarcodesCsv, FilteredBarcodesCsvRow, read_filtered_barcodes_set,
};
pub use self::in_flight::{InFlightPool, Reservation, TryIntoIterator};
pub use self::libraries::{
    CHEMISTRY, DataType, FASTQ_ID, FEATURE_TYPES, LANES, LIBS_ANY_OPT_HDRS, LIBS_ANY_REQ_HDRS,
    Lanes, Library, PHYSICAL_LIBRARY_ID, PLATFORM, ParseFeatureType, READ_PATH, SUBSAMPLE_RATE,
    SequencingDataFormat, SubsampleRate, data_type_for_row, default_physical_library_id,
    library_type_short, validate_chemistry_for_platform, validate_gex_platforms_uniform,
    validate_platform_for_library_type,
};
pub use self::localize::{localize_dir, localize_file};
pub use self::metrics_file::MetricsFile;
pub use self::probe_set::{
    AlignmentScore, GapInfo, MAPQ_GAP_MAPPED_NOT_WITHIN_MAX_ERR, MAPQ_HALF_MAPPED,
    MAPQ_SPLIT_MAPPED, MAX_GAP_ERROR_RATE, MappedGap, MappedGapAlignmentInfo, MappedProbe,
    MappedProbeHalf, Probe, ProbeRegion, ProbeSetReference, ProbeSetReferenceMetadata, ProbeType,
    is_deprecated_probe, merge_probe_set_csvs, read_csv_comment_metadata,
};
pub use self::reference::feature_checker::compute_feature_dist;
pub use self::reference::feature_extraction::{FeatureData, FeatureExtractor};
pub use self::reference::feature_reference::{
    BeamMode, FeatureConfig, FeatureDef, FeatureReference, FeatureReferencePath, FeatureType,
    HASHTAG, MHC_ALLELE, NO_ALLELE, PatternAnchoring, REQUIRED_FEATURE_TAGS, SpecificityControls,
    TargetGeneIndicesFile, TargetSet, get_genome_from_feature_id,
};
pub use self::reference::genome_of_chrom::genome_of_chrom;
pub use self::reference::probe_set_reference::TargetSetPath;
pub use self::reference::reference_info::{
    MULTI_GENOME_SEPARATOR, ReferenceGenomes, ReferenceInfo,
};
pub use self::rna_read::{
    AdapterTrimmingParameters, RnaChunk, RnaLibraryInfo, RnaProcessor, RnaRead, UmiPart,
    extract_barcode, find_with_one_mismatch, get_probe_barcode_range, make_library_info,
};
pub use self::sample_def::{COUNT_HELP, FastqMode, SampleDef, SampleDefBuilder};
pub use self::sorted_counts::{
    MergeSortedCounts, SortedCountsFile, SpillingHistogram, SpillingHistogramFactory,
    merge_sorted_counts_files, top_n_sorted_counts, write_sorted_counts,
    write_sorted_counts_from_histogram, write_sorted_counts_from_ordered_histogram,
};
pub use self::spatial_libraries::{SpatialLibrariesParsed, parse_spatial_libraries_csv};
pub use self::spill_vec::{SpillVec, SpillVecReader};
pub use self::target_panel_summary::{TargetPanelSummary, TargetPanelSummaryFormat};
pub use self::types::{
    AlignShardFile, AlignerParam, AlignerSettings, BamContigInfo, BarcodeMultiplexingType,
    BarcodeSetFormat, BarcodeThenFeatureOrder, BarcodeToSample, BcSegmentCountFormat, BcUmiInfo,
    CellLevel, CountShardFile, CrMultiGraph, CrMultiGraphBuilder, FeatureBarcodeCount,
    FeatureBarcodeType, FeatureCountFormat, FeatureReferenceFormat, FileOrBytes, Fingerprint,
    GeneticDemuxParams, GenomeName, H5File, LibraryInfo, LibraryType, MinimapPreset, Mtx,
    PROBE_IDX_SENTINEL_VALUE, PlatformMetric, ProbeBarcodeCount, ReadLevel, SamHeaderFile, Sample,
    SampleAssignment, SampleBarcodes, SampleBarcodesFile, SampleId, SequencingPlatform,
    TargetingMethod, UmiCount, VdjChainType,
};
pub use self::utils::{BisectDirection, bisect, intersect_vecs, load_txt};
pub use self::websummary::{AlertConfig, AlertIfMetricIs, ExtractMode, MetricEtlConfig};
pub use fastq_set::ERROR_CODE_INFO;

/// Required headers for the legacy spatial libraries CSV schema.
pub const LIBS_LEGACY_REQ_HDRS: &[&str] = &["fastqs", "library_type", "sample"];

/// Optional headers for the legacy spatial libraries CSV schema.
pub const LIBS_LEGACY_OPT_HDRS: &[&str] = &["project"];

/// An entry in a libraries CSV file.
#[derive(Debug)]
pub struct LegacyLibrariesEntry {
    /// Path to the FASTQ files
    pub fastqs: UniversalPath,
    /// Library type
    pub library_type: LibraryType,
    /// Sample name
    pub sample: String,
    /// Project name
    pub project: Option<String>,
}

/// Parse a libraries CSV file.
pub fn parse_legacy_libraries_csv(file: &Path) -> Result<Vec<LegacyLibrariesEntry>> {
    let mut parser = CsvParser::new(file, LIBS_LEGACY_REQ_HDRS.iter().copied(), "Libraries CSV")
        .with_context(|| format!("Error opening --libraries file: {}", file.display()))?;

    let mut libraries: Vec<LegacyLibrariesEntry> = Vec::new();

    for i in 0..parser.len() {
        parser.set_line(i);

        let fastqs = parser.require_string("fastqs")?;
        let sample = parser.require_string("sample")?;
        let library_type: LibraryType = parser.parse_field("library_type", "valid library_type")?;
        // CELLRANGER-7889: this previously only parsed "auto VDJ", so maintain this invariant.
        if let Some(chain_type) = library_type.vdj_chain_type() {
            ensure!(
                chain_type == VdjChainType::Auto,
                "invalid library_type {library_type}"
            );
        }

        let project = parser.get_extra_data().get("project").cloned();

        let def = LegacyLibrariesEntry {
            fastqs: fastqs.into(),
            library_type,
            sample,
            project,
        };

        libraries.push(def);
    }

    Ok(libraries)
}

// initialize insta test harness
#[cfg(test)]
#[ctor::ctor(unsafe)]
fn init() {
    // this ensures insta knows where to find its snap tests
    let cwd = std::env::current_dir().unwrap();
    let workspace_root = cwd.parent().unwrap();
    unsafe { std::env::set_var("INSTA_WORKSPACE_ROOT", workspace_root) }
}
