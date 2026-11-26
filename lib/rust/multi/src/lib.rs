//! multi
#![deny(missing_docs)]

mod barcode_sample_assignment;
mod cmo_set;
mod config;
mod deprecated_os;

pub use self::barcode_sample_assignment::SampleAssignmentCsv;
pub use self::config::multiconst::{
    DEFAULT_INCLUDE_INTRONS, FEATURE, GENE_EXPRESSION, LIBRARIES, VDJ,
};
pub use self::config::preflight::{
    SectionCtx, build_feature_reference_with_cmos, check_feature_reference, check_gex_reference,
    check_libraries, check_readable, check_samples, check_vdj_reference,
};
pub use self::config::{
    CellCallingMode, ChemistryParam, ChemistrySet, GeneExpressionParams, LibrariesCsv,
    MultiConfigCsv, MultiConfigCsvFile, PROBE_BARCODE_ID_GROUPING, ProbeBarcodeIterationMode,
    SampleBarcodeColumn, SampleRow, SamplesCsv, StaticPipelineConfig, create_feature_config,
    feature_config_keys, gex_config_keys, vdj_config_keys,
};
pub use self::deprecated_os::oscheck;
