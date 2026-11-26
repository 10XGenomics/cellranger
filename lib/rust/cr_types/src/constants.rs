//! cr_types::constants

/// Default minimum CRISPR UMI threshold.
pub const DEFAULT_MIN_CRISPR_UMI_THRESHOLD: usize = 3;

/// Default for `[feature] min-crispr-reads-per-umi`.
///
/// Zero applies no minimum read count.
pub const DEFAULT_MIN_CRISPR_READS_PER_UMI: usize = 0;

/// Name of the environment variable command line inputs are stashed in
pub const COMMAND_LINE_ENV_VARIABLE_NAME: &str = "CMDLINE";

/// Default value for non command line runs
pub const COMMAND_LINE_ENV_DEFAULT_VALUE: &str = "NA";
