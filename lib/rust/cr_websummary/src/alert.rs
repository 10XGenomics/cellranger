//! Alarms in the websummary (aka alerts)

use cr_types::LibraryType;
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

/// Alert level enumeration.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "UPPERCASE")]
pub enum AlertLevel {
    /// Error level.
    Error,
    /// Warning level.
    Warn,
    /// Info level.
    Info,
}

/// Specification of Alarm/Alert that appear in the web summary.
///
/// NOTE: Currently in cellranger, an alert specification looks like this:
/// ```text
/// {
///     "raw_value": 0.15510204081632653,
///     "raised": true,
///     "parent": "multi_vdj_assembly_contig_pair_productive_full_len_bc_frac",
///     "level": "ERROR",
///     "title": "Low Cells With Productive V-J Spanning Pair",
///     "formatted_value": "15.5%",
///     "test": "",
///     "message": "Ideal > 30%. This can indicate poor cell quality, low yield from the RT reaction, poor specificity of the V(D)J enrichment, poor sequencing quality, or the use of an unsupported chemistry type (e.g., using Single Cell 3' for V(D)J assembly). Application performance is likely to be affected",
///     "id": "multi_vdj_assembly_contig_pair_productive_full_len_bc_frac"
/// }
/// ```
/// Only the fields `level`, `title`, `formatted_value` and `message` are used in the web summary
/// react code.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
pub struct AlertSpec {
    /// The alert level.
    pub level: AlertLevel,
    /// The alert title.
    pub title: String,
    /// The formatted value.
    pub formatted_value: String,
    /// The alert message.
    pub message: String,
}

/// Common alert configuration data that may be relevant in many contexts.
#[derive(Debug, Clone, Default)]
pub struct AlertContext {
    /// Whether RTL mode is enabled.
    pub is_rtl: bool,
    /// Whether ARC chemistry is used.
    pub is_arc_chemistry: bool,
    /// The library types.
    pub library_types: HashSet<LibraryType>,
    /// The multiplexing method.
    pub multiplexing_method: Option<cr_types::BarcodeMultiplexingType>,
    /// Whether 5' chemistry is used.
    pub is_fiveprime: bool,
    /// Whether introns are included.
    pub include_introns: bool,
    /// Whether preflight was skipped.
    pub no_preflight: bool,
}

/// Trait for types that can generate alerts.
pub trait Alert {
    /// Return alerts for this context.
    fn alerts(&self, _ctx: &AlertContext) -> Vec<AlertSpec> {
        // Default impl has no alerts
        vec![]
    }
}
