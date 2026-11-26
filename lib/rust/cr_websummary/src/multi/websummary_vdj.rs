use super::websummary::MetricsTraitWrapper;
use crate::alert::AlertLevel;
use crate::{
    Alert, AlertContext, AlertSpec, ChartWithHelp, GenericTable, PlotlyChart, TableRow,
    TitleWithHelp,
};
use cr_types::{BarcodeMultiplexingType, LibraryType};
use serde::{Deserialize, Serialize};
use serde_json::value::Value;
use websummary_derive::Alert;

const FLEX_VDJ_BETA_MESSAGE: &str = "Flex V(D)J is currently in beta development. Cell calling, V(D)J metrics, and clonotypes may change as protocols are optimized. Please interpret these results with caution and contact your 10x Genomics representative for any questions.";

/// VDJ parameters table for web summary.
#[derive(Debug, Serialize, Deserialize, PartialEq, Eq, Clone, Default)]
#[serde(into = "GenericTable")]
pub struct VdjParametersTable {
    /// The chemistry name.
    pub chemistry: String,
    /// The VDJ reference name.
    pub vdj_reference: Option<String>,
    /// The VDJ reference path.
    pub vdj_reference_path: Option<String>,
    /// Whether gamma delta analysis was used.
    pub gamma_delta: bool,
    /// Whether denovo analysis was used.
    pub denovo: bool,
}

impl From<VdjParametersTable> for GenericTable {
    fn from(info: VdjParametersTable) -> GenericTable {
        let VdjParametersTable {
            chemistry,
            vdj_reference,
            vdj_reference_path,
            gamma_delta: _, // Only used for alert
            denovo: _,      // Only used for alert
        } = info;
        let rows = vec![
            TableRow::two_col("Chemistry", chemistry),
            TableRow::two_col("V(D)J Reference", vdj_reference.unwrap_or_default()),
            TableRow::two_col(
                "V(D)J Reference Path",
                vdj_reference_path.unwrap_or_default(),
            ),
        ];
        GenericTable {
            header: None,
            rows,
            grouping_header: None,
        }
    }
}

impl Alert for VdjParametersTable {
    fn alerts(&self, ctx: &AlertContext) -> Vec<AlertSpec> {
        let mut alerts = vec![];
        if self.gamma_delta {
            alerts.push(AlertSpec {
                level: AlertLevel::Warn,
                title: "Unsupported workflow used".to_string(),
                formatted_value: String::default(),
                message: "Gamma Delta TCR analysis is not a supported workflow. Algorithm performance cannot be guaranteed.".to_string(),
            });
        }
        if ctx.multiplexing_method
            == Some(BarcodeMultiplexingType::ReadLevel(cr_types::ReadLevel::OH))
            && !ctx.library_types.contains(&LibraryType::Gex)
            && ctx.library_types.iter().any(|t: &LibraryType| t.is_vdj())
        {
            alerts.push(AlertSpec {
            level: AlertLevel::Info,
            title: "GEX and VDJ libraries are recommended to be analyzed together for optimal results.".to_string(),
            formatted_value: String::default(),
            message: r"Multiplexing performance cannot be guaranteed".into(),
            });
        }
        if ctx.is_rtl {
            alerts.push(AlertSpec {
                level: AlertLevel::Info,
                title: "Flex V(D)J is in beta".to_string(),
                formatted_value: String::default(),
                message: FLEX_VDJ_BETA_MESSAGE.to_string(),
            });
        }
        if self.denovo {
            alerts.push(AlertSpec {
                level: AlertLevel::Warn,
                title: "Denovo workflow used".to_string(),
                formatted_value: String::default(),
                message: "Denovo is a non-standard VDJ analysis workflow, if run without a reference only a subset of outputs and metrics are generated.".to_string(),
            });
        }

        alerts
    }
}

/// VDJ diagnostics.
#[derive(Serialize, Clone, Default)]
pub struct VdjDiagnostics {
    /// Filter metrics.
    pub filter_metrics: Option<Value>,
}

/// Clonotype information for web summary.
#[derive(Serialize, Deserialize, Clone)]
pub struct ClonotypeInfo {
    /// The clonotype table.
    pub table: GenericTable,
    /// The clonotype plot.
    pub plot: PlotlyChart,
    /// The help text.
    pub help: TitleWithHelp,
}

impl Alert for ClonotypeInfo {}

/// Sample VDJ web summary.
#[derive(Serialize, Clone, Alert)]
pub struct SampleVdjWebSummary {
    /// Clonotype information.
    pub clonotype_info: Option<ClonotypeInfo>,
    /// Barcode rank plot.
    pub barcode_rank_plot: Option<ChartWithHelp>,
    /// Metrics.
    #[serde(skip)]
    pub metrics: MetricsTraitWrapper,
}

impl SampleVdjWebSummary {
    /// Remove large data for size reduction.
    pub fn remove_large_data(&mut self) {
        self.clonotype_info = None;
    }
}

/// Library VDJ web summary.
#[derive(Serialize, Clone, Alert)]
pub struct LibraryVdjWebSummary {
    /// The parameters table.
    pub parameters_table: VdjParametersTable,
    /// Barcode rank plot. None if there are 0 cells.
    pub barcode_rank_plot: Option<ChartWithHelp>,
    /// Metrics.
    #[serde(skip)]
    pub metrics: MetricsTraitWrapper,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flex_vdj_alerts(is_rtl: bool) -> Vec<AlertSpec> {
        let ctx = AlertContext {
            is_rtl,
            ..Default::default()
        };
        VdjParametersTable::default()
            .alerts(&ctx)
            .into_iter()
            .filter(|a| a.message == FLEX_VDJ_BETA_MESSAGE)
            .collect()
    }

    #[test]
    fn flex_vdj_beta_alert_only_for_flex() {
        assert_eq!(flex_vdj_alerts(true).len(), 1);
        assert!(flex_vdj_alerts(false).is_empty());
    }

    #[test]
    fn flex_vdj_beta_alert_is_info_level() {
        assert!(matches!(flex_vdj_alerts(true)[0].level, AlertLevel::Info));
    }
}
