//! Martian stage GET_GDNA_METRICS

use crate::gdna_utils::compute_gdna_metrics;
use crate::probe_barcode_matrix::read_umis_per_probe_in_cells;
use anyhow::Result;
use cr_types::{H5File, TargetSetPath};
use martian::{MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeWrite;
use martian_filetypes::json_file::JsonFile;
use serde::{Deserialize, Serialize};

#[derive(Serialize)]
pub struct GdnaMetric {
    estimated_gdna_content: f64,
    estimated_gdna_unspliced_threshold: f64,
}

#[derive(Serialize)]
pub struct GdnaPlottingSummary {
    unspliced_counts: Vec<f64>,
    spliced_counts: Vec<f64>,
    model_crit_point: f64,
    model_constant: f64,
    model_slope: f64,
}

#[derive(Clone, Deserialize, MartianStruct)]
pub struct GetGdnaMetricsStageInputs {
    pub raw_probe_bc_matrix: H5File,
    pub probe_set: TargetSetPath,
}

#[derive(Serialize, Deserialize, MartianStruct)]
pub struct GetGdnaMetricsStageOutputs {
    pub summary: JsonFile<GdnaMetric>,
    pub gdna_plot_sufficient_stats: JsonFile<GdnaPlottingSummary>,
}

/// Martian stage GET_GDNA_METRICS
pub struct GetGdnaMetrics;

#[make_mro(mem_gb = 2, volatile = strict)]
impl MartianMain for GetGdnaMetrics {
    type StageInputs = GetGdnaMetricsStageInputs;
    type StageOutputs = GetGdnaMetricsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let gdna_metrics = compute_gdna_metrics(
            &read_umis_per_probe_in_cells(&args.raw_probe_bc_matrix)?,
            &args.probe_set,
        )?;

        let summary: JsonFile<_> = rover.make_path("summary");
        summary.write(&GdnaMetric {
            estimated_gdna_content: gdna_metrics.estimated_percentage_of_gdna_umi,
            estimated_gdna_unspliced_threshold: gdna_metrics.estimated_gdna_per_probe.ceil(),
        })?;

        let plotly_summary = GdnaPlottingSummary {
            unspliced_counts: gdna_metrics.unspliced_counts.clone(),
            spliced_counts: gdna_metrics.spliced_counts.clone(),
            model_constant: gdna_metrics.estimated_model.model.constant,
            model_crit_point: gdna_metrics.estimated_model.model.critical_point,
            model_slope: gdna_metrics.estimated_model.model.slope,
        };
        let gdna_plot_sufficient_stats: JsonFile<_> = rover.make_path("gdna_plot_sufficient_stats");
        gdna_plot_sufficient_stats.write(&plotly_summary).unwrap();

        Ok(GetGdnaMetricsStageOutputs {
            summary,
            gdna_plot_sufficient_stats,
        })
    }
}
