//! Martian stage ASM_METRICS

use crate::assembly::{BarcodeDataFile, VdjPrimers};
use anyhow::{Context, Result};
use cr_types::{ChemistryDef, MetricsFile, PlatformMetric, SequencingPlatform};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::{FileTypeRead, LazyFileTypeIO};
use metric::{JsonReport, JsonReporter};
use serde::{Deserialize, Serialize};
use std::fs::read_to_string;
use std::path::PathBuf;
use vdj_ann::{RefData, make_vdj_ref_data_core};
use vdj_asm_utils::{BarcodeData, BarcodeDataSum, metrics_json};
use vdj_reference::VdjReceptor;

mod filetypes {
    use martian_derive::martian_filetype;
    use serde::{Deserialize, Serialize};

    martian_filetype!(TxtFile, "txt");
}
use filetypes::TxtFile;

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
#[expect(missing_docs)]
pub struct AsmMetricsStageInputs {
    pub chemistry_def: ChemistryDef,
    pub vdj_reference_path: Option<PathBuf>,
    pub receptor: Option<VdjReceptor>,
    pub inner_enrichment_primers: Option<PathBuf>,
    pub total_read_pairs: Option<i64>,
    pub barcode_full: BarcodeDataFile,
    pub config_declared_platform: Option<SequencingPlatform>,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct AsmMetricsStageOutputs {
    pub metrics_summary_json: MetricsFile,
    pub report: TxtFile,
}

/// Martian stage ASM_METRICS
pub struct AsmMetrics;

#[make_mro(mem_gb = 8, volatile = strict)]
impl MartianMain for AsmMetrics {
    type StageInputs = AsmMetricsStageInputs;
    type StageOutputs = AsmMetricsStageOutputs;
    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let single_end = !args.chemistry_def.is_paired_end();
        let is_tcr =
            args.receptor == Some(VdjReceptor::TR) || args.receptor == Some(VdjReceptor::TRGD);
        let is_bcr = args.receptor == Some(VdjReceptor::IG);
        let mut refdata = RefData::new();
        if let Some(ref ref_path) = args.vdj_reference_path {
            let fasta_path = ref_path.join("fasta/regions.fa");
            let fasta = read_to_string(&fasta_path)
                .with_context(|| fasta_path.to_string_lossy().to_string())?;
            make_vdj_ref_data_core(&mut refdata, &fasta, "", is_tcr, is_bcr, None);
        };
        let primers = VdjPrimers::new(
            args.vdj_reference_path.clone(),
            args.inner_enrichment_primers,
            args.receptor,
        )?;
        let bc_data: Vec<BarcodeData> = args
            .barcode_full
            .lazy_reader()?
            .map(std::result::Result::unwrap)
            .collect();
        let bc_data_sum = BarcodeDataSum::sum(&bc_data, &refdata);
        let report_file: TxtFile = rover.make_path("report");
        let mut report = report_file.buf_writer()?;
        let metrics_reporter = metrics_json(
            &bc_data_sum,
            single_end,
            &refdata,
            &primers.inner_primers,
            &primers.outer_primers,
            args.total_read_pairs,
            &mut report,
        );
        let reference_reporter = if let Some(ref_path) = args.vdj_reference_path {
            let report: JsonReporter = JsonFile::new(ref_path, "reference").read()?;
            report.add_prefix("vdj_reference")
        } else {
            JsonReporter::default()
        };
        let platform_reporter = PlatformMetric {
            config_declared_platform: args.config_declared_platform,
        }
        .to_json_reporter();
        let metrics_summary_json = MetricsFile::from_reporter(
            &rover,
            "metrics_summary_json",
            &(metrics_reporter + reference_reporter + platform_reporter),
        )?;

        Ok(AsmMetricsStageOutputs {
            metrics_summary_json,
            report: report_file,
        })
    }
}
