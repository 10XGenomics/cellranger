//! Martian stage SANITIZE_VDJ_ANALYZER

use super::pick_beam_analyzer::BeamAnalyzerOutputs;
use crate::{BamFile, FastqFile, HtmlFile, ParquetFile};
use anyhow::Result;
use cr_types::CrMultiGraph;
use io::hard_link_file;
use itertools::Itertools;
use martian::MartianFileType;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro, martian_filetype};
use martian_filetypes::FileTypeRead;
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::PathBuf;

macro_rules! link_fields {
    ($value:expr, $chain:expr, $sample:expr, $section:expr, $rover:expr, [$($field:ident),* $(,)?] $(,)?) => {{
        let value = $value;
        Ok(Self {
            $($field: link_file(
                value.$field,
                &[$chain, $sample, $section, stringify!($field)],
                $rover,
            )?),*
        })
    }};
}

martian_filetype!(BamBaiFile, "bam.bai");
martian_filetype!(BarcodeBriefFile, "bdf.bincode");
martian_filetype!(BedFile, "bed");
martian_filetype!(FaFile, "fa");
martian_filetype!(FastaFaiFile, "fasta.fai");
martian_filetype!(FastaFile, "fasta");
martian_filetype!(ProtoFile, "pb");
martian_filetype!(TsvFile, "tsv");
martian_filetype!(TxtFile, "txt");
martian_filetype!(VloupeFile, "vloupe");

/// Clonotype files for one VDJ analyzer.
#[derive(Clone, Default, Serialize, Deserialize, MartianStruct)]
struct VdjClonotypeFiles {
    airr_rearrangement: Option<TsvFile>,
    all_contig_annotations_csv: Option<CsvFile<()>>,
    all_contig_annotations_json: Option<JsonFile<()>>,
    clonotypes_csv: Option<CsvFile<()>>,
    concat_ref_bam: Option<BamFile>,
    concat_ref_bam_bai: Option<BamBaiFile>,
    concat_ref_fasta: Option<FastaFile>,
    concat_ref_fasta_fai: Option<FastaFaiFile>,
    consensus_annotations_csv: Option<CsvFile<()>>,
    consensus_bam: Option<BamFile>,
    consensus_bam_bai: Option<BamBaiFile>,
    consensus_fasta: Option<FastaFile>,
    consensus_fasta_fai: Option<FastaFaiFile>,
    donor_ref_fa: Option<FaFile>,
    enclone_output: Option<ProtoFile>,
    filtered_contig_annotations_csv: Option<CsvFile<()>>,
}

/// Report files for one VDJ analyzer.
#[derive(Clone, Default, Serialize, Deserialize, MartianStruct)]
struct VdjReportFiles {
    all_contig_barcodes: Option<JsonFile<()>>,
    annotations_bed: Option<BedFile>,
    barcode_brief: Option<BarcodeBriefFile>,
    cdr3_barcodes: Option<JsonFile<()>>,
    cell_barcodes: Option<JsonFile<()>>,
    clonotype_info_json: Option<JsonFile<()>>,
    contig_fasta: Option<FastaFile>,
    contig_fasta_fai: Option<FastaFaiFile>,
    contig_fastq: Option<FastqFile>,
    filter_metrics: Option<JsonFile<()>>,
    filter_summary: Option<HtmlFile>,
    filtered_contig_fasta: Option<FastaFile>,
    filtered_contig_fastq: Option<FastqFile>,
    metrics_summary_csv: Option<CsvFile<()>>,
    metrics_summary_json: Option<JsonFile<()>>,
    per_bc_filters: Option<ParquetFile>,
    productive_barcodes: Option<JsonFile<()>>,
    productive_cell_barcodes: Option<JsonFile<()>>,
    report: Option<TxtFile>,
    umi_summary: Option<TsvFile>,
    vdj_contig_info: Option<ProtoFile>,
    vloupe: Option<VloupeFile>,
    web_summary: Option<HtmlFile>,
    web_summary_data: Option<JsonFile<()>>,
}

/// Outputs of one VDJ analyzer: clonotypes, antigen specificity, and the report.
#[derive(Clone, Default, Serialize, Deserialize, MartianStruct)]
struct VdjAnalyzer {
    clonotype: VdjClonotypeFiles,
    beam_analyzer: Option<BeamAnalyzerOutputs>,
    report: VdjReportFiles,
}

/// Per-sample VDJ analyzers, keyed by sample ID.
type AnalyzerMap = HashMap<String, VdjAnalyzer>;

/// The Martian stage inputs.
#[derive(Deserialize, MartianStruct)]
pub struct SanitizeVdjAnalyzerStageInputs {
    multi_graph: Option<JsonFile<CrMultiGraph>>,
    vdj_t_analyzer: Option<AnalyzerMap>,
    vdj_t_gd_analyzer: Option<AnalyzerMap>,
    vdj_b_analyzer: Option<AnalyzerMap>,
}

/// The Martian stage outputs.
#[derive(Serialize, Deserialize, MartianStruct)]
pub struct SanitizeVdjAnalyzerStageOutputs {
    vdj_t_analyzer: AnalyzerMap,
    vdj_t_gd_analyzer: AnalyzerMap,
    vdj_b_analyzer: AnalyzerMap,
}

/// Martian stage SANITIZE_VDJ_ANALYZER.
pub struct SanitizeVdjAnalyzer;

#[make_mro(volatile = false)]
impl MartianMain for SanitizeVdjAnalyzer {
    type StageInputs = SanitizeVdjAnalyzerStageInputs;
    type StageOutputs = SanitizeVdjAnalyzerStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let sample_ids: Vec<_> = match args.multi_graph {
            Some(multi_graph) => multi_graph
                .read()?
                .samples
                .into_iter()
                .map(|sample| sample.sample_id)
                .collect(),
            None => Vec::new(),
        };
        Ok(SanitizeVdjAnalyzerStageOutputs {
            vdj_t_analyzer: analyzer_map(args.vdj_t_analyzer, &sample_ids, "vdj_t", &rover)?,
            vdj_t_gd_analyzer: analyzer_map(
                args.vdj_t_gd_analyzer,
                &sample_ids,
                "vdj_t_gd",
                &rover,
            )?,
            vdj_b_analyzer: analyzer_map(args.vdj_b_analyzer, &sample_ids, "vdj_b", &rover)?,
        })
    }
}

/// Hard-link the analyzer map into this stage, or return an empty analyzer for each sample.
fn analyzer_map(
    analyzers: Option<AnalyzerMap>,
    sample_ids: &[String],
    chain: &str,
    rover: &MartianRover,
) -> Result<AnalyzerMap> {
    let Some(analyzers) = analyzers else {
        return Ok(sample_ids
            .iter()
            .map(|sample_id| (sample_id.clone(), VdjAnalyzer::default()))
            .collect());
    };
    analyzers
        .into_iter()
        .map(|(sample_id, analyzer)| {
            let linked = analyzer.hard_link(chain, &sample_id, rover)?;
            Ok((sample_id, linked))
        })
        .collect()
}

impl VdjAnalyzer {
    /// Hard-link every file into this stage directory.
    fn hard_link(self, chain: &str, sample_id: &str, rover: &MartianRover) -> Result<Self> {
        Ok(Self {
            clonotype: self.clonotype.link_with_prefix(chain, sample_id, rover)?,
            beam_analyzer: self
                .beam_analyzer
                .map(|outputs| outputs.link_with_prefix(chain, sample_id, rover))
                .transpose()?,
            report: self.report.link_with_prefix(chain, sample_id, rover)?,
        })
    }
}

impl VdjClonotypeFiles {
    fn link_with_prefix(self, chain: &str, sample_id: &str, rover: &MartianRover) -> Result<Self> {
        link_fields!(
            self,
            chain,
            sample_id,
            "clonotype",
            rover,
            [
                airr_rearrangement,
                all_contig_annotations_csv,
                all_contig_annotations_json,
                clonotypes_csv,
                concat_ref_bam,
                concat_ref_bam_bai,
                concat_ref_fasta,
                concat_ref_fasta_fai,
                consensus_annotations_csv,
                consensus_bam,
                consensus_bam_bai,
                consensus_fasta,
                consensus_fasta_fai,
                donor_ref_fa,
                enclone_output,
                filtered_contig_annotations_csv,
            ],
        )
    }
}

impl VdjReportFiles {
    fn link_with_prefix(self, chain: &str, sample_id: &str, rover: &MartianRover) -> Result<Self> {
        link_fields!(
            self,
            chain,
            sample_id,
            "report",
            rover,
            [
                all_contig_barcodes,
                annotations_bed,
                barcode_brief,
                cdr3_barcodes,
                cell_barcodes,
                clonotype_info_json,
                contig_fasta,
                contig_fasta_fai,
                contig_fastq,
                filter_metrics,
                filter_summary,
                filtered_contig_fasta,
                filtered_contig_fastq,
                metrics_summary_csv,
                metrics_summary_json,
                per_bc_filters,
                productive_barcodes,
                productive_cell_barcodes,
                report,
                umi_summary,
                vdj_contig_info,
                vloupe,
                web_summary,
                web_summary_data,
            ],
        )
    }
}

impl BeamAnalyzerOutputs {
    fn link_with_prefix(self, chain: &str, sample_id: &str, rover: &MartianRover) -> Result<Self> {
        link_fields!(
            self,
            chain,
            sample_id,
            "beam_analyzer",
            rover,
            [
                antigen_specificity_scores,
                antigen_assignment,
                clonotype_concordance,
                exact_subclonotype_concordance,
                specificity_summary,
                antigen_vdj_metrics_json,
                antigen_vdj_metrics_bin,
                per_barcode,
            ],
        )
    }
}

/// Hard-link one file. The new name is the prefix joined with `_`, then the original basename.
fn link_file<T: MartianFileType>(
    file: Option<T>,
    prefixes: &[&str],
    rover: &MartianRover,
) -> Result<Option<T>> {
    let Some(file) = file else {
        return Ok(None);
    };
    let source = file.as_ref();
    let base = source.file_name().unwrap().display();
    let name = format!("{}_{base}", prefixes.iter().format("_"));
    let dest: PathBuf = rover.make_path(name);
    hard_link_file(source, &dest)?;
    Ok(Some(T::from_path(&dest)))
}

#[cfg(test)]
mod tests {
    use super::{SanitizeVdjAnalyzerStageInputs, VdjAnalyzer};

    #[test]
    fn enabled_receptor_with_null_beam_outputs_deserializes() {
        assert!(VdjAnalyzer::default().beam_analyzer.is_none());
        let mut analyzer = serde_json::to_value(VdjAnalyzer::default()).unwrap();
        analyzer["beam_analyzer"] = serde_json::Value::Null;
        let inputs = serde_json::json!({
            "multi_graph": null,
            "vdj_t_analyzer": { "sample1": analyzer },
            "vdj_t_gd_analyzer": null,
            "vdj_b_analyzer": null,
        });
        let parsed: SanitizeVdjAnalyzerStageInputs =
            serde_json::from_value(inputs).expect("null beam outputs should deserialize");
        let vdj_t = parsed.vdj_t_analyzer.expect("enabled receptor");
        let sample = vdj_t.get("sample1").expect("sample");
        assert!(sample.beam_analyzer.is_none());
        assert!(parsed.vdj_t_gd_analyzer.is_none());
        assert!(parsed.vdj_b_analyzer.is_none());
    }
}
