//! Martian stage SUMMARIZE_INSERT_PRIMING

use anyhow::Result;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::{FileTypeRead, FileTypeWrite, LazyFileTypeIO};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use vdj_ann::ContigAnnotation;
use vdj_filter_barcodes::InsertPrimingDiagnostics;

/// Totals over a set of contig annotations, used as the denominators of the insert priming
/// metrics.
#[derive(Default)]
struct AnnotationTotals {
    num_contigs: usize,
    num_umis: usize,
    barcodes: HashSet<String>,
    cell_barcodes: HashSet<String>,
}

impl AnnotationTotals {
    fn add_contig(&mut self, barcode: &str, umi_count: usize, is_cell: bool) {
        self.num_contigs += 1;
        self.num_umis += umi_count;
        if !self.barcodes.contains(barcode) {
            self.barcodes.insert(barcode.to_string());
        }
        if is_cell && !self.cell_barcodes.contains(barcode) {
            self.cell_barcodes.insert(barcode.to_string());
        }
    }

    fn from_annotations(
        annotations: impl IntoIterator<Item = Result<ContigAnnotation>>,
    ) -> Result<Self> {
        let mut totals = Self::default();
        for ann in annotations {
            let ann = ann?;
            totals.add_contig(&ann.barcode, ann.umi_count, ann.is_cell);
        }
        Ok(totals)
    }
}

/// Metrics describing the outcome of the insert priming chimeric contig filter.
///
/// The scope is the annotated barcodes: diagnostics records for barcodes without any annotation
/// (for example, barcodes of another sample in a multiplexed library) are ignored. The
/// annotations are those left after filtering, so the pre-filter totals used as denominators are
/// the annotated totals plus what the filter removed.
///
/// Counts are always reported; fractions are omitted when their denominator is zero.
#[derive(Serialize, Deserialize, Debug, PartialEq)]
struct InsertPrimingMetrics {
    /// Contigs flagged as putatively chimeric, whether removed or kept.
    vdj_insert_priming_candidate_contigs: usize,
    /// Flagged contigs removed from the outputs.
    vdj_insert_priming_filtered_contigs: usize,
    /// Removed contigs as a fraction of all contigs before filtering.
    #[serde(skip_serializing_if = "Option::is_none")]
    vdj_insert_priming_filtered_contigs_frac: Option<f64>,
    /// UMIs on removed contigs as a fraction of all contig UMIs before filtering.
    #[serde(skip_serializing_if = "Option::is_none")]
    vdj_insert_priming_filtered_umis_frac: Option<f64>,
    /// Barcodes with at least one removed contig.
    vdj_insert_priming_filtered_bcs: usize,
    /// Barcodes with a removed contig as a fraction of annotated barcodes.
    #[serde(skip_serializing_if = "Option::is_none")]
    vdj_insert_priming_filtered_bcs_frac: Option<f64>,
    /// Barcodes with a removed contig that are called as cells.
    vdj_insert_priming_filtered_bcs_in_cells: usize,
    /// Flagged contigs kept because no source barcode was confirmed.
    vdj_insert_priming_kept_no_source_contigs: usize,
    /// Flagged contigs kept despite a confirmed source barcode, because their UMI count is too
    /// close to the group's primary contig.
    vdj_insert_priming_kept_high_ratio_contigs: usize,
}

fn frac(numerator: usize, denominator: usize) -> Option<f64> {
    (denominator > 0).then(|| numerator as f64 / denominator as f64)
}

fn compute_metrics(
    diagnostics: &InsertPrimingDiagnostics,
    totals: &AnnotationTotals,
) -> InsertPrimingMetrics {
    let mut candidate_contigs = 0;
    let mut filtered_contigs = 0;
    let mut filtered_umis = 0;
    let mut kept_no_source_contigs = 0;
    let mut kept_high_ratio_contigs = 0;
    let mut filtered_barcodes = HashSet::new();

    for record in &diagnostics.putative_chimeric_records {
        if !totals.barcodes.contains(&record.barcode) {
            continue;
        }
        candidate_contigs += 1;
        if record.filtered {
            filtered_contigs += 1;
            filtered_umis += record.putative_chimeric_contig.umi_count;
            filtered_barcodes.insert(record.barcode.as_str());
        } else if record.source_barcodes.is_empty() {
            kept_no_source_contigs += 1;
        } else {
            kept_high_ratio_contigs += 1;
        }
    }

    InsertPrimingMetrics {
        vdj_insert_priming_candidate_contigs: candidate_contigs,
        vdj_insert_priming_filtered_contigs: filtered_contigs,
        vdj_insert_priming_filtered_contigs_frac: frac(
            filtered_contigs,
            totals.num_contigs + filtered_contigs,
        ),
        vdj_insert_priming_filtered_umis_frac: frac(filtered_umis, totals.num_umis + filtered_umis),
        vdj_insert_priming_filtered_bcs: filtered_barcodes.len(),
        vdj_insert_priming_filtered_bcs_frac: frac(filtered_barcodes.len(), totals.barcodes.len()),
        vdj_insert_priming_filtered_bcs_in_cells: filtered_barcodes
            .iter()
            .filter(|bc| totals.cell_barcodes.contains(**bc))
            .count(),
        vdj_insert_priming_kept_no_source_contigs: kept_no_source_contigs,
        vdj_insert_priming_kept_high_ratio_contigs: kept_high_ratio_contigs,
    }
}

/// The Martian stage inputs.
#[derive(Clone, Deserialize, MartianStruct)]
pub struct SummarizeInsertPrimingStageInputs {
    insert_priming_diagnostics: JsonFile<InsertPrimingDiagnostics>,
    all_contig_annotations: JsonFile<Vec<ContigAnnotation>>,
}

/// The Martian stage outputs.
#[derive(Serialize, Deserialize, MartianStruct)]
pub struct SummarizeInsertPrimingStageOutputs {
    metrics_summary: JsonFile<InsertPrimingMetrics>,
}

/// Martian stage SUMMARIZE_INSERT_PRIMING
pub struct SummarizeInsertPriming;

/// Summarize what the insert priming chimeric contig filter did to a library or sample.
#[make_mro(volatile = strict)]
impl MartianMain for SummarizeInsertPriming {
    type StageInputs = SummarizeInsertPrimingStageInputs;
    type StageOutputs = SummarizeInsertPrimingStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let diagnostics = args.insert_priming_diagnostics.read()?;
        let totals =
            AnnotationTotals::from_annotations(args.all_contig_annotations.lazy_reader()?)?;
        let metrics = compute_metrics(&diagnostics, &totals);
        let metrics_summary: JsonFile<_> = rover.make_path("metrics_summary");
        metrics_summary.write(&metrics)?;
        Ok(SummarizeInsertPrimingStageOutputs { metrics_summary })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use vdj_filter_barcodes::{ChimericContigRecord, ContigInfo, SourceBarcode};

    fn contig_info(name: &str, umi_count: usize, kept: bool) -> ContigInfo {
        ContigInfo {
            contig_name: name.to_string(),
            output_name: kept.then(|| name.to_string()),
            umi_count,
            v_gene: Some("TRBV1".to_string()),
            cdr3_aa: Some("CASSF".to_string()),
            cdr3_nt: Some("TGT".to_string()),
        }
    }

    /// A record for `barcode`'s second contig with `umi_count` UMIs, flagged against a primary
    /// contig with 20 UMIs.
    fn record(
        barcode: &str,
        umi_count: usize,
        sources: &[&str],
        filtered: bool,
    ) -> ChimericContigRecord {
        ChimericContigRecord {
            barcode: barcode.to_string(),
            putative_chimeric_contig: contig_info(
                &format!("{barcode}_contig_2"),
                umi_count,
                !filtered,
            ),
            primary_origin_contigs: vec![contig_info(&format!("{barcode}_contig_1"), 20, true)],
            common_prefix_lengths: vec![30],
            source_barcodes: sources
                .iter()
                .map(|bc| SourceBarcode {
                    barcode: (*bc).to_string(),
                    umi_count: 30,
                })
                .collect(),
            filtered,
        }
    }

    fn diagnostics(records: Vec<ChimericContigRecord>) -> InsertPrimingDiagnostics {
        InsertPrimingDiagnostics {
            putative_chimeric_records: records,
            primary_origin_contigs: vec![],
        }
    }

    fn totals(contigs: &[(&str, usize, bool)]) -> AnnotationTotals {
        let mut totals = AnnotationTotals::default();
        for &(barcode, umi_count, is_cell) in contigs {
            totals.add_contig(barcode, umi_count, is_cell);
        }
        totals
    }

    #[test]
    fn empty_diagnostics_report_zero_counts_and_defined_fractions() {
        let metrics = compute_metrics(
            &InsertPrimingDiagnostics::default(),
            &totals(&[("AAA-1", 10, true), ("CCC-1", 5, false)]),
        );
        assert_eq!(
            metrics,
            InsertPrimingMetrics {
                vdj_insert_priming_candidate_contigs: 0,
                vdj_insert_priming_filtered_contigs: 0,
                vdj_insert_priming_filtered_contigs_frac: Some(0.0),
                vdj_insert_priming_filtered_umis_frac: Some(0.0),
                vdj_insert_priming_filtered_bcs: 0,
                vdj_insert_priming_filtered_bcs_frac: Some(0.0),
                vdj_insert_priming_filtered_bcs_in_cells: 0,
                vdj_insert_priming_kept_no_source_contigs: 0,
                vdj_insert_priming_kept_high_ratio_contigs: 0,
            }
        );
    }

    #[test]
    fn no_annotations_omit_fractions() {
        let metrics = compute_metrics(&InsertPrimingDiagnostics::default(), &totals(&[]));
        assert_eq!(metrics.vdj_insert_priming_filtered_contigs_frac, None);
        assert_eq!(metrics.vdj_insert_priming_filtered_umis_frac, None);
        assert_eq!(metrics.vdj_insert_priming_filtered_bcs_frac, None);
        let json = serde_json::to_value(&metrics).unwrap();
        assert!(
            json.get("vdj_insert_priming_filtered_contigs_frac")
                .is_none()
        );
        assert_eq!(json["vdj_insert_priming_candidate_contigs"], 0);
    }

    #[test]
    fn filtered_and_kept_records_are_counted_by_outcome() {
        // Post-filter annotations: AAA-1 and CCC-1 have two contigs each, GGG-1 and TTT-1 one.
        let annotations = totals(&[
            ("AAA-1", 20, true),
            ("AAA-1", 4, true),
            ("CCC-1", 20, false),
            ("CCC-1", 6, false),
            ("GGG-1", 20, true),
            ("TTT-1", 20, true),
        ]);
        let diag = diagnostics(vec![
            // Removed from AAA-1, a cell.
            record("AAA-1", 2, &["GGG-1"], true),
            // Removed from CCC-1, which is not a cell.
            record("CCC-1", 3, &["GGG-1", "TTT-1"], true),
            // Kept, no source confirmed.
            record("GGG-1", 8, &[], false),
            // Kept, source confirmed but UMI ratio too high.
            record("TTT-1", 19, &["GGG-1"], false),
        ]);
        let metrics = compute_metrics(&diag, &annotations);
        assert_eq!(metrics.vdj_insert_priming_candidate_contigs, 4);
        assert_eq!(metrics.vdj_insert_priming_filtered_contigs, 2);
        // 2 removed of (6 annotated + 2 removed) contigs.
        assert_eq!(metrics.vdj_insert_priming_filtered_contigs_frac, Some(0.25));
        // 5 removed UMIs (2 + 3) of (90 annotated + 5 removed).
        assert_eq!(
            metrics.vdj_insert_priming_filtered_umis_frac,
            Some(5.0 / 95.0)
        );
        assert_eq!(metrics.vdj_insert_priming_filtered_bcs, 2);
        assert_eq!(metrics.vdj_insert_priming_filtered_bcs_frac, Some(0.5));
        assert_eq!(metrics.vdj_insert_priming_filtered_bcs_in_cells, 1);
        assert_eq!(metrics.vdj_insert_priming_kept_no_source_contigs, 1);
        assert_eq!(metrics.vdj_insert_priming_kept_high_ratio_contigs, 1);
    }

    #[test]
    fn barcode_with_two_filtered_contigs_counts_once() {
        let annotations = totals(&[("AAA-1", 20, true)]);
        let mut second = record("AAA-1", 5, &["GGG-1"], true);
        second.putative_chimeric_contig.contig_name = "AAA-1_contig_3".to_string();
        let diag = diagnostics(vec![record("AAA-1", 2, &["GGG-1"], true), second]);
        let metrics = compute_metrics(&diag, &annotations);
        assert_eq!(metrics.vdj_insert_priming_filtered_contigs, 2);
        assert_eq!(metrics.vdj_insert_priming_filtered_bcs, 1);
        assert_eq!(metrics.vdj_insert_priming_filtered_bcs_in_cells, 1);
    }

    #[test]
    fn records_outside_the_annotated_barcodes_are_ignored() {
        // A per-sample view: OTHER-1 belongs to another sample.
        let annotations = totals(&[("AAA-1", 20, true)]);
        let diag = diagnostics(vec![
            record("AAA-1", 2, &["OTHER-1"], true),
            record("OTHER-1", 3, &["AAA-1"], true),
            record("OTHER-1", 3, &[], false),
        ]);
        let metrics = compute_metrics(&diag, &annotations);
        assert_eq!(metrics.vdj_insert_priming_candidate_contigs, 1);
        assert_eq!(metrics.vdj_insert_priming_filtered_contigs, 1);
        assert_eq!(metrics.vdj_insert_priming_filtered_bcs, 1);
        assert_eq!(metrics.vdj_insert_priming_kept_no_source_contigs, 0);
    }

    #[test]
    fn diagnostics_survive_a_json_round_trip() {
        let diag = diagnostics(vec![record("AAA-1", 2, &["GGG-1"], true)]);
        let parsed: InsertPrimingDiagnostics =
            serde_json::from_str(&serde_json::to_string(&diag).unwrap()).unwrap();
        let metrics = compute_metrics(&parsed, &totals(&[("AAA-1", 20, true)]));
        assert_eq!(metrics.vdj_insert_priming_filtered_contigs, 1);
        assert_eq!(
            parsed.putative_chimeric_records[0].source_barcodes[0].barcode,
            "GGG-1"
        );
    }
}
