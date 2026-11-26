//! Martian stage MATCH_VDJ_AGGR_OUTS

use crate::write_contig_proto::ProtoFile;
use anyhow::{Context, Result};
use io::{hard_link_martianfile, hard_link_martianfile_into_dir, hard_link_recursive};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro, martian_filetype};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::{CsvFile, TsvFile};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
use vdj_reference::VdjReceptor;

martian_filetype!(FaFile, "fa");
martian_filetype!(FastaFile, "fasta");
martian_filetype!(VdjLoupeFile, "vloupe");
martian_filetype! {HtmlFile, "html"}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct VdjAggrResults {
    airr_rearrangement: TsvFile<()>,
    clonotypes: CsvFile<()>,
    donor_regions: FaFile,
    consensus_fasta: FastaFile,
    filtered_contig_annotations_csv: CsvFile<()>,
    consensus_annotations_csv: CsvFile<()>,
    web_summary_data: JsonFile<()>,
    vloupe: Option<VdjLoupeFile>,
    filter_summary: HtmlFile,
    enclone_output: ProtoFile,
}

impl VdjAggrResults {
    fn hard_link(self, dest_dir: &Path) -> Result<Self> {
        std::fs::create_dir(dest_dir).with_context(|| dest_dir.display().to_string())?;
        let Self {
            airr_rearrangement,
            clonotypes,
            donor_regions,
            consensus_fasta,
            filtered_contig_annotations_csv,
            consensus_annotations_csv,
            web_summary_data,
            vloupe,
            filter_summary,
            enclone_output,
        } = self;
        Ok(Self {
            airr_rearrangement: hard_link_martianfile_into_dir(airr_rearrangement, dest_dir)?,
            clonotypes: hard_link_martianfile_into_dir(clonotypes, dest_dir)?,
            donor_regions: hard_link_martianfile_into_dir(donor_regions, dest_dir)?,
            consensus_fasta: hard_link_martianfile_into_dir(consensus_fasta, dest_dir)?,
            filtered_contig_annotations_csv: hard_link_martianfile_into_dir(
                filtered_contig_annotations_csv,
                dest_dir,
            )?,
            consensus_annotations_csv: hard_link_martianfile_into_dir(
                consensus_annotations_csv,
                dest_dir,
            )?,
            web_summary_data: hard_link_martianfile_into_dir(web_summary_data, dest_dir)?,
            vloupe: vloupe
                .map(|x| hard_link_martianfile_into_dir(x, dest_dir))
                .transpose()?,
            filter_summary: hard_link_martianfile_into_dir(filter_summary, dest_dir)?,
            enclone_output: hard_link_martianfile_into_dir(enclone_output, dest_dir)?,
        })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct AntigenAggrResults {
    antigen_specificity_scores: Option<CsvFile<()>>,
    per_barcode_csv: Option<CsvFile<()>>,
}

impl AntigenAggrResults {
    fn hard_link(self, rover: &MartianRover) -> Result<Self> {
        Ok(Self {
            antigen_specificity_scores: self
                .antigen_specificity_scores
                .map(|x| hard_link_martianfile(x, rover))
                .transpose()?,
            per_barcode_csv: self
                .per_barcode_csv
                .map(|x| hard_link_martianfile(x, rover))
                .transpose()?,
        })
    }
}

// It would have been better if we received a single vec of a struct, but
// that does not play well with martian map call. So we will take each individual
// field as a vector. All the vectors in this struct should be the same length
#[derive(Debug, Clone, Deserialize, MartianStruct)]
pub struct MatchVdjOutsStageInputs {
    receptors: Vec<VdjReceptor>,
    clonotypes: Vec<CsvFile<()>>,
    donor_ref_fas: Vec<FaFile>,
    consensus_fastas: Vec<FastaFile>,
    vdj_reference_paths: Vec<PathBuf>, // Should be the same reference
    filtered_contig_annotations_csvs: Vec<CsvFile<()>>,
    consensus_annotations_csvs: Vec<CsvFile<()>>,
    web_summary_data: Vec<JsonFile<()>>,
    vloupes: Option<Vec<VdjLoupeFile>>, // TODO: Not an Option after vlconverter is in place
    antigen_analysis: Vec<Option<AntigenAggrResults>>,
    antigen_aggr_web_summary_data_in: Vec<Option<JsonFile<()>>>,
    airr_rearrangements: Vec<TsvFile<()>>,
    filter_summaries: Vec<HtmlFile>,
    enclone_outputs: Vec<ProtoFile>,
}

impl MatchVdjOutsStageInputs {
    fn pick_idx(&self, idx: Option<usize>) -> Option<VdjAggrResults> {
        idx.map(|i| VdjAggrResults {
            airr_rearrangement: self.airr_rearrangements[i].clone(),
            clonotypes: self.clonotypes[i].clone(),
            donor_regions: self.donor_ref_fas[i].clone(),
            consensus_fasta: self.consensus_fastas[i].clone(),
            filtered_contig_annotations_csv: self.filtered_contig_annotations_csvs[i].clone(),
            consensus_annotations_csv: self.consensus_annotations_csvs[i].clone(),
            web_summary_data: self.web_summary_data[i].clone(),
            vloupe: self.vloupes.as_ref().map(|v| v[i].clone()),
            filter_summary: self.filter_summaries[i].clone(),
            enclone_output: self.enclone_outputs[i].clone(),
        })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct MatchVdjOutsStageOutputs {
    vdj_t_results: Option<VdjAggrResults>,
    vdj_t_gd_results: Option<VdjAggrResults>,
    vdj_b_results: Option<VdjAggrResults>,
    vdj_reference_path: Option<PathBuf>,
    antigen_results: Option<AntigenAggrResults>,
    antigen_aggr_web_summary_data: Option<JsonFile<()>>,
}

impl MatchVdjOutsStageOutputs {
    fn hard_link(self, rover: &MartianRover) -> Result<Self> {
        let Self {
            vdj_t_results,
            vdj_t_gd_results,
            vdj_b_results,
            vdj_reference_path,
            antigen_results,
            antigen_aggr_web_summary_data,
        } = self;

        let vdj_t: PathBuf = rover.make_path("vdj_t");
        let vdj_t_gd: PathBuf = rover.make_path("vdj_t_gd");
        let vdj_b: PathBuf = rover.make_path("vdj_b");

        Ok(Self {
            vdj_t_results: vdj_t_results.map(|x| x.hard_link(&vdj_t)).transpose()?,
            vdj_t_gd_results: vdj_t_gd_results
                .map(|x| x.hard_link(&vdj_t_gd))
                .transpose()?,
            vdj_b_results: vdj_b_results.map(|x| x.hard_link(&vdj_b)).transpose()?,
            vdj_reference_path: vdj_reference_path
                .map(|x| hard_link_recursive(&x, rover.make_path("vdj_reference")))
                .transpose()?,
            antigen_results: antigen_results.map(|x| x.hard_link(rover)).transpose()?,
            antigen_aggr_web_summary_data: antigen_aggr_web_summary_data
                .map(|x| hard_link_martianfile(x, rover))
                .transpose()?,
        })
    }
}

/// Martian stage MATCH_VDJ_AGGR_OUTS
pub struct MatchVdjOuts;

#[make_mro(stage_name = MATCH_VDJ_AGGR_OUTS, volatile = strict)]
impl MartianMain for MatchVdjOuts {
    type StageInputs = MatchVdjOutsStageInputs;
    type StageOutputs = MatchVdjOutsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        assert!(
            args.receptors.len() <= 2,
            "Cannot have more than 2 elements in aggr_results"
        );

        let tcr_idx = args.receptors.iter().position(|&r| r == VdjReceptor::TR);
        let tcrgd_idx = args.receptors.iter().position(|&r| r == VdjReceptor::TRGD);
        let ig_idx = args.receptors.iter().position(|&r| r == VdjReceptor::IG);

        let mut antigen_analysis: Vec<AntigenAggrResults> = args
            .antigen_analysis
            .iter()
            .filter_map(|aar| {
                aar.as_ref().and_then(|aar| {
                    if aar.antigen_specificity_scores.is_none() && aar.per_barcode_csv.is_none() {
                        None
                    } else {
                        Some(aar.clone())
                    }
                })
            })
            .collect();

        assert!(
            antigen_analysis.len() <= 1,
            "Cannot have more than 1 antigen analysis result"
        );

        let antigen_analysis = antigen_analysis.pop();

        let antigen_aggr_web_summary_data = args
            .antigen_aggr_web_summary_data_in
            .clone()
            .into_iter()
            .flatten()
            .next();

        MatchVdjOutsStageOutputs {
            vdj_t_results: args.pick_idx(tcr_idx),
            vdj_t_gd_results: args.pick_idx(tcrgd_idx),
            vdj_b_results: args.pick_idx(ig_idx),
            vdj_reference_path: args.vdj_reference_paths.first().cloned(),
            antigen_results: antigen_analysis,
            antigen_aggr_web_summary_data,
        }
        .hard_link(&rover)
    }
}
