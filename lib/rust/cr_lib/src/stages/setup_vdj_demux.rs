//! Martian stage SETUP_VDJ_DEMUX

use crate::{GexMatrices, SampleMatrices};
use anyhow::Result;
use cr_types::{BarcodeMultiplexingType, CrMultiGraph, Fingerprint, LibraryType};
use itertools::{Either, Itertools, zip_eq};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeRead;
use martian_filetypes::json_file::JsonFile;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct SetupVDJDemuxStageInputs {
    pub multi_matrices: Option<Vec<SampleMatrices>>,
    pub multi_graph: Option<JsonFile<CrMultiGraph>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct VdjDemuxSampleInfo {
    pub sample_id: String,
    pub gex_matrices: Option<GexMatrices>,
    pub sample_barcode_ids: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct SetupVDJDemuxStageOutputs {
    pub is_multi: bool,
    pub is_not_multi: bool,
    pub has_antigen: bool,
    /// One element per sample, in the order of `CrMultiGraph::samples`.
    pub per_sample_info: Option<Vec<VdjDemuxSampleInfo>>,
    pub multiplexing_method: Option<BarcodeMultiplexingType>,
}

/// Martian stage SETUP_VDJ_DEMUX
pub struct SetupVDJDemux;

#[make_mro(volatile = strict)]
impl MartianMain for SetupVDJDemux {
    type StageInputs = SetupVDJDemuxStageInputs;
    type StageOutputs = SetupVDJDemuxStageOutputs;
    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let multi_graph = match args.multi_graph {
            Some(multi_graph) => multi_graph.read()?,
            None => {
                return Ok(SetupVDJDemuxStageOutputs {
                    is_multi: false,
                    is_not_multi: true,
                    has_antigen: false,
                    per_sample_info: None,
                    multiplexing_method: None,
                });
            }
        };

        let has_antigen = multi_graph.has_library_type(LibraryType::Antigen);
        let is_read_level_multiplexed = multi_graph.is_read_level_multiplexed();
        let multiplexing_method = multi_graph.barcode_multiplexing_type();
        let num_samples = multi_graph.samples.len();
        let per_sample_info = zip_eq(
            multi_graph.samples,
            args.multi_matrices.map_or_else(
                || Either::Left(std::iter::repeat_n(None, num_samples)),
                |xs| Either::Right(xs.into_iter().map(Some)),
            ),
        )
        .map(|(sample, sample_matrices)| {
            let sample_barcode_ids = sample
                .fingerprints
                .iter()
                .flat_map(Fingerprint::tag_names)
                .cloned()
                .collect();
            let gex_matrices = sample_matrices
                .map(|sample_matrices| {
                    assert_eq!(sample.sample_id, sample_matrices.sample.as_str());
                    GexMatrices::from_sample_matrices(sample_matrices, is_read_level_multiplexed)
                        .hardlink(&rover)
                })
                .transpose()?;
            anyhow::Ok(VdjDemuxSampleInfo {
                sample_id: sample.sample_id,
                gex_matrices,
                sample_barcode_ids,
            })
        })
        .try_collect()?;

        Ok(SetupVDJDemuxStageOutputs {
            is_multi: true,
            is_not_multi: false,
            has_antigen,
            per_sample_info: Some(per_sample_info),
            multiplexing_method,
        })
    }
}
