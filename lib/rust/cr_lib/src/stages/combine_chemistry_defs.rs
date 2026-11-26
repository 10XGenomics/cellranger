//! Martian stage COMBINE_CHEMISTRY_DEFS

use anyhow::{Result, ensure};
use cr_types::{
    ChemistryDef, ChemistryDefs, ChemistryDefsExt, LibraryType, MetricsFile, PlatformMetric,
    SequencingPlatform, VdjChainType,
};
use itertools::{Itertools, zip_eq};
use martian::{MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use metric::{JsonReport, JsonReporter, TxHashMap};
use serde::{Deserialize, Serialize};
use std::iter::chain;
use vdj_reference::VdjReceptor;

/// Select the library type based on the receptor. The receptor is None for VDJ de-novo.
fn library_type_from_vdj_receptor(receptor: Option<VdjReceptor>) -> LibraryType {
    match receptor {
        None => LibraryType::Vdj(VdjChainType::Auto),
        Some(VdjReceptor::IG) => LibraryType::Vdj(VdjChainType::VdjB),
        Some(VdjReceptor::TR) => LibraryType::Vdj(VdjChainType::VdjT),
        Some(VdjReceptor::TRGD) => LibraryType::Vdj(VdjChainType::VdjTGD),
    }
}

#[derive(Clone, Deserialize, MartianStruct)]
pub struct CombineChemistryDefsStageInputs {
    pub count_chemistry_defs: Option<ChemistryDefs>,
    pub vdj_chemistry_defs: Option<Vec<ChemistryDef>>,
    pub vdj_receptors: Option<Vec<Option<VdjReceptor>>>,
    pub count_config_declared_platforms: Option<TxHashMap<LibraryType, SequencingPlatform>>,
    pub vdj_config_declared_platforms: Option<Vec<Option<SequencingPlatform>>>,
}

#[derive(Deserialize, Serialize, MartianStruct)]
pub struct CombineChemistryDefsStageOutputs {
    pub chemistry_defs: ChemistryDefs,
    pub summary: MetricsFile,
}

/// Martian stage COMBINE_CHEMISTRY_DEFS
pub struct CombineChemistryDefs;

#[make_mro(volatile = strict)]
impl MartianMain for CombineChemistryDefs {
    type StageInputs = CombineChemistryDefsStageInputs;
    type StageOutputs = CombineChemistryDefsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        assert_eq!(
            args.vdj_receptors.is_some(),
            args.vdj_chemistry_defs.is_some()
        );

        let vdj_receptors = args.vdj_receptors.unwrap_or_default();
        ensure!(vdj_receptors.iter().all_unique(), "{vdj_receptors:?}");

        // Hard link the dynamic whitelists so they outlive the upstream stages.
        // The file names already carry the library prefix, except that the VDJ
        // chemistry defs of different receptors share one, so prefix those with
        // the VDJ library type.
        let count_chemistry_defs = args
            .count_chemistry_defs
            .unwrap_or_default()
            .into_iter()
            .map(|(library_type, chemistry_def)| {
                anyhow::Ok((library_type, chemistry_def.hard_link(rover.files_path())?))
            });
        let vdj_chemistry_defs = zip_eq(
            vdj_receptors.clone(),
            args.vdj_chemistry_defs.unwrap_or_default(),
        )
        .map(|(receptor, chem_def)| {
            let library_type = library_type_from_vdj_receptor(receptor);
            anyhow::Ok((
                library_type,
                chem_def.hard_link_with_prefix(rover.files_path(), library_type.as_str())?,
            ))
        });
        let chemistry_defs: ChemistryDefs =
            chain(count_chemistry_defs, vdj_chemistry_defs).try_collect()?;

        let vdj_config_declared_platforms: TxHashMap<LibraryType, PlatformMetric> = zip_eq(
            vdj_receptors,
            args.vdj_config_declared_platforms.unwrap_or_default(),
        )
        .map(|(receptor, config_declared_platform)| {
            (
                library_type_from_vdj_receptor(receptor),
                PlatformMetric {
                    config_declared_platform,
                },
            )
        })
        .collect();

        let config_declared_platforms: TxHashMap<LibraryType, PlatformMetric> = chain(
            args.count_config_declared_platforms
                .unwrap_or_default()
                .into_iter()
                .map(|(lib_type, config_declared_platform)| {
                    (
                        lib_type,
                        PlatformMetric {
                            config_declared_platform: Some(config_declared_platform),
                        },
                    )
                }),
            vdj_config_declared_platforms,
        )
        .collect();

        let summary = MetricsFile::from_reporter(
            &rover,
            "chemistry_defs",
            &(JsonReporter::from(("chemistry_defs", chemistry_defs.to_value()))
                + config_declared_platforms.to_json_reporter()),
        )?;
        Ok(CombineChemistryDefsStageOutputs {
            chemistry_defs,
            summary,
        })
    }
}
