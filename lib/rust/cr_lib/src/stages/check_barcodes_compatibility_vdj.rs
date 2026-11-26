//! Martian stage CHECK_BARCODES_COMPATIBILITY_VDJ

use super::check_barcodes_compatibility::merge_counts;
use super::sample_valid_barcodes;
use anyhow::{Result, ensure};
use barcode::BcSegSeq;
use cr_types::{
    ChemistryDef, ChemistryDefs, ChemistryName, ERROR_CODE_INFO, LibraryType, SampleDef,
};
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use metric::{TxHashMap, TxHashSet};
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;

const MIN_VDJ_SIMILARITY: f64 = 0.2;
const CELL_CALLING_THRESH: f64 = 0.9;

#[derive(Clone, Deserialize, MartianStruct)]
pub struct CheckBarcodesCompatibilityVdjStageInputs {
    pub vdj_chemistry_def: ChemistryDef,
    pub vdj_sample_def: Vec<SampleDef>,
    pub count_chemistry_defs: ChemistryDefs,
    pub gex_sample_def: Vec<SampleDef>,
    pub check_library_compatibility: bool,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct CheckBarcodesCompatibilityVdjStageOutputs {
    /// Computed only if there is a GEX library.
    pub similarity_score: Option<f64>,
}

/// Martian stage CHECK_BARCODES_COMPATIBILITY_VDJ
pub struct CheckBarcodesCompatibilityVdj;

/// Sort barcodes by read count and take the barcodes containing the top CELL_CALLING_THRESH percent
/// of reads as cells
fn approx_call_cells(c: &TxHashMap<BcSegSeq, usize>) -> TxHashSet<BcSegSeq> {
    let reads_threshold = (CELL_CALLING_THRESH * c.values().sum::<usize>() as f64).ceil() as u64;
    let mut total_reads = 0;
    c.iter()
        .sorted_by_key(|&(barcode, reads)| (Reverse(reads), barcode))
        .filter_map(|(&barcode, &reads)| {
            let is_cell = total_reads < reads_threshold;
            total_reads += reads as u64;
            is_cell.then_some(barcode)
        })
        .collect()
}

#[make_mro(volatile = strict)]
impl MartianMain for CheckBarcodesCompatibilityVdj {
    type StageInputs = CheckBarcodesCompatibilityVdjStageInputs;
    type StageOutputs = CheckBarcodesCompatibilityVdjStageOutputs;
    fn main(&self, args: Self::StageInputs, _rover: MartianRover) -> Result<Self::StageOutputs> {
        let Some(gex_chemistry_def) = args.count_chemistry_defs.get(&LibraryType::Gex) else {
            // Antibody only case. We do not check for compatibility as of now. Something
            // we want to add in the future after looking at data.
            return Ok(CheckBarcodesCompatibilityVdjStageOutputs {
                similarity_score: None,
            });
        };

        const ALLOWED_GEX_CHEM: [ChemistryName; 16] = [
            ChemistryName::Custom,
            ChemistryName::FivePrimePE,
            ChemistryName::FivePrimePEV3,
            ChemistryName::FivePrimePEOCMV3,
            ChemistryName::FivePrimeR1,
            ChemistryName::FivePrimeR2,
            ChemistryName::FivePrimeHT,
            ChemistryName::FivePrimeR2OCM,
            ChemistryName::FivePrimeR2V3,
            ChemistryName::FivePrimeR2OCMV3,
            ChemistryName::Flex_v2_R1,
            ChemistryName::Flex_v2_RNA_R2,
            ChemistryName::Flex_v2_singleplex,
            ChemistryName::MFRP_RNA_R1,
            ChemistryName::MFRP_RNA,
            ChemistryName::SFRP,
        ];
        ensure!(
            ALLOWED_GEX_CHEM.contains(&gex_chemistry_def.name),
            "Only 5' Universal and Flex chemistries are supported with VDJ. Got {:?}",
            gex_chemistry_def.name
        );

        let gex_sample_def: Vec<_> = args
            .gex_sample_def
            .into_iter()
            .filter(|sdef| sdef.library_type.unwrap_or_default() == LibraryType::Gex)
            .collect();
        assert!(!gex_sample_def.is_empty());

        assert_eq!(
            gex_chemistry_def.barcode_whitelist_spec().gel_bead(),
            args.vdj_chemistry_def.barcode_whitelist_spec().gel_bead(),
        );
        let whitelist = gex_chemistry_def
            .barcode_whitelist_source()?
            .gel_bead()
            .as_whitelist()?;

        let gex_bc_hist: TxHashMap<BcSegSeq, usize> = gex_sample_def
            .iter()
            .map(|sdef| {
                sample_valid_barcodes(
                    sdef,
                    gex_chemistry_def.barcode_range().gel_bead(),
                    None,
                    &whitelist,
                )
            })
            .fold_ok(TxHashMap::default(), merge_counts)?;

        let vdj_bc_hist: TxHashMap<BcSegSeq, usize> = args
            .vdj_sample_def
            .iter()
            .map(|sdef| {
                sample_valid_barcodes(
                    sdef,
                    args.vdj_chemistry_def.barcode_range().gel_bead(),
                    None,
                    &whitelist,
                )
            })
            .fold_ok(TxHashMap::default(), merge_counts)?;

        let vdj_cells = approx_call_cells(&vdj_bc_hist);
        let gex_cells = approx_call_cells(&gex_bc_hist);
        let similarity =
            (gex_cells.intersection(&vdj_cells).count() as f64) / (vdj_cells.len() as f64);

        if args.check_library_compatibility {
            use LibraryType::GeneExpression;
            ensure!(
                similarity >= MIN_VDJ_SIMILARITY,
                "TXRNGR10007: Barcodes from the [{GeneExpression}] library and the [VDJ] library \
                 have insufficient overlap: {similarity:.4} < {MIN_VDJ_SIMILARITY}. \
                 This usually indicates the libraries originated from different cells or samples. \
                 This error can usually be fixed by providing correct FASTQ files from the same \
                 sample. If you are certain the input libraries are matched, you can bypass \
                 this check by adding `check-library-compatibility,false` in the \
                 [gene-expression] section of your config CSV. \
                 If you have questions regarding this error or your results, please contact \
                 support@10xgenomics.com. {ERROR_CODE_INFO}",
            );
        }

        Ok(CheckBarcodesCompatibilityVdjStageOutputs {
            similarity_score: Some(similarity),
        })
    }
}

#[cfg(test)]
mod barcode_compatibility_tests {
    use super::*;
    use cr_types::{FastqMode, SampleDefBuilder};
    use insta::assert_debug_snapshot;
    use universal_io::UniversalPath;

    fn gex_chem_map(name: ChemistryName) -> ChemistryDefs {
        [(LibraryType::Gex, ChemistryDef::named(name))]
            .into_iter()
            .collect()
    }

    #[test]
    fn test_invalid_gex_chemistry() {
        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
                    .library_type(LibraryType::VdjAuto)
                    .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::ThreePrimeV1),
            gex_sample_def: vec![
                SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
                    .library_type(LibraryType::Gex)
                    .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert!(outs.is_err());

        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
                    .library_type(LibraryType::VdjAuto)
                    .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::ThreePrimeV2),
            gex_sample_def: vec![
                SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
                    .library_type(LibraryType::Gex)
                    .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert!(outs.is_err());

        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
                    .library_type(LibraryType::VdjAuto)
                    .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::ThreePrimeV3PolyA),
            gex_sample_def: vec![
                SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
                    .library_type(LibraryType::Gex)
                    .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert!(outs.is_err());
    }

    #[test]
    fn test_fb_only() {
        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
                    .library_type(LibraryType::VdjAuto)
                    .build(),
            ],
            count_chemistry_defs: [(
                LibraryType::Antibody,
                ChemistryDef::named(ChemistryName::FeatureBarcodingOnly),
            )]
            .into_iter()
            .collect(),
            gex_sample_def: vec![
                SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default())
                    .library_type(LibraryType::Antibody)
                    .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args).unwrap();
        assert!(outs.similarity_score.is_none());
    }

    #[test]
    fn test_valid_pair() {
        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1018272"
                        .into(),
                )
                .sample_names(vec!["1018272_PBMC_1k_v2_UserB_tcr"])
                .sample_indices(vec!["AGAATGGTTT"])
                .library_type(LibraryType::VdjAuto)
                .lanes(vec![2])
                .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::FivePrimeR2),
            gex_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1017703"
                        .into(),
                )
                .sample_names(vec!["1017703_PBMC_1k_v2_UserB_gex"])
                .sample_indices(vec!["TATCAGCCTA"])
                .library_type(LibraryType::Gex)
                .lanes(vec![2])
                .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert_debug_snapshot!(outs.unwrap());

        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1018288"
                        .into(),
                )
                .sample_names(vec!["1018288_PBMC_1k_v2_UserB_tcr"])
                .sample_indices(vec!["ATGGGTGAAA"])
                .library_type(LibraryType::VdjAuto)
                .lanes(vec![2])
                .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::FivePrimeR2),
            gex_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1017703"
                        .into(),
                )
                .sample_names(vec!["1017703_PBMC_1k_v2_UserB_gex"])
                .sample_indices(vec!["TATCAGCCTA"])
                .library_type(LibraryType::Gex)
                .lanes(vec![2])
                .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert_debug_snapshot!(outs.unwrap());

        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1018274"
                        .into(),
                )
                .sample_names(vec!["1018274_PBMC_1k_v2_UserB_tcr"])
                .sample_indices(vec!["CACAATCCCA"])
                .library_type(LibraryType::VdjAuto)
                .lanes(vec![2])
                .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::FivePrimeR2),
            gex_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1017705"
                        .into(),
                )
                .sample_names(vec!["1017705_PBMC_1k_v2_UserB_gex"])
                .sample_indices(vec!["TGTCCCAACG"])
                .library_type(LibraryType::Gex)
                .lanes(vec![2])
                .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert_debug_snapshot!(outs.unwrap());

        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1018290"
                        .into(),
                )
                .sample_names(vec!["1018290_PBMC_1k_v2_UserB_tcr"])
                .sample_indices(vec!["TCCGGGACAA"])
                .library_type(LibraryType::VdjAuto)
                .lanes(vec![2])
                .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::FivePrimeR2),
            gex_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1017705"
                        .into(),
                )
                .sample_names(vec!["1017705_PBMC_1k_v2_UserB_gex"])
                .sample_indices(vec!["TGTCCCAACG"])
                .library_type(LibraryType::Gex)
                .lanes(vec![2])
                .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert_debug_snapshot!(outs.unwrap());
    }

    #[test]
    fn test_invalid_pair() {
        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1018290"
                        .into(),
                )
                .sample_names(vec!["1018290_PBMC_1k_v2_UserB_tcr"])
                .sample_indices(vec!["TCCGGGACAA"])
                .library_type(LibraryType::VdjAuto)
                .lanes(vec![2])
                .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::FivePrimeR2),
            gex_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1017703"
                        .into(),
                )
                .sample_names(vec!["1017703_PBMC_1k_v2_UserB_gex"])
                .sample_indices(vec!["TATCAGCCTA"])
                .library_type(LibraryType::Gex)
                .lanes(vec![2])
                .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert!(outs.is_err());

        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1018274"
                        .into(),
                )
                .sample_names(vec!["1018274_PBMC_1k_v2_UserB_tcr"])
                .sample_indices(vec!["CACAATCCCA"])
                .library_type(LibraryType::VdjAuto)
                .lanes(vec![2])
                .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::FivePrimeR2),
            gex_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1017703"
                        .into(),
                )
                .sample_names(vec!["1017703_PBMC_1k_v2_UserB_gex"])
                .sample_indices(vec!["TATCAGCCTA"])
                .library_type(LibraryType::Gex)
                .lanes(vec![2])
                .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert!(outs.is_err());

        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1018272"
                        .into(),
                )
                .sample_names(vec!["1018272_PBMC_1k_v2_UserB_tcr"])
                .sample_indices(vec!["AGAATGGTTT"])
                .library_type(LibraryType::VdjAuto)
                .lanes(vec![2])
                .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::FivePrimeR2),
            gex_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1017705"
                        .into(),
                )
                .sample_names(vec!["1017705_PBMC_1k_v2_UserB_gex"])
                .sample_indices(vec!["TGTCCCAACG"])
                .library_type(LibraryType::Gex)
                .lanes(vec![2])
                .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert!(outs.is_err());

        let args = CheckBarcodesCompatibilityVdjStageInputs {
            vdj_chemistry_def: ChemistryDef::named(ChemistryName::VdjPE),
            vdj_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1018288"
                        .into(),
                )
                .sample_names(vec!["1018288_PBMC_1k_v2_UserB_tcr"])
                .sample_indices(vec!["ATGGGTGAAA"])
                .library_type(LibraryType::VdjAuto)
                .lanes(vec![2])
                .build(),
            ],
            count_chemistry_defs: gex_chem_map(ChemistryName::FivePrimeR2),
            gex_sample_def: vec![
                SampleDefBuilder::new(
                    FastqMode::BCL_PROCESSOR,
                    "../dui_tests/test_resources/cellranger-count/barcode_matching_vdj_gex/1017705"
                        .into(),
                )
                .sample_names(vec!["1017705_PBMC_1k_v2_UserB_gex"])
                .sample_indices(vec!["TGTCCCAACG"])
                .library_type(LibraryType::Gex)
                .lanes(vec![2])
                .build(),
            ],
            check_library_compatibility: true,
        };
        let outs = CheckBarcodesCompatibilityVdj.test_run_tmpdir(args);
        assert!(outs.is_err());
    }
}
