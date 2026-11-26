//! Martian stage MULTI_PREFLIGHT
//! Run pre-flight checks.

use crate::MultiParams;
use crate::preflight::{
    check_crispr_target_genes, check_resource_limits, check_vdj_inner_enrichment_primers,
    check_vdj_known_enrichment_primers, hostname, validate_target_panel,
};
use anyhow::{Context, Result, bail, ensure};
use base64::Engine;
use base64::prelude::BASE64_STANDARD;
use cr_types::{
    AlignerParam, ChemistryName, ERROR_CODE_INFO, FileOrBytes, ReferenceGenomes, ReferenceInfo,
    TargetSetPath, merge_probe_set_csvs,
};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use multi::{
    ChemistryParam, GENE_EXPRESSION, MultiConfigCsv, MultiConfigCsvFile, SectionCtx,
    build_feature_reference_with_cmos, check_gex_reference, check_libraries, check_samples,
    check_vdj_reference, oscheck,
};
use serde::{Deserialize, Serialize};
use std::fs::File;
use std::io::{BufWriter, Cursor};
use std::path::PathBuf;
use universal_io::UniversalPath;

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct MultiPreflightInputs {
    pub config: FileOrBytes,
    pub params: Option<MultiParams>,
    pub is_pd: bool,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct MultiPreflightOutputs {}

/// Martian stage MULTI_PREFLIGHT
pub struct MultiPreflight;

#[make_mro(volatile = strict, mem_gb = 2)]
impl MartianMain for MultiPreflight {
    type StageInputs = MultiPreflightInputs;
    type StageOutputs = MultiPreflightOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let hostname = hostname();
        check_resource_limits()?;
        if std::env::var("TENX_IGNORE_DEPRECATED_OS").map_or(true, |s| s != "1") {
            oscheck(|warning| {
                rover.alarm(warning).unwrap();
            })?;
        }
        // make a new chunk per sample_def to do chemistry detection
        let cfg = match args.config {
            FileOrBytes {
                bytes: Some(ref bytes),
                file: None,
            } => {
                let bytes = BASE64_STANDARD.decode(bytes)?;
                MultiConfigCsv::from_reader(Cursor::new(bytes), "bytes")
            }
            FileOrBytes {
                bytes: None,
                file: Some(ref file),
            } => {
                ensure!(
                    file.extension().and_then(|ext| ext.to_str()) == Some("csv"),
                    "TXRNGR10021: config file must have .csv extension. {ERROR_CODE_INFO}"
                );
                MultiConfigCsvFile::from(file).read()
            }
            FileOrBytes {
                bytes: None,
                file: None,
            }
            | FileOrBytes {
                bytes: Some(_),
                file: Some(_),
            } => bail!(
                "TXRNGR10022: exactly one of either config file or config bytes must be provided. \
                 {ERROR_CODE_INFO}"
            ),
        }?;

        let gene_expression = cfg.gene_expression.as_ref();
        let (transcriptome, target_genes) = if let Some(gex) = gene_expression {
            ensure!(
                gex.chemistry != Some(ChemistryParam::Custom) || args.is_pd,
                "TXRNGR10023: Unknown chemistry {} in [{GENE_EXPRESSION}] section. {ERROR_CODE_INFO}",
                ChemistryName::Custom
            );

            let transcriptome = gex
                .user_provided_reference_path()
                .map(|ref_path| {
                    check_gex_reference(
                        &SectionCtx {
                            section: "gene-expression",
                            field: "reference",
                        },
                        ref_path,
                        &hostname,
                    )
                })
                .transpose()?;

            // Checksum a local reference here. A remote one is checksummed by
            // PARSE_MULTI_CONFIG once it is localized.
            if let Some(local) = gex
                .user_provided_reference_path()
                .and_then(UniversalPath::local_path)
            {
                ReferenceInfo::from_reference_path(local)?.validate()?;
            }
            let ref_info = gex
                .user_provided_reference_path()
                .map(ReferenceGenomes::from_reference_path)
                .transpose()?;

            let probe_set_csv = match gex.probe_set() {
                [] => None,
                [probe_set] => Some(probe_set.clone()),
                probe_sets => {
                    // Ensure that the input probe CSVs themselves are valid before
                    // merging them.
                    for probe_set in probe_sets {
                        validate_target_panel(
                            &rover,
                            transcriptome.as_ref(),
                            ref_info.as_ref(),
                            probe_set,
                            false, // allow merging very small probe sets
                        )
                        .with_context(|| probe_set.to_string())?;
                    }

                    let probe_set_csv: PathBuf = rover.make_path("probe_set.csv");
                    merge_probe_set_csvs(
                        probe_sets,
                        BufWriter::new(File::create(&probe_set_csv)?),
                        transcriptome.as_ref().zip(ref_info.as_ref()),
                    )?;
                    Some(TargetSetPath::from(probe_set_csv))
                }
            };

            let target_genes = probe_set_csv
                .as_ref()
                .map(|probe_set_csv| {
                    validate_target_panel(
                        &rover,
                        transcriptome.as_ref(),
                        ref_info.as_ref(),
                        probe_set_csv,
                        true,
                    )
                })
                .transpose()?;
            (transcriptome, target_genes)
        } else {
            (None, None)
        };

        let aligner = gene_expression.and_then(|gex| gex.aligner.as_ref());
        ensure!(
            args.is_pd || aligner != Some(&AlignerParam::Minimap2),
            "TXRNGR10024: minimap2 is an unsupported aligner. {ERROR_CODE_INFO}"
        );

        let (feature_reference, _tenx_cmos) =
            build_feature_reference_with_cmos(&cfg, args.is_pd, &hostname)?;

        if let (Some(transcriptome), Some(feature_reference)) = (&transcriptome, &feature_reference)
        {
            check_crispr_target_genes(transcriptome, feature_reference, target_genes.as_ref())?;
        }

        if let Some(ref vdj) = cfg.vdj {
            if let Some(ref reference_path) = vdj.reference_path {
                let vdj_ref = check_vdj_reference(
                    &SectionCtx {
                        section: "vdj",
                        field: "reference",
                    },
                    reference_path,
                    &rover.make_path::<PathBuf>("vdj_reference"),
                    &hostname,
                )?;
                if let Some(ref primers) = vdj.inner_enrichment_primers {
                    check_vdj_inner_enrichment_primers(
                        Some(reference_path),
                        Some(&vdj_ref),
                        primers,
                    )?;
                } else {
                    check_vdj_known_enrichment_primers(reference_path, &vdj_ref)?;
                }
            }
            // denovo mode
            if let Some(ref primers) = vdj.inner_enrichment_primers {
                check_vdj_inner_enrichment_primers(None, None, primers)?;
            }
            if vdj.denovo == Some(true) {
                ensure!(
                    cfg.samples.is_none() || args.is_pd,
                    "TXRNGR10025: Multiplexing with denovo mode is unsupported. {ERROR_CODE_INFO}",
                );
            }
        }

        check_libraries(&cfg, feature_reference.clone(), args.is_pd, &hostname)?;
        let custom_chemistry_defs = args
            .params
            .as_ref()
            .map(MultiParams::to_custom_chemistry_defs)
            .transpose()?
            .unwrap_or_default();
        check_samples(&cfg, feature_reference.clone(), &custom_chemistry_defs)?;

        Ok(MultiPreflightOutputs {})
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use glob::glob;
    use insta::{assert_debug_snapshot, assert_snapshot};
    use itertools::Itertools;
    use multi::check_feature_reference;
    use std::path::Path;
    use test_refdata::refdata_available;

    fn test_run_stage_is_pd(
        csv_file: impl AsRef<Path>,
        is_pd: bool,
    ) -> Result<MultiPreflightOutputs> {
        MultiPreflight.test_run_tmpdir(MultiPreflightInputs {
            config: FileOrBytes {
                bytes: None,
                file: Some(csv_file.as_ref().into()),
            },
            params: None,
            is_pd,
        })
    }

    fn test_run_stage(csv_file: impl AsRef<Path>) -> Result<MultiPreflightOutputs> {
        test_run_stage_is_pd(csv_file, false)
    }

    #[test]
    fn test_gex_missing_gex_section() {
        let outs = test_run_stage("test/multi/invalid_csvs/gex_missing_gex_section.csv");
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn test_gex_multi_dup1() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/gex_multi_dup1.csv");
        assert_debug_snapshot!(&outs);
    }

    #[test]
    fn test_gex_multi_dup2() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/gex_multi_dup2.csv");
        assert_snapshot!(&outs.unwrap_err());
    }

    #[test]
    fn test_invalid_feature_references() -> Result<()> {
        const HEADER: &str = "id,name,read,pattern,sequence,feature_type";
        const ROW: &str = "CD3,CD3_TotalB,R2,5PNNNNNNNNNN(BC)NNNNNNNNN,AACAAGACCCTTGAG";

        // Invalid feature references that are not checked in as files. Each is written to a
        // temporary file so the whole path through check_feature_reference is exercised.
        let inline_csvs: Vec<(&str, Vec<u8>)> = vec![
            (
                "bad_utf8",
                b"id,name,read,pattern,sequence,feature_type\n\
                  CD3,C\xff3_TotalB,R2,5PNNNNNNNNNN(BC)NNNNNNNNN,AACAAGACCCTTGAG,CRISPR Guide Capture\n"
                    .to_vec(),
            ),
            (
                "comment_line",
                format!("{HEADER}\n# a comment line\n{ROW},CRISPR Guide Capture\n").into_bytes(),
            ),
            (
                "crispr_non_targeting_spelling",
                "id,name,read,pattern,sequence,feature_type,target_gene_id,target_gene_name\n\
                 NT_01,NT_01,R2,(BC)GTTTAAGAGCTAAGCTGGAA,GGCGAGTTCGACCCTAAAAG,CRISPR Guide Capture,Non-targeting,Non-Targeting\n"
                    .into(),
            ),
            (
                "duplicate_header",
                format!("{HEADER},name\n{ROW},CRISPR Guide Capture,other\n").into_bytes(),
            ),
            ("empty_file", Vec::new()),
            (
                "isotype_control_bad",
                format!("{HEADER},isotype_control\n{ROW},Antibody Capture,maybe\n").into_bytes(),
            ),
            (
                "missing_fields_row",
                format!("{HEADER}\nCD3,CD3_TotalB,R2,5PNNNNNNNNNN(BC)NNNNNNNNN\n").into_bytes(),
            ),
            (
                "non_ascii_name",
                format!("{HEADER}\nCD3,C\u{f1}3_TotalB,R2,5PNNNNNNNNNN(BC)NNNNNNNNN,AACAAGACCCTTGAG, CRISPR Guide Capture\n")
                    .into_bytes(),
            ),
            (
                "ragged_row",
                format!("{HEADER}\n{ROW},CRISPR Guide Capture,extra\n").into_bytes(),
            ),
            (
                "reserved_column",
                format!("{HEADER},genome\n{ROW},CRISPR Guide Capture,GRCh38\n").into_bytes(),
            ),
            (
                "tab_in_name",
                format!("{HEADER}\nCD3,CD3\tTotalB,R2,5PNNNNNNNNNN(BC)NNNNNNNNN,AACAAGACCCTTGAG,CRISPR Guide Capture\n")
                    .into_bytes(),
            ),
        ];

        let dir = tempfile::tempdir()?;
        let mut feat_csvs: Vec<(String, PathBuf)> = glob("test/feature/invalid_csvs/*.csv")?
            .map(|path| path.map(|p| (p.display().to_string(), p)))
            .try_collect()?;
        for (name, contents) in inline_csvs {
            let path = dir.path().join(format!("{name}.csv"));
            std::fs::write(&path, contents)?;
            feat_csvs.push((format!("inline/{name}.csv"), path));
        }
        feat_csvs.sort();

        let outs: Vec<_> = feat_csvs
            .iter()
            .map(|(name, feat_csv)| {
                (
                    name,
                    check_feature_reference(
                        &"feature reference",
                        &feat_csv.as_path().into(),
                        "Fake Host",
                        None,
                    )
                    .expect_err(&format!(
                        "Expected error on invalid feature reference csv {name}"
                    ))
                    .to_string(),
                )
            })
            .collect();
        assert_debug_snapshot!(outs);
        Ok(())
    }

    #[test]
    fn test_gex_multi_no_feature() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/gex_multi_no_feature.csv");
        assert_debug_snapshot!(&outs);
    }

    #[test]
    fn test_gex_multi_only() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/gex_multi_only.csv");
        assert_snapshot!(&outs.unwrap_err());
    }

    #[test]
    fn test_gex_multi_unsupp() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/gex_multi_unsupp.csv");
        assert_snapshot!(&outs.unwrap_err());
    }

    #[test]
    fn test_invalid_antigen_specificity_section() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/beamab_vdj_gex_invalid_antigen_spec1.csv");
        assert_snapshot!(&outs.unwrap_err());
    }

    #[test]
    fn test_invalid_antigen_specificity_section_allele_not_found() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/beamt_vdj_gex_invalid_antigen_spec1.csv");
        assert_snapshot!(&outs.unwrap_err());
    }

    #[test]
    fn test_invalid_beamab_with_allele() {
        let outs = test_run_stage("test/multi/beamab_vdj_gex_with_allele.csv");
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn test_invalid_beamab_config_w_allele_featureref_no_allele() {
        let outs = test_run_stage("test/multi/beamab_config_w_allele_featureref_no_allele.csv");
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn beamab_config_no_allele_featureref_w_allele() {
        let outs = test_run_stage("test/multi/beamab_config_no_allele_featureref_w_allele.csv");
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn beamt_config_no_allele_featureref_w_allele() {
        let outs = test_run_stage("test/multi/beamt_config_no_allele_featureref_w_allele.csv");
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn beamt_config_no_allele_featureref_no_allele() {
        let outs = test_run_stage("test/multi/beamt_config_no_allele_featureref_no_allele.csv");
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn beamt_config_incompatible_allele() {
        let outs = test_run_stage("test/multi/beamt_config_incompatible_allele.csv");
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn test_invalid_feature_functional_map_section() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/beamab_vdj_gex_invalid_functional_map.csv");
        assert_snapshot!(&outs.unwrap_err());
    }

    #[test]
    fn test_mfrp_ab_multi() {
        if !refdata_available() {
            return;
        }
        assert!(test_run_stage_is_pd("test/multi/mfrp_ab_multi.csv", true).is_ok());
        let outs = test_run_stage("test/multi/mfrp_ab_multi.csv");
        assert_debug_snapshot!(&outs);
    }

    #[test]
    fn test_mfrp_ab_multi_invalid_probe_barcode() {
        if !refdata_available() {
            return;
        }
        let outs =
            test_run_stage("test/multi/invalid_csvs/mfrp_ab_multi_invalid_probe_barcode.csv");
        assert_debug_snapshot!(&outs);
    }

    #[test]
    fn test_mfrp_ab_multi_unknown_probe_barcode() {
        if !refdata_available() {
            return;
        }
        let outs =
            test_run_stage("test/multi/invalid_csvs/mfrp_ab_multi_unknown_probe_barcode.csv");
        assert_debug_snapshot!(&outs);
    }

    #[test]
    fn test_mfrp_ab_multi_without_ab_library() {
        if !refdata_available() {
            return;
        }
        let outs = test_run_stage("test/multi/mfrp_ab_multi_without_ab_library.csv");
        assert_debug_snapshot!(&outs);
    }

    #[test]
    fn test_overhang_multiplexing() {
        if !refdata_available() {
            return;
        }

        let outs = test_run_stage("test/multi/invalid_csvs/invalid_overhang_ids.csv");
        assert_debug_snapshot!(&outs.unwrap_err().to_string());
    }
}
