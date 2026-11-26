//! Martian stage COMPUTE_INGEST_GUARDS.
//!
//! Select the ingestion sub-pipeline and reject a selection that cannot run.

use anyhow::{Result, bail};
use cr_types::{ChemistryDefs, LibraryType, MetricsFile, TargetSetPath};
use martian::{MartianMain, MartianRover};
use martian_derive::{MartianStruct, make_mro};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// The Martian stage inputs.
#[derive(Clone, Deserialize, MartianStruct)]
pub struct ComputeIngestGuardsStageInputs {
    pub align_first: Option<bool>,
    pub chemistry_defs: ChemistryDefs,
    pub target_set: Option<TargetSetPath>,
    pub no_bam: bool,
    pub reference_path: Option<PathBuf>,
}

/// The Martian stage outputs.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct ComputeIngestGuardsStageOutputs {
    pub disable_sort_first: bool,
    pub disable_align_first: bool,
    pub summary: MetricsFile,
}

/// Return the align-first requirement this run does not meet, if any.
///
/// Align-first resolves every Gene Expression read through probe alignment and
/// has no transcriptome-alignment path, so it processes a probe (Flex) run and
/// nothing else: a Gene Expression library, an RTL chemistry, and a probe set.
/// A chemistry whose RTL status is unknown -- a custom chemistry -- is not
/// assumed to be RTL.
///
/// This is the single statement of what align-first can process. Selecting the
/// path by default and validating an explicit request are the same question,
/// so both ask it here.
fn unmet_align_first_requirement(
    chemistry_defs: &ChemistryDefs,
    target_set: Option<&TargetSetPath>,
) -> Option<String> {
    let Some(chemistry_def) = chemistry_defs.get(&LibraryType::Gex) else {
        return Some("this run configures no Gene Expression library".to_string());
    };
    if target_set.is_none() {
        return Some("this run supplies no probe set".to_string());
    }
    if chemistry_def.is_rtl() != Some(true) {
        return Some(format!(
            "the Gene Expression chemistry {} is not RTL",
            chemistry_def.name
        ));
    }
    None
}

/// Return true when a gapfill probe set, create-bam, and a reference transcriptome all coincide.
///
/// A gapfill probe set has one or more paired or unpaired gap-align probes.
fn gapfill_bam_transcriptome_default_is_sort_first(
    target_set: Option<&TargetSetPath>,
    no_bam: bool,
    reference_path: Option<&Path>,
) -> Result<bool> {
    if no_bam || reference_path.is_none() {
        return Ok(false);
    }
    let Some(target_set) = target_set else {
        return Ok(false);
    };
    target_set.has_gap_align_probes()
}

/// Resolve the three-state align_first request into the path this run takes.
///
/// Null selects align-first for the runs it can process and sort-first for the
/// rest, except that a gapfill probe set combined with `create-bam=true` and a
/// reference transcriptome also defaults to sort-first. False selects
/// sort-first. True asserts that align-first can process this run, and is
/// refused when it cannot -- a request that cannot be honored is an error
/// rather than a silent downgrade to the other path.
fn resolve_align_first(
    align_first: Option<bool>,
    chemistry_defs: &ChemistryDefs,
    target_set: Option<&TargetSetPath>,
    no_bam: bool,
    reference_path: Option<&Path>,
) -> Result<bool> {
    let unmet = || unmet_align_first_requirement(chemistry_defs, target_set);
    match align_first {
        Some(false) => Ok(false),
        None => {
            if unmet().is_some() {
                return Ok(false);
            }
            if gapfill_bam_transcriptome_default_is_sort_first(target_set, no_bam, reference_path)?
            {
                return Ok(false);
            }
            Ok(true)
        }
        Some(true) => match unmet() {
            Some(reason) => bail!("align_first was requested, but {reason}"),
            None => Ok(true),
        },
    }
}

/// Martian stage COMPUTE_INGEST_GUARDS.
///
/// `_SLFE_MATRIX_COMPUTER` instantiates two ingestion sub-pipelines with the
/// same signature -- `_READ_ALIGNER` (sort-first) and
/// `_ALIGN_FIRST_READ_ALIGNER` -- and runs exactly one. Martian does not allow
/// inline negation in a `disabled=` expression, so this stage emits both
/// complementary guards for the two call sites.
pub struct ComputeIngestGuards;

#[make_mro(volatile = strict)]
impl MartianMain for ComputeIngestGuards {
    type StageInputs = ComputeIngestGuardsStageInputs;
    type StageOutputs = ComputeIngestGuardsStageOutputs;

    /// Run the Martian stage COMPUTE_INGEST_GUARDS.
    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let align_first = resolve_align_first(
            args.align_first,
            &args.chemistry_defs,
            args.target_set.as_ref(),
            args.no_bam,
            args.reference_path.as_deref(),
        )?;
        let summary: MetricsFile = rover.make_path("summary");
        summary.write(&serde_json::json!({ "align_first": align_first }))?;
        Ok(Self::StageOutputs {
            summary,
            // sort-first runs when NOT align_first; align-first runs when align_first.
            disable_sort_first: align_first,
            disable_align_first: !align_first,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cr_types::{ChemistryDef, ChemistryName};

    fn defs(name: ChemistryName) -> ChemistryDefs {
        [(LibraryType::Gex, ChemistryDef::named(name))]
            .into_iter()
            .collect()
    }

    /// A probe-set path that is never read by these tests.
    fn target_set() -> TargetSetPath {
        TargetSetPath::from("probe_set.csv")
    }

    /// Build an RTL-only probe-set CSV in a temp dir and return both handles.
    ///
    /// The CSV lives for the lifetime of the returned temp directory.
    fn rtl_only_probe_set() -> (tempfile::TempDir, TargetSetPath) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("probes.csv");
        std::fs::write(
            &path,
            "#probe_set_file_format=3.0\n#panel_name=rtl\n\
             #reference_genome=GRCh38\n#reference_version=2024-A\n\
             gene_id,probe_seq,probe_id,included,region\n\
             G1,ACGTACGT,G1|p1,TRUE,\n",
        )
        .unwrap();
        (dir, TargetSetPath::from(path))
    }

    /// Build a gapfill probe-set CSV in a temp dir and return both handles.
    ///
    /// The CSV contains one paired gap-align probe alongside one RTL probe
    /// and lives for the lifetime of the returned temp directory.
    fn gapfill_probe_set() -> (tempfile::TempDir, TargetSetPath) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("probes.csv");
        std::fs::write(
            &path,
            "#probe_set_file_format=3.0\n#panel_name=gapfill\n\
             #reference_genome=GRCh38\n#reference_version=2024-A\n\
             gene_id,probe_seq,probe_id,included,region\n\
             G1,ACGTACGT,G1|p1,TRUE,\n\
             G2,ACGT-ACGT-ACGT,G2|p2,TRUE,\n",
        )
        .unwrap();
        (dir, TargetSetPath::from(path))
    }

    fn reference() -> &'static Path {
        Path::new("/does/not/need/to/exist")
    }

    #[test]
    fn test_rtl_chemistry_with_probe_set_is_supported() {
        assert_eq!(
            unmet_align_first_requirement(&defs(ChemistryName::MFRP_RNA), Some(&target_set())),
            None
        );
    }

    #[test]
    fn test_rtl_chemistry_without_probe_set_is_unsupported() {
        assert!(unmet_align_first_requirement(&defs(ChemistryName::MFRP_RNA), None).is_some());
    }

    #[test]
    fn test_non_rtl_chemistry_with_probe_set_is_unsupported() {
        assert!(
            unmet_align_first_requirement(
                &defs(ChemistryName::FivePrimeR2OCMV3),
                Some(&target_set())
            )
            .is_some()
        );
    }

    #[test]
    fn test_unknown_rtl_status_is_unsupported() {
        let mut chemistry_def = ChemistryDef::named(ChemistryName::MFRP_RNA);
        chemistry_def.name = ChemistryName::Custom;
        assert_eq!(chemistry_def.is_rtl(), None);
        let chemistry_defs = [(LibraryType::Gex, chemistry_def)].into_iter().collect();
        assert!(unmet_align_first_requirement(&chemistry_defs, Some(&target_set())).is_some());
    }

    #[test]
    fn test_no_gene_expression_library_is_unsupported() {
        assert!(unmet_align_first_requirement(&ChemistryDefs::default(), None).is_some());
    }

    /// A feature-barcode-only run has no GEX chemistry; its probe set never reaches the resolver.
    #[test]
    fn test_feature_barcode_only_run_is_unsupported() {
        let chemistry_defs = [(
            LibraryType::Antibody,
            ChemistryDef::named(ChemistryName::ThreePrimeV3PolyA),
        )]
        .into_iter()
        .collect();
        assert!(unmet_align_first_requirement(&chemistry_defs, None).is_some());
        assert!(!resolve_align_first(None, &chemistry_defs, None, true, None).unwrap());
    }

    #[test]
    fn test_null_selects_align_first_for_a_supported_run() {
        let (_dir, probe_set) = rtl_only_probe_set();
        assert!(
            resolve_align_first(
                None,
                &defs(ChemistryName::MFRP_RNA),
                Some(&probe_set),
                true,
                None,
            )
            .unwrap()
        );
    }

    #[test]
    fn test_null_selects_sort_first_for_an_unsupported_run() {
        assert!(
            !resolve_align_first(
                None,
                &defs(ChemistryName::FivePrimeR2OCMV3),
                Some(&target_set()),
                true,
                None,
            )
            .unwrap()
        );
    }

    #[test]
    fn test_false_selects_sort_first_whether_or_not_the_run_is_supported() {
        for name in [ChemistryName::MFRP_RNA, ChemistryName::FivePrimeR2OCMV3] {
            assert!(
                !resolve_align_first(Some(false), &defs(name), Some(&target_set()), true, None,)
                    .unwrap(),
                "align-first was selected for {name} despite align_first = false"
            );
        }
    }

    #[test]
    fn test_true_selects_align_first_for_a_supported_run() {
        assert!(
            resolve_align_first(
                Some(true),
                &defs(ChemistryName::MFRP_RNA),
                Some(&target_set()),
                true,
                None,
            )
            .unwrap()
        );
    }

    #[test]
    fn test_true_is_refused_for_an_unsupported_run() {
        let err = resolve_align_first(
            Some(true),
            &defs(ChemistryName::FivePrimeR2OCMV3),
            Some(&target_set()),
            true,
            None,
        )
        .unwrap_err()
        .to_string();
        assert!(
            err.contains("align_first was requested, but") && err.contains("is not RTL"),
            "unexpected error: {err}"
        );
    }

    /// Default picks sort-first on a gapfill probe set with create-bam and a reference.
    #[test]
    fn test_null_selects_sort_first_for_gapfill_bam_and_reference() {
        let (_dir, probe_set) = gapfill_probe_set();
        let reference = reference();
        assert!(
            !resolve_align_first(
                None,
                &defs(ChemistryName::MFRP_RNA),
                Some(&probe_set),
                false,
                Some(reference),
            )
            .unwrap()
        );
    }

    /// Explicit align_first=true wins even on an otherwise-sort-first gapfill run.
    #[test]
    fn test_true_keeps_align_first_for_gapfill_bam_and_reference() {
        let (_dir, probe_set) = gapfill_probe_set();
        let reference = reference();
        assert!(
            resolve_align_first(
                Some(true),
                &defs(ChemistryName::MFRP_RNA),
                Some(&probe_set),
                false,
                Some(reference),
            )
            .unwrap()
        );
    }

    /// Default stays align-first on a gapfill run without create-bam.
    #[test]
    fn test_null_selects_align_first_for_gapfill_without_bam() {
        let (_dir, probe_set) = gapfill_probe_set();
        let reference = reference();
        assert!(
            resolve_align_first(
                None,
                &defs(ChemistryName::MFRP_RNA),
                Some(&probe_set),
                true,
                Some(reference),
            )
            .unwrap()
        );
    }

    /// Default stays align-first on a gapfill run without a reference transcriptome.
    #[test]
    fn test_null_selects_align_first_for_gapfill_without_reference() {
        let (_dir, probe_set) = gapfill_probe_set();
        assert!(
            resolve_align_first(
                None,
                &defs(ChemistryName::MFRP_RNA),
                Some(&probe_set),
                false,
                None,
            )
            .unwrap()
        );
    }

    /// Default stays align-first on an RTL-only probe set even with create-bam and a reference.
    #[test]
    fn test_null_selects_align_first_for_rtl_only_bam_and_reference() {
        let (_dir, probe_set) = rtl_only_probe_set();
        let reference = reference();
        assert!(
            resolve_align_first(
                None,
                &defs(ChemistryName::MFRP_RNA),
                Some(&probe_set),
                false,
                Some(reference),
            )
            .unwrap()
        );
    }
}
