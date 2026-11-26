//! Helpers for producting adapter trimmers.

use crate::LibraryType;
use crate::chemistry::{ChemistryDef, ChemistryName};
use crate::rna_read::AdapterTrimmingParameters;
use crate::types::{AlignerParam, FeatureBarcodeType};
use anyhow::{Result, bail};
use fastq_set::{AdapterLayout, DEFAULT_MAX_R2_LENGTH, ReadSplittingStrategy, TrimmerConfig};

/// R2 length cap applied when aligning with STAR.
const STAR_MAX_R2_LENGTH: usize = 90;

/// This cannot be derived from the static `barcode`/`umi` offset/length
/// fields in `chemistry_defs.json`: the real construct has variable-length UMI
/// (9-11bp, a 15/16bp bc1, 14/15bp bc2).
const VISIUM_HD_R1_LEN: usize = 43;

/// Return a trimmer for the provided chemistry, library type, layout and params.
/// Return None if we can't uniquely determine one.
/// Return Err if we can't get necessary parameters from the chemistry.
pub fn trimmer_for_chemistry(
    chem: &ChemistryDef,
    library_type: LibraryType,
    layout: AdapterLayout,
    params: &AdapterTrimmingParameters,
) -> Result<Option<TrimmerConfig>> {
    if chem.name.is_spatial() && chem.name.is_rtl() == Some(true) {
        Ok(Some(require_valid_trimmer(
            TrimmerConfig {
                layout,
                splitting_strategy: ReadSplittingStrategy::FixedOffset {
                    offset: VISIUM_HD_R1_LEN,
                },
                allow_truncated_constructs: false,
                is_directional: params.is_directional,
                max_r2_length: max_r2_length_for_aligner(params.aligner),
            },
            chem.name,
            library_type,
        )?))
    } else if chem.name.is_spatial() {
        Ok(Some(require_valid_trimmer(
            TrimmerConfig {
                layout,
                splitting_strategy: ReadSplittingStrategy::FixedOffset {
                    offset: VISIUM_HD_R1_LEN,
                },
                allow_truncated_constructs: true,
                is_directional: params.is_directional,
                max_r2_length: max_r2_length_for_aligner(params.aligner),
            },
            chem.name,
            library_type,
        )?))
    } else if library_type.is_gex() && (chem.name.is_sc_3p_v3() || chem.name.is_sc_3p_v4()) {
        let Some(bc_umi_r1_offset) = chem.bc_umi_offset_into_r1() else {
            bail!("bc + umi not defined on R1 for {}", chem.name);
        };
        assert!(
            layout == layouts::UNIVERSAL_GEX,
            "empirically determined adapter layout {} is incompatible with detected 3' GEX chemistry",
            layouts::describe(&layout),
        );
        Ok(Some(require_valid_trimmer(
            TrimmerConfig {
                layout: layouts::UNIVERSAL_GEX,
                splitting_strategy: ReadSplittingStrategy::FixedOffset {
                    offset: bc_umi_r1_offset,
                },
                allow_truncated_constructs: library_type.is_gex(),
                is_directional: params.is_directional,
                max_r2_length: max_r2_length_for_aligner(params.aligner),
            },
            chem.name,
            library_type,
        )?))
    } else if chem.name.is_sc_5p_v3() {
        let Some(bc_umi_r1_offset) = chem.bc_umi_offset_into_r1() else {
            bail!("bc + umi not defined on R1 for {}", chem.name);
        };
        let splitting_strategy = if library_type.is_gex() {
            ReadSplittingStrategy::FixedOffset {
                offset: bc_umi_r1_offset,
            }
        } else {
            ReadSplittingStrategy::AdapterLocated {}
        };
        Ok(Some(require_valid_trimmer(
            TrimmerConfig {
                layout,
                splitting_strategy,
                allow_truncated_constructs: library_type.is_gex(),
                is_directional: params.is_directional,
                max_r2_length: max_r2_length_for_aligner(params.aligner),
            },
            chem.name,
            library_type,
        )?))
    } else if chem.name.is_rtl() == Some(true) {
        Ok(Some(require_valid_trimmer(
            TrimmerConfig {
                layout,
                splitting_strategy: ReadSplittingStrategy::AdapterLocated {},
                allow_truncated_constructs: false,
                is_directional: params.is_directional,
                max_r2_length: max_r2_length_for_aligner(params.aligner),
            },
            chem.name,
            library_type,
        )?))
    } else {
        Ok(None)
    }
}

/// Return a trimmer for a custom chemistry, library type, layout and params.
pub fn trimmer_for_custom_chemistry(
    chem: &ChemistryDef,
    library_type: LibraryType,
    layout: AdapterLayout,
    params: &AdapterTrimmingParameters,
    is_spatial: bool,
) -> Result<TrimmerConfig> {
    let allow_truncated_constructs = layout == layouts::UNIVERSAL_GEX;
    let splitting_strategy = if is_spatial {
        // Spatial long-read: always a fixed-offset split at the empirically
        // established Visium HD R1 length.
        ReadSplittingStrategy::FixedOffset {
            offset: VISIUM_HD_R1_LEN,
        }
    } else if layout.target_prefix.is_some() {
        ReadSplittingStrategy::AdapterLocated {}
    } else {
        // Universal GEX (the only layout with no target_prefix, aside from
        // FLEX_SPATIAL_GEX which is only reachable via is_spatial above).
        let Some(bc_umi_r1_offset) = chem.bc_umi_offset_into_r1() else {
            bail!("bc + umi not defined on R1 for {}", chem.name);
        };
        ReadSplittingStrategy::FixedOffset {
            offset: bc_umi_r1_offset,
        }
    };
    require_valid_trimmer(
        TrimmerConfig {
            layout,
            splitting_strategy,
            allow_truncated_constructs,
            is_directional: params.is_directional,
            max_r2_length: max_r2_length_for_aligner(params.aligner),
        },
        chem.name,
        library_type,
    )
}

/// Verify that [`AdapterLayout::target_prefix`] must be `Some` when the
/// splitting strategy is [`ReadSplittingStrategy::AdapterLocated`].
fn require_valid_trimmer(
    trimmer: TrimmerConfig,
    chem_name: ChemistryName,
    library_type: LibraryType,
) -> Result<TrimmerConfig> {
    if matches!(
        trimmer.splitting_strategy,
        ReadSplittingStrategy::AdapterLocated {}
    ) && trimmer.layout.target_prefix.is_none()
    {
        bail!(
            "the detected chemistry: {chem_name} ({library_type}): requires splitting_strategy is AdapterLocated \
            but the selected adapter layout has no target_prefix ({}). This means the empirically-detected adapter layout is \
            incompatible with the chemistry selected.",
            layouts::describe(&trimmer.layout),
        );
    }
    Ok(trimmer)
}

/// Adapter layouts this `(chemistry, library_type)` pair may legitimately
/// produce.
///
/// `None` means this pair's layouts are not characterised -- either the
/// chemistry never undergoes empirical adapter detection, or its
/// relationship to the canonical layouts has not been established for this
/// library type.
///
/// This is purely structural: it says nothing about whether a
/// `(chemistry, library_type)` pair is on-market supported on any
/// particular platform (see [`crate::chemistry::sbx_support`] for SBX
/// policy).
///
/// Exhaustive over both `ChemistryName` and `LibraryType` with no wildcard
/// arm on either axis, so adding a new chemistry, or wiring up a new
/// library type for an existing chemistry, is a compile error until someone
/// decides what it does. The inner match destructures the real
/// `LibraryType` variants (`GeneExpression`, `FeatureBarcodes(_)`, `Vdj(_)`,
/// `Atac`) rather than the `Gex`/`Antibody`/`Crispr` associated consts,
/// since matching on a const pattern can't be checked for exhaustiveness.
pub fn layouts_for_chemistry(
    chemistry: ChemistryName,
    library_type: LibraryType,
) -> Option<&'static [AdapterLayout]> {
    #[allow(clippy::enum_glob_use)]
    use ChemistryName::*;
    match chemistry {
        SFRP => match library_type {
            LibraryType::GeneExpression => Some(&[layouts::FLEX_V1_GEX, layouts::FLEX_V2_GEX]),
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody) => {
                Some(&[layouts::FLEX_ANTIBODY])
            }
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Crispr) => Some(&[
                layouts::FLEX_HYBRID_CRISPR,
                layouts::FLEX_HYBRID_CRISPR_TRUNCATED_R2,
                layouts::FLEX_CRISPR,
                layouts::FLEX_CRISPR_TRUNCATED_R2,
            ]),
            _ => None,
        },
        MFRP_R1_48_uncollapsed => None,
        MFRP_RNA_R1 => match library_type {
            LibraryType::GeneExpression => Some(&[layouts::FLEX_V1_GEX]),
            _ => None,
        },
        MFRP_Ab_R1 => match library_type {
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody) => {
                Some(&[layouts::FLEX_ANTIBODY])
            }
            _ => None,
        },
        MFRP_CRISPR => match library_type {
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Crispr) => Some(&[
                layouts::FLEX_HYBRID_CRISPR,
                layouts::FLEX_HYBRID_CRISPR_TRUNCATED_R2,
            ]),
            _ => None,
        },
        // `Flex_v2_R1_71` is the chemistry for REFLEX, which needs adapter
        // sequences of its own before its layouts can be characterised.
        Flex_v2_R1_71 => None,
        Flex_v2_R1 => match library_type {
            LibraryType::GeneExpression => Some(&[layouts::FLEX_V2_GEX]),
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody) => {
                Some(&[layouts::FLEX_ANTIBODY])
            }
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Crispr) => {
                Some(&[layouts::FLEX_CRISPR, layouts::FLEX_CRISPR_TRUNCATED_R2])
            }
            _ => None,
        },
        Flex_v2_CRISPR_R2_1 => match library_type {
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Crispr) => Some(&[
                layouts::FLEX_HYBRID_CRISPR,
                layouts::FLEX_HYBRID_CRISPR_TRUNCATED_R2,
            ]),
            _ => None,
        },
        // Ignores the sample barcode, so it accepts both the standard and
        // hybrid CRISPR construct (and their truncated-R2 twins).
        Flex_v2_singleplex => match library_type {
            LibraryType::GeneExpression => Some(&[layouts::FLEX_V2_GEX]),
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody) => {
                Some(&[layouts::FLEX_ANTIBODY])
            }
            LibraryType::FeatureBarcodes(FeatureBarcodeType::Crispr) => Some(&[
                layouts::FLEX_CRISPR,
                layouts::FLEX_CRISPR_TRUNCATED_R2,
                layouts::FLEX_HYBRID_CRISPR,
                layouts::FLEX_HYBRID_CRISPR_TRUNCATED_R2,
            ]),
            _ => None,
        },
        SpatialHdV1Rtl | SpatialHdV1ElevenMm => match library_type {
            LibraryType::GeneExpression => Some(&[layouts::FLEX_SPATIAL_GEX]),
            _ => None,
        },

        Custom
        | CombinatorialMultiplexingV1
        | MFRP_RNA
        | MFRP_Ab
        | MFRP_47
        | MFRP_96_R1
        | MFRP_96_RNA_R2
        | MFRP_uncollapsed
        | MFRP_Ab_R2pos50
        | Flex_v2_96_R1
        | Flex_v2_96_RNA_R2
        | Flex_v2_RNA_R2
        | Flex_v2_Ab_R2_45
        | Flex_v2_Ab_R2_64
        | FeatureBarcodingOnly
        | VdjPE
        | VdjR2
        | VdjPEV3
        | VdjPEOCMV3
        | VdjR2V3
        | VdjR2OCMV3
        | VdjR1
        | FivePrimeR1
        | FivePrimeR2
        | FivePrimeR2OCM
        | FivePrimeHT
        | FivePrimePE
        | FivePrimeR1V3
        | FivePrimeR1OCMV3
        | FivePrimeR2V3
        | FivePrimeR2OCMV3
        | FivePrimePEV3
        | FivePrimePEOCMV3
        | ThreePrimeV1
        | ThreePrimeV2
        | ThreePrimeV3PolyA
        | ThreePrimeV3CS1
        | ThreePrimeV3PolyAOCM
        | ThreePrimeV3CS1OCM
        | ThreePrimeV3HTPolyA
        | ThreePrimeV3HTCS1
        | ThreePrimeV4PolyA
        | ThreePrimeV4CS1
        | ThreePrimeV4PolyAOCM
        | ThreePrimeV4CS1OCM
        | SpatialThreePrimeV1
        | SpatialThreePrimeV2
        | SpatialThreePrimeV3
        | SpatialThreePrimeV4
        | SpatialThreePrimeV5
        | SpatialHdV1ThreePrime
        | SpatialHdV1ThreePrimeElevenMm
        | ArcV1
        | AtacV1
        | SfrpNoTrimR2
        | MfrpR1NoTrimR2 => None,
    }
}

/// Verify that an empirically-detected adapter layout is one this
/// chemistry/library_type pair may legitimately produce.
///
/// Consults the full [`layouts_for_chemistry`] table, so it catches pairs
/// like `Flex-v2-R1` detected against a `FLEX_V1_GEX` layout, which share
/// the `AdapterLocated` splitting strategy and both have a `target_prefix`
/// but are not a real assay.
///
/// A `None` result from `layouts_for_chemistry` means the chemistry's
/// layouts are not characterised, and passes through by design.
pub fn validate_layout_for_chemistry(
    chem_name: ChemistryName,
    library_type: LibraryType,
    layout: &AdapterLayout,
) -> Result<()> {
    let Some(sanctioned) = layouts_for_chemistry(chem_name, library_type) else {
        return Ok(());
    };
    if !sanctioned.contains(layout) {
        bail!(
            "TXRNGR10135: the empirically-detected adapter layout ({}) for chemistry \
            {chem_name} ({library_type}) is not one of the layouts this chemistry may \
            legitimately produce ({}). This means the detected chemistry is \
            incompatible with the detected adapter layout.",
            layouts::describe(layout),
            layouts::describe_all(sanctioned),
        );
    }
    Ok(())
}

/// Return a trimmer for 5' libraries.
pub fn trimmer_5p(
    params: &AdapterTrimmingParameters,
    library_type: LibraryType,
) -> Option<TrimmerConfig> {
    let bc_umi_r1_offset = ChemistryName::FivePrimeR2V3
        .def()
        .bc_umi_offset_into_r1()
        .expect("bc + umi offset should be defined for 5' v3 chemistry");
    let (layout, allow_truncated_constructs, splitting_strategy) = match library_type {
        LibraryType::Gex => (
            layouts::UNIVERSAL_GEX,
            true,
            ReadSplittingStrategy::FixedOffset {
                offset: bc_umi_r1_offset,
            },
        ),
        LibraryType::Antibody => (
            layouts::FIVE_PRIME_ANTIBODY,
            false,
            ReadSplittingStrategy::AdapterLocated {},
        ),
        LibraryType::Crispr => (
            layouts::FIVE_PRIME_CRISPR_TRUNCATED_R2,
            false,
            ReadSplittingStrategy::AdapterLocated {},
        ),
        _ => {
            return None;
        }
    };
    Some(TrimmerConfig {
        layout,
        splitting_strategy,
        allow_truncated_constructs,
        is_directional: params.is_directional,
        max_r2_length: max_r2_length_for_aligner(params.aligner),
    })
}

/// Return compatible trimmer candidates for Visium libraries.
pub fn trimmer_spatial(
    params: &AdapterTrimmingParameters,
    library_type: LibraryType,
) -> Vec<TrimmerConfig> {
    if !library_type.is_gex() {
        return vec![];
    }
    let max_r2_length = max_r2_length_for_aligner(params.aligner);
    [
        (layouts::FLEX_SPATIAL_GEX, false),
        (layouts::UNIVERSAL_GEX, true),
    ]
    .into_iter()
    .map(|(layout, allow_truncated_constructs)| TrimmerConfig {
        layout,
        splitting_strategy: ReadSplittingStrategy::FixedOffset {
            offset: VISIUM_HD_R1_LEN,
        },
        allow_truncated_constructs,
        is_directional: params.is_directional,
        max_r2_length,
    })
    .collect()
}

/// Return compatible trimmers for flex libraries.
pub fn trimmer_flex(
    params: &AdapterTrimmingParameters,
    library_type: LibraryType,
) -> Vec<TrimmerConfig> {
    let layouts: &[AdapterLayout] = match library_type {
        LibraryType::Gex => &[layouts::FLEX_V2_GEX, layouts::FLEX_V1_GEX],
        LibraryType::Antibody => &[layouts::FLEX_ANTIBODY],
        LibraryType::Crispr => &[
            layouts::FLEX_CRISPR,
            layouts::FLEX_HYBRID_CRISPR,
            layouts::FLEX_CRISPR_TRUNCATED_R2,
            layouts::FLEX_HYBRID_CRISPR_TRUNCATED_R2,
        ],
        _ => return vec![],
    };
    let max_r2_length = max_r2_length_for_aligner(params.aligner);
    layouts
        .iter()
        .map(|layout| TrimmerConfig {
            layout: layout.clone(),
            splitting_strategy: ReadSplittingStrategy::AdapterLocated {},
            allow_truncated_constructs: false,
            is_directional: params.is_directional,
            max_r2_length,
        })
        .collect()
}

/// Returns the maximum R2 length to use for the given aligner.
fn max_r2_length_for_aligner(aligner: AlignerParam) -> usize {
    match aligner {
        AlignerParam::Star => STAR_MAX_R2_LENGTH,
        _ => DEFAULT_MAX_R2_LENGTH,
    }
}

/// Statically-defined adapter layouts.
pub mod layouts {

    use AdapterKind::{
        NexteraR2Bp12Rc, R1Bp12, R1Bp12Rc, RocheSmartRc, SmallRnaR2Rc, Spacer, SplintV1,
        TruncatedR2Rc, X12Capture,
    };
    use fastq_set::{AdapterKind, AdapterLayout};

    /// 3' and 5' gene expression libraries.
    pub const UNIVERSAL_GEX: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: None,
        target_prefix: None,
        terminal_3p: RocheSmartRc,
    };

    /// All 5' antibody libraries.
    pub const FIVE_PRIME_ANTIBODY: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: None,
        target_prefix: Some(Spacer),
        terminal_3p: NexteraR2Bp12Rc,
    };

    /// Deprecated 5' CRISPR libraries.
    pub const FIVE_PRIME_CRISPR_TRUNCATED_R2: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: None,
        target_prefix: Some(Spacer),
        terminal_3p: TruncatedR2Rc,
    };

    /// Flex v2 gene expression libraries.
    pub const FLEX_V2_GEX: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: Some(X12Capture),
        target_prefix: Some(Spacer),
        terminal_3p: SmallRnaR2Rc,
    };

    /// Flex v1 gene expression libraries.
    pub const FLEX_V1_GEX: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: Some(X12Capture),
        target_prefix: Some(SplintV1),
        terminal_3p: SmallRnaR2Rc,
    };

    /// Probe-based (RTL) Visium HD libraries.
    pub const FLEX_SPATIAL_GEX: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: None,
        target_prefix: None,
        terminal_3p: SmallRnaR2Rc,
    };

    /// All flex (v1 and v2) antibody libraries.
    pub const FLEX_ANTIBODY: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: Some(X12Capture),
        target_prefix: Some(Spacer),
        terminal_3p: NexteraR2Bp12Rc,
    };

    /// Standard flex v2 CRISPR libraries.
    pub const FLEX_CRISPR: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: Some(X12Capture),
        target_prefix: Some(Spacer),
        terminal_3p: R1Bp12Rc,
    };

    /// Hybrid flex v2 and Flex v1 CRISPR libraries.
    pub const FLEX_HYBRID_CRISPR: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: None,
        target_prefix: Some(X12Capture),
        terminal_3p: R1Bp12Rc,
    };

    /// Deprecated flex v2 CRISPR libraries.
    pub const FLEX_CRISPR_TRUNCATED_R2: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: Some(X12Capture),
        target_prefix: Some(Spacer),
        terminal_3p: TruncatedR2Rc,
    };

    /// Deprecated hybrid flex v2 and Flex v1 CRISPR libraries.
    pub const FLEX_HYBRID_CRISPR_TRUNCATED_R2: AdapterLayout = AdapterLayout {
        terminal_5p: R1Bp12,
        probe_prefix: None,
        target_prefix: Some(X12Capture),
        terminal_3p: TruncatedR2Rc,
    };

    /// Every named layout, paired with the identifier of its constant.
    const NAMED_LAYOUTS: &[(&str, &AdapterLayout)] = &[
        ("UNIVERSAL_GEX", &UNIVERSAL_GEX),
        ("FIVE_PRIME_ANTIBODY", &FIVE_PRIME_ANTIBODY),
        (
            "FIVE_PRIME_CRISPR_TRUNCATED_R2",
            &FIVE_PRIME_CRISPR_TRUNCATED_R2,
        ),
        ("FLEX_V2_GEX", &FLEX_V2_GEX),
        ("FLEX_V1_GEX", &FLEX_V1_GEX),
        ("FLEX_SPATIAL_GEX", &FLEX_SPATIAL_GEX),
        ("FLEX_ANTIBODY", &FLEX_ANTIBODY),
        ("FLEX_CRISPR", &FLEX_CRISPR),
        ("FLEX_HYBRID_CRISPR", &FLEX_HYBRID_CRISPR),
        ("FLEX_CRISPR_TRUNCATED_R2", &FLEX_CRISPR_TRUNCATED_R2),
        (
            "FLEX_HYBRID_CRISPR_TRUNCATED_R2",
            &FLEX_HYBRID_CRISPR_TRUNCATED_R2,
        ),
    ];

    /// Human-readable description of a layout for error messages: the name of the
    /// matching constant in this module (e.g. `FLEX_V2_GEX`), or the full
    /// `Debug` representation if the layout is not one of the named constants.
    pub fn describe(layout: &AdapterLayout) -> String {
        NAMED_LAYOUTS
            .iter()
            .find(|(_, named)| *named == layout)
            .map_or_else(|| format!("{layout:?}"), |(name, _)| (*name).to_string())
    }

    /// Like [`describe`], for a list of layouts: `[FLEX_V2_GEX, FLEX_V1_GEX]`.
    pub fn describe_all(layouts: &[AdapterLayout]) -> String {
        let names: Vec<String> = layouts.iter().map(describe).collect();
        format!("[{}]", names.join(", "))
    }

    #[cfg(test)]
    mod test {
        use super::*;

        #[test]
        fn test_short_3p_search() {
            assert!(!UNIVERSAL_GEX.terminal_3p_short_search());
            assert!(!FLEX_SPATIAL_GEX.terminal_3p_short_search());
            assert!(!FIVE_PRIME_ANTIBODY.terminal_3p_short_search());
            assert!(FIVE_PRIME_CRISPR_TRUNCATED_R2.terminal_3p_short_search());
            assert!(!FLEX_V2_GEX.terminal_3p_short_search());
            assert!(!FLEX_V1_GEX.terminal_3p_short_search());
            assert!(!FLEX_ANTIBODY.terminal_3p_short_search());
            assert!(FLEX_CRISPR_TRUNCATED_R2.terminal_3p_short_search());
            assert!(FLEX_HYBRID_CRISPR_TRUNCATED_R2.terminal_3p_short_search());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use strum::IntoEnumIterator;

    /// Every layout returned by [`layouts_for_chemistry`] must actually be
    /// producible for that `(chemistry, library_type)` pair: reachable via
    /// `trimmer_flex`/`trimmer_5p` (non-spatial) or `trimmer_spatial`
    /// (spatial) as a candidate for that library type, and accepted by
    /// `trimmer_for_chemistry` for that layout and library type.
    ///
    /// This is an oracle independent of the match in
    /// [`layouts_for_chemistry`], which is what makes it worth having: it
    /// catches a layout that's listed but never actually offered or
    /// accepted, rather than merely restating the match arms.
    #[test]
    fn test_characterised_pairs_are_reachable() {
        let params = AdapterTrimmingParameters {
            is_directional: true,
            aligner: AlignerParam::Star,
        };

        for chem_name in ChemistryName::iter() {
            for library_type in [LibraryType::Gex, LibraryType::Antibody, LibraryType::Crispr] {
                let Some(sanctioned) = layouts_for_chemistry(chem_name, library_type) else {
                    continue;
                };
                let def = ChemistryDef::named(chem_name);
                let candidates: Vec<AdapterLayout> = if chem_name.is_spatial() {
                    trimmer_spatial(&params, library_type)
                        .into_iter()
                        .map(|t| t.layout)
                        .collect()
                } else {
                    let mut v: Vec<AdapterLayout> = trimmer_flex(&params, library_type)
                        .into_iter()
                        .map(|t| t.layout)
                        .collect();
                    v.extend(trimmer_5p(&params, library_type).map(|t| t.layout));
                    v
                };
                for layout in sanctioned {
                    assert!(
                        candidates.contains(layout)
                            && trimmer_for_chemistry(&def, library_type, layout.clone(), &params)
                                .is_ok_and(|t| t.is_some()),
                        "{chem_name} / {library_type}: layout {} is not reachable by \
                        trimmer_for_chemistry",
                        layouts::describe(layout)
                    );
                }
            }
        }
    }

    #[test]
    fn test_rtl_chem_with_universal_trimmer_rejected() {
        let params = AdapterTrimmingParameters {
            is_directional: true,
            aligner: AlignerParam::Star,
        };
        let chem = ChemistryDef::named(ChemistryName::SFRP);
        assert!(
            trimmer_for_chemistry(&chem, LibraryType::Gex, layouts::UNIVERSAL_GEX, &params)
                .is_err()
        );
    }

    #[test]
    fn test_validate_layout_for_chemistry_rejects_wrong_flex_generation() {
        // A v2 chemistry detected against a v1 GEX layout is not a real
        // assay -- Flex_v2_R1/Gex only sanctions FLEX_V2_GEX, not
        // FLEX_V1_GEX, even though both layouts use `AdapterLocated`
        // splitting and both have a `target_prefix`.
        assert!(
            validate_layout_for_chemistry(
                ChemistryName::Flex_v2_R1,
                LibraryType::Gex,
                &layouts::FLEX_V1_GEX,
            )
            .is_err()
        );
    }

    #[test]
    fn test_validate_layout_for_chemistry_accepts_sanctioned_layout() {
        assert!(
            validate_layout_for_chemistry(
                ChemistryName::Flex_v2_R1,
                LibraryType::Gex,
                &layouts::FLEX_V2_GEX,
            )
            .is_ok()
        );
    }

    #[test]
    fn test_validate_layout_for_chemistry_flex_v2_singleplex_crispr_two_layouts() {
        // Flex_v2_singleplex ignores the sample barcode, so it accepts both
        // the standard and hybrid CRISPR construct (documented exception).
        assert!(
            validate_layout_for_chemistry(
                ChemistryName::Flex_v2_singleplex,
                LibraryType::Crispr,
                &layouts::FLEX_CRISPR,
            )
            .is_ok()
        );
        assert!(
            validate_layout_for_chemistry(
                ChemistryName::Flex_v2_singleplex,
                LibraryType::Crispr,
                &layouts::FLEX_HYBRID_CRISPR,
            )
            .is_ok()
        );
    }

    #[test]
    fn test_validate_layout_for_chemistry_custom_passes_through() {
        // `layouts_for_chemistry` returning `None` (in practice only
        // `Custom`) must pass through as `Ok(())`.
        assert!(
            validate_layout_for_chemistry(
                ChemistryName::Custom,
                LibraryType::Gex,
                &layouts::UNIVERSAL_GEX,
            )
            .is_ok()
        );
    }
}
