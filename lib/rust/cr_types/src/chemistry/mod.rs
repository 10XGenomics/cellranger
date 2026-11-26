//! Specification of analysis chemistries.

use crate::LibraryType;
use anyhow::{Result, bail, ensure};
use barcode::{
    BarcodeConstruct, BarcodeId, BcSegSeq, ReqStrand, Whitelist, WhitelistSource, WhitelistSpec,
};
use chemistry_defs::get_chemistry_def;
use fastq_set::{RpRange, WhichEnd, WhichRead};
use itertools::{Itertools, chain};
use martian::{AsMartianPrimaryType, MartianPrimaryType};
use martian_derive::{MartianStruct, MartianType};
use metric::{AsMetricPrefix, JsonReport, JsonReporter, TxHashMap, TxHashSet, join_metric_name};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::HashMap;
use std::fmt::{Display, Formatter};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::str::FromStr;
use strum::{Display, EnumIter, EnumString};

pub(crate) mod adapter;
pub(crate) mod chemistry_defs;
pub(crate) mod sbx_support;

/// "Auto" chemistries which are not fully specified and need to be further refined.
#[derive(
    Copy,
    Clone,
    Debug,
    Eq,
    Hash,
    PartialEq,
    Ord,
    PartialOrd,
    Display,
    EnumIter,
    EnumString,
    Serialize,
    Deserialize,
)]
#[expect(missing_docs)]
pub enum AutoChemistryName {
    #[serde(rename = "auto")]
    #[strum(serialize = "auto")]
    Count,
    #[serde(rename = "threeprime", alias = "SC3P_auto")]
    #[strum(to_string = "threeprime", serialize = "SC3P_auto")]
    ThreePrime,
    #[serde(rename = "fiveprime", alias = "SC5P_auto")]
    #[strum(to_string = "fiveprime", serialize = "SC5P_auto")]
    FivePrime,
    #[serde(rename = "SCVDJ_auto")]
    #[strum(serialize = "SCVDJ_auto")]
    Vdj,
}

const THREE_PRIME_AUTO_CHEMS: [ChemistryName; 9] = [
    ChemistryName::ThreePrimeV1,
    ChemistryName::ThreePrimeV2,
    ChemistryName::ThreePrimeV3PolyA,
    ChemistryName::ThreePrimeV3CS1,
    ChemistryName::ThreePrimeV3HTPolyA,
    ChemistryName::ThreePrimeV3HTCS1,
    ChemistryName::ThreePrimeV4PolyA,
    ChemistryName::ThreePrimeV4CS1,
    // ARC is not supported by count, but is included to improve debugging
    // of reagent mix-ups.
    ChemistryName::ArcV1,
];

const FIVE_PRIME_AUTO_CHEMS: [ChemistryName; 4] = [
    ChemistryName::FivePrimeR2,
    ChemistryName::FivePrimePE,
    ChemistryName::FivePrimeR2V3,
    ChemistryName::FivePrimePEV3,
];

const VDJ_AUTO_CHEMS: [ChemistryName; 5] = [
    ChemistryName::VdjPE,
    ChemistryName::VdjR2,
    ChemistryName::VdjPEV3,
    ChemistryName::VdjR2V3,
    ChemistryName::ThreePrimeV3PolyA,
];

impl AutoChemistryName {
    /// Return the allowed chemistries for this auto chemistry mode.
    /// Which RTL chemistries are allowed is determined somewhat dynamically,
    /// thus we require passing some configuration parameters.
    pub fn allowed_chemistries(
        &self,
        is_pd: bool,
        is_rtl_multiplexed: bool,
        using_rtl_uncollapsed_probe_barcodes: bool,
    ) -> TxHashSet<ChemistryName> {
        match self {
            Self::ThreePrime => THREE_PRIME_AUTO_CHEMS.iter().copied().collect(),
            Self::FivePrime => FIVE_PRIME_AUTO_CHEMS.iter().copied().collect(),
            Self::Vdj => {
                let flex_chems = [if is_rtl_multiplexed {
                    ChemistryName::Flex_v2_R1_71
                } else {
                    ChemistryName::Flex_v2_singleplex
                }];
                chain(VDJ_AUTO_CHEMS.iter().copied(), flex_chems).collect()
            }
            Self::Count => {
                let frp_chems = if is_rtl_multiplexed {
                    if is_pd {
                        // PD
                        if using_rtl_uncollapsed_probe_barcodes {
                            // Uncollapsed probe barcode chemistries
                            [
                                ChemistryName::MFRP_uncollapsed,
                                ChemistryName::MFRP_R1_48_uncollapsed,
                            ]
                            .as_slice()
                        } else {
                            // Collapsed probe barcode chemistries
                            [
                                ChemistryName::MFRP_RNA,
                                ChemistryName::MFRP_Ab,
                                ChemistryName::MFRP_47,
                                ChemistryName::MFRP_96_R1,
                                ChemistryName::MFRP_96_RNA_R2,
                                ChemistryName::MFRP_RNA_R1,
                                ChemistryName::MFRP_Ab_R1,
                                ChemistryName::MFRP_Ab_R2pos50,
                                ChemistryName::MFRP_CRISPR,
                                ChemistryName::Flex_v2_R1,
                                ChemistryName::Flex_v2_R1_71,
                                ChemistryName::Flex_v2_RNA_R2,
                                ChemistryName::Flex_v2_Ab_R2_45,
                                ChemistryName::Flex_v2_Ab_R2_64,
                                ChemistryName::Flex_v2_CRISPR_R2_1,
                            ]
                            .as_slice()
                        }
                    } else {
                        // CS
                        [
                            ChemistryName::MFRP_RNA,
                            ChemistryName::MFRP_Ab,
                            ChemistryName::MFRP_RNA_R1,
                            ChemistryName::MFRP_Ab_R1,
                            ChemistryName::MFRP_Ab_R2pos50,
                            ChemistryName::MFRP_CRISPR,
                            ChemistryName::Flex_v2_R1,
                            ChemistryName::Flex_v2_R1_71,
                            ChemistryName::Flex_v2_RNA_R2,
                            ChemistryName::Flex_v2_Ab_R2_45,
                            ChemistryName::Flex_v2_Ab_R2_64,
                            ChemistryName::Flex_v2_CRISPR_R2_1,
                        ]
                        .as_slice()
                    }
                } else {
                    // Without a [samples] section
                    [ChemistryName::SFRP, ChemistryName::Flex_v2_singleplex].as_slice()
                };
                chain!(&THREE_PRIME_AUTO_CHEMS, &FIVE_PRIME_AUTO_CHEMS, frp_chems)
                    .copied()
                    .collect()
            }
        }
    }
}

/// Chemistry names supported by Cellranger excluding auto chemistries
/// - PE stands for "Paired End"
#[derive(
    Copy,
    Clone,
    Debug,
    Eq,
    PartialEq,
    Hash,
    Ord,
    PartialOrd,
    Display,
    EnumIter,
    EnumString,
    Serialize,
    Deserialize,
    MartianType,
)]
#[expect(missing_docs, non_camel_case_types)]
pub enum ChemistryName {
    /// Custom chemistry
    #[serde(rename = "custom")]
    #[strum(serialize = "custom")]
    Custom,

    /// Combinatorial Multiplexing
    CombinatorialMultiplexingV1,

    /// Singleplex fixed RNA profiling
    SFRP,

    /// Multiplex fixed RNA profiling
    #[serde(rename = "MFRP-RNA")]
    #[strum(serialize = "MFRP-RNA")]
    MFRP_RNA,

    /// Multiplex fixed RNA profiling, antibody capture
    #[serde(rename = "MFRP-Ab")]
    #[strum(serialize = "MFRP-Ab")]
    MFRP_Ab,

    /// Multiplex fixed RNA profiling with 47 probe barcodes
    #[serde(rename = "MFRP-47")]
    #[strum(serialize = "MFRP-47")]
    MFRP_47,

    /// Flex 96-plex beta
    #[serde(rename = "MFRP-96-R1")]
    #[strum(serialize = "MFRP-96-R1")]
    MFRP_96_R1,

    /// Flex Gene Expression 96-plex beta
    #[serde(rename = "MFRP-96-RNA-R2")]
    #[strum(serialize = "MFRP-96-RNA-R2")]
    MFRP_96_RNA_R2,

    /// Multiplex fixed RNA profiling without collapsing base-balanced barcodes
    #[serde(rename = "MFRP-uncollapsed")]
    #[strum(serialize = "MFRP-uncollapsed")]
    MFRP_uncollapsed,

    /// Multiplex fixed RNA profiling (probeBC on R1)
    #[serde(rename = "MFRP-RNA-R1")]
    #[strum(serialize = "MFRP-RNA-R1")]
    MFRP_RNA_R1,

    /// Multiplex fixed RNA profiling, antibody capture (probeBC on R1)
    #[serde(rename = "MFRP-Ab-R1")]
    #[strum(serialize = "MFRP-Ab-R1")]
    MFRP_Ab_R1,

    /// Multiplex fixed RNA profiling (probeBC on R1) with 192 non-base-balanced probe barcodes
    #[serde(rename = "MFRP-R1-48-uncollapsed")]
    #[strum(serialize = "MFRP-R1-48-uncollapsed")]
    MFRP_R1_48_uncollapsed,

    /// Multiplex fixed RNA Profiling (probe barcode at R2:50)
    #[serde(rename = "MFRP-Ab-R2pos50")]
    #[strum(serialize = "MFRP-Ab-R2pos50")]
    MFRP_Ab_R2pos50,

    /// Multiplex fixed RNA Profiling (CRISPR)
    #[serde(rename = "MFRP-CRISPR")]
    #[strum(serialize = "MFRP-CRISPR")]
    MFRP_CRISPR,

    /// Flex v2 96-plex beta
    #[serde(rename = "Flex-v2-96-R1")]
    #[strum(serialize = "Flex-v2-96-R1")]
    Flex_v2_96_R1,

    /// Flex v2 Gene Expression 96-plex beta
    #[serde(rename = "Flex-v2-96-RNA-R2")]
    #[strum(serialize = "Flex-v2-96-RNA-R2")]
    Flex_v2_96_RNA_R2,

    /// GEM-X Flex v2
    #[serde(rename = "Flex-v2-R1")]
    #[strum(serialize = "Flex-v2-R1")]
    Flex_v2_R1,

    /// GEM-X Flex v2 (R1:71)
    #[serde(rename = "Flex-v2-R1:71")]
    #[strum(serialize = "Flex-v2-R1:71")]
    Flex_v2_R1_71,

    /// GEM-X Flex v2 Gene Expression
    #[serde(rename = "Flex-v2-RNA-R2")]
    #[strum(serialize = "Flex-v2-RNA-R2")]
    Flex_v2_RNA_R2,

    /// GEM-X Flex v2 Antibody (R2:45)
    #[serde(rename = "Flex-v2-Ab-R2:45")]
    #[strum(serialize = "Flex-v2-Ab-R2:45")]
    Flex_v2_Ab_R2_45,

    /// GEM-X Flex v2 Antibody (R2:64)
    #[serde(rename = "Flex-v2-Ab-R2:64")]
    #[strum(serialize = "Flex-v2-Ab-R2:64")]
    Flex_v2_Ab_R2_64,

    /// GEM-X Flex v2 CRISPR (R2:1)
    #[serde(rename = "Flex-v2-CRISPR-R2:1")]
    #[strum(serialize = "Flex-v2-CRISPR-R2:1")]
    Flex_v2_CRISPR_R2_1,

    /// GEM-X Flex v2 singleplex
    #[serde(rename = "Flex-v2-singleplex")]
    #[strum(serialize = "Flex-v2-singleplex")]
    Flex_v2_singleplex,

    #[serde(rename = "SC-FB")]
    #[strum(serialize = "SC-FB")]
    FeatureBarcodingOnly,

    #[serde(rename = "SCVDJ")]
    #[strum(serialize = "SCVDJ")]
    VdjPE,
    #[serde(rename = "SCVDJ-R2")]
    #[strum(serialize = "SCVDJ-R2")]
    VdjR2,
    #[serde(rename = "SCVDJ-v3")]
    #[strum(serialize = "SCVDJ-v3")]
    VdjPEV3,
    #[serde(rename = "SCVDJ-v3-OCM")]
    #[strum(serialize = "SCVDJ-v3-OCM")]
    VdjPEOCMV3,
    #[serde(rename = "SCVDJ-R2-v3")]
    #[strum(serialize = "SCVDJ-R2-v3")]
    VdjR2V3,
    #[serde(rename = "SCVDJ-R2-OCM-v3")]
    #[strum(serialize = "SCVDJ-R2-OCM-v3")]
    VdjR2OCMV3,
    #[serde(rename = "SCVDJ-R1")]
    #[strum(serialize = "SCVDJ-R1")]
    VdjR1, // Deprecated now, does not have a V2 version

    // N.B. OCM was only added for these for internal purposes and
    // so only ever added for R2, not R1-only or paired-end.
    #[serde(rename = "SC5P-R1")]
    #[strum(serialize = "SC5P-R1")]
    FivePrimeR1,
    #[serde(rename = "SC5P-R2")]
    #[strum(serialize = "SC5P-R2")]
    FivePrimeR2,
    #[serde(rename = "SC5P-R2-OCM")]
    #[strum(serialize = "SC5P-R2-OCM")]
    FivePrimeR2OCM,
    #[serde(rename = "SC5PHT")]
    #[strum(serialize = "SC5PHT")]
    FivePrimeHT,
    #[serde(rename = "SC5P-PE")]
    #[strum(serialize = "SC5P-PE")]
    FivePrimePE,

    #[serde(rename = "SC5P-R1-v3")]
    #[strum(serialize = "SC5P-R1-v3")]
    FivePrimeR1V3,
    #[serde(rename = "SC5P-R1-OCM-v3")]
    #[strum(serialize = "SC5P-R1-OCM-v3")]
    FivePrimeR1OCMV3,
    #[serde(rename = "SC5P-R2-v3")]
    #[strum(serialize = "SC5P-R2-v3")]
    FivePrimeR2V3,
    #[serde(rename = "SC5P-R2-OCM-v3")]
    #[strum(serialize = "SC5P-R2-OCM-v3")]
    FivePrimeR2OCMV3,
    #[serde(rename = "SC5P-PE-v3")]
    #[strum(serialize = "SC5P-PE-v3")]
    FivePrimePEV3,
    #[serde(rename = "SC5P-PE-OCM-v3")]
    #[strum(serialize = "SC5P-PE-OCM-v3")]
    FivePrimePEOCMV3,

    #[serde(rename = "SC3Pv1")]
    #[strum(serialize = "SC3Pv1")]
    ThreePrimeV1,
    #[serde(rename = "SC3Pv2")]
    #[strum(serialize = "SC3Pv2")]
    ThreePrimeV2,

    #[serde(rename = "SC3Pv3-polyA")]
    #[strum(serialize = "SC3Pv3-polyA")]
    ThreePrimeV3PolyA,
    #[serde(rename = "SC3Pv3-CS1")]
    #[strum(serialize = "SC3Pv3-CS1")]
    ThreePrimeV3CS1,

    #[serde(rename = "SC3Pv3-polyA-OCM")]
    #[strum(serialize = "SC3Pv3-polyA-OCM")]
    ThreePrimeV3PolyAOCM,
    #[serde(rename = "SC3Pv3-CS1-OCM")]
    #[strum(serialize = "SC3Pv3-CS1-OCM")]
    ThreePrimeV3CS1OCM,

    #[serde(rename = "SC3Pv3HT-polyA")]
    #[strum(serialize = "SC3Pv3HT-polyA")]
    ThreePrimeV3HTPolyA,
    #[serde(rename = "SC3Pv3HT-CS1")]
    #[strum(serialize = "SC3Pv3HT-CS1")]
    ThreePrimeV3HTCS1,

    #[serde(rename = "SC3Pv4-polyA")]
    #[strum(serialize = "SC3Pv4-polyA")]
    ThreePrimeV4PolyA,
    #[serde(rename = "SC3Pv4-CS1")]
    #[strum(serialize = "SC3Pv4-CS1")]
    ThreePrimeV4CS1,

    #[serde(rename = "SC3Pv4-polyA-OCM")]
    #[strum(serialize = "SC3Pv4-polyA-OCM")]
    ThreePrimeV4PolyAOCM,
    #[serde(rename = "SC3Pv4-CS1-OCM")]
    #[strum(serialize = "SC3Pv4-CS1-OCM")]
    ThreePrimeV4CS1OCM,

    #[serde(rename = "SPATIAL3Pv1")]
    #[strum(serialize = "SPATIAL3Pv1")]
    SpatialThreePrimeV1,
    #[serde(rename = "SPATIAL3Pv2")]
    #[strum(serialize = "SPATIAL3Pv2")]
    SpatialThreePrimeV2,
    #[serde(rename = "SPATIAL3Pv3")]
    #[strum(serialize = "SPATIAL3Pv3")]
    SpatialThreePrimeV3,
    #[serde(rename = "SPATIAL3Pv4")]
    #[strum(serialize = "SPATIAL3Pv4")]
    SpatialThreePrimeV4,
    #[serde(rename = "SPATIAL3Pv5")]
    #[strum(serialize = "SPATIAL3Pv5")]
    SpatialThreePrimeV5,

    #[serde(rename = "SPATIAL-HD-v1")]
    #[strum(serialize = "SPATIAL-HD-v1")]
    SpatialHdV1Rtl,

    #[serde(rename = "SPATIAL-HD-v1-3P")]
    #[strum(serialize = "SPATIAL-HD-v1-3P")]
    SpatialHdV1ThreePrime,

    #[serde(rename = "SPATIAL-HD-v1-11mm")]
    #[strum(serialize = "SPATIAL-HD-v1-11mm")]
    SpatialHdV1ElevenMm,

    #[serde(rename = "SPATIAL-HD-v1-3P-11mm")]
    #[strum(serialize = "SPATIAL-HD-v1-3P-11mm")]
    SpatialHdV1ThreePrimeElevenMm,

    #[serde(rename = "ARC-v1")]
    #[strum(serialize = "ARC-v1")]
    ArcV1,

    #[serde(rename = "ATAC-v1")]
    #[strum(serialize = "ATAC-v1")]
    AtacV1,

    #[serde(rename = "SFRP-no-trim-R2")]
    #[strum(serialize = "SFRP-no-trim-R2")]
    SfrpNoTrimR2,

    #[serde(rename = "MFRP-R1-no-trim-R2")]
    #[strum(serialize = "MFRP-R1-no-trim-R2")]
    MfrpR1NoTrimR2,
}

impl ChemistryName {
    /// Return the static chemistry def that matches this name.
    /// Panic for custom chemistry.
    pub fn def(self) -> ChemistryDef {
        ChemistryDef::named(self)
    }

    /// Return Some(true) if an RTL chemistry, Some(false) if not an RTL chemistry, and None if unknown.
    /// Custom and spatial chemistries may be either 3'GEX or RTL.
    pub fn is_rtl(&self) -> Option<bool> {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        match self {
            // Custom and spatial chemistries may be either 3'GEX or RTL.
            Custom | SpatialThreePrimeV1 | SpatialThreePrimeV2 | SpatialThreePrimeV3
            | SpatialThreePrimeV4 | SpatialThreePrimeV5 => None,

            // FRP chemistries are RTL.
            SFRP
            | SfrpNoTrimR2
            | MFRP_RNA
            | MFRP_Ab
            | MFRP_47
            | MFRP_96_R1
            | MFRP_96_RNA_R2
            | MFRP_uncollapsed
            | MFRP_RNA_R1
            | MFRP_Ab_R1
            | MFRP_R1_48_uncollapsed
            | MFRP_Ab_R2pos50
            | MFRP_CRISPR
            | MfrpR1NoTrimR2
            | Flex_v2_96_R1
            | Flex_v2_96_RNA_R2
            | Flex_v2_R1
            | Flex_v2_R1_71
            | Flex_v2_RNA_R2
            | Flex_v2_Ab_R2_45
            | Flex_v2_Ab_R2_64
            | Flex_v2_CRISPR_R2_1
            | Flex_v2_singleplex
            | SpatialHdV1Rtl
            | SpatialHdV1ElevenMm => Some(true),

            // All other chemistries are not RTL.
            // These are explicitly listed for future exhaustiveness checks.
            FeatureBarcodingOnly
            | VdjPE
            | VdjR2
            | VdjPEV3
            | VdjR2V3
            | VdjR1
            | VdjPEOCMV3
            | VdjR2OCMV3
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
            | ArcV1
            | AtacV1
            | CombinatorialMultiplexingV1
            | SpatialHdV1ThreePrime
            | SpatialHdV1ThreePrimeElevenMm => Some(false),
        }
    }

    /// Return true if a this is an SFRP chemistry.
    pub fn is_sfrp(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        match self {
            SFRP | SfrpNoTrimR2 | Flex_v2_singleplex => true,
            MFRP_RNA
            | MFRP_Ab
            | MFRP_47
            | MFRP_96_R1
            | MFRP_96_RNA_R2
            | MFRP_uncollapsed
            | MFRP_RNA_R1
            | MFRP_Ab_R1
            | MFRP_R1_48_uncollapsed
            | MFRP_Ab_R2pos50
            | MFRP_CRISPR
            | MfrpR1NoTrimR2
            | Flex_v2_96_R1
            | Flex_v2_96_RNA_R2
            | Flex_v2_R1
            | Flex_v2_R1_71
            | Flex_v2_RNA_R2
            | Flex_v2_Ab_R2_45
            | Flex_v2_Ab_R2_64
            | Flex_v2_CRISPR_R2_1
            | Custom
            | FeatureBarcodingOnly
            | VdjPE
            | VdjR2
            | VdjPEV3
            | VdjR2V3
            | VdjR1
            | VdjPEOCMV3
            | VdjR2OCMV3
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
            | SpatialHdV1Rtl
            | SpatialHdV1ElevenMm
            | SpatialHdV1ThreePrime
            | SpatialHdV1ThreePrimeElevenMm
            | ArcV1
            | AtacV1
            | CombinatorialMultiplexingV1 => false,
        }
    }

    /// Return true if this is an MFRP chemistry.
    pub fn is_mfrp(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        match self {
            MFRP_RNA
            | MFRP_Ab
            | MFRP_47
            | MFRP_96_R1
            | MFRP_96_RNA_R2
            | MFRP_uncollapsed
            | MFRP_RNA_R1
            | MFRP_Ab_R1
            | MFRP_R1_48_uncollapsed
            | MFRP_Ab_R2pos50
            | MFRP_CRISPR
            | MfrpR1NoTrimR2
            | Flex_v2_96_R1
            | Flex_v2_96_RNA_R2
            | Flex_v2_R1
            | Flex_v2_R1_71
            | Flex_v2_RNA_R2
            | Flex_v2_Ab_R2_45
            | Flex_v2_Ab_R2_64
            | Flex_v2_CRISPR_R2_1 => true,
            Custom
            | SFRP
            | Flex_v2_singleplex
            | FeatureBarcodingOnly
            | VdjPE
            | VdjR2
            | VdjPEV3
            | VdjR2V3
            | VdjR1
            | VdjPEOCMV3
            | VdjR2OCMV3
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
            | SpatialHdV1Rtl
            | SpatialHdV1ElevenMm
            | SpatialHdV1ThreePrime
            | SpatialHdV1ThreePrimeElevenMm
            | ArcV1
            | AtacV1
            | SfrpNoTrimR2
            | CombinatorialMultiplexingV1 => false,
        }
    }

    /// Return true if this is a single-cell 3' v3 chemistry.
    pub fn is_sc_3p_v3(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        match self {
            ThreePrimeV3PolyA | ThreePrimeV3CS1 | ThreePrimeV3PolyAOCM | ThreePrimeV3CS1OCM
            | ThreePrimeV3HTPolyA | ThreePrimeV3HTCS1 => true,
            Custom
            | SFRP
            | SfrpNoTrimR2
            | MFRP_RNA
            | MFRP_Ab
            | MFRP_47
            | MFRP_96_R1
            | MFRP_96_RNA_R2
            | MFRP_uncollapsed
            | MFRP_RNA_R1
            | MFRP_Ab_R1
            | MFRP_R1_48_uncollapsed
            | MFRP_Ab_R2pos50
            | MFRP_CRISPR
            | MfrpR1NoTrimR2
            | Flex_v2_96_R1
            | Flex_v2_96_RNA_R2
            | Flex_v2_R1
            | Flex_v2_R1_71
            | Flex_v2_RNA_R2
            | Flex_v2_Ab_R2_45
            | Flex_v2_Ab_R2_64
            | Flex_v2_CRISPR_R2_1
            | Flex_v2_singleplex
            | FeatureBarcodingOnly
            | VdjPE
            | VdjR2
            | VdjPEV3
            | VdjR2V3
            | VdjR1
            | VdjPEOCMV3
            | VdjR2OCMV3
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
            | ThreePrimeV4PolyA
            | ThreePrimeV4CS1
            | ThreePrimeV4PolyAOCM
            | ThreePrimeV4CS1OCM
            | SpatialThreePrimeV1
            | SpatialThreePrimeV2
            | SpatialThreePrimeV3
            | SpatialThreePrimeV4
            | SpatialThreePrimeV5
            | SpatialHdV1Rtl
            | SpatialHdV1ElevenMm
            | SpatialHdV1ThreePrime
            | SpatialHdV1ThreePrimeElevenMm
            | ArcV1
            | AtacV1
            | CombinatorialMultiplexingV1 => false,
        }
    }

    /// Return true if this is a single-cell 3' v4 (GEM-X) chemistry.
    pub fn is_sc_3p_v4(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        match self {
            ThreePrimeV4PolyA | ThreePrimeV4CS1 | ThreePrimeV4PolyAOCM | ThreePrimeV4CS1OCM => true,
            Custom
            | SFRP
            | SfrpNoTrimR2
            | MFRP_RNA
            | MFRP_Ab
            | MFRP_47
            | MFRP_96_R1
            | MFRP_96_RNA_R2
            | MFRP_uncollapsed
            | MFRP_RNA_R1
            | MFRP_Ab_R1
            | MFRP_R1_48_uncollapsed
            | MFRP_Ab_R2pos50
            | MFRP_CRISPR
            | MfrpR1NoTrimR2
            | Flex_v2_96_R1
            | Flex_v2_96_RNA_R2
            | Flex_v2_R1
            | Flex_v2_R1_71
            | Flex_v2_RNA_R2
            | Flex_v2_Ab_R2_45
            | Flex_v2_Ab_R2_64
            | Flex_v2_CRISPR_R2_1
            | Flex_v2_singleplex
            | FeatureBarcodingOnly
            | VdjPE
            | VdjR2
            | VdjPEV3
            | VdjR2V3
            | VdjR1
            | VdjPEOCMV3
            | VdjR2OCMV3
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
            | SpatialThreePrimeV1
            | SpatialThreePrimeV2
            | SpatialThreePrimeV3
            | SpatialThreePrimeV4
            | SpatialThreePrimeV5
            | SpatialHdV1Rtl
            | SpatialHdV1ElevenMm
            | SpatialHdV1ThreePrime
            | SpatialHdV1ThreePrimeElevenMm
            | ArcV1
            | AtacV1
            | CombinatorialMultiplexingV1 => false,
        }
    }

    /// Return true if this is a single-cell 5' v3 (GEM-X) chemistry.
    pub fn is_sc_5p_v3(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        match self {
            FivePrimeR1V3 | FivePrimeR1OCMV3 | FivePrimeR2V3 | FivePrimeR2OCMV3 | FivePrimePEV3
            | FivePrimePEOCMV3 => true,
            Custom
            | SFRP
            | SfrpNoTrimR2
            | MFRP_RNA
            | MFRP_Ab
            | MFRP_47
            | MFRP_96_R1
            | MFRP_96_RNA_R2
            | MFRP_uncollapsed
            | MFRP_RNA_R1
            | MFRP_Ab_R1
            | MFRP_R1_48_uncollapsed
            | MFRP_Ab_R2pos50
            | MFRP_CRISPR
            | MfrpR1NoTrimR2
            | Flex_v2_96_R1
            | Flex_v2_96_RNA_R2
            | Flex_v2_R1
            | Flex_v2_R1_71
            | Flex_v2_RNA_R2
            | Flex_v2_Ab_R2_45
            | Flex_v2_Ab_R2_64
            | Flex_v2_CRISPR_R2_1
            | Flex_v2_singleplex
            | FeatureBarcodingOnly
            | VdjPE
            | VdjR2
            | VdjPEV3
            | VdjR2V3
            | VdjR1
            | VdjPEOCMV3
            | VdjR2OCMV3
            | FivePrimeR1
            | FivePrimeR2
            | FivePrimeR2OCM
            | FivePrimeHT
            | FivePrimePE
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
            | SpatialHdV1Rtl
            | SpatialHdV1ElevenMm
            | SpatialHdV1ThreePrime
            | SpatialHdV1ThreePrimeElevenMm
            | ArcV1
            | AtacV1
            | CombinatorialMultiplexingV1 => false,
        }
    }

    /// Return true if this chemistry is compatible with the provided library type.
    /// NOTE: this method is currently only used for Flex, SC3Pv3, and SC3Pv4.
    /// The full implementation would be verbose.
    ///
    /// This can be expanded in the future if other products
    /// need to answer this question.
    pub fn compatible_with_library_type(&self, library_type: LibraryType) -> bool {
        assert!(
            self.is_mfrp()
                || self.is_sfrp()
                || self.is_sc_3p_v3()
                || self.is_sc_3p_v4()
                || self == &Custom
        );
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        match library_type {
            LibraryType::Gex => matches!(
                self,
                Custom
                    | SFRP
                    | SfrpNoTrimR2
                    | MFRP_RNA
                    | MFRP_47
                    | MFRP_96_R1
                    | MFRP_96_RNA_R2
                    | MFRP_uncollapsed
                    | MFRP_RNA_R1
                    | MFRP_R1_48_uncollapsed
                    | MfrpR1NoTrimR2
                    | Flex_v2_96_R1
                    | Flex_v2_96_RNA_R2
                    | Flex_v2_R1
                    | Flex_v2_RNA_R2
                    | Flex_v2_singleplex
                    | ThreePrimeV3PolyA
                    | ThreePrimeV3PolyAOCM
                    | ThreePrimeV3HTPolyA
                    | ThreePrimeV4PolyA
                    | ThreePrimeV4PolyAOCM
            ),
            LibraryType::Antibody | LibraryType::Custom => matches!(
                self,
                Custom
                    | SFRP
                    | MFRP_Ab
                    | MFRP_47
                    | MFRP_96_R1
                    | MFRP_uncollapsed
                    | MFRP_Ab_R1
                    | MFRP_R1_48_uncollapsed
                    | MFRP_Ab_R2pos50
                    | Flex_v2_96_R1
                    | Flex_v2_R1
                    | Flex_v2_Ab_R2_45
                    | Flex_v2_Ab_R2_64
                    | Flex_v2_singleplex
                    | ThreePrimeV3PolyA
                    | ThreePrimeV3CS1
                    | ThreePrimeV3PolyAOCM
                    | ThreePrimeV3CS1OCM
                    | ThreePrimeV3HTPolyA
                    | ThreePrimeV3HTCS1
                    | ThreePrimeV4PolyA
                    | ThreePrimeV4PolyAOCM
                    | ThreePrimeV4CS1
                    | ThreePrimeV4CS1OCM
            ),
            LibraryType::Crispr => matches!(
                self,
                Custom
                    | SFRP
                    | MFRP_47
                    | MFRP_96_R1
                    | MFRP_96_RNA_R2
                    | MFRP_uncollapsed
                    | MFRP_R1_48_uncollapsed
                    | MFRP_CRISPR
                    | Flex_v2_96_R1
                    | Flex_v2_96_RNA_R2
                    | Flex_v2_R1
                    | Flex_v2_R1_71
                    | Flex_v2_RNA_R2
                    | Flex_v2_CRISPR_R2_1
                    | Flex_v2_singleplex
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
            ),
            LibraryType::Cellplex => matches!(
                self,
                Custom
                    | ThreePrimeV3CS1
                    | ThreePrimeV3CS1OCM
                    | ThreePrimeV3HTCS1
                    | ThreePrimeV4CS1
                    | ThreePrimeV4CS1OCM
            ),
            LibraryType::Vdj(_) => matches!(self, Custom | Flex_v2_R1_71 | Flex_v2_singleplex),
            LibraryType::Antigen | LibraryType::Atac => {
                panic!("The library type {library_type} is not supported by the chemistry {self}.")
            }
        }
    }

    /// Return true if this is a spatial (Visium/Visium HD) chemistry.
    pub fn is_spatial(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        matches!(
            self,
            SpatialThreePrimeV1
                | SpatialThreePrimeV2
                | SpatialThreePrimeV3
                | SpatialThreePrimeV4
                | SpatialThreePrimeV5
                | SpatialHdV1Rtl
                | SpatialHdV1ThreePrime
                | SpatialHdV1ElevenMm
                | SpatialHdV1ThreePrimeElevenMm
        )
    }

    /// Return true if a spatial chemistry that supports CytAssist
    pub fn is_cytassist_compatible(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        matches!(
            self,
            SpatialThreePrimeV4
                | SpatialThreePrimeV5
                | SpatialHdV1Rtl
                | SpatialHdV1ElevenMm
                | SpatialHdV1ThreePrime
                | SpatialHdV1ThreePrimeElevenMm
        )
    }

    /// Return true if a spatial chemistry that supports feature barcoding
    pub fn is_spatial_fb(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        matches!(
            self,
            SpatialThreePrimeV3
                | SpatialThreePrimeV4
                | SpatialThreePrimeV5
                | SpatialHdV1Rtl
                | SpatialHdV1ThreePrime
                | SpatialHdV1ElevenMm
                | SpatialHdV1ThreePrimeElevenMm
        )
    }

    /// Return true if a spatial chemistry is a Visium SD one that supports feature barcoding
    pub fn is_visium_sd_fb(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        matches!(
            self,
            SpatialThreePrimeV3 | SpatialThreePrimeV4 | SpatialThreePrimeV5
        )
    }

    /// Return true if spatial chemistry requires a probeset
    pub fn does_spatial_need_probeset(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        matches!(
            self,
            SpatialThreePrimeV3
                | SpatialThreePrimeV4
                | SpatialThreePrimeV5
                | SpatialHdV1Rtl
                | SpatialHdV1ElevenMm
        )
    }

    /// Return true if this is an overhang (OCM) chemistry.
    pub fn is_ocm(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        matches!(
            self,
            VdjPEOCMV3
                | VdjR2OCMV3
                | FivePrimeR2OCM
                | FivePrimeR1OCMV3
                | FivePrimeR2OCMV3
                | FivePrimePEOCMV3
                | ThreePrimeV3PolyAOCM
                | ThreePrimeV3CS1OCM
                | ThreePrimeV4PolyAOCM
                | ThreePrimeV4CS1OCM
        )
    }

    /// Return overhang version of chemistry.
    pub fn get_overhang_version(&self) -> Result<ChemistryName> {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        match self {
            ThreePrimeV3PolyA => Ok(ThreePrimeV3PolyAOCM),
            ThreePrimeV3CS1 => Ok(ThreePrimeV3CS1OCM),
            ThreePrimeV4PolyA => Ok(ThreePrimeV4PolyAOCM),
            ThreePrimeV4CS1 => Ok(ThreePrimeV4CS1OCM),
            FivePrimeR1V3 => Ok(FivePrimeR1OCMV3),
            FivePrimeR2 => Ok(FivePrimeR2OCM),
            FivePrimeR2V3 => Ok(FivePrimeR2OCMV3),
            FivePrimePEV3 => Ok(FivePrimePEOCMV3),
            VdjPEV3 => Ok(VdjPEOCMV3),
            VdjR2V3 => Ok(VdjR2OCMV3),

            _ => bail!("Overhang chemistry undefined for {self}"),
        }
    }

    /// Return true if a VDJ chemistry.
    pub fn is_vdj(&self) -> bool {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;
        matches!(
            self,
            VdjPE | VdjR1 | VdjR2 | VdjPEV3 | VdjR2V3 | ThreePrimeV3PolyA | VdjPEOCMV3 | VdjR2OCMV3
        )
    }
}

/// An auto or refined chemistry name.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(untagged)] // Ensures that this (de)serializes from/to a string
pub enum AutoOrRefinedChemistry {
    /// An auto chemistry name.
    Auto(AutoChemistryName),
    /// A refined chemistry name.
    Refined(ChemistryName),
}

impl AsMartianPrimaryType for AutoOrRefinedChemistry {
    fn as_martian_primary_type() -> MartianPrimaryType {
        MartianPrimaryType::Str
    }
}

impl FromStr for AutoOrRefinedChemistry {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<AutoOrRefinedChemistry> {
        Ok(if let Ok(auto_chem) = AutoChemistryName::try_from(s) {
            AutoOrRefinedChemistry::Auto(auto_chem)
        } else if let Ok(chem) = ChemistryName::try_from(s) {
            AutoOrRefinedChemistry::Refined(chem)
        } else {
            bail!("Could not parse {s} as AutoOrRefinedChemistry")
        })
    }
}

impl From<AutoChemistryName> for AutoOrRefinedChemistry {
    fn from(auto_chem: AutoChemistryName) -> AutoOrRefinedChemistry {
        AutoOrRefinedChemistry::Auto(auto_chem)
    }
}

impl From<ChemistryName> for AutoOrRefinedChemistry {
    fn from(chem: ChemistryName) -> AutoOrRefinedChemistry {
        AutoOrRefinedChemistry::Refined(chem)
    }
}

impl Display for AutoOrRefinedChemistry {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result<(), std::fmt::Error> {
        match self {
            AutoOrRefinedChemistry::Auto(x) => write!(f, "{x}"),
            AutoOrRefinedChemistry::Refined(x) => write!(f, "{x}"),
        }
    }
}

impl AutoOrRefinedChemistry {
    #[expect(non_upper_case_globals)]
    /// Alias for custom chemistry.
    pub const Custom: Self = Self::Refined(ChemistryName::Custom);

    /// Return whether the chemistry is RTL.
    /// Return None if the chemistry is auto.
    pub fn is_rtl(&self) -> Option<bool> {
        match self {
            Self::Auto(_) => None,
            Self::Refined(name) => name.is_rtl(),
        }
    }

    /// Return true if this chemistry is specifically an MFRP variant.
    pub fn is_mfrp(&self) -> bool {
        match self {
            Self::Auto(_) => false,
            Self::Refined(name) => name.is_mfrp(),
        }
    }

    /// Return Some if the chemistry is refined, None if auto.
    pub fn refined(&self) -> Option<ChemistryName> {
        if let Self::Refined(name) = *self {
            Some(name)
        } else {
            None
        }
    }

    /// Return true if this is an auto chemistry.
    pub fn is_auto(&self) -> bool {
        self.auto().is_some()
    }

    /// Return Some if the chemistry is auto, None if refined.
    pub fn auto(&self) -> Option<AutoChemistryName> {
        if let Self::Auto(mode) = *self {
            Some(mode)
        } else {
            None
        }
    }
}

impl ChemistryName {
    /// Return the headers for bamtofastq.
    pub fn bamtofastq_headers(&self) -> &'static [&'static str] {
        #[allow(clippy::enum_glob_use)]
        use ChemistryName::*;

        match self {
            // standard 'modern' chemistries
            ThreePrimeV2 | ThreePrimeV3PolyA | ThreePrimeV3CS1 | ThreePrimeV3PolyAOCM
            | ThreePrimeV3CS1OCM | ThreePrimeV3HTPolyA | ThreePrimeV3HTCS1 | ThreePrimeV4PolyA
            | ThreePrimeV4CS1 | ThreePrimeV4PolyAOCM | ThreePrimeV4CS1OCM | SpatialThreePrimeV1
            | SpatialThreePrimeV2 | SpatialThreePrimeV3 | SpatialThreePrimeV4
            | SpatialThreePrimeV5 | FivePrimeR2 | FivePrimeR2OCM | FivePrimeHT | FivePrimeR2V3
            | FivePrimeR2OCMV3 | FeatureBarcodingOnly | SFRP | SfrpNoTrimR2
            | Flex_v2_singleplex | ArcV1 => &[
                "10x_bam_to_fastq:R1(CR:CY,UR:UY)",
                "10x_bam_to_fastq:R2(SEQ:QUAL)",
            ],

            // Multiplexed fixed RNA profiling
            MFRP_RNA
            | MFRP_Ab
            | MFRP_47
            | MFRP_96_R1
            | MFRP_96_RNA_R2
            | MFRP_uncollapsed
            | MFRP_RNA_R1
            | MFRP_Ab_R1
            | MFRP_R1_48_uncollapsed
            | MFRP_Ab_R2pos50
            | MFRP_CRISPR
            | MfrpR1NoTrimR2
            | Flex_v2_96_R1
            | Flex_v2_96_RNA_R2
            | Flex_v2_R1
            | Flex_v2_R1_71
            | Flex_v2_RNA_R2
            | Flex_v2_Ab_R2_45
            | Flex_v2_Ab_R2_64
            | Flex_v2_CRISPR_R2_1 => &[
                "10x_bam_to_fastq:R1(GR:GY,UR:UY,1R:1Y)",
                "10x_bam_to_fastq:R2(SEQ:QUAL,2R:2Y)",
            ],

            // old school 3' v1 chemistry
            ThreePrimeV1 => &[
                "10x_bam_to_fastq:I1(CR:CY)",
                "10x_bam_to_fastq:R1(SEQ:QUAL)",
                "10x_bam_to_fastq:R2(UR:UY)",
            ],

            // VDJ chemistry should not be coming through here - may need changing if
            // we decide to make bamtofastq compatible BAMs from VDJ in the future.
            VdjR1 | VdjR2 | VdjPE | VdjR2V3 | VdjPEV3 | VdjPEOCMV3 | VdjR2OCMV3 => {
                panic!("VDJ don't yet make a normal BAM file")
            }
            CombinatorialMultiplexingV1 => &[], // can come back to this later.

            // this chemistry supported for customers & bamtofastq doesn't work, so don't emit any
            // bamtofastq headers
            FivePrimeR1 | FivePrimeR1V3 | FivePrimeR1OCMV3 => &[],

            // 5' PE chem
            FivePrimePE | FivePrimePEV3 | FivePrimePEOCMV3 => &[
                "10x_bam_to_fastq:R1(CR:CY,UR:UY,SEQ:QUAL)",
                "10x_bam_to_fastq:R2(SEQ:QUAL)",
            ],

            // for custom chemistry, don't bother with bamtofastq headers
            Custom => &[],

            // for ATAC BAMs generated by ATAC-v1 or ARC-v1
            AtacV1 => &[
                "10x_bam_to_fastq:R1(SEQ:QUAL,TR:TQ)",
                "10x_bam_to_fastq:R2(SEQ:QUAL,TR:TQ)",
                "10x_bam_to_fastq:I1(BC:QT)",
                "10x_bam_to_fastq:I2(CR:CY)",
                "10x_bam_to_fastq_seqnames:R1,R3,I1,R2",
            ],
            SpatialHdV1Rtl
            | SpatialHdV1ThreePrime
            | SpatialHdV1ElevenMm
            | SpatialHdV1ThreePrimeElevenMm => &[
                "10x_bam_to_fastq:R1(1R:1Y)",
                "10x_bam_to_fastq:R2(SEQ:QUAL,2R:2Y)",
            ],
        }
    }
}

/// One component of an RNA read.
#[derive(Copy, Serialize, Deserialize, Clone, PartialEq, Eq, Debug, MartianStruct)]
pub struct RnaReadComponent {
    #[mro_type = "string"]
    pub(crate) read_type: WhichRead,
    /// The offset of the RNA part within the read.
    pub offset: usize,
    /// The length of the RNA part within the read, if explicit.
    pub length: Option<usize>,
    pub(crate) min_length: Option<usize>,
}

impl From<RnaReadComponent> for RpRange {
    fn from(v: RnaReadComponent) -> RpRange {
        RpRange::new(v.read_type, v.offset, v.length)
    }
}

/// One component of a UMI.
#[derive(Serialize, Deserialize, Clone, PartialEq, Eq, Debug, MartianStruct)]
pub struct UmiReadComponent {
    /// The read from which to extract the UMI.
    #[mro_type = "string"]
    pub read_type: WhichRead,
    /// The offset of the UMI within the read.
    pub offset: usize,
    /// The length of the UMI. At most this number of bases will be extracted for use as a UMI.
    pub length: usize,
    /// The minimum required length of the UMI, or `None` if the full length is required.
    pub min_length: Option<usize>,
}

/// The kind of a barcode segment.
#[derive(
    Serialize, Deserialize, Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Hash, Debug, MartianType,
)]
#[serde(rename_all = "snake_case")]
#[expect(missing_docs)]
pub enum BarcodeKind {
    GelBead,
    LeftProbe,
    RightProbe,
    SpotSegment,
    // To enable OCM multiplexing
    Overhang,
}

/// One component of a segmented barcode.
#[derive(Serialize, Deserialize, Clone, PartialEq, Eq, Hash, Debug, MartianStruct)]
pub struct BarcodeReadComponent {
    #[mro_type = "string"]
    pub(crate) read_type: WhichRead,
    pub(crate) kind: BarcodeKind,
    pub(crate) offset: usize,
    pub(crate) length: usize,
    pub(crate) whitelist: WhitelistSpec,
}

impl BarcodeReadComponent {
    /// Return the kind.
    pub fn kind(&self) -> BarcodeKind {
        self.kind
    }

    /// Return the whitelist.
    pub fn whitelist(&self) -> &WhitelistSpec {
        &self.whitelist
    }

    /// Return the length of this barcode segment.
    pub fn length(&self) -> usize {
        self.length
    }

    /// Return the offset of this barcode segment.
    pub fn offset(&self) -> usize {
        self.offset
    }

    /// Return the `RpRange` of this barcode segment.
    pub fn rprange(&self) -> RpRange {
        RpRange::new(self.read_type, self.offset, Some(self.length))
    }

    /// Return the `Range` of this barcode segment.
    pub fn range(&self) -> Range<usize> {
        Range::from(self.rprange())
    }

    /// Return whether this barcode componenet is a probe barcode.
    pub fn is_probe(&self) -> bool {
        matches!(self.kind, BarcodeKind::LeftProbe | BarcodeKind::RightProbe)
    }

    /// Replace the whitelist with a dynamically generated translation.
    /// Use the provided other whitelist for the translated sequences.
    /// The whitelist will be written to the provided path.
    pub fn translate_whitelist_with_id_map(
        &mut self,
        id_map: &TxHashMap<BarcodeId, BarcodeId>,
        translate_to: &WhitelistSource,
        path: PathBuf,
    ) -> Result<()> {
        let source = self.whitelist.as_source()?;
        let mut file = BufWriter::new(File::create(&path)?);
        for row in source.create_translation_from_id_map(id_map, translate_to)? {
            writeln!(file, "{}\t{}\t{}", row.0, row.1, row.2)?;
        }
        file.flush()?;
        self.whitelist = WhitelistSpec::DynamicTranslation {
            translation_whitelist_path: path,
        };
        Ok(())
    }

    /// Hard link a dynamically generated translation whitelist into `dest_dir`
    /// and point this component at the link, so that the whitelist outlives
    /// the stage that generated it. Other whitelists are left unchanged.
    /// The link keeps the file name of the original.
    pub fn hard_link(self, dest_dir: &Path) -> Result<Self> {
        self.hard_link_with_prefix(dest_dir, None::<&str>)
    }

    /// Hard link a dynamically generated translation whitelist into `dest_dir`
    /// as `hard_link` does, but name the link by joining `prefix` and the file
    /// name of the original with `join_metric_name`.
    pub fn hard_link_with_prefix(
        self,
        dest_dir: &Path,
        prefix: impl AsMetricPrefix,
    ) -> Result<Self> {
        let whitelist = match self.whitelist {
            WhitelistSpec::DynamicTranslation {
                translation_whitelist_path,
            } => {
                let file_name = translation_whitelist_path
                    .file_name()
                    .unwrap()
                    .to_str()
                    .unwrap();
                let dest = dest_dir.join(join_metric_name(prefix, file_name));
                io::hard_link_file(&translation_whitelist_path, &dest)?;
                WhitelistSpec::DynamicTranslation {
                    translation_whitelist_path: dest,
                }
            }
            whitelist => whitelist,
        };
        Ok(Self { whitelist, ..self })
    }

    /// For a translated whitelist build a sequence to id map
    pub fn build_seq_to_id_map(&self) -> Result<TxHashMap<BcSegSeq, BarcodeId>> {
        self.whitelist().as_source()?.as_translation_seq_to_id()
    }
}

fn bc_vec_to_construct(comps: &[BarcodeReadComponent]) -> BarcodeConstruct<&BarcodeReadComponent> {
    use BarcodeKind::{GelBead, LeftProbe, Overhang, RightProbe, SpotSegment};
    match comps {
        [] => panic!("No barcode segments"),
        [gel_bead] => {
            assert_eq!(gel_bead.kind, GelBead);
            BarcodeConstruct::GelBeadOnly(gel_bead)
        }
        [first, other] => match [first.kind, other.kind] {
            [GelBead, LeftProbe | RightProbe] => {
                BarcodeConstruct::new_gel_bead_and_probe(first, other)
            }
            [GelBead, Overhang] => BarcodeConstruct::GelBeadOnly(first),
            [SpotSegment, SpotSegment] => BarcodeConstruct::SpatialSegmented([first, other]),
            _ => unimplemented!("Combination of two other kinds segments are not supported"),
        },
        [first, second, third, fourth] => {
            match (first.kind, second.kind, third.kind, fourth.kind) {
                (GelBead, GelBead, GelBead, RightProbe) => {
                    BarcodeConstruct::new_segmented_gel_bead_and_sample(
                        [first, second, third],
                        fourth,
                    )
                }
                _ => unimplemented!(
                    "Barcodes with four segments other than gel-bead+sample are not supported"
                ),
            }
        }
        [_, _, _] => unimplemented!("Barcodes with three segments are not supported"),
        [_, _, _, _, _, ..] => {
            unimplemented!("Barcodes with five or more segments are not supported")
        }
    }
}

/// Methods by which barcodes are extracted from the read
#[derive(Serialize, Deserialize, Clone, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
#[serde(tag = "method", content = "params")]
pub enum BarcodeExtraction {
    /// A barcode chemistry where the multiplexing barcode may have a variable position.
    /// All possible positions will be checked, starting from the offset specified
    /// in the chemistry, up to max_offset (inclusive).
    /// For offset: 10, min_offset: -1, max_offset: 2, we would check each of positions
    /// [9, 10, 11, 12]
    ///
    /// TODO: decide if we want to generalize this across BarcodeConstruct instead
    /// of special-casing to only multiplexing barcodees.
    VariableMultiplexingBarcode {
        /// The minimum offset.
        min_offset: i64,
        /// The maximum offset.
        max_offset: i64,
    },
    /// A two part barcode chemistry, where the two parts are adjacent to
    /// each other. The position of bc1 is flexible due to variable length
    /// regions upstream of bc1 and the possibility of indels. Instead of an
    /// independent extraction, extract both bc1 and bc2 simultaneously.
    /// Barcode correction would allow both indels and mismatches.
    JointBc1Bc2 {
        /// The minimum possible starting position of barcode part 1
        min_offset: usize,
        /// The maximum possible starting position of barcode part 1 (inclusive)
        max_offset: usize,
    },
}

impl AsMartianPrimaryType for BarcodeExtraction {
    fn as_martian_primary_type() -> MartianPrimaryType {
        MartianPrimaryType::Map
    }
}

/// Define a chemistry supported by our RNA products.
///
/// A chemistry tells you where & how to look for various read components
/// (cell barcode, cDNA sequence, UMI, sample index) from the FASTQ
/// cluster data. It is convenient to specify the chemistry as a JSON
/// file and let `ChemistryDef` deserialize it.
///
/// As an example, consider the Single Cell V(D)J read layout below:
/// ![Plot](../../../../doc-media/fastq/scvdj_chem.png)
/// The corresponding chemistry definition would be:
///
/// - Barcode is present in the first 16 bases of Read 1.
///   This translates to a `read_type` "R1", `read_offset` 0
///   and `read_length` 16. Valid options for `read_type` are
///   "R1", "R2", "I1", "I2"
///   ``` text
///   {
///       "barcode_read_length": 16,
///       "barcode_read_offset": 0,
///       "barcode_read_type": "R1",
///       "barcode_whitelist": "737K-august-2016",
///   ```
/// - Description and name for the chemistry
///   ``` text
///       "description": "Single Cell V(D)J",
///       "name": "SCVDJ",
///   ```
/// - Specify the `endedness` of the product. This would be `three_prime` for Single Cell
///   3' Gene expression and `five_prime` for VDJ and 5' Gene expression
///   ``` text
///       "endedness": "five_prime",
///   ```
/// - Every RNA product will have cDNA sequences in
///   one or both of read1 and read2. Hence an `rna_read`
///   definition is necessary for each chemistry. `rna_read2`
///   is optional. For V(D)J, `rna_read` would be the bases in read1
///   beyond the spacer sequence and `rna_read2` would be all the
///   bases in read2. It is not necessary that `rna_read` correspond to
///   read1. For example, in Single Cell 5' R2-only mode, `rna_read`
///   would be all of read2 and `rna_read2` would be empty.
///   ``` text
///       "rna": {
///          "length": null,
///          "offset": 41,
///          "read_type": "R1",
///       }
///   ```
/// - Optionally specify `rna_read2`
///   ``` text
///       "rna2": {
///          "length": null,
///          "offset": 0,
///          "read_type": "R2",
///       }
///   ```
/// - Strandedness is `+` when the rna_read and the transcript are
///   expected to be in the same orientation and `-` otherwise.
///   ``` text
///       "strandedness": "+",
///   ```
/// - UMI is present in the bases 16-25 of read1
///   ``` text
///       "umi": {
///           "length": 10,
///           "min_length": null,
///           "offset": 16,
///           "read_type": "R1"
///       }
///   }
///   ```
#[derive(Serialize, Deserialize, Clone, PartialEq, Eq, Debug, MartianStruct)]
#[serde(deny_unknown_fields)]
pub struct ChemistryDef {
    /// The name of the chemistry.
    pub name: ChemistryName,
    /// The description of the chemistry.
    pub description: String,
    /// The 5' or 3' endedness of the chemistry.
    #[mro_type = "string"]
    pub endedness: Option<WhichEnd>,
    /// The forward or reverse strandedness of the chemistry.
    #[mro_type = "string"]
    pub strandedness: ReqStrand,
    barcode: Vec<BarcodeReadComponent>,
    /// The UMI read components.
    pub umi: Vec<UmiReadComponent>,
    /// The first RNA read component.
    pub rna: RnaReadComponent,
    /// The optional second RNA read component.
    pub(crate) rna2: Option<RnaReadComponent>,
    /// The barcode extraction strategy, if any.
    barcode_extraction: Option<BarcodeExtraction>,
}

impl JsonReport for ChemistryDef {
    fn to_json_reporter(&self) -> JsonReporter {
        let Value::Object(map) = serde_json::to_value(self).unwrap() else {
            unreachable!();
        };
        map.into_iter()
            // Only report the newly introduced key if it's not null
            .filter(|(k, v)| !((k == "barcode_extraction" || k == "adapter") && v == &Value::Null))
            .map(|(k, v)| (format!("chemistry_{k}"), v))
            .collect()
    }
}

impl ChemistryDef {
    /// Return whether this chemistry is OCM.
    pub fn is_ocm(&self) -> bool {
        self.barcode
            .iter()
            .any(|x| x.kind() == BarcodeKind::Overhang)
    }

    /// Return whether this chemistry is RTL.
    pub fn is_rtl(&self) -> Option<bool> {
        self.name.is_rtl()
    }

    /// Return true if this chemistry is spatial.
    pub fn is_spatial(&self) -> bool {
        self.name.is_spatial()
    }

    /// Select a statically-defined chemistry definition by name.
    /// Panics if there is no chemistry def with this name.
    pub fn named(name: ChemistryName) -> Self {
        get_chemistry_def(name)
            .cloned()
            .unwrap_or_else(|| panic!("no chemistry definition found for {name}"))
    }

    /// Return whether this is a paired-end chemistry.
    pub fn is_paired_end(&self) -> bool {
        self.rna2.is_some()
    }

    /// Return the barcode construct for this chemistry.
    pub fn barcode_construct(&self) -> BarcodeConstruct<&BarcodeReadComponent> {
        bc_vec_to_construct(&self.barcode)
    }

    /// Return the sample barcode read component, if one exists for this chemistry.
    pub fn sample_barcode(&self) -> Option<&BarcodeReadComponent> {
        self.barcode
            .iter()
            .filter(|x| matches!(x.kind(), BarcodeKind::Overhang | BarcodeKind::RightProbe))
            .at_most_one()
            .unwrap()
    }

    /// Return the range of the sample barcode within the full barcode sequence.
    /// Panics if there is no sample barcode component in the chemistry.
    pub fn sample_barcode_range(&self) -> Range<usize> {
        let gelbead_len: usize = self
            .barcode
            .iter()
            .filter(|x| x.kind() == BarcodeKind::GelBead)
            .map(BarcodeReadComponent::length)
            .sum();
        let sample_barcode = self
            .barcode
            .iter()
            .filter(|x| matches!(x.kind(), BarcodeKind::Overhang | BarcodeKind::RightProbe))
            .exactly_one()
            .unwrap();
        match sample_barcode.kind() {
            BarcodeKind::Overhang => {
                assert!(
                    self.barcode
                        .iter()
                        .filter(|x| x.kind() == BarcodeKind::GelBead)
                        .all(|x| x.offset == 0),
                );
                sample_barcode.range()
            }
            BarcodeKind::RightProbe => gelbead_len..gelbead_len + sample_barcode.length(),
            _ => unreachable!("{self:?}"),
        }
    }

    /// Return the barcode range for each portion of the barcode.
    pub fn barcode_range(&self) -> BarcodeConstruct<RpRange> {
        if matches!(
            self.barcode_extraction,
            Some(BarcodeExtraction::JointBc1Bc2 { .. })
        ) {
            panic!("Barcode range cannot be extracted for joint extraction using this function")
        }
        self.barcode_construct().map(BarcodeReadComponent::rprange)
    }

    /// Return the read type for each portion of the barcode.
    pub fn barcode_read_type(&self) -> BarcodeConstruct<WhichRead> {
        self.barcode_construct().map(|bc| bc.read_type)
    }

    /// Get the whitelist specification for each portion of the barcode.
    pub fn barcode_whitelist_spec(&self) -> BarcodeConstruct<&WhitelistSpec> {
        self.barcode_construct()
            .map(BarcodeReadComponent::whitelist)
    }

    /// Get the whitelist source for each portion of the barcode.
    /// This is fallible because it inspects the content of disk to determine
    /// where to get each whitelist.
    pub fn barcode_whitelist_source(&self) -> Result<BarcodeConstruct<WhitelistSource>> {
        self.barcode_whitelist_spec()
            .map_result(WhitelistSpec::as_source)
    }

    /// Load all of the whitelists for this chemistry into memory and return them.
    pub fn barcode_whitelist(&self) -> Result<BarcodeConstruct<Whitelist>> {
        self.barcode_whitelist_source()?
            .as_ref()
            .map_result(WhitelistSource::as_whitelist)
    }

    /// Return the minimum read length.
    pub fn min_read_length(&self, which: WhichRead) -> usize {
        // Minimum number of bases required for alignment/assembly
        const MIN_RNA_BASES: usize = 25;

        // this is a special case because there's 15bp of TSO at the beginning
        //   of R1 which is not really alignable
        if self.name == ChemistryName::FivePrimePE && which == WhichRead::R1 {
            return 81;
        }

        if self.name == ChemistryName::FivePrimePEV3 && which == WhichRead::R1 {
            return 83;
        }

        let mut result = 0;
        // FIXME: CELLRANGER-9135 we probably should update this method to account
        // for cases where we have variable-position probe barcodes to ensure
        // that length filtering and other checks still work correctly.
        for bc in &self.barcode {
            if bc.read_type == which {
                result = result.max(bc.offset + bc.length);
            }
        }

        for umi in &self.umi {
            if umi.read_type == which {
                result = result.max(umi.offset + umi.min_length.unwrap_or(umi.length));
            }
        }

        if self.rna.read_type == which {
            result = result.max(self.rna.offset + self.rna.min_length.unwrap_or(MIN_RNA_BASES));
        }
        if let Some(rna2) = self.rna2
            && rna2.read_type == which
        {
            result = result.max(rna2.offset + rna2.length.unwrap_or(MIN_RNA_BASES));
        }

        result
    }

    /// Return the BC + UMI offset when both are on R1
    pub fn bc_umi_offset_into_r1(&self) -> Option<usize> {
        let mut max_offset = 0;

        for bc in &self.barcode {
            if bc.read_type != WhichRead::R1 {
                return None;
            }
            max_offset = max_offset.max(bc.offset + bc.length);
        }

        for umi in &self.umi {
            if umi.read_type != WhichRead::R1 {
                return None;
            }
            max_offset = max_offset.max(umi.offset + umi.length);
        }

        Some(max_offset)
    }

    /// Return the barcode extraction strategy, if any.
    pub fn barcode_extraction(&self) -> Option<&BarcodeExtraction> {
        self.barcode_extraction.as_ref()
    }

    /// Translate the probe barcode whitelist using the provided ID mapping.
    /// Exactly one barcode read component should be of the appropriate type.
    /// The translated whitelist will be written to the provided path.
    pub fn translate_probe_barcode_whitelist_with_id_map(
        &mut self,
        id_map: &TxHashMap<BarcodeId, BarcodeId>,
        translate_to: &WhitelistSource,
        path: PathBuf,
    ) -> Result<()> {
        self.barcode
            .iter_mut()
            .filter(|x| x.is_probe())
            .exactly_one()
            .unwrap()
            .translate_whitelist_with_id_map(id_map, translate_to, path)
    }

    /// Hard link any dynamically generated translation whitelists into
    /// `dest_dir` and return this chemistry def referring to the links.
    /// The links keep the file names of the originals.
    pub fn hard_link(self, dest_dir: &Path) -> Result<Self> {
        self.hard_link_with_prefix(dest_dir, None::<&str>)
    }

    /// Hard link any dynamically generated translation whitelists into
    /// `dest_dir` as `hard_link` does, but name each link by joining `prefix`
    /// and the file name of the original with `join_metric_name`.
    pub fn hard_link_with_prefix(
        self,
        dest_dir: &Path,
        prefix: impl AsMetricPrefix + Copy,
    ) -> Result<Self> {
        let barcode: Vec<_> = self
            .barcode
            .into_iter()
            .map(|component| component.hard_link_with_prefix(dest_dir, prefix))
            .try_collect()?;
        Ok(Self { barcode, ..self })
    }

    /// Override the probe barcode read component's offset to be the provided
    /// value on R2.
    ///
    /// Note that this also removes any existing barcode extraction strategy.
    /// The caller must pre-verify that this is in fact an MFRP chemistry.
    pub fn override_probe_barcode_extraction(&mut self, r2_offset: usize) {
        assert_eq!(2, self.barcode.len());
        assert_eq!(BarcodeKind::RightProbe, self.barcode[1].kind);
        self.barcode[1].offset = r2_offset;
        self.barcode[1].read_type = WhichRead::R2;
        self.barcode_extraction = None;
    }
}

/// One chemistry def per library type.
pub type ChemistryDefs = HashMap<LibraryType, ChemistryDef>;
/// One chemistry spec per library type.
pub type ChemistrySpecs = HashMap<LibraryType, AutoOrRefinedChemistry>;

/// Extension methods for `ChemistryDefs`.
pub trait ChemistryDefsExt {
    /// Return the library type of the primary chemistry: the only entry
    /// when there is only one, else GEX. Fails when there are multiple
    /// chemistry definitions and no GEX (checked when it's looked up).
    fn primary_library_type(&self) -> LibraryType;

    /// Return the primary chemistry definition.
    fn primary(&self) -> &ChemistryDef;

    /// Return the chemistry name.
    fn name(&self) -> String;

    /// Return the chemistry description.
    fn description(&self) -> String;

    /// Return whether this chemistry is OCM.
    fn is_ocm(&self) -> bool;

    /// Return whether this chemistry is RTL.
    fn is_rtl(&self) -> Option<bool>;

    /// Return the endedness of this chemistry.
    fn endedness(&self) -> Option<WhichEnd>;

    /// Convert `self` to a `Value`.
    fn to_value(&self) -> Value;
}

impl ChemistryDefsExt for ChemistryDefs {
    /// Return the library type of the only chemistry definition when there is
    /// only one, else the GEX library type.
    fn primary_library_type(&self) -> LibraryType {
        if let Ok((library_type, _)) = self.iter().exactly_one() {
            *library_type
        } else {
            LibraryType::Gex
        }
    }

    /// Return the only chemistry definition when there is only one.
    /// Return the GEX chemistry definition when there are multiple.
    /// Fail when there are multiple chemistry definitions and no GEX.
    fn primary(&self) -> &ChemistryDef {
        let library_type = self.primary_library_type();
        self.get(&library_type).unwrap_or_else(|| {
            panic!("no chemistry def found for primary library type {library_type:?}")
        })
    }

    /// Return a comma-separated list of the chemistry names.
    fn name(&self) -> String {
        self.iter()
            .sorted_by_key(|&(library_type, _)| library_type)
            .map(|(_, chem)| &chem.name)
            .unique()
            .join(", ")
    }

    /// Return a comma-separated list of the chemistry descriptions.
    fn description(&self) -> String {
        self.iter()
            .sorted_by_key(|&(library_type, _)| library_type)
            .map(|(_, chem)| &chem.description)
            .unique()
            .join(", ")
    }

    /// Return whether this chemistry is OCM.
    fn is_ocm(&self) -> bool {
        self.values()
            .map(ChemistryDef::is_ocm)
            .dedup()
            .exactly_one()
            .unwrap()
    }

    /// Return whether this chemistry is RTL.
    fn is_rtl(&self) -> Option<bool> {
        self.values()
            .filter_map(ChemistryDef::is_rtl)
            .dedup()
            .at_most_one()
            .unwrap()
    }

    /// Return the endedness of the chemistry.
    fn endedness(&self) -> Option<WhichEnd> {
        self.values()
            .filter_map(|x| x.endedness)
            .dedup()
            .at_most_one()
            .unwrap()
    }

    /// Convert `self` to a `Value`.
    fn to_value(&self) -> Value {
        serde_json::to_value(self).unwrap()
    }
}

#[derive(Serialize, Deserialize, Clone, PartialEq, Eq, Debug, MartianType)]
struct ReadDefs {
    strand: ReqStrand,
    endedness: Option<WhichEnd>,
    rna_read_type: WhichRead,
    rna_read_offset: usize,
    rna_read_length: Option<usize>,
    rna_read_min_length: Option<usize>,
    rna_read2_type: Option<WhichRead>,
    rna_read2_offset: Option<usize>,
    rna_read2_length: Option<usize>,
    rna_read2_min_length: Option<usize>,
    umi_read_type: WhichRead,
    umi_read_offset: usize,
    umi_read_length: usize,
    umi_read_min_length: Option<usize>,
    barcode_read_type: WhichRead,
    barcode_read_offset: usize,
    barcode_read_length: usize,
    right_probe_barcode_read_type: Option<WhichRead>,
    right_probe_barcode_read_offset: Option<usize>,
    right_probe_barcode_read_length: Option<usize>,
    right_probe_barcode_whitelist: Option<String>,
    right_probe_barcode_strand: Option<ReqStrand>,
    right_probe_barcode_kind: Option<BarcodeKind>,
}

/// An index scheme definition, used to build a custom chemistry definition.
#[derive(Serialize, Deserialize, Clone, PartialEq, Eq, Debug, MartianStruct)]
pub struct IndexScheme {
    name: String,
    read_defs: ReadDefs,
    barcode_extraction: Option<BarcodeExtraction>,
}

impl IndexScheme {
    /// Convert this IndexScheme to a ChemistryDef.
    /// Match logic from lib/python/puppy/argshim/lena.py, function `make_custom_chemistry_def`
    pub fn into_chemistry_def(self, barcode_whitelist: &str) -> Result<ChemistryDef> {
        let name = ChemistryName::Custom;
        let description = format!("custom: {}", self.name);
        let strandedness = self.read_defs.strand;
        let endedness = self.read_defs.endedness;

        // FIXME: CELLRANGER-8653 this is not a good long-term solution.
        // Better would be to allow searching for a whitelist in either the
        // regular or translation locations, and determine which is which based
        // on that. This would require ensuring that whitelists in each location
        // do not have naming collisions.
        let translation = matches!(
            barcode_whitelist,
            "3M-3pgex-may-2023_NXT" | "3M-february-2018_NXT"
        );

        let gel_bead_barcode = BarcodeReadComponent {
            read_type: self.read_defs.barcode_read_type,
            kind: BarcodeKind::GelBead,
            offset: self.read_defs.barcode_read_offset,
            length: self.read_defs.barcode_read_length,
            whitelist: WhitelistSpec::TxtFile {
                name: barcode_whitelist.into(),
                translation,
                strand: ReqStrand::Forward,
            },
        };

        let probe_barcode = if let Some(read_type) = self.read_defs.right_probe_barcode_read_type {
            let right_probe_barcode_whitelist =
                self.read_defs.right_probe_barcode_whitelist.unwrap();
            assert!(!right_probe_barcode_whitelist.is_empty());
            let strand = self
                .read_defs
                .right_probe_barcode_strand
                .unwrap_or_else(|| {
                    if read_type == WhichRead::R1 && !right_probe_barcode_whitelist.ends_with("-r1")
                    {
                        ReqStrand::Reverse
                    } else {
                        ReqStrand::Forward
                    }
                });
            let whitelist = WhitelistSpec::TxtFile {
                name: right_probe_barcode_whitelist,
                translation: true,
                strand,
            };

            let length = whitelist.as_source()?.barcode_seq_len()?;
            if let Some(right_probe_barcode_read_length) =
                self.read_defs.right_probe_barcode_read_length
            {
                assert_eq!(right_probe_barcode_read_length, length);
            }
            let bc_kind = self
                .read_defs
                .right_probe_barcode_kind
                .unwrap_or(BarcodeKind::RightProbe);
            Some(BarcodeReadComponent {
                read_type,
                kind: bc_kind,
                offset: self.read_defs.right_probe_barcode_read_offset.unwrap(),
                length,
                whitelist,
            })
        } else {
            None
        };

        if let Some(barcode_extraction) = self.barcode_extraction.as_ref() {
            match barcode_extraction {
                BarcodeExtraction::JointBc1Bc2 { .. } => {
                    // TODO: validate that we actually have an index scheme that looks like spatial
                }
                BarcodeExtraction::VariableMultiplexingBarcode { .. } => {
                    ensure!(
                        probe_barcode.is_some(),
                        "invalid index scheme: \
                        variable multiplexing barcode extraction strategy but does \
                        not have a probe barcode read component defined"
                    );
                }
            }
        }

        let barcode = std::iter::once(gel_bead_barcode)
            .chain(probe_barcode)
            .collect();

        let umi = vec![UmiReadComponent {
            read_type: self.read_defs.umi_read_type,
            offset: self.read_defs.umi_read_offset,
            length: self.read_defs.umi_read_length,
            min_length: self.read_defs.umi_read_min_length,
        }];

        let rna = RnaReadComponent {
            read_type: self.read_defs.rna_read_type,
            offset: self.read_defs.rna_read_offset,
            length: self.read_defs.rna_read_length,
            min_length: self.read_defs.rna_read_min_length,
        };

        let rna2 = self
            .read_defs
            .rna_read2_type
            .map(|read_type| RnaReadComponent {
                read_type,
                offset: self.read_defs.rna_read2_offset.unwrap(),
                length: self.read_defs.rna_read2_length,
                min_length: self.read_defs.rna_read2_min_length,
            });

        Ok(ChemistryDef {
            name,
            description,
            endedness,
            strandedness,
            barcode,
            umi,
            rna,
            rna2,
            barcode_extraction: self.barcode_extraction,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use insta::assert_json_snapshot;
    use strum::IntoEnumIterator;

    fn dynamic_whitelist_path(def: &ChemistryDef) -> &Path {
        let WhitelistSpec::DynamicTranslation {
            translation_whitelist_path,
        } = def
            .barcode
            .iter()
            .find(|x| x.is_probe())
            .unwrap()
            .whitelist()
        else {
            panic!("expected a dynamic translation whitelist");
        };
        translation_whitelist_path
    }

    #[test]
    fn test_hard_link_keeps_file_name() {
        let src_dir = tempfile::tempdir().unwrap();
        let dest_dir = tempfile::tempdir().unwrap();
        let src = src_dir.path().join("translation.tsv");
        std::fs::write(&src, "a\tb\tc\n").unwrap();

        let mut def = ChemistryDef::named(ChemistryName::MFRP_RNA);
        let probe = def.barcode.iter_mut().find(|x| x.is_probe()).unwrap();
        probe.whitelist = WhitelistSpec::DynamicTranslation {
            translation_whitelist_path: src,
        };
        let def = def.hard_link(dest_dir.path()).unwrap();
        assert_eq!(
            dynamic_whitelist_path(&def),
            dest_dir.path().join("translation.tsv")
        );
    }

    #[test]
    fn test_hard_link_dynamic_whitelists() {
        let src_dir = tempfile::tempdir().unwrap();
        let dest_dir = tempfile::tempdir().unwrap();
        let src = src_dir.path().join("translation.tsv");
        std::fs::write(&src, "a\tb\tc\n").unwrap();

        let mut def = ChemistryDef::named(ChemistryName::MFRP_RNA);
        let probe = def.barcode.iter_mut().find(|x| x.is_probe()).unwrap();
        probe.whitelist = WhitelistSpec::DynamicTranslation {
            translation_whitelist_path: src.clone(),
        };
        let def = def.hard_link_with_prefix(dest_dir.path(), "VDJ-T").unwrap();

        let expected = dest_dir.path().join("VDJ-T_translation.tsv");
        let WhitelistSpec::DynamicTranslation {
            translation_whitelist_path,
        } = def
            .barcode
            .iter()
            .find(|x| x.is_probe())
            .unwrap()
            .whitelist()
        else {
            panic!("expected a dynamic translation whitelist");
        };
        assert_eq!(translation_whitelist_path, &expected);

        // The link remains readable after the original is removed.
        drop(src_dir);
        assert_eq!(std::fs::read_to_string(expected).unwrap(), "a\tb\tc\n");
    }

    #[test]
    fn test_parse_auto() {
        assert_eq!(
            "threeprime".parse::<AutoChemistryName>().unwrap(),
            AutoChemistryName::ThreePrime
        );
        assert_eq!(
            "SC3P_auto".parse::<AutoChemistryName>().unwrap(),
            AutoChemistryName::ThreePrime
        );
    }

    #[test]
    fn test_standard_chemistry_defs() {
        for chem_name in ChemistryName::iter().filter(|name| {
            *name != ChemistryName::Custom
                && *name != ChemistryName::VdjR1
                && *name != ChemistryName::AtacV1
        }) {
            println!("Testing {chem_name}");
            let _ = ChemistryDef::named(chem_name);
        }
    }

    #[test]
    fn test_index_scheme_to_chemistry_def() {
        let index_scheme = IndexScheme {
            name: "MFRP (probeBC at R2:69)".to_string(),
            read_defs: ReadDefs {
                strand: ReqStrand::Reverse,
                endedness: Some(WhichEnd::ThreePrime),
                barcode_read_type: WhichRead::R1,
                barcode_read_length: 16,
                barcode_read_offset: 0,
                right_probe_barcode_read_type: Some(WhichRead::R2),
                right_probe_barcode_whitelist: Some(
                    "probe-barcodes-fixed-rna-profiling-rna".to_string(),
                ),
                right_probe_barcode_read_offset: Some(68),
                right_probe_barcode_read_length: None,
                right_probe_barcode_strand: None,
                right_probe_barcode_kind: None,
                rna_read_type: WhichRead::R2,
                rna_read_offset: 0,
                rna_read_length: Some(50),
                rna_read_min_length: Some(50),
                rna_read2_type: None,
                rna_read2_offset: None,
                rna_read2_length: None,
                rna_read2_min_length: None,
                umi_read_type: WhichRead::R1,
                umi_read_offset: 16,
                umi_read_length: 12,
                umi_read_min_length: Some(10),
            },
            barcode_extraction: None,
        };
        assert_eq!(
            index_scheme
                .into_chemistry_def("737K-fixed-rna-profiling")
                .unwrap(),
            ChemistryDef {
                name: ChemistryName::Custom,
                description: "custom: MFRP (probeBC at R2:69)".to_string(),
                barcode_extraction: None,
                ..ChemistryDef::named(ChemistryName::MFRP_RNA)
            }
        );
    }

    #[test]
    fn test_display_impl() {
        assert_eq!(AutoChemistryName::Count.to_string(), "auto");
        assert_eq!(ChemistryName::VdjPE.to_string(), "SCVDJ");
    }

    #[test]
    fn test_auto_or_refined_chemistry() {
        assert_eq!(
            "auto".parse::<AutoOrRefinedChemistry>().unwrap(),
            AutoOrRefinedChemistry::Auto(AutoChemistryName::Count)
        );
        assert_eq!(
            "SCVDJ".parse::<AutoOrRefinedChemistry>().unwrap(),
            AutoOrRefinedChemistry::Refined(ChemistryName::VdjPE)
        );
        assert!("boo".parse::<AutoOrRefinedChemistry>().is_err());
    }

    #[test]
    fn test_serde_auto_or_refined_chem() {
        use AutoOrRefinedChemistry::{Auto, Refined};
        assert_eq!(
            serde_json::to_string(&Auto(AutoChemistryName::Count)).unwrap(),
            serde_json::to_string("auto").unwrap()
        );
        assert_eq!(
            serde_json::to_string(&Refined(ChemistryName::VdjPE)).unwrap(),
            serde_json::to_string("SCVDJ").unwrap()
        );
        assert_eq!(
            serde_json::from_str::<AutoOrRefinedChemistry>(r#""threeprime""#).unwrap(),
            Auto(AutoChemistryName::ThreePrime)
        );
        assert_eq!(
            serde_json::from_str::<AutoOrRefinedChemistry>(r#""SC3Pv3-polyA""#).unwrap(),
            Refined(ChemistryName::ThreePrimeV3PolyA)
        );
    }

    #[test]
    fn test_martian_type_auto_or_refined_chem() {
        assert_eq!(
            AutoOrRefinedChemistry::as_martian_primary_type(),
            MartianPrimaryType::Str
        );
    }

    #[test]
    fn test_from_auto() {
        for auto_chem in AutoChemistryName::iter() {
            let c: AutoOrRefinedChemistry = auto_chem.into();
            assert_eq!(c, AutoOrRefinedChemistry::Auto(auto_chem));
        }
    }

    #[test]
    fn test_from_refined() {
        for chem in ChemistryName::iter() {
            let c: AutoOrRefinedChemistry = chem.into();
            assert_eq!(c, AutoOrRefinedChemistry::Refined(chem));
        }
    }

    #[test]
    fn test_min_read_length() {
        use ChemistryName::{
            FivePrimeHT, FivePrimePE, FivePrimeR1, FivePrimeR2, ThreePrimeV1, ThreePrimeV2,
            ThreePrimeV3HTPolyA, ThreePrimeV3PolyA, VdjPE, VdjR2,
        };
        use WhichRead::{I1, R1, R2};
        assert_eq!(ChemistryDef::named(ThreePrimeV1).min_read_length(I1), 14);
        assert_eq!(ChemistryDef::named(ThreePrimeV1).min_read_length(R1), 25);
        assert_eq!(ChemistryDef::named(ThreePrimeV1).min_read_length(R2), 10);

        assert_eq!(ChemistryDef::named(ThreePrimeV2).min_read_length(R1), 26);
        assert_eq!(ChemistryDef::named(ThreePrimeV2).min_read_length(R2), 25);

        assert_eq!(
            ChemistryDef::named(ThreePrimeV3PolyA).min_read_length(R1),
            26
        );
        assert_eq!(
            ChemistryDef::named(ThreePrimeV3PolyA).min_read_length(R2),
            25
        );

        assert_eq!(
            ChemistryDef::named(ThreePrimeV3HTPolyA).min_read_length(R1),
            26
        );
        assert_eq!(
            ChemistryDef::named(ThreePrimeV3HTPolyA).min_read_length(R2),
            25
        );

        assert_eq!(ChemistryDef::named(FivePrimeR1).min_read_length(R1), 66);
        assert_eq!(ChemistryDef::named(FivePrimeR1).min_read_length(R2), 0);

        assert_eq!(ChemistryDef::named(FivePrimeR2).min_read_length(R1), 26);
        assert_eq!(ChemistryDef::named(FivePrimeR2).min_read_length(R2), 25);

        assert_eq!(ChemistryDef::named(FivePrimeHT).min_read_length(R1), 26);
        assert_eq!(ChemistryDef::named(FivePrimeHT).min_read_length(R2), 25);

        assert_eq!(ChemistryDef::named(FivePrimePE).min_read_length(R1), 81);
        assert_eq!(ChemistryDef::named(FivePrimePE).min_read_length(R2), 25);

        assert_eq!(ChemistryDef::named(VdjPE).min_read_length(R1), 66);
        assert_eq!(ChemistryDef::named(VdjPE).min_read_length(R2), 25);

        assert_eq!(ChemistryDef::named(VdjR2).min_read_length(R1), 26);
        assert_eq!(ChemistryDef::named(VdjR2).min_read_length(R2), 25);
    }

    #[test]
    fn test_chem_json_report() {
        assert_json_snapshot!(
            ChemistryDef::named(ChemistryName::ThreePrimeV3PolyA).to_json_reporter()
        );
    }

    #[test]
    fn test_vec_to_construct_1() {
        let barcode = vec![BarcodeReadComponent {
            read_type: WhichRead::R1,
            kind: BarcodeKind::GelBead,
            offset: 0,
            length: 16,
            whitelist: WhitelistSpec::TxtFile {
                name: "737K-august-2016".to_string(),
                translation: false,
                strand: ReqStrand::Forward,
            },
        }];
        assert_eq!(
            bc_vec_to_construct(&barcode),
            BarcodeConstruct::GelBeadOnly(&barcode[0])
        );
    }

    #[test]
    fn test_vec_to_construct_2() {
        let barcode = vec![
            BarcodeReadComponent {
                read_type: WhichRead::R1,
                kind: BarcodeKind::GelBead,
                offset: 0,
                length: 16,
                whitelist: WhitelistSpec::TxtFile {
                    name: "737K-august-2016".to_string(),
                    translation: false,
                    strand: ReqStrand::Forward,
                },
            },
            BarcodeReadComponent {
                read_type: WhichRead::R2,
                kind: BarcodeKind::RightProbe,
                offset: 40,
                length: 8,
                whitelist: WhitelistSpec::TxtFile {
                    name: "turtle-scheme1a-right".to_string(),
                    translation: true,
                    strand: ReqStrand::Forward,
                },
            },
        ];
        assert_eq!(
            bc_vec_to_construct(&barcode),
            BarcodeConstruct::new_gel_bead_and_probe(&barcode[0], &barcode[1])
        );
    }

    #[test]
    #[should_panic]
    fn test_vec_to_construct_3() {
        let barcode = vec![
            BarcodeReadComponent {
                read_type: WhichRead::R1,
                kind: BarcodeKind::GelBead,
                offset: 0,
                length: 16,
                whitelist: WhitelistSpec::TxtFile {
                    name: "737K-august-2016".to_string(),
                    translation: false,
                    strand: ReqStrand::Forward,
                },
            },
            BarcodeReadComponent {
                read_type: WhichRead::R2,
                kind: BarcodeKind::LeftProbe,
                offset: 0,
                length: 8,
                whitelist: WhitelistSpec::TxtFile {
                    name: "turtle-scheme1a-left".to_string(),
                    translation: true,
                    strand: ReqStrand::Forward,
                },
            },
            BarcodeReadComponent {
                read_type: WhichRead::R2,
                kind: BarcodeKind::RightProbe,
                offset: 40,
                length: 8,
                whitelist: WhitelistSpec::TxtFile {
                    name: "turtle-scheme1a-right".to_string(),
                    translation: true,
                    strand: ReqStrand::Forward,
                },
            },
        ];
        bc_vec_to_construct(&barcode);
    }

    #[test]
    fn test_vec_to_construct_2_spatial() {
        let barcode = vec![
            BarcodeReadComponent {
                read_type: WhichRead::R1,
                kind: BarcodeKind::SpotSegment,
                offset: 35,
                length: 7,
                whitelist: WhitelistSpec::TxtFile {
                    name: "omni-part1.txt".to_string(),
                    translation: false,
                    strand: ReqStrand::Forward,
                },
            },
            BarcodeReadComponent {
                read_type: WhichRead::R1,
                kind: BarcodeKind::SpotSegment,
                offset: 49,
                length: 7,
                whitelist: WhitelistSpec::TxtFile {
                    name: "omni-part2.txt".to_string(),
                    translation: false,
                    strand: ReqStrand::Forward,
                },
            },
        ];

        assert_eq!(
            bc_vec_to_construct(&barcode),
            BarcodeConstruct::SpatialSegmented([&barcode[0], &barcode[1]])
        );
    }

    #[test]
    #[should_panic]
    fn test_vec_to_construct_illegal_1() {
        let barcode = vec![];
        bc_vec_to_construct(&barcode);
    }

    #[test]
    #[should_panic]
    fn test_vec_to_construct_illegal_2() {
        let barcode = vec![
            BarcodeReadComponent {
                read_type: WhichRead::R1,
                kind: BarcodeKind::GelBead,
                offset: 0,
                length: 16,
                whitelist: WhitelistSpec::TxtFile {
                    name: "737K-august-2016".to_string(),
                    translation: false,
                    strand: ReqStrand::Forward,
                },
            },
            BarcodeReadComponent {
                read_type: WhichRead::R1,
                kind: BarcodeKind::GelBead,
                offset: 16,
                length: 16,
                whitelist: WhitelistSpec::TxtFile {
                    name: "737K-august-2016".to_string(),
                    translation: false,
                    strand: ReqStrand::Forward,
                },
            },
        ];
        bc_vec_to_construct(&barcode);
    }

    #[test]
    #[should_panic]
    fn test_vec_to_construct_illegal_3() {
        let barcode = vec![
            BarcodeReadComponent {
                read_type: WhichRead::R2,
                kind: BarcodeKind::RightProbe,
                offset: 0,
                length: 16,
                whitelist: WhitelistSpec::TxtFile {
                    name: "turtle-scheme1-right".to_string(),
                    translation: true,
                    strand: ReqStrand::Forward,
                },
            },
            BarcodeReadComponent {
                read_type: WhichRead::R2,
                kind: BarcodeKind::RightProbe,
                offset: 16,
                length: 16,
                whitelist: WhitelistSpec::TxtFile {
                    name: "turtle-scheme1-right".to_string(),
                    translation: true,
                    strand: ReqStrand::Forward,
                },
            },
        ];
        bc_vec_to_construct(&barcode);
    }

    #[test]
    fn test_whitelist_spec() {
        assert_eq!(
            serde_json::from_str::<WhitelistSpec>(
                r#"{
                    "name": "3M-february-2018_TRU"
                }"#,
            )
            .unwrap(),
            WhitelistSpec::TxtFile {
                name: "3M-february-2018_TRU".into(),
                translation: false,
                strand: ReqStrand::Forward,
            }
        );

        assert_eq!(
            serde_json::from_str::<WhitelistSpec>(
                r#"{
                    "name": "3M-february-2018_TRU",
                    "translation": false
                }"#,
            )
            .unwrap(),
            WhitelistSpec::TxtFile {
                name: "3M-february-2018_TRU".into(),
                translation: false,
                strand: ReqStrand::Forward,
            }
        );

        assert_eq!(
            serde_json::from_str::<WhitelistSpec>(
                r#"{
                    "name": "3M-february-2018_TRU",
                    "translation": true
                }"#,
            )
            .unwrap(),
            WhitelistSpec::TxtFile {
                name: "3M-february-2018_TRU".into(),
                translation: true,
                strand: ReqStrand::Forward,
            }
        );

        assert_eq!(
            serde_json::from_str::<WhitelistSpec>(
                r#"{
                    "slide": "heildelberg_build2",
                    "part": "bc1"
                }"#,
            )
            .unwrap(),
            WhitelistSpec::SlideFile {
                slide: "heildelberg_build2".into(),
                part: slide_design::OligoPart::Bc1,
            }
        );
    }

    #[test]
    fn test_umi_spec() {
        assert_eq!(
            serde_json::from_str::<UmiReadComponent>(
                r#"{
                    "length": 12,
                    "min_length": 10,
                    "offset": 16,
                    "read_type": "R1"
                }"#,
            )
            .unwrap(),
            UmiReadComponent {
                read_type: WhichRead::R1,
                length: 12,
                min_length: Some(10),
                offset: 16,
            }
        );
    }
}
