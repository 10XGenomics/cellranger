//! Shared library-row types and Universal-format header constants used by
//! both the multi config `[libraries]` parser and the Space Ranger
//! `--libraries` CSV ingestion path.
//!
//! These types describe a single sequencing library at the "Universal" level
//! of detail — platform, read path, feature type, and the originating
//! sequencer's data layout (`DataType`). The Space Ranger `--libraries`
//! Universal-format file parser lives at [`crate::spatial_libraries`];
//! multi config's `[libraries]` section parser builds the same `Library`
//! rows directly from a parsed multi-config `Section`.

use crate::chemistry::AutoOrRefinedChemistry;
use crate::sample_def::{FastqMode, SampleDef};
use crate::types::{SequencingPlatform, VdjChainType};
use crate::{FeatureBarcodeType, LibraryType};
use anyhow::{Result, anyhow, bail, ensure};
use metric::{TxHashMap, TxHashSet};
use regex::Regex;
use serde::{Deserialize, Serialize};
use std::str::FromStr;
use universal_io::UniversalPath;

/// CSV header for platform column.
pub const PLATFORM: &str = "platform";

/// CSV header for read_path column.
pub const READ_PATH: &str = "read_path";

/// CSV header for feature_types column.
pub const FEATURE_TYPES: &str = "feature_types";

/// CSV header for fastq_id column.
pub const FASTQ_ID: &str = "fastq_id";

/// CSV header for physical_library_id column.
pub const PHYSICAL_LIBRARY_ID: &str = "physical_library_id";

/// CSV header for lanes column.
pub const LANES: &str = "lanes";

/// CSV header for subsample_rate column.
pub const SUBSAMPLE_RATE: &str = "subsample_rate";

/// CSV header for chemistry column.
pub const CHEMISTRY: &str = "chemistry";

/// Required headers for the Universal libraries CSV format.
pub const LIBS_ANY_REQ_HDRS: &[&str] = &[PLATFORM, READ_PATH, FEATURE_TYPES];

/// Optional headers for the multi config `[libraries]` Universal format.
pub const LIBS_ANY_OPT_HDRS: &[&str] = &[
    FASTQ_ID,
    PHYSICAL_LIBRARY_ID,
    LANES,
    SUBSAMPLE_RATE,
    CHEMISTRY,
];

/// Optional headers for the Universal libraries CSV format as accepted by the
/// Space Ranger `--libraries` parser.
pub const LIBS_SPATIAL_OPT_HDRS: &[&str] = &[FASTQ_ID, PHYSICAL_LIBRARY_ID, LANES];

/// Specifies which lanes to use.
/// TODO: Use `LaneSpec` here.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(from = "Option<Vec<usize>>", into = "Option<Vec<usize>>")]
pub enum Lanes {
    /// Use all lanes.
    Any,
    /// Use the specified lanes.
    Lanes(Vec<usize>),
}

impl Lanes {
    /// Check if this lane specification overlaps with another.
    pub fn overlaps(&self, other: &Lanes) -> bool {
        use self::Lanes::{Any, Lanes};
        match (self, other) {
            (Any, _) | (_, Any) => true,
            (Lanes(l1), Lanes(l2)) => {
                let l1: TxHashSet<_> = l1.iter().copied().collect();
                let l2: TxHashSet<_> = l2.iter().copied().collect();
                // if the intersection isn't empty, we overlap
                l1.intersection(&l2).count() > 0
            }
        }
    }
}

impl From<Option<Vec<usize>>> for Lanes {
    fn from(o: Option<Vec<usize>>) -> Self {
        match o {
            None => Lanes::Any,
            Some(ls) => Lanes::Lanes(ls),
        }
    }
}

impl From<Lanes> for Option<Vec<usize>> {
    fn from(val: Lanes) -> Option<Vec<usize>> {
        match val {
            Lanes::Any => None,
            Lanes::Lanes(ls) => Some(ls),
        }
    }
}

/// subsample_rate
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(transparent)]
pub struct SubsampleRate(pub f64);

/// How should we interpret the data in the source directory?
#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
pub enum DataType {
    /// FASTQ files from `bcl2fastq`
    Bcl2Fastq {
        /// The FASTQ ID.
        fastq_id: String,
        /// Which lanes to use.
        lanes: Lanes,
        /// Fastq ID might be edited to handle case of duplicate fastq IDs referring to different data.
        ilmn_fastq_id: Option<String>,
    },
    /// FASTQ files from `BclProcessor`
    BclProcessor {
        /// Sample index sequences.
        sample_indices: Vec<String>,
        /// Which lanes to use.
        lanes: Lanes,
    },
    /// Long-read files with additional specifications.
    LongRead {
        /// The sequencing data format.
        format: SequencingDataFormat,
    },
}

/// Known sequencing data formats.
#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
pub enum SequencingDataFormat {
    /// Expect to read FASTQ files.
    Fastq,
    /// Expect to read BAM files.
    Bam,
}

/// One row of the section [libraries].
#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
pub struct Library {
    /// Physical library identifier.
    pub physical_library_id: String,
    /// The feature type of the library.
    pub feature_type: LibraryType,
    /// Subsample rate for downsampling reads.
    pub subsample_rate: Option<SubsampleRate>,
    /// Chemistry specification.
    pub chemistry: Option<AutoOrRefinedChemistry>,
    /// Path to the read files.
    pub read_path: UniversalPath,
    /// Sequencing platform.
    pub platform: SequencingPlatform,
    /// Data type describing the source files.
    pub data_type: DataType,
}

impl Library {
    /// Return true if the library is CMO.
    pub fn is_multiplexing(&self) -> bool {
        self.feature_type == LibraryType::Cellplex
    }

    /// Return true if the library is VDJ.
    pub fn is_vdj(&self) -> bool {
        self.feature_type.is_vdj()
    }

    /// Return true if the library is antigen.
    pub fn is_antigen(&self) -> bool {
        self.feature_type.is_fb_type(FeatureBarcodeType::Antigen)
    }

    /// Return true if the library is GEX.
    pub fn is_gex(&self) -> bool {
        self.feature_type.is_gex()
    }

    /// Return true if the library is CRISPR.
    pub fn is_crispr(&self) -> bool {
        self.feature_type.is_fb_type(FeatureBarcodeType::Crispr)
    }

    /// Return true if the manual chemistry is RTL.
    pub fn is_rtl(&self) -> bool {
        matches!(self.chemistry, Some(AutoOrRefinedChemistry::Refined(chem)) if chem.is_rtl() == Some(true))
    }

    /// Return true if the sequencing data from these two libraries overlap.
    pub fn overlaps(&self, other: &Library) -> bool {
        if self.read_path != other.read_path {
            return false;
        }
        match &self.data_type {
            DataType::Bcl2Fastq {
                fastq_id,
                lanes,
                ilmn_fastq_id,
            } => {
                let DataType::Bcl2Fastq {
                    fastq_id: fastq_id1,
                    lanes: lanes1,
                    ilmn_fastq_id: ilmn_fastq_id1,
                } = &other.data_type
                else {
                    return false;
                };
                let fastq_id1 = ilmn_fastq_id1.as_ref().unwrap_or(fastq_id1);
                let fastq_id = ilmn_fastq_id.as_ref().unwrap_or(fastq_id);
                if fastq_id1 != fastq_id {
                    return false;
                }
                lanes1.overlaps(lanes)
            }
            DataType::BclProcessor {
                sample_indices,
                lanes,
            } => {
                let DataType::BclProcessor {
                    sample_indices: sample_indices1,
                    lanes: lanes1,
                } = &other.data_type
                else {
                    return false;
                };
                // Check for overlap between sample indices.
                if sample_indices.iter().all(|i| !sample_indices1.contains(i)) {
                    return false;
                }
                // Some index overlap - only a problem if there is lanes overlap.
                lanes1.overlaps(lanes)
            }
            DataType::LongRead { format } => {
                let DataType::LongRead { format: format1 } = &other.data_type else {
                    return false;
                };
                format == format1
            }
        }
    }

    /// Convert to `SampleDef`, leaving the platform undeclared.
    pub fn to_sample_def(&self) -> SampleDef {
        self.build_sample_def(None)
    }

    /// Convert to `SampleDef`, recording this library's platform as user-declared.
    pub fn to_sample_def_with_declared_platform(&self) -> SampleDef {
        self.build_sample_def(Some(self.platform))
    }

    fn build_sample_def(&self, declared_platform: Option<SequencingPlatform>) -> SampleDef {
        let library_type = Some({
            // CELLRANGER-7889: this was previously an domain boundary where all
            // VDJ chain types would be collapsed down into a single "VDJ" type.
            // Retain this invariant for the moment by collapsing all VDJ chain types
            // down to Auto.
            let library_type = self.feature_type;
            if library_type.is_vdj() {
                LibraryType::VdjAuto
            } else {
                library_type
            }
        });
        let gem_group = Some(1);
        match &self.data_type {
            DataType::Bcl2Fastq {
                fastq_id,
                lanes,
                ilmn_fastq_id,
            } => {
                let sample_name = match ilmn_fastq_id {
                    Some(orig) => orig.clone(),
                    None => fastq_id.clone(),
                };
                SampleDef {
                    fastq_mode: FastqMode::ILMN_BCL2FASTQ,
                    gem_group,
                    lanes: lanes.clone().into(),
                    library_type,
                    r1_length: None,
                    r2_length: None,
                    read_path: self.read_path.clone(),
                    sample_indices: None,
                    sample_names: Some(vec![sample_name]),
                    subsample_rate: self.subsample_rate.map(|sr| sr.0),
                    fastq_id: Some(fastq_id.clone()),
                    declared_platform,
                }
            }
            DataType::BclProcessor {
                sample_indices,
                lanes,
            } => {
                // Heuristic to use the flowcell id as the fastq_id based on how internal fastqs
                // are along paths like:
                // /somepath/pipestances/HKWWVDSXC/BCL_PROCESSOR_PD/...
                // This works on the path's string form whether it is local or
                // remote.
                let pattern = r"([^/]+)/BCL_PROCESSOR_PD";
                let re = Regex::new(pattern).unwrap();

                let flow_cell_id = re
                    .captures(&self.read_path.to_string())
                    .and_then(|caps| caps.get(1).map(|m| String::from(m.as_str())));
                SampleDef {
                    fastq_mode: FastqMode::BCL_PROCESSOR,
                    gem_group,
                    lanes: lanes.clone().into(),
                    library_type,
                    r1_length: None,
                    r2_length: None,
                    read_path: self.read_path.clone(),
                    sample_indices: Some(sample_indices.clone()),
                    sample_names: None,
                    subsample_rate: self.subsample_rate.map(|sr| sr.0),
                    fastq_id: flow_cell_id,
                    declared_platform,
                }
            }
            DataType::LongRead { format: _format } => SampleDef {
                // TODO: use the format spec here instead of platform, SampleDef
                // shouldn't know about platforms
                fastq_mode: self.platform.fastq_mode(),
                gem_group,
                lanes: None,
                library_type,
                r1_length: None,
                r2_length: None,
                read_path: self.read_path.clone(),
                sample_indices: None,
                sample_names: None,
                subsample_rate: self.subsample_rate.map(|sr| sr.0),
                fastq_id: None,
                declared_platform,
            },
        }
    }
}

/// Per-row platform/library-type compatibility check.
///
/// Long-read platforms (ONT, PacBio) are only supported with Gene Expression
/// libraries. SBX additionally excludes VDJ and Custom feature barcoding
/// libraries. Illumina is unrestricted here -- not because every library
/// type is settled policy for it, but because it isn't yet gated by library
/// type in CS.
pub fn validate_platform_for_library_type(
    platform: SequencingPlatform,
    library_type: LibraryType,
) -> Result<()> {
    if matches!(
        platform,
        SequencingPlatform::OxfordNanopore | SequencingPlatform::PacBio
    ) {
        ensure!(
            library_type.is_gex(),
            "TXRNGR10108: [libraries] Only Gene Expression libraries are supported with ONT or \
             PacBio platforms. {}",
            crate::ERROR_CODE_INFO,
        );
    }
    if platform == SequencingPlatform::Sbx {
        ensure!(
            !library_type.is_vdj() && library_type != LibraryType::Custom,
            "TXRNGR10136: [libraries] VDJ and Custom feature barcoding libraries are not \
             supported on the SBX platform. {}",
            crate::ERROR_CODE_INFO,
        );
    }
    Ok(())
}

/// Per-row chemistry/platform compatibility check.
///
/// Only SBX is restricted: only a subset of (chemistry, library_type) pairs
/// are on-market supported on SBX (see [`crate::is_supported_on_sbx`]).
/// Every other platform accepts any chemistry here -- not because that's
/// settled policy, but because those platforms aren't yet gated by
/// chemistry in CS. Auto chemistries are always accepted here since they
/// are resolved later, during chemistry detection.
pub fn validate_chemistry_for_platform(
    platform: SequencingPlatform,
    chemistry: AutoOrRefinedChemistry,
    library_type: LibraryType,
) -> Result<()> {
    if platform != SequencingPlatform::Sbx {
        return Ok(());
    }
    let AutoOrRefinedChemistry::Refined(chemistry) = chemistry else {
        return Ok(());
    };
    ensure!(
        crate::is_supported_on_sbx(chemistry, library_type),
        "TXRNGR10133: [libraries] Chemistry {chemistry} is not supported for {library_type} \
         libraries on the SBX platform. {}",
        crate::ERROR_CODE_INFO,
    );
    Ok(())
}

/// Cross-row uniformity check: all Gene Expression libraries must share a
/// single sequencing platform.
///
/// Shared between the multi config `[libraries]` preflight and the Space
/// Ranger `--libraries` CSV ingestion path.
pub fn validate_gex_platforms_uniform<S: std::hash::BuildHasher>(
    gex_platforms: &std::collections::HashSet<SequencingPlatform, S>,
) -> Result<()> {
    ensure!(
        gex_platforms.len() <= 1,
        "TXRNGR10109: [libraries] All Gene Expression libraries must use the same sequencing \
         platform. {}",
        crate::ERROR_CODE_INFO,
    );
    Ok(())
}

/// Wrapper type for case-insensitive parsing of the `feature_types` column.
pub struct ParseFeatureType(pub LibraryType);

impl FromStr for ParseFeatureType {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Ok(ParseFeatureType(match s.to_ascii_lowercase().as_str() {
            "gene expression" => LibraryType::Gex,
            "vdj" => LibraryType::VdjAuto,
            "vdj-t" => LibraryType::Vdj(VdjChainType::VdjT),
            "vdj-t-gd" => LibraryType::Vdj(VdjChainType::VdjTGD),
            "vdj-b" => LibraryType::Vdj(VdjChainType::VdjB),
            "antibody capture" => LibraryType::Antibody,
            "multiplexing capture" => LibraryType::Cellplex,
            "crispr guide capture" => LibraryType::Crispr,
            "antigen capture" => LibraryType::Antigen,
            "custom" => LibraryType::Custom,
            _ => bail!("unknown feature_type '{s}'"),
        }))
    }
}

/// The `physical_library_id` assigned to a library of type `ft` when none is
/// given: `{short}_1`. Every library of a type in a single-GEM-well run gets
/// this id, matching the `(gem_group, library_type)` grouping of the legacy
/// count/vdj pipelines.
pub fn default_physical_library_id(ft: LibraryType) -> String {
    format!("{}_1", library_type_short(ft))
}

/// Short identifier prefix for the given library type, used to auto-generate
/// `physical_library_id` values when the column is omitted from a libraries
/// CSV row.
pub fn library_type_short(ft: LibraryType) -> &'static str {
    match ft {
        LibraryType::Gex => "GEX",
        LibraryType::FeatureBarcodes(fb) => {
            #[allow(clippy::enum_glob_use)]
            use FeatureBarcodeType::*;
            match fb {
                Antibody => "ABC",
                Antigen => "AGC",
                Crispr => "CGC",
                Custom => "CUST",
                Multiplexing => "CMO",
            }
        }
        LibraryType::Vdj(ct) => {
            #[allow(clippy::enum_glob_use)]
            use VdjChainType::*;
            match ct {
                Auto => "VDJ",
                VdjT => "VDJT",
                VdjB => "VDJB",
                VdjTGD => "VDJTGD",
            }
        }
        LibraryType::Atac => unreachable!(),
    }
}

/// Build the `DataType` for a Universal libraries CSV row based on platform.
///
/// Mirrors the platform → data_type mapping at
/// `multi/src/config/mod.rs` (Universal format branch). For Illumina rows,
/// `fastq_id` is required and may be transparently renamed when the same
/// id has been used by a previous row in the file (tracked via
/// `fastq_id_counts`, so duplicate ids stay distinct but the original is
/// preserved as `ilmn_fastq_id` for downstream bcl2fastq matching).
pub fn data_type_for_row(
    platform: SequencingPlatform,
    fastq_id: Option<String>,
    lanes: Lanes,
    fastq_id_counts: &mut TxHashMap<String, usize>,
) -> Result<DataType> {
    Ok(match platform {
        SequencingPlatform::Illumina => {
            let mut fastq_id = fastq_id
                .ok_or_else(|| anyhow!("missing required field '{FASTQ_ID}' for platform=ilmn"))?;
            let mut ilmn_fastq_id = None;
            let count = fastq_id_counts.entry(fastq_id.clone()).or_insert(0);
            *count += 1;
            if *count > 1 {
                ilmn_fastq_id = Some(fastq_id.clone());
                fastq_id = format!("{fastq_id} ({count})");
            }
            DataType::Bcl2Fastq {
                fastq_id,
                ilmn_fastq_id,
                lanes,
            }
        }
        SequencingPlatform::OxfordNanopore | SequencingPlatform::PacBio => DataType::LongRead {
            format: SequencingDataFormat::Bam,
        },
        SequencingPlatform::Sbx => DataType::LongRead {
            format: SequencingDataFormat::Fastq,
        },
        SequencingPlatform::Ultima => {
            todo!("library specifications for additional sequencers");
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemistry::{AutoChemistryName, ChemistryName};

    #[test]
    fn test_validate_chemistry_for_platform_sbx_auto_always_ok() {
        // Auto chemistries are resolved later, during detection, so they
        // must never be rejected here.
        assert!(
            validate_chemistry_for_platform(
                SequencingPlatform::Sbx,
                AutoOrRefinedChemistry::Auto(AutoChemistryName::Count),
                LibraryType::Gex,
            )
            .is_ok()
        );
    }

    #[test]
    fn test_validate_chemistry_for_platform_sbx_supported() {
        assert!(
            validate_chemistry_for_platform(
                SequencingPlatform::Sbx,
                AutoOrRefinedChemistry::Refined(ChemistryName::SFRP),
                LibraryType::Gex,
            )
            .is_ok()
        );
    }

    #[test]
    fn test_validate_chemistry_for_platform_sbx_unsupported() {
        let err = validate_chemistry_for_platform(
            SequencingPlatform::Sbx,
            AutoOrRefinedChemistry::Refined(ChemistryName::MFRP_RNA_R1),
            LibraryType::Antibody,
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("MFRP-RNA-R1"), "{err}");
        assert!(err.contains("Antibody"), "{err}");
        assert!(err.contains("SBX"), "{err}");
    }

    #[test]
    fn test_validate_platform_for_library_type_sbx_rejects_vdj_and_custom() {
        assert!(
            validate_platform_for_library_type(SequencingPlatform::Sbx, LibraryType::VdjAuto)
                .is_err()
        );
        assert!(
            validate_platform_for_library_type(SequencingPlatform::Sbx, LibraryType::Custom)
                .is_err()
        );
    }
}
