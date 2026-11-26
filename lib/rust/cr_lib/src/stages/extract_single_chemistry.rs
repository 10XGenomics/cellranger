//! Martian stage EXTRACT_SINGLE_CHEMISTRY.
//! This is a utility stage to extract a single pre-declared library type from
//! the map of chemistries produced by DETECT_CHEMISTRY. If no library type is
//! provided, the stage asserts that only a single chemistry is present and
//! returns it.
//!
//! This is a shim to accomodate code written from when DETECT_CHEMISTRY only
//! produced a single output, and ideally should be eliminated from the pipeline
//! through long-term refactoring.

use anyhow::{Result, anyhow};
use cr_types::{ChemistryDef, ChemistryDefs, LibraryType, SequencingPlatform};
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use metric::TxHashMap;
use serde::{Deserialize, Serialize};

#[derive(Clone, Deserialize, MartianStruct)]
pub struct Inputs {
    pub chemistry_defs: ChemistryDefs,
    pub config_declared_platforms: TxHashMap<LibraryType, SequencingPlatform>,
    pub library_to_extract: Option<LibraryType>,
}

#[derive(Serialize, Deserialize, MartianStruct)]
pub struct Outputs {
    pub chemistry_def: ChemistryDef,
    /// The platform the user explicitly declared for the extracted library, if any.
    pub config_declared_platform: Option<SequencingPlatform>,
}

/// Select the user-declared platform of the extracted library. With no explicit
/// library, at most one platform may be declared. Returns `None` if none was declared.
fn select_declared_platform(
    declared: &TxHashMap<LibraryType, SequencingPlatform>,
    library_to_extract: Option<LibraryType>,
) -> Result<Option<SequencingPlatform>> {
    match library_to_extract {
        Some(library_type) => Ok(declared.get(&library_type).copied()),
        None => declared
            .values()
            .copied()
            .dedup()
            .at_most_one()
            .map_err(|e| anyhow!("multiple declared platforms: {e}")),
    }
}

/// Martian stage EXTRACT_SINGLE_CHEMISTRY
pub struct ExtractSingleChemistry;

#[make_mro(volatile = strict)]
impl MartianMain for ExtractSingleChemistry {
    type StageInputs = Inputs;
    type StageOutputs = Outputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let (chemistry_def, config_declared_platform) =
            if let Some(library_to_extract) = args.library_to_extract {
                let chemistry_def = args
                    .chemistry_defs
                    .get(&library_to_extract)
                    .ok_or_else(|| anyhow!("no chemistry for {library_to_extract} is present"))?
                    .clone();
                (
                    chemistry_def,
                    select_declared_platform(
                        &args.config_declared_platforms,
                        Some(library_to_extract),
                    )?,
                )
            } else {
                (
                    args.chemistry_defs.into_values().dedup().exactly_one()?,
                    select_declared_platform(&args.config_declared_platforms, None)?,
                )
            };
        let chemistry_def = chemistry_def.hard_link(rover.files_path())?;
        Ok(Self::StageOutputs {
            chemistry_def,
            config_declared_platform,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn declared(
        entries: &[(LibraryType, SequencingPlatform)],
    ) -> TxHashMap<LibraryType, SequencingPlatform> {
        entries.iter().copied().collect()
    }

    #[test]
    fn test_undeclared_platform_is_none() {
        let empty = declared(&[]);
        assert_eq!(select_declared_platform(&empty, None).unwrap(), None);
        assert_eq!(
            select_declared_platform(&empty, Some(LibraryType::Gex)).unwrap(),
            None
        );
    }

    #[test]
    fn test_declared_platform_for_requested_library() {
        let map = declared(&[
            (LibraryType::Gex, SequencingPlatform::PacBio),
            (LibraryType::Antibody, SequencingPlatform::Illumina),
        ]);
        assert_eq!(
            select_declared_platform(&map, Some(LibraryType::Gex)).unwrap(),
            Some(SequencingPlatform::PacBio)
        );
        assert_eq!(
            select_declared_platform(&map, Some(LibraryType::Crispr)).unwrap(),
            None
        );
    }

    #[test]
    fn test_single_declared_platform_without_library() {
        let map = declared(&[(LibraryType::Gex, SequencingPlatform::OxfordNanopore)]);
        assert_eq!(
            select_declared_platform(&map, None).unwrap(),
            Some(SequencingPlatform::OxfordNanopore)
        );
    }

    #[test]
    fn test_conflicting_declared_platforms_without_library() {
        let map = declared(&[
            (LibraryType::Gex, SequencingPlatform::PacBio),
            (LibraryType::Antibody, SequencingPlatform::Illumina),
        ]);
        assert!(select_declared_platform(&map, None).is_err());
    }
}
