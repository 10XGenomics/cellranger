//! SBX on-market policy: which `(chemistry, library_type)` pairs are
//! supported on-market on Roche SBX.
//!
//! This is deliberately separate from the structural question of which
//! adapter layouts a `(chemistry, library_type)` pair may legitimately
//! produce (see [`crate::chemistry::adapter::layouts_for_chemistry`], which
//! is platform-neutral and reused for ONT/PacBio). This module answers only
//! the SBX policy question: is this pair on the SBX on-market allowed
//! list?
//!
//! A pair's absence from this list means one of two things depending on
//! where it's checked: in CS it is rejected as unsupported before layout
//! validation runs, so the absence is unreachable there; in PD it is simply
//! unchecked, since PD does not restrict which chemistries a layout may
//! legitimately pair with.

use crate::LibraryType;
use crate::chemistry::ChemistryName;

/// The SBX on-market chemistry/library_type allow list.
pub const SBX_SUPPORTED_CHEMS: &[(ChemistryName, LibraryType)] = &[
    // ---- Flex v1 GEX. ----
    (ChemistryName::SFRP, LibraryType::Gex),
    (ChemistryName::MFRP_RNA_R1, LibraryType::Gex),
    // ---- Flex v2 GEX. ----
    (ChemistryName::Flex_v2_R1, LibraryType::Gex),
    (ChemistryName::Flex_v2_singleplex, LibraryType::Gex),
    // ---- Antibody. ----
    (ChemistryName::SFRP, LibraryType::Antibody),
    (ChemistryName::MFRP_Ab_R1, LibraryType::Antibody),
    (ChemistryName::Flex_v2_R1, LibraryType::Antibody),
    (ChemistryName::Flex_v2_singleplex, LibraryType::Antibody),
    // ---- CRISPR. ----
    (ChemistryName::SFRP, LibraryType::Crispr),
    (ChemistryName::MFRP_CRISPR, LibraryType::Crispr),
    (ChemistryName::Flex_v2_CRISPR_R2_1, LibraryType::Crispr),
    (ChemistryName::Flex_v2_R1, LibraryType::Crispr),
    (ChemistryName::Flex_v2_singleplex, LibraryType::Crispr),
    // ---- Visium HD: GEX only, deliberately no Antibody. ----
    (ChemistryName::SpatialHdV1Rtl, LibraryType::Gex),
    (ChemistryName::SpatialHdV1ElevenMm, LibraryType::Gex),
];

/// Return true if this `(chemistry, library_type)` pair is supported
/// on-market on SBX.
///
/// False for any chemistry with no entry at all.
pub fn is_supported_on_sbx(chemistry: ChemistryName, library_type: LibraryType) -> bool {
    SBX_SUPPORTED_CHEMS.contains(&(chemistry, library_type))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemistry::adapter::layouts_for_chemistry;

    /// Every pair on the SBX allow list must be structurally valid --
    /// otherwise the platform would accept a chemistry/library_type pair
    /// that can never produce a layout it's approved to be detected
    /// against.
    #[test]
    fn test_sbx_supported_chems_are_structurally_characterised() {
        for &(chemistry, library_type) in SBX_SUPPORTED_CHEMS {
            assert!(
                layouts_for_chemistry(chemistry, library_type).is_some(),
                "{chemistry} / {library_type} is on the SBX allow list but \
                has no characterised adapter layouts"
            );
        }
    }

    #[test]
    fn test_custom_is_not_supported_on_sbx() {
        assert!(!is_supported_on_sbx(
            ChemistryName::Custom,
            LibraryType::Gex
        ));
    }
}
