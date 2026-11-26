//! BAM tag constants.

use bitflags::bitflags;

/// Alignment score tag.
pub const ALIGNMENT_SCORE_TAG: &[u8] = b"AS";
/// Edit Levenshtein distance tag.
pub const EDIT_DISTANCE_TAG: &[u8] = b"NM";

/// Read group tag.
pub const READ_GROUP_TAG: &[u8] = b"RG";
/// Processed barcode sequence tag.
pub const PROC_BC_SEQ_TAG: &[u8] = b"CB";
/// Spatial barcode tag.
pub const SPATIAL_BC_TAG: &[u8] = b"sb";
/// Processed UMI sequence tag.
pub const PROC_UMI_SEQ_TAG: &[u8] = b"UB";
/// Feature raw tag.
pub const FEATURE_RAW_TAG: &[u8] = b"fr";
/// Feature quality tag.
pub const FEATURE_QUAL_TAG: &[u8] = b"fq";
/// Feature sequence tag.
pub const FEATURE_SEQ_TAG: &[u8] = b"fb";
/// Feature IDs tag.
pub const FEATURE_IDS_TAG: &[u8] = b"fx";
/// Probe tag.
pub const PROBE_TAG: &[u8] = b"pr";
/// Gap coordinates tag.
pub const GAP_COORDINATES_TAG: &[u8] = b"gc";
/// Extra flags tag.
pub const EXTRA_FLAGS_TAG: &[u8] = b"xf";

/// Raw UMI sequence tag.
pub const RAW_UMI_SEQ_TAG: &[u8] = b"UR";
/// Raw UMI quality tag.
pub const RAW_UMI_QUAL_TAG: &[u8] = b"UY";

/// Raw barcode sequence tag.
pub const RAW_BARCODE_SEQ_TAG: &[u8] = b"CR";
/// Raw barcode quality tag.
pub const RAW_BARCODE_QUAL_TAG: &[u8] = b"CY";

/// Raw gel bead barcode sequence tag.
pub const RAW_GEL_BEAD_BARCODE_SEQ_TAG: &[u8] = b"GR";
/// Raw gel bead barcode quality tag.
pub const RAW_GEL_BEAD_BARCODE_QUAL_TAG: &[u8] = b"GY";

/// Rest of R1 sequence tag.
pub const REST_R1_SEQ_TAG: &[u8] = b"1R";
/// Rest of R1 quality tag.
pub const REST_R1_QUAL_TAG: &[u8] = b"1Y";

/// Rest of R2 sequence tag.
pub const REST_R2_SEQ_TAG: &[u8] = b"2R";
/// Rest of R2 quality tag.
pub const REST_R2_QUAL_TAG: &[u8] = b"2Y";

/// Transcript tag.
pub const TRANSCRIPT_TAG: &[u8] = b"TX";
/// Gene ID tag.
pub const GENE_ID_TAG: &[u8] = b"GX";
/// Gene name tag.
pub const GENE_NAME_TAG: &[u8] = b"GN";
/// Region tag.
pub const REGION_TAG: &[u8] = b"RE";
/// Multimapper tag.
pub const MULTIMAPPER_TAG: &[u8] = b"mm";
/// Antisense tag (equivalent to TX, but for antisense alignments).
pub const ANTISENSE_TAG: &[u8] = b"AN";

/// Unpaired gene ID tag.
pub const UNPAIRED_GENE_ID_TAG: &[u8] = b"gX";
/// Unpaired gene name tag.
pub const UNPAIRED_GENE_NAME_TAG: &[u8] = b"gN";

bitflags! {
    #[derive(Default)]
    /// Extra alignment bit flags, stored in the BAM tag xf:i.
    pub struct ExtraFlags: u32 {
        /// Confidently mapped to transcriptome
        const CONF_MAPPED = 1u32;
        /// This read's (BC, UMI, feature) combination was discarded in favor of a different feature
        /// with higher read support.
        const LOW_SUPPORT_UMI = 2u32;
        /// Mates mapped to incompatible sets of genes
        const GENE_DISCORDANT = 4u32;
        /// This read is representative for a molecule and can be treated as a UMI count.
        const UMI_COUNT = 8u32;
        /// Confidently assigned feature barcode
        const CONF_FEATURE = 16u32;
        /// DEFUNCT. Previously indicated this read's (BC, UMI, feature) combination
        /// was not counted only because the read count was too low. Implies not a LOW_SUPPORT_UMI
        const FILTERED_TARGET_UMI = 32u32;
    }
}
