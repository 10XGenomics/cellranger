use super::probe_set_reference::TargetSetPath;
use crate::probe_set::{ProbeSetReferenceMetadata, is_deprecated_probe, strip_deprecated_prefix};
use crate::reference::reference_info::ReferenceInfo;
use crate::{
    FeatureBarcodeType, FeatureID, FeatureName, GenomeName, LibraryType,
    martian_universal_path_type,
};
use anyhow::{Context, Result, anyhow, bail, ensure};
use csv::{self, StringRecord};
use fastq_set::WhichRead;
use itertools::{Itertools, chain, zip_eq};
use martian::{AsMartianPrimaryType, MartianPrimaryType};
use martian_derive::{MartianStruct, MartianType};
use martian_filetypes::LazyFileTypeIO;
use martian_filetypes::tabular_file::CsvFileNoHeader;
use metric::{AsMetricPrefix, TxHashMap, TxHashSet};
use regex::Regex;
use serde::{Deserialize, Serialize};
use serde_with::DeserializeFromStr;
use std::borrow::Cow;
use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet};
use std::io::{BufReader, Read, Write};
use std::path::Path;
use std::str::{self, FromStr};
use std::string::String;
use std::sync::LazyLock;
use strum::{Display, IntoEnumIterator};
use transcriptome::{Gene, Transcriptome};

/// Required tags for the feature reference.
pub const REQUIRED_FEATURE_TAGS: &[&str] = &[
    "id",
    "name",
    "genome",
    "feature_type",
    "read",
    "pattern",
    "sequence",
];

/// Required columns for the feature reference.
pub const REQUIRED_FEATURE_REF_COLS: &[&str] =
    &["id", "name", "read", "pattern", "sequence", "feature_type"];

/// Placeholder marking the feature barcode position within a feature reference pattern.
const BARCODE_PLACEHOLDER: &str = "(BC)";

/// Column names that cannot be used as custom feature tags: they are reserved for internal use.
const RESERVED_TAG_COLUMNS: &[&str] = &["genome"];

/// Feature reference tag holding a boolean flag.
const ISOTYPE_CONTROL: &str = "isotype_control";

/// Feature reference tags naming the gene a CRISPR guide targets.
const TARGET_GENE_ID: &str = "target_gene_id";
const TARGET_GENE_NAME: &str = "target_gene_name";

/// The one accepted spelling of the CRISPR non-targeting control.
const NON_TARGETING: &str = "Non-Targeting";

/// The error code carried by every feature reference validation failure.
pub(crate) const FEATURE_REF_ERROR_CODE: &str = "TXRNGR10139";

/// Build the error for a feature reference that failed validation.
///
/// Every feature reference validation failure carries [`FEATURE_REF_ERROR_CODE`], and the message
/// says which rule failed.
pub(crate) fn feature_ref_error(msg: impl std::fmt::Display) -> anyhow::Error {
    let msg = msg.to_string();
    let msg = msg.trim_end();
    let sep = if msg.contains('\n') {
        "\n"
    } else if msg.ends_with(['.', '!', '?']) {
        " "
    } else {
        ". "
    };
    anyhow!(
        "{FEATURE_REF_ERROR_CODE}: {msg}{sep}{}",
        crate::ERROR_CODE_INFO
    )
}

static RE_5P_MARKER: LazyLock<Regex> = LazyLock::new(|| Regex::new("^5[Pp]?[-_]?").unwrap());
static RE_3P_MARKER: LazyLock<Regex> = LazyLock::new(|| Regex::new("[-_]?3[Pp]?$").unwrap());
static RE_ANCHORED_PATTERN: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^(\^?)([ACGTN]*)\(BC\)([ACGTN]*)\$?$").unwrap());

/// Replace the human-friendly `5P`/`3P` markers of a pattern with the regex `^`/`$` anchors.
pub(crate) fn normalize_pattern_markers(pattern: &str) -> Cow<'_, str> {
    match RE_5P_MARKER.replace(pattern, "^") {
        Cow::Borrowed(_) => RE_3P_MARKER.replace(pattern, "$"),
        Cow::Owned(five_p) => Cow::Owned(RE_3P_MARKER.replace(&five_p, "$").into_owned()),
    }
}

/// Targeting antigen column name.
pub const TARGETING_ANTIGEN: &str = "targeting_antigen";

/// Functional name column name.
pub const FUNCTIONAL_NAME: &str = "functional_name";

/// Controls for specificity analysis.
#[expect(missing_docs)]
#[derive(PartialEq, Eq, Debug, Clone, Deserialize, Serialize, MartianStruct)]
pub struct SpecificityControls {
    pub control_for_allele: HashMap<String, String>,
    pub has_mhc_allele_column: bool,
}

/// Information related to BEAM extracted from multi config CSV.
#[expect(missing_docs)]
#[derive(PartialEq, Eq, Debug, Clone, Deserialize, Serialize, MartianStruct)]
pub struct FeatureConfig {
    pub beam_mode: Option<BeamMode>,
    pub specificity_controls: Option<SpecificityControls>,
    pub functional_map: Option<HashMap<String, String>>,
    pub hashtag_ids: Option<Vec<String>>,
}

/// MHC allele column name.
pub const MHC_ALLELE: &str = "mhc_allele";

/// Constant for no allele.
pub const NO_ALLELE: &str = "no_allele";

/// Hashtag column name.
pub const HASHTAG: &str = "hashtag";

/// BEAM mode for antigen analysis.
#[derive(PartialEq, Eq, Hash, Debug, Clone, Copy, Serialize, Deserialize, MartianType, Display)]
#[serde(rename_all = "lowercase")]
pub enum BeamMode {
    /// BEAM antibody mode.
    #[serde(rename = "beam_ab")]
    #[strum(to_string = "beam_ab")]
    BeamAB,
    /// BEAM T-cell mode.
    #[serde(rename = "beam_t")]
    #[strum(to_string = "beam_t")]
    BeamT,
}

impl FromStr for BeamMode {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<BeamMode> {
        Ok(match s {
            "beam_ab" => BeamMode::BeamAB,
            "beam_t" => BeamMode::BeamT,
            _ => bail!(
                "Unknown variant '{s}' for beam mode. Supported variants are: [beam_ab, beam_t]"
            ),
        })
    }
}

/// CSV file type for target gene indices.
pub type TargetGeneIndicesFile = CsvFileNoHeader<u32>;

/// A target set, which is composed of a name and a vector of on-target feature indices.
#[derive(PartialEq, Eq, Serialize, Deserialize, Clone, Debug)]
pub struct TargetSet {
    /// The name of the feature reference.
    name: String,

    /// A set of the on-target feature indices.
    feature_indices: TxHashSet<u32>,
}

impl TargetSet {
    /// Create a TargetSet from a name and a set of on-target feature indices.
    pub fn from_indices(name: &str, feature_indices: TxHashSet<u32>) -> TargetSet {
        TargetSet {
            name: name.to_string(),
            feature_indices,
        }
    }

    /// Create a TargetSet from a name and a slice of on-target bools.
    pub fn from_bools(name: &str, on_target: &[bool]) -> TargetSet {
        TargetSet::from_indices(
            name,
            on_target
                .iter()
                .enumerate()
                .filter_map(|(i, boolean)| boolean.then_some(i as u32))
                .collect(),
        )
    }

    /// Create a TargetSet from a name and a feature reference path.
    pub fn load(name: &str, path: &TargetGeneIndicesFile) -> Result<TargetSet> {
        Ok(TargetSet::from_indices(name, path.read_all()?))
    }

    /// Return the name of the feature reference.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Return a set of on-target feature indices.
    pub fn feature_indices(&self) -> &TxHashSet<u32> {
        &self.feature_indices
    }

    /// Return whether the specified feature index is on target.
    pub fn is_on_target(&self, feature_index: u32) -> bool {
        self.feature_indices.contains(&feature_index)
    }

    /// Return a sorted vector of on-target feature indices.
    pub fn to_feature_indices_vec(&self) -> Vec<u32> {
        self.feature_indices.iter().copied().sorted().collect()
    }
}

/// Feature type enumeration.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, DeserializeFromStr,
)]
#[serde(into = "&str")]
pub enum FeatureType {
    /// Gene expression.
    Gene,
    /// Feature barcode type.
    Barcode(FeatureBarcodeType),
    /// Protein expression (used by Xenium for in situ protein expression).
    ProteinExpression,
    /// Negative control probe (used by Xenium).
    NegativeControlProbe,
    /// Negative control codeword (used by Xenium).
    NegativeControlCodeword,
    /// Unassigned codeword (used by Xenium).
    UnassignedCodeword,
    /// Genomic control (used by Xenium).
    GenomicControl,
    /// Deprecated codeword (used by Xenium).
    DeprecatedCodeword,
    /// Unknown feature type (used by Xenium).
    Unknown,
    /// ATAC peaks.
    Peaks,
}

impl AsMartianPrimaryType for FeatureType {
    fn as_martian_primary_type() -> MartianPrimaryType {
        MartianPrimaryType::Str
    }
}

impl FeatureType {
    /// Return whether this feature type is multiplexing.
    pub fn is_multiplexing(&self) -> bool {
        *self == Self::Barcode(FeatureBarcodeType::Multiplexing)
    }

    const GENE_EXP: &'static str = "Gene Expression";
    const PROTEIN_EXP: &'static str = "Protein Expression";
    const PEAKS: &'static str = "Peaks";
    const NEGATIVE_CONTROL_PROBE: &'static str = "Negative Control Probe";
    const NEGATIVE_CONTROL_CODEWORD: &'static str = "Negative Control Codeword";
    const UNASSIGNED_CODEWORD: &'static str = "Unassigned Codeword";
    const GENOMIC_CONTROL: &'static str = "Genomic Control";
    const DEPRECATED_CODEWORD: &'static str = "Deprecated Codeword";
    const UNKNOWN: &'static str = "Unknown";

    /// Return the string representation of this feature type.
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Gene => Self::GENE_EXP,
            Self::Barcode(x) => x.as_str(),
            Self::ProteinExpression => Self::PROTEIN_EXP,
            Self::Peaks => Self::PEAKS,
            Self::NegativeControlProbe => Self::NEGATIVE_CONTROL_PROBE,
            Self::NegativeControlCodeword => Self::NEGATIVE_CONTROL_CODEWORD,
            Self::UnassignedCodeword => Self::UNASSIGNED_CODEWORD,
            Self::GenomicControl => Self::GENOMIC_CONTROL,
            Self::DeprecatedCodeword => Self::DEPRECATED_CODEWORD,
            Self::Unknown => Self::UNKNOWN,
        }
    }

    const GENE_EXP_SNAKE_CASE: &'static str = "gene_expression";
    const PROTEIN_EXP_SNAKE_CASE: &'static str = "protein_expression";
    const PEAKS_SNAKE_CASE: &'static str = "peaks";
    const NEGATIVE_CONTROL_PROBE_SNAKE_CASE: &'static str = "negative_control_probe";
    const NEGATIVE_CONTROL_CODEWORD_SNAKE_CASE: &'static str = "negative_control_codeword";
    const UNASSIGNED_CODEWORD_SNAKE_CASE: &'static str = "unassigned_codeword";
    const GENOMIC_CONTROL_SNAKE_CASE: &'static str = "genomic_control";
    const DEPRECATED_CODEWORD_SNAKE_CASE: &'static str = "deprecated_codeword";
    const UNKNOWN_SNAKE_CASE: &'static str = "unknown";

    /// Return a snake_case representation of this feature type.
    pub fn as_snake_case(&self) -> &'static str {
        match self {
            Self::Gene => Self::GENE_EXP_SNAKE_CASE,
            Self::Barcode(bc) => bc.as_snake_case(),
            Self::ProteinExpression => Self::PROTEIN_EXP_SNAKE_CASE,
            Self::Peaks => Self::PEAKS_SNAKE_CASE,
            Self::NegativeControlProbe => Self::NEGATIVE_CONTROL_PROBE_SNAKE_CASE,
            Self::NegativeControlCodeword => Self::NEGATIVE_CONTROL_CODEWORD_SNAKE_CASE,
            Self::UnassignedCodeword => Self::UNASSIGNED_CODEWORD_SNAKE_CASE,
            Self::GenomicControl => Self::GENOMIC_CONTROL_SNAKE_CASE,
            Self::DeprecatedCodeword => Self::DEPRECATED_CODEWORD_SNAKE_CASE,
            Self::Unknown => Self::UNKNOWN_SNAKE_CASE,
        }
    }

    /// Parse a snake-case representation of this feature type.
    pub fn from_snake_case(s: &str) -> Result<Self> {
        Ok(match s {
            Self::GENE_EXP_SNAKE_CASE => Self::Gene,
            Self::PROTEIN_EXP_SNAKE_CASE => Self::ProteinExpression,
            Self::PEAKS_SNAKE_CASE => Self::Peaks,
            Self::NEGATIVE_CONTROL_PROBE_SNAKE_CASE => Self::NegativeControlProbe,
            Self::NEGATIVE_CONTROL_CODEWORD_SNAKE_CASE => Self::NegativeControlCodeword,
            Self::UNASSIGNED_CODEWORD_SNAKE_CASE => Self::UnassignedCodeword,
            Self::GENOMIC_CONTROL_SNAKE_CASE => Self::GenomicControl,
            Self::DEPRECATED_CODEWORD_SNAKE_CASE => Self::DeprecatedCodeword,
            Self::UNKNOWN_SNAKE_CASE => Self::Unknown,
            _ => FeatureType::Barcode(FeatureBarcodeType::from_snake_case(s)?),
        })
    }
}

impl From<FeatureType> for &'static str {
    fn from(value: FeatureType) -> &'static str {
        value.as_str()
    }
}

impl FromStr for FeatureType {
    type Err = <FeatureBarcodeType as FromStr>::Err;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Ok(match s {
            Self::GENE_EXP => Self::Gene,
            Self::PROTEIN_EXP => Self::ProteinExpression,
            Self::PEAKS => Self::Peaks,
            Self::NEGATIVE_CONTROL_PROBE => Self::NegativeControlProbe,
            Self::NEGATIVE_CONTROL_CODEWORD => Self::NegativeControlCodeword,
            Self::UNASSIGNED_CODEWORD => Self::UnassignedCodeword,
            Self::GENOMIC_CONTROL => Self::GenomicControl,
            Self::DEPRECATED_CODEWORD => Self::DeprecatedCodeword,
            Self::UNKNOWN => Self::Unknown,
            _ => Self::Barcode(FeatureBarcodeType::from_str(s)?),
        })
    }
}

impl From<FeatureType> for LibraryType {
    fn from(value: FeatureType) -> Self {
        match value {
            FeatureType::Gene => LibraryType::Gex,
            FeatureType::Barcode(ft) => LibraryType::FeatureBarcodes(ft),
            FeatureType::Peaks => LibraryType::Atac,
            FeatureType::ProteinExpression
            | FeatureType::NegativeControlProbe
            | FeatureType::NegativeControlCodeword
            | FeatureType::UnassignedCodeword
            | FeatureType::GenomicControl
            | FeatureType::DeprecatedCodeword
            | FeatureType::Unknown => {
                unimplemented!(
                    "This feature type can't be converted to a LibraryType; the concept of library is not valid here."
                )
            }
        }
    }
}

impl AsMetricPrefix for FeatureType {
    /// Return the metric prefix for this feature type.
    fn as_metric_prefix(&self) -> Option<&str> {
        match self {
            Self::Gene => None,
            Self::Peaks => None,
            Self::Barcode(ft) => ft.as_metric_prefix(),
            Self::ProteinExpression
            | Self::NegativeControlProbe
            | Self::NegativeControlCodeword
            | Self::UnassignedCodeword
            | Self::GenomicControl
            | Self::DeprecatedCodeword
            | Self::Unknown => {
                unimplemented!(
                    "This feature type can't be converted to a metric prefix as there should be no metrics computed based on it here."
                )
            }
        }
    }
}

/// How a feature reference pattern positions the feature barcode within the read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, strum::EnumIter)]
pub enum PatternAnchoring {
    /// The barcode starts at the first base of the read (`^(BC)`).
    FivePrimePos1Anchored,
    /// The barcode follows a prefix of one or more bases anchored to the read start
    /// (`^ACGT(BC)`).
    FivePrimePos2PlusAnchored,
    /// The barcode is located by flanking sequence without a read-start anchor
    /// (`ACGT(BC)`, `(BC)ACGT`).
    SeqAnchored,
    /// The barcode may occur at any position in the read (bare `(BC)`).
    Untethered,
    /// Any pattern that is not one of the other classes.
    Other,
}

impl PatternAnchoring {
    /// Return the name used for this anchoring in metric names.
    pub fn metric_name(self) -> &'static str {
        match self {
            Self::FivePrimePos1Anchored => "5p_pos1_anchored",
            Self::FivePrimePos2PlusAnchored => "5p_pos2plus_anchored",
            Self::SeqAnchored => "seq_anchored",
            Self::Untethered => "untethered",
            Self::Other => "other",
        }
    }
}

/// Feature reference entry.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct FeatureDef {
    /// The feature index.
    pub index: usize,
    /// The feature ID.
    pub id: String,
    /// The feature name.
    pub name: String,
    /// The genome name.
    pub genome: GenomeName,
    /// The feature barcode sequence.
    pub sequence: String,
    /// The feature barcode pattern.
    pub pattern: String,
    /// Which read the feature barcode is on.
    pub read: WhichRead,
    /// The feature type.
    pub feature_type: FeatureType,
    /// Additional feature tags.
    pub tags: HashMap<String, String>,
}

// a mask for which ascii characters are valid, equivalent to python
// > set(string.printable) - set(string.whitespace) - set("/,'\"\\`")
const VALID_ID_CHARS: &[bool] = &[
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, true, false, true, true, true, true, false,
    true, true, true, true, false, true, true, false, true, true, true, true, true, true, true,
    true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true,
    true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true,
    true, true, true, true, true, false, true, true, true, false, true, true, true, true, true,
    true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true,
    true, true, true, true, true, true, true, true, true, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false, false, false, false, false, false, false, false,
    false, false, false, false, false, false,
];

impl FeatureDef {
    /// Create a FeatureDef from a CSV string record.
    pub fn from_string_record(
        data: &StringRecord,
        headers: &StringRecord,
        index: usize,
    ) -> Result<FeatureDef> {
        let get_col = |col_name: &str| {
            for i in 0..headers.len() {
                if &headers[i] == col_name {
                    return &data[i];
                }
            }

            panic!("column not found: {col_name}");
        };

        let mut tags = HashMap::new();

        for i in 0..headers.len() {
            if REQUIRED_FEATURE_REF_COLS.contains(&&headers[i]) {
                continue;
            }
            // skip extra CSV columns with an empty header name: fixes CR-4396
            if !headers[i].is_empty() {
                tags.insert(headers[i].to_string(), data[i].to_string());
            }
        }

        let feature_type_str = get_col("feature_type");
        let feature_type = FeatureBarcodeType::from_str(feature_type_str).map_err(|_| {
            feature_ref_error(format!(
                "Unknown feature_type '{feature_type_str}' in the feature reference must be one of {}",
                FeatureBarcodeType::iter().format(", ")
            ))
        })?;

        let read = match WhichRead::from_str(get_col("read")) {
            Ok(WhichRead::R1) => WhichRead::R1,
            Ok(WhichRead::R2) => WhichRead::R2,
            _ => {
                return Err(feature_ref_error(format!(
                    "The feature definition file contains a read type value '{}' which is not one of the allowed read types 'R1' or 'R2'.",
                    get_col("read")
                )));
            }
        };

        let id = get_col("id").to_string();
        for (i, c) in id.chars().enumerate() {
            if c.is_ascii_whitespace() {
                return Err(feature_ref_error(format!(
                    "Feature id field cannot contain whitespace: '{c}'",
                )));
            }
            let c_index = c as usize;
            if !(c_index < VALID_ID_CHARS.len() && VALID_ID_CHARS[c_index]) {
                return Err(feature_ref_error(format!(
                    "Feature id field contains illegal character at position {}: '{id}'. \
                 Feature ids may only ASCII characters, and must not use whitespace, \
                 slash, quote, or comma characters.",
                    i + 1
                )));
            }
        }

        // The name ends up in tab-separated outputs.
        let name = get_col("name");
        if name.contains('\t') {
            return Err(feature_ref_error(format!(
                "Feature name field cannot contain tabs: '{name}'"
            )));
        }

        if let Some(value) = tags.get(ISOTYPE_CONTROL)
            && !matches!(value.to_ascii_lowercase().as_str(), "true" | "false")
        {
            return Err(feature_ref_error(format!(
                "Feature reference column/tag {ISOTYPE_CONTROL} should be TRUE or FALSE, but has \
                 unexpected value: {value}"
            )));
        }

        if feature_type == FeatureBarcodeType::Crispr {
            check_non_targeting_spelling(name, &tags)?;
        }

        Ok(FeatureDef {
            index,
            id: get_col("id").to_string(),
            name: get_col("name").to_string(),
            genome: GenomeName::default(),
            sequence: get_col("sequence").to_string(),
            pattern: get_col("pattern").to_string(),
            read,
            feature_type: FeatureType::Barcode(feature_type),
            tags,
        })
    }

    /// Add a tag to this feature definition.
    pub fn add_tag(&mut self, tag_key: String, tag_value: String) -> Result<()> {
        // Insert returns the existing value if present
        match self.tags.insert(tag_key.clone(), tag_value) {
            Some(value) => Err(feature_ref_error(format!(
                "Duplicate value in feature reference: {tag_key} with value {value}"
            ))),
            None => Ok(()),
        }
    }

    /// Classify this feature's pattern by how it anchors the barcode within the read.
    ///
    /// The `5P` and `3P` markers are equivalent to `^` and `$`. A pattern is classified
    /// when it is an optional `^`, bases (`ACGTN`), exactly one `(BC)`, bases, and an
    /// optional `$`. The class is determined by what precedes `(BC)`; bases after `(BC)`
    /// and a trailing `$` are accepted in every class:
    /// - `^(BC)` is `FivePrimePos1Anchored`
    /// - `^` plus one or more bases is `FivePrimePos2PlusAnchored`
    /// - no `^`, with bases before or after `(BC)`, is `SeqAnchored`
    /// - bare `(BC)` is `Untethered`
    ///
    /// Any other pattern is `Other`.
    pub fn pattern_anchoring(&self) -> PatternAnchoring {
        let pattern = normalize_pattern_markers(&self.pattern);
        let Some(captures) = RE_ANCHORED_PATTERN.captures(&pattern) else {
            return PatternAnchoring::Other;
        };
        let anchored = !captures[1].is_empty();
        let has_prefix = !captures[2].is_empty();
        let has_suffix = !captures[3].is_empty();
        match (anchored, has_prefix, has_suffix) {
            (true, false, _) => PatternAnchoring::FivePrimePos1Anchored,
            (true, true, _) => PatternAnchoring::FivePrimePos2PlusAnchored,
            (false, false, false) if pattern == BARCODE_PLACEHOLDER => PatternAnchoring::Untethered,
            (false, false, false) => PatternAnchoring::Other,
            (false, _, _) => PatternAnchoring::SeqAnchored,
        }
    }

    fn len(&self) -> usize {
        // The `^` and `$` anchors are not bases and do not contribute to the length.
        let pat = normalize_pattern_markers(&self.pattern);
        let pat = pat.replacen(BARCODE_PLACEHOLDER, &self.sequence, 1);

        pat.chars()
            .fold(0usize, |len, c| match c.to_ascii_uppercase() {
                'A' | 'C' | 'G' | 'T' | 'N' => len + 1,
                _ => len,
            })
    }
}

/// Check that a CRISPR guide targeting the non-targeting control spells it exactly
/// `Non-Targeting` in both `target_gene_name` and `target_gene_id`.
fn check_non_targeting_spelling(feature_name: &str, tags: &HashMap<String, String>) -> Result<()> {
    let is_non_targeting = |value: &str| {
        value
            .chars()
            .filter(|c| !c.is_ascii_punctuation())
            .collect::<String>()
            .eq_ignore_ascii_case("nontargeting")
    };
    let (Some(gene_name), Some(gene_id)) = (tags.get(TARGET_GENE_NAME), tags.get(TARGET_GENE_ID))
    else {
        return Ok(());
    };
    if gene_name.is_empty() || gene_id.is_empty() {
        return Ok(());
    }
    for (tag, value) in [(TARGET_GENE_NAME, gene_name), (TARGET_GENE_ID, gene_id)] {
        if is_non_targeting(value) && value != NON_TARGETING {
            return Err(feature_ref_error(format!(
                "CRISPR: '{value}' was specified as the {tag} for the feature {feature_name} in the \
             feature reference, but it must be spelled exactly as '{NON_TARGETING}'."
            )));
        }
    }
    Ok(())
}

/// Reject non-ASCII text in a feature reference record.
fn check_ascii(record: &StringRecord) -> Result<()> {
    if !record.iter().all(str::is_ascii) {
        let line = record.position().map_or(0, csv::Position::line);
        return Err(feature_ref_error(format!(
            "The feature reference csv file contains non-ascii characters on line {line}.\n\nRow:\n{}",
            record.iter().join(",")
        )));
    }
    Ok(())
}

/// Rewrite a csv failure caused by the content of a feature reference as a validation error.
/// Other failures, such as I/O errors, pass through unchanged.
fn csv_read_error(err: csv::Error) -> anyhow::Error {
    let line = |pos: &Option<csv::Position>| pos.as_ref().map_or(0, csv::Position::line);
    let msg = match err.kind() {
        csv::ErrorKind::Utf8 { pos, err } => Some(format!(
            "The feature reference csv file has one or more invalid utf-8 characters on line {}: \
             invalid utf-8 sequence in field {}, after {} valid bytes.",
            line(pos),
            err.field() + 1,
            err.valid_up_to()
        )),
        csv::ErrorKind::UnequalLengths {
            pos,
            expected_len,
            len,
        } if len > expected_len => Some(format!(
            "Your feature reference csv file contains more columns than the header on line {}. \
             Please use a csv file with a header for each column.\nYou might have an comma \
             character in a field. Commas are permitted in some fields, but fields containing \
             commas must be enclosed in quotes.",
            line(pos)
        )),
        csv::ErrorKind::UnequalLengths { pos, .. } => Some(format!(
            "Your feature reference csv file is missing fields on line {}. Ensure that each row \
             has an entry for every header column.\nYou might have an extra comma character in \
             the CSV header.",
            line(pos)
        )),
        _ => None,
    };
    msg.map_or_else(|| anyhow::Error::from(err), feature_ref_error)
}

fn validate_headers(record: &StringRecord) -> Result<()> {
    if record.is_empty() {
        return Err(feature_ref_error(
            "The feature reference csv file has no data.",
        ));
    }
    check_ascii(record)?;
    let hdrs: TxHashSet<_> = record.iter().collect();
    let (found, missing) = REQUIRED_FEATURE_REF_COLS
        .iter()
        .partition::<Vec<&str>, _>(|&req| hdrs.contains(req));
    if !missing.is_empty() {
        return Err(feature_ref_error(format!(
            r#"The feature reference file header does not contain one or more required comma-separated fields: "{}".
The following fields were found: "{}".
Please check that your file is in CSV format and has the required field names."#,
            missing.iter().format(", "),
            found.iter().format(", ")
        )));
    }
    // Columns with an empty name are skipped when building tags (CELLRANGER-4396), so they may repeat.
    let duplicated = record
        .iter()
        .filter(|col| !col.is_empty())
        .counts()
        .into_iter()
        .filter_map(|(col, count)| (count > 1).then_some(col))
        .sorted()
        .collect_vec();
    if !duplicated.is_empty() {
        return Err(feature_ref_error(format!(
            "The feature reference csv has a duplicated column: {}",
            duplicated.iter().format(", ")
        )));
    }
    if let Some(col) = record.iter().find(|col| RESERVED_TAG_COLUMNS.contains(col)) {
        return Err(feature_ref_error(format!(
            "Found invalid column name \"{col}.\" This name cannot be used as a custom feature \
             tag because it is reserved for internal use."
        )));
    }
    Ok(())
}

martian_universal_path_type! {
    /// Path to a feature reference CSV file.
    pub FeatureReferencePath, "csv"
}

impl FeatureReferencePath {
    /// Read the feature reference file, using an optional feature config.
    pub fn read(&self, feature_config: Option<&FeatureConfig>) -> Result<FeatureReference> {
        FeatureReference::from_csv(self, feature_config)
    }
}

/// Return the genome name of this feature ID.
pub fn get_genome_from_feature_id<'a>(id: &str, genomes: &'a [GenomeName]) -> &'a GenomeName {
    match genomes {
        [] => panic!("Trying to get genome from feature ID without any genomes"),
        [genome] => genome,
        _ => {
            let stripped_id = GenomeName::from(strip_deprecated_prefix(id));
            genomes
                .iter()
                .find(|&g| stripped_id.starts_with(g.as_str()))
                .with_context(|| {
                    format!(
                        "Genome for feature {id} not in genome list {}",
                        genomes.iter().format(", ")
                    )
                })
                .unwrap()
        }
    }
}

/// Contains all the 'features' in a GEX analysis.  A feature
/// is either a gene from the standard genome reference, or
/// a Feature Barcode declared in the feature reference.
/// Each feature is given an id, which is an index into the
/// `features_defs` field.
#[derive(Clone, Debug, Default, Eq, PartialEq, Deserialize, Serialize)]
pub struct FeatureReference {
    /// The feature definitions.
    pub feature_defs: Vec<FeatureDef>,
    /// For each feature barcode type, a hashmap from the pattern sequence to the feature_id.
    pub feature_maps: HashMap<FeatureBarcodeType, HashMap<String, Vec<usize>>>,
    /// Lookup a gene index given a gene.
    pub gene_to_index: HashMap<Gene, usize>,
    /// Optional set of on-target features.
    pub target_set: Option<TargetSet>,
}

impl FeatureReference {
    /// Estimate the memory bytes required for the given feature count.
    pub fn estimate_mem_bytes_for_feature_count(num_features: usize) -> usize {
        // The feature reference bincode file typically comes under 10MB for ~30k
        // features. Assuming 1kB per feature (slight over-estimate)
        1_024 * num_features
    }

    /// Return the number of features.
    pub fn num_features(&self) -> usize {
        self.feature_defs.len()
    }

    /// Return the number of features for each feature type.
    pub fn num_features_per_type(&self) -> HashMap<FeatureType, usize> {
        self.feature_defs.iter().counts_by(|feat| feat.feature_type)
    }

    /// Create a new feature reference from a CSV file.
    fn from_csv(
        path: &FeatureReferencePath,
        feature_config: Option<&FeatureConfig>,
    ) -> Result<Self> {
        FeatureReference::new(
            &[],
            None,
            Some(path.open_maybe_compressed()?),
            None,
            None,
            None,
            feature_config,
        )
    }

    /// Read a feature reference from a transcriptome reference, probe set, and feature reference CSV.
    pub fn from_paths(
        transcriptome_reference_path: Option<&Path>,
        feature_reference: Option<&FeatureReferencePath>,
        target_set_name: Option<&str>,
        target_set_path: Option<&TargetSetPath>,
        target_features_path: Option<&TargetGeneIndicesFile>,
        feature_config: Option<&FeatureConfig>,
    ) -> Result<Self> {
        assert!(
            transcriptome_reference_path.is_some()
                || target_set_path.is_some()
                || feature_reference.is_some()
        );

        let transcriptome_genomes = transcriptome_reference_path
            .map(ReferenceInfo::from_reference_path)
            .transpose()?
            .map(|x| x.genomes);
        let probe_set_genomes = target_set_path
            .map(ProbeSetReferenceMetadata::load_from)
            .transpose()?
            .map(|x| x.reference_genomes());
        let genomes = transcriptome_genomes
            .or(probe_set_genomes)
            .unwrap_or_default();

        let txome = transcriptome_reference_path
            .map(Transcriptome::from_reference_path)
            .transpose()?;

        let target_set = target_set_name
            .zip(target_features_path)
            .map(|(name, path)| TargetSet::load(name, path))
            .transpose()?;

        let feature_ref_stream = feature_reference
            .map(|x| x.open_maybe_compressed())
            .transpose()?;

        let target_genes_and_included = target_set_path
            .map(|x| x.read_genes_and_included(transcriptome_reference_path))
            .transpose()?;

        FeatureReference::new(
            &genomes,
            txome.as_ref(),
            feature_ref_stream,
            target_set_name,
            target_set,
            target_genes_and_included.as_deref(),
            feature_config,
        )
    }

    /// Create a new feature reference. See `from_paths` for details.
    pub fn new<R: Read>(
        genomes: &[GenomeName],
        txome: Option<&Transcriptome>,
        csv_stream: Option<R>,
        target_set_name: Option<&str>,
        target_set: Option<TargetSet>,
        target_genes_and_included: Option<&[(FeatureID, FeatureName, bool)]>,
        feature_config: Option<&FeatureConfig>,
    ) -> Result<FeatureReference> {
        // Create gene features
        let mut fdefs: Vec<_> = txome
            .map(|x| x.genes.as_slice())
            .unwrap_or_default()
            .iter()
            .enumerate()
            .map(|(index, gene)| FeatureDef {
                index,
                id: gene.id.clone(),
                name: gene.name.clone(),
                genome: get_genome_from_feature_id(&gene.id, genomes).clone(),
                sequence: String::default(),
                pattern: String::default(),
                read: WhichRead::R2,
                feature_type: FeatureType::Gene,
                tags: HashMap::new(),
            })
            .collect();

        // Create non-gene probe features.
        let probe_features = target_genes_and_included
            .unwrap_or_default()
            .iter()
            .filter(|(id, _, _)| !txome.is_some_and(|x| x.gene_id_to_idx.contains_key(id)))
            .zip(fdefs.len()..)
            .map(|((id, name, _included), index)| FeatureDef {
                index,
                id: id.clone(),
                name: name.clone(),
                genome: get_genome_from_feature_id(id, genomes).clone(),
                sequence: String::default(),
                pattern: String::default(),
                read: WhichRead::R2,
                feature_type: FeatureType::Gene,
                tags: HashMap::new(),
            });
        fdefs.extend(probe_features);

        // Construct the map of genes to indices.
        let gene_to_index: HashMap<Gene, usize> = fdefs
            .iter()
            .map(|x| {
                (
                    Gene {
                        id: x.id.clone(),
                        name: x.name.clone(),
                    },
                    x.index,
                )
            })
            .collect();

        // Construct the set of on-target feature indices.
        let target_set = if let Some(target_genes_and_included) = target_genes_and_included {
            // target_set contains all genes targeted by probes ignoring included when filter_probes is false.
            let target_set_indices_orig = target_set.map(|x| x.feature_indices).unwrap_or_default();
            let target_set_indices_probe = target_genes_and_included
                .iter()
                .filter(|&&(ref id, _, included)| included && !is_deprecated_probe(id))
                .cloned()
                .map(|(id, name, _)| gene_to_index[&Gene { id, name }] as u32);
            let target_set_indices =
                chain(target_set_indices_orig, target_set_indices_probe).collect();
            Some(TargetSet::from_indices(
                target_set_name.unwrap(),
                target_set_indices,
            ))
        } else {
            assert!(target_set.is_none());
            None
        };

        // Validate contents of specificty_controls in feature_config
        let mut seen_this_control_id = HashMap::new();
        let mut seen_this_mhc_allele = HashMap::new();
        if let Some(feature_config) = feature_config
            && let Some(specificty_controls) = &feature_config.specificity_controls
        {
            let mhc_alleles: Vec<String> = specificty_controls
                .control_for_allele
                .keys()
                .cloned()
                .collect();
            let control_ids: Vec<String> = specificty_controls
                .control_for_allele
                .values()
                .cloned()
                .collect();
            for mhc_allele in mhc_alleles {
                seen_this_mhc_allele.insert(mhc_allele, false);
            }
            for control_id in control_ids {
                seen_this_control_id.insert(control_id, false);
            }
            match (
                specificty_controls.has_mhc_allele_column,
                feature_config.beam_mode,
            ) {
                (true, Some(BeamMode::BeamAB)) => bail!(
                    "Error parsing config CSV: The `mhc_allele` column in \
                     [antigen-specificity] section is invalid for BCR Antigen Capture."
                ),
                (false, Some(BeamMode::BeamT)) => bail!(
                    "Error parsing config CSV: The `mhc_allele` column in \
                     [antigen-specificity] section is required for TCR Antigen Capture."
                ),
                _ => (),
            };
        }

        let mut fmaps = HashMap::new();
        let mut all_feature_ids = HashSet::new();
        if let Some(csv) = csv_stream {
            let reader = BufReader::new(csv);
            let mut csv_reader = csv::ReaderBuilder::new()
                .trim(csv::Trim::All)
                .from_reader(reader);

            let header = csv_reader.headers().map_err(csv_read_error)?.clone();
            validate_headers(&header)?;

            let hashtag_ids = feature_config.and_then(|f| f.hashtag_ids.as_ref());

            let mut feature_types_seen: HashSet<FeatureBarcodeType> = HashSet::new();
            let mut last_feature_type: Option<FeatureBarcodeType> = None;
            let mut cmo_ids = HashMap::new();
            // Create feature barcode (fBC) features. Unlike the Python parser
            // (lib/python/cellranger/rna/feature_ref.py:parse_feature_def_file), `#` comment
            // lines are not skipped.
            for record in csv_reader.records() {
                let record = record.map_err(csv_read_error)?;
                check_ascii(&record)?;
                let feat_idx = fdefs.len();
                let mut fdef = FeatureDef::from_string_record(&record, &header, feat_idx)?;
                all_feature_ids.insert(fdef.id.clone());

                let FeatureType::Barcode(feature_barcode_type) = fdef.feature_type else {
                    unreachable!();
                };

                if feature_barcode_type == FeatureBarcodeType::Multiplexing {
                    let line = record.position().unwrap().line();
                    match cmo_ids.entry(fdef.id.clone()) {
                        Entry::Occupied(o) => {
                            return Err(feature_ref_error(format!(
                                "Multiplexing Capture features sharing id \"{}\" found on lines {} and {line}",
                                fdef.id,
                                o.get()
                            )));
                        }
                        Entry::Vacant(v) => {
                            v.insert(line);
                        }
                    }
                }
                if feature_barcode_type == FeatureBarcodeType::Antibody
                    && hashtag_ids.is_some_and(|x| x.contains(&fdef.id))
                {
                    fdef.add_tag(HASHTAG.to_string(), "True".to_string())?;
                }
                if feature_barcode_type == FeatureBarcodeType::Antigen {
                    if let Some(feature_config) = feature_config {
                        if let Some(specificity_controls) = &feature_config.specificity_controls {
                            // Add tags corresponding to control id
                            // First, find allele (if beam-ab, set to None)
                            let allele = match fdef.tags.get(MHC_ALLELE) {
                                Some(allelle) => {
                                    if feature_config.beam_mode == Some(BeamMode::BeamAB) {
                                        return Err(feature_ref_error(
                                            "Error parsing feature reference: The `mhc_allele` column \
                                         is invalid for BCR Antigen Capture.",
                                        ));
                                    }
                                    // Throw an error if feature reference has MHC allele but not multi config csv
                                    if !specificity_controls.has_mhc_allele_column {
                                        return Err(feature_ref_error(format!(
                                            "Feature reference CSV contains `{MHC_ALLELE}` column but \
                                         `{MHC_ALLELE}` is not present in the \
                                         [antigen-specificity] section of the config CSV."
                                        )));
                                    }
                                    allelle.as_str()
                                }
                                None => NO_ALLELE,
                            };
                            // Check if multi config CSV has correct allele and control feature id pairing
                            if allele != NO_ALLELE {
                                for (al, ctrl) in &specificity_controls.control_for_allele {
                                    if ctrl == &fdef.id && al != allele {
                                        return Err(feature_ref_error(format!(
                                            "Error parsing feature reference: Feature id {ctrl} has \
                                         MHC allele parameter {allele} which is incompatible with \
                                         the MHC allele {al} in [antigen-specificity] section of \
                                         config CSV."
                                        )));
                                    }
                                }
                            }

                            if let Some(seen) = seen_this_control_id.get_mut(&fdef.id) {
                                *seen = true;
                            }
                            if let Some(seen) = seen_this_mhc_allele.get_mut(allele) {
                                *seen = true;
                            }

                            let control_id = specificity_controls.control_for_allele.get(allele);

                            if let Some(control_id) = control_id {
                                // If the control_id for the current feature is equal to the current feature id,
                                // The current feature is non-targeting.
                                let is_targeting = if control_id.eq(&fdef.id) {
                                    "False"
                                } else {
                                    "True"
                                };

                                fdef.add_tag(
                                    TARGETING_ANTIGEN.to_string(),
                                    is_targeting.to_string(),
                                )?;
                            } else {
                                // if allele is not present in the specificity_controls, then this allele does not have
                                // a control.
                                fdef.add_tag(TARGETING_ANTIGEN.to_string(), "Null".to_string())?;
                            }
                        } else {
                            fdef.add_tag(TARGETING_ANTIGEN.to_string(), "Null".to_string())?;
                        }

                        // Only add tag to feature ref if [feature-functional-map] section
                        if let Some(functional_map) = &feature_config.functional_map {
                            if let Some(functional_name) = functional_map.get(&fdef.id) {
                                fdef.add_tag(FUNCTIONAL_NAME.to_string(), functional_name.clone())?;
                            } else {
                                // If [feature-functional-map] exists but it doesn't include this feature, add Null
                                fdef.add_tag(FUNCTIONAL_NAME.to_string(), "Null".to_string())?;
                            }
                        }
                    } else {
                        fdef.add_tag(TARGETING_ANTIGEN.to_string(), "Null".to_string())?;
                    }
                }
                match last_feature_type {
                    None => {
                        feature_types_seen.insert(feature_barcode_type);
                    }
                    Some(lft) => {
                        // If we have switched from the last feature type, but the new feature type
                        // is already in the feature types seen, it means we have had a block of
                        // the new feature type before the block of last feature type:
                        // Feature ref example:
                        // Feature type A
                        // Feature type B
                        // Feature type B -> last feature type
                        // Feature type A -> new feature type
                        if !(feature_barcode_type == lft
                            || !feature_types_seen.contains(&feature_barcode_type))
                        {
                            return Err(feature_ref_error(
                                "Features of the same type must be contiguous in the feature reference file.",
                            ));
                        }
                    }
                };
                last_feature_type = Some(feature_barcode_type);
                fmaps
                    .entry(feature_barcode_type)
                    .or_insert_with(HashMap::new)
                    .entry(fdef.sequence.clone())
                    .or_insert_with(Vec::new)
                    .push(feat_idx);

                fdefs.push(fdef);
            }

            let duplicate_ids: Vec<_> = fdefs.iter().map(|x| &x.id).duplicates().collect();
            if !duplicate_ids.is_empty() {
                return Err(feature_ref_error(format!(
                    "{} duplicate feature ID(s) found in feature reference: {}",
                    duplicate_ids.len(),
                    duplicate_ids.into_iter().format(", ")
                )));
            }
        }

        // Validate the content of feature-functional-map in feature_config
        let mut feature_ids_in_functional_map = HashSet::new();
        if let Some(feature_config) = feature_config
            && let Some(functional_map) = &feature_config.functional_map
        {
            for feature_id in functional_map.keys() {
                feature_ids_in_functional_map.insert(feature_id.clone());
            }
        }
        if !feature_ids_in_functional_map.is_subset(&all_feature_ids) {
            return Err(feature_ref_error(format!(
                "Error parsing feature reference: Feature ids {:?} are in [feature-functional-map] \
             section of config CSV but are not in the feature reference.",
                &feature_ids_in_functional_map - &all_feature_ids
            )));
        }

        let mut missing_control_ids = Vec::new();
        for (control_id, seen) in seen_this_control_id {
            if !seen {
                missing_control_ids.push(control_id);
            }
        }
        if !missing_control_ids.is_empty() {
            missing_control_ids.sort();
            return Err(feature_ref_error(format!(
                "Antigen Capture feature id(s) {missing_control_ids:?} provided in \
                 [antigen-specificity] section of config CSV not found in feature reference.",
            )));
        }
        let mut missing_mhc_alleles = Vec::new();
        for (mhc_allele, seen) in seen_this_mhc_allele {
            if !seen {
                missing_mhc_alleles.push(mhc_allele);
            }
        }
        if !missing_mhc_alleles.is_empty() {
            missing_mhc_alleles.sort();
            return Err(feature_ref_error(format!(
                "Antigen Capture MHC allele(s) {missing_mhc_alleles:?} provided in [antigen-specificity] section of config CSV not found in feature reference."
            )));
        }

        Ok(FeatureReference {
            feature_defs: fdefs,
            feature_maps: fmaps,
            gene_to_index,
            target_set,
        })
    }

    /// This function is only safe to append Multiplexing Capture features,
    /// other feature invariants may not be preserved
    pub fn append_feature_defs(&mut self, fdefs: &[FeatureDef]) {
        // this does not need to validate for existing CMO ids because CMOs are only allowed from
        // only one of:
        //   1) the cmo-set
        //   2) the feature-ref
        //   3) builtins
        for fdef in fdefs {
            use FeatureBarcodeType::Multiplexing;
            assert_eq!(fdef.feature_type, FeatureType::Barcode(Multiplexing));
            let index = self.feature_defs.len();
            self.feature_maps
                .entry(Multiplexing)
                .or_default()
                .entry(fdef.sequence.clone())
                .or_default()
                .push(index);
            self.feature_defs.push(FeatureDef {
                index,
                ..fdef.clone()
            });
        }
    }

    /// Return the gene index for the given gene.
    pub fn gene_index(&self, gene: &Gene) -> usize {
        self.gene_to_index[gene]
    }

    /// Return the feature reference of the features for which `keep` is true, in their original
    /// order and with consecutive indices. The target set is renumbered, and it is dropped when it
    /// has no remaining features.
    /// `keep`: whether to keep each feature, indexed by the position of the feature definition.
    pub fn select_features(&self, keep: &[bool]) -> FeatureReference {
        assert_eq!(keep.len(), self.feature_defs.len());
        let new_index: Vec<Option<usize>> = keep
            .iter()
            .scan(0, |next, &keep| {
                Some(keep.then(|| {
                    *next += 1;
                    *next - 1
                }))
            })
            .collect();
        let feature_defs: Vec<FeatureDef> = zip_eq(&self.feature_defs, &new_index)
            .filter_map(|(feature_def, &index)| {
                Some(FeatureDef {
                    index: index?,
                    ..feature_def.clone()
                })
            })
            .collect();
        let remap = |old: usize| new_index[old];
        let feature_maps = self
            .feature_maps
            .iter()
            .map(|(feature_type, patterns)| {
                let patterns = patterns
                    .iter()
                    .map(|(pattern, indices)| {
                        (
                            pattern.clone(),
                            indices.iter().filter_map(|&i| remap(i)).collect(),
                        )
                    })
                    .collect();
                (*feature_type, patterns)
            })
            .collect();
        let gene_to_index = self
            .gene_to_index
            .iter()
            .filter_map(|(gene, &i)| Some((gene.clone(), remap(i)?)))
            .collect();
        let target_set = self.target_set.as_ref().and_then(|target_set| {
            let feature_indices: TxHashSet<u32> = target_set
                .feature_indices()
                .iter()
                .filter_map(|&i| remap(i as usize))
                .map(|i| u32::try_from(i).unwrap())
                .collect();
            (!feature_indices.is_empty())
                .then(|| TargetSet::from_indices(target_set.name(), feature_indices))
        });
        FeatureReference {
            feature_defs,
            feature_maps,
            gene_to_index,
            target_set,
        }
    }

    /// Return whether this feature reference has target features.
    pub fn has_target_features(&self) -> bool {
        self.target_set.is_some()
    }

    /// Get the set of Genes corresponding to self.target_set, if not None
    /// TODO: TargetSet should backed by this HashSet of Genes, not u32
    pub fn target_genes(&self) -> Option<HashSet<Gene>> {
        let target_set = self.target_set.as_ref()?;
        Some(
            self.gene_to_index
                .iter()
                .filter_map(|(gene, &index)| {
                    target_set
                        .is_on_target(index as u32)
                        .then_some(gene.clone())
                })
                .collect(),
        )
    }

    /// Get the set of Multiplexing Capture feature ids
    pub fn multiplexing_ids(&self) -> TxHashSet<String> {
        self.feature_defs
            .iter()
            .filter(|x| x.feature_type == FeatureType::Barcode(FeatureBarcodeType::Multiplexing))
            .map(|x| x.id.clone())
            .collect()
    }

    /// Get the set of Antibody feature ids
    pub fn antibody_ids(&self) -> TxHashSet<String> {
        self.feature_defs
            .iter()
            .filter(|x| x.feature_type == FeatureType::Barcode(FeatureBarcodeType::Antibody))
            .map(|x| x.id.clone())
            .collect()
    }

    /// Get the minimum read lengths per feature type
    pub fn min_feature_read_lengths(&self) -> TxHashMap<FeatureType, TxHashMap<WhichRead, usize>> {
        self.feature_defs
            .iter()
            .fold(TxHashMap::default(), |mut set, x| {
                let read = x.read;
                let len = x.len();
                match set.entry(x.feature_type) {
                    Entry::Occupied(mut e) => match e.get_mut().entry(read) {
                        Entry::Occupied(mut e) if len < *e.get() => {
                            e.insert(len);
                        }
                        Entry::Vacant(e) => {
                            e.insert(len);
                        }
                        Entry::Occupied(_) => {}
                    },
                    Entry::Vacant(e) => {
                        let mut v = TxHashMap::default();
                        v.insert(read, len);
                        e.insert(v);
                    }
                }
                set
            })
    }

    /// Write the feature reference to a CSV file.
    pub fn to_csv(&self, writer: &mut impl Write) -> Result<()> {
        let custom_tags: Vec<&str> = self
            .feature_defs
            .iter()
            .flat_map(|d| d.tags.keys())
            .unique()
            .sorted()
            .map(String::as_str)
            .collect();
        writeln!(
            writer,
            "{}",
            chain(REQUIRED_FEATURE_REF_COLS, &custom_tags).format(","),
        )?;
        for fdef in &self.feature_defs {
            // we're writing out the feature reference, skip gene features
            if fdef.feature_type == FeatureType::Gene {
                continue;
            }
            let read = match fdef.read {
                WhichRead::R1 => "R1",
                WhichRead::R2 => "R2",
                WhichRead::I1 => "I1",
                WhichRead::I2 => "I2",
            };
            writeln!(
                writer,
                "{},{},{read},{},{},{}{}{}",
                fdef.id,
                fdef.name,
                fdef.pattern,
                fdef.sequence,
                fdef.feature_type.as_str(),
                if custom_tags.is_empty() { "" } else { "," },
                custom_tags
                    .iter()
                    .map(|&tag| fdef.tags.get(tag).map_or("", String::as_str))
                    .format(","),
            )?;
        }
        Ok(())
    }

    /// Write the feature reference to a TSV file. Creates the `features.tsv.gz` file in the output folder.
    pub fn to_tsv(&self, w: &mut impl Write) -> Result<()> {
        for fd in &self.feature_defs {
            write!(w, "{}\t{}\t{}", fd.id, fd.name, fd.feature_type.as_str())?;
        }
        Ok(())
    }

    /// Validate Beam feature reference (make sure at most one non-targeting antigen_type per beam-ab feature ref
    /// and one non-targeting per allele for beam-t)
    pub fn validate_beam_feature_ref(&self, beam_mode: BeamMode) -> Result<()> {
        let antigen_type_per_allele = self
            .feature_defs
            .iter()
            .filter(|fdef| fdef.feature_type == FeatureType::Barcode(FeatureBarcodeType::Antigen))
            .map(|fdef| {
                let allele = fdef.tags.get(MHC_ALLELE).map_or("", String::as_str);
                let antigen_type = fdef
                    .tags
                    .get(TARGETING_ANTIGEN)
                    .map_or("", String::as_str)
                    .to_lowercase();
                (allele, antigen_type)
            })
            .into_group_map();

        for (allele, antigen_types) in antigen_type_per_allele {
            match beam_mode {
                BeamMode::BeamAB => ensure!(
                    allele.is_empty(),
                    "Error parsing feature reference: Value '{allele}' provided for mhc_allele. \
                     The `mhc_allele` column is invalid for BCR Antigen Capture.",
                ),
                BeamMode::BeamT => ensure!(
                    !allele.is_empty(),
                    "Error parsing feature reference: Missing value for mhc_allele. \
                     The `mhc_allele` column is required for TCR Antigen capture"
                ),
            }

            let num_empty = antigen_types.iter().filter(|&f| f.is_empty()).count();
            ensure!(
                num_empty == 0 || num_empty == antigen_types.len(),
                if allele.is_empty() {
                    anyhow!(
                        "Error parsing feature reference: Empty values for antigen_type detected"
                    )
                } else {
                    anyhow!(
                        "Error parsing feature reference: Empty values for antigen_type detected \
                         for mhc_allele: '{allele}'"
                    )
                }
            );

            let num_non_targeting = antigen_types.into_iter().filter(|f| f == "False").count();
            ensure!(
                num_non_targeting < 2,
                if allele.is_empty() {
                    anyhow!(
                        "Error parsing feature reference: More than one non-targeting \
                         antigen_type detected"
                    )
                } else {
                    anyhow!(
                        "Error parsing feature reference: More than one non-targeting \
                         antigen_type detected for mhc_allele: '{allele}'"
                    )
                }
            );
        }

        Ok(())
    }

    /// Return an iterator over feature definitions matching the filter.
    pub fn iter_feature_defs<F>(&self, feature_type_filter: F) -> impl Iterator<Item = &FeatureDef>
    where
        F: Fn(FeatureType) -> bool,
    {
        self.feature_defs
            .iter()
            .filter(move |fdef| feature_type_filter(fdef.feature_type))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufWriter, Seek, Write};
    use std::path::PathBuf;
    use std::slice;
    use tempfile::NamedTempFile;

    // initialize insta test harness
    #[ctor::ctor(unsafe)]
    fn init() {
        // this ensures insta knows where to find its snap tests
        let cwd = std::env::current_dir().unwrap();
        let workspace_root = cwd.parent().unwrap();
        unsafe { std::env::set_var("INSTA_WORKSPACE_ROOT", workspace_root) }
    }

    const CITESEQ_CSV: &str = "test/feature/citeseq.csv";

    #[test]
    fn test_pattern_anchoring() {
        let anchoring = |pattern: &str| {
            FeatureDef {
                index: 0,
                id: String::new(),
                name: String::new(),
                genome: GenomeName::default(),
                sequence: String::new(),
                pattern: pattern.to_string(),
                read: WhichRead::R2,
                feature_type: FeatureType::Barcode(FeatureBarcodeType::Crispr),
                tags: HashMap::new(),
            }
            .pattern_anchoring()
        };
        let cases = [
            (
                PatternAnchoring::FivePrimePos1Anchored,
                vec![
                    "^(BC)",
                    "5P-(BC)",
                    "5p_(BC)",
                    "5(BC)",
                    "^(BC)T",
                    "^(BC)ACGTN",
                    "^(BC)$",
                    "^(BC)3P",
                    "5P-(BC)AC-3P",
                ],
            ),
            (
                PatternAnchoring::FivePrimePos2PlusAnchored,
                vec![
                    "^AC(BC)",
                    "^ACGTN(BC)",
                    "5P-AC(BC)",
                    "^AC(BC)T",
                    "5P-AC(BC)T-3P",
                ],
            ),
            (
                PatternAnchoring::SeqAnchored,
                vec![
                    "TTCCAGCTTAGCTCTTAAAC(BC)",
                    "AC(BC)",
                    "N(BC)",
                    "(BC)T",
                    "AC(BC)3P",
                    "AC(BC)T$",
                    "(BC)ACGT-3P",
                ],
            ),
            (PatternAnchoring::Untethered, vec!["(BC)"]),
        ];
        for (expected, patterns) in cases {
            for pattern in patterns {
                assert_eq!(anchoring(pattern), expected, "{pattern}");
            }
        }
        for pattern in [
            "", "(BC)$", "(BC)-3P", "(BC)(BC)", "^ac(BC)", "^AX(BC)", "^AC", "^(BC)x",
        ] {
            assert_eq!(anchoring(pattern), PatternAnchoring::Other, "{pattern}");
        }
    }

    #[test]
    fn test_normalize_pattern_markers() {
        assert_eq!(normalize_pattern_markers("5P-AC(BC)T-3P"), "^AC(BC)T$");
        assert_eq!(normalize_pattern_markers("5_(BC)"), "^(BC)");
        assert_eq!(normalize_pattern_markers("(BC)3p"), "(BC)$");
        assert_eq!(normalize_pattern_markers("^AC(BC)"), "^AC(BC)");
    }

    #[test]
    fn test_feature_def_len_with_markers() {
        let len = |pattern: &str| {
            FeatureDef {
                index: 0,
                id: String::new(),
                name: String::new(),
                genome: GenomeName::default(),
                sequence: "ACGTACGT".to_string(),
                pattern: pattern.to_string(),
                read: WhichRead::R2,
                feature_type: FeatureType::Barcode(FeatureBarcodeType::Crispr),
                tags: HashMap::new(),
            }
            .len()
        };
        assert_eq!(len("(BC)"), 8);
        assert_eq!(len("5P-AC(BC)T-3P"), 11);
        assert_eq!(len("^AC(BC)T$"), 11);
    }

    fn read_feature_ref(path: &Path) -> FeatureReference {
        FeatureReference::from_csv(&FeatureReferencePath::from(path), None).unwrap()
    }

    #[test]
    fn test_select_features() {
        let mut feature_ref = read_feature_ref(Path::new(CITESEQ_CSV));
        let n = feature_ref.num_features();
        assert!(n >= 4);
        // The target set has the first three features.
        let on_target: Vec<bool> = (0..n).map(|i| i < 3).collect();
        feature_ref.target_set = Some(TargetSet::from_bools("targets", &on_target));
        // Drop the second feature.
        let keep: Vec<bool> = (0..n).map(|i| i != 1).collect();
        let selected = feature_ref.select_features(&keep);

        assert_eq!(selected.num_features(), n - 1);
        assert!(
            selected
                .feature_defs
                .iter()
                .enumerate()
                .all(|(i, feature_def)| feature_def.index == i)
        );
        assert_eq!(selected.feature_defs[0].id, feature_ref.feature_defs[0].id);
        assert_eq!(selected.feature_defs[1].id, feature_ref.feature_defs[2].id);
        // The target set keeps the features 0 and 2, which are now 0 and 1.
        let target_set = selected.target_set.as_ref().unwrap();
        assert_eq!(target_set.name(), "targets");
        assert_eq!(target_set.to_feature_indices_vec(), vec![0, 1]);
        // Every index of the feature maps is a valid index of the selected feature reference.
        let indices = selected
            .feature_maps
            .values()
            .flat_map(|patterns| patterns.values().flatten());
        assert!(indices.clone().count() > 0);
        assert!(indices.into_iter().all(|&i| i < n - 1));
        // Dropping every target feature drops the target set.
        let keep: Vec<bool> = (0..n).map(|i| i >= 3).collect();
        assert!(feature_ref.select_features(&keep).target_set.is_none());
        // Keeping every feature is the identity.
        assert_eq!(feature_ref.select_features(&vec![true; n]), feature_ref);
    }

    #[test]
    fn test_to_csv() {
        let ref1 = read_feature_ref(Path::new(CITESEQ_CSV));
        let mut buf = Vec::new();
        ref1.to_csv(&mut buf).unwrap();
        let ref2 = FeatureReference::new(&[], None, Some(buf.as_slice()), None, None, None, None)
            .context(String::from_utf8(buf).unwrap())
            .unwrap();
        assert_eq!(ref1, ref2);
    }

    #[test]
    fn test_read_gzipped_feature_reference() {
        let plain = read_feature_ref(Path::new(CITESEQ_CSV));
        let bytes = std::fs::read(CITESEQ_CSV).unwrap();
        let mut f = NamedTempFile::with_suffix(".csv.gz").unwrap();
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(&bytes).unwrap();
        f.write_all(&enc.finish().unwrap()).unwrap();
        assert_eq!(read_feature_ref(f.path()), plain);
    }

    #[test]
    fn test_read_zstd_feature_reference() {
        let plain = read_feature_ref(Path::new(CITESEQ_CSV));
        let bytes = std::fs::read(CITESEQ_CSV).unwrap();
        let mut f = NamedTempFile::with_suffix(".csv.zst").unwrap();
        f.write_all(&zstd::encode_all(bytes.as_slice(), 3).unwrap())
            .unwrap();
        assert_eq!(read_feature_ref(f.path()), plain);
    }

    /// A `file://` URL is classified as remote by `UniversalPath` and read
    /// through `object_store`'s local-filesystem backend rather than
    /// `std::fs` directly, exercising the same code path an `s3://` feature
    /// reference would take.
    #[test]
    fn test_read_feature_reference_over_object_store() {
        let plain = read_feature_ref(Path::new(CITESEQ_CSV));
        let remote_path = PathBuf::from(format!(
            "file://{}",
            std::fs::canonicalize(CITESEQ_CSV).unwrap().display()
        ));
        assert_eq!(read_feature_ref(&remote_path), plain);
    }

    #[test]
    fn test_serialize_feature_type() -> Result<()> {
        let gex = "\"Gene Expression\"";
        assert_eq!(serde_json::to_string(&FeatureType::Gene)?, gex);
        assert_eq!(serde_json::from_str::<FeatureType>(gex)?, FeatureType::Gene);

        let mut f = tempfile::tempfile()?;
        bincode::serialize_into(BufWriter::new(&f), &FeatureType::Gene)?;
        f.rewind()?;
        let gex: FeatureType = bincode::deserialize_from(BufReader::new(f))?;
        assert_eq!(gex, FeatureType::Gene);

        Ok(())
    }

    #[test]
    fn test_get_genome_from_feature_id() {
        let x = GenomeName::from("X");
        let ab = GenomeName::from("A_B");
        assert_eq!(get_genome_from_feature_id("A_B_C", slice::from_ref(&x)), &x);
        assert_eq!(
            get_genome_from_feature_id("A_B_C", &[x.clone(), ab.clone()]),
            &ab
        );
        assert_eq!(
            get_genome_from_feature_id("DEPRECATED_A_B_C", slice::from_ref(&x)),
            &x
        );
        assert_eq!(
            get_genome_from_feature_id("DEPRECATED_A_B_C", &[x.clone(), ab.clone()]),
            &ab
        );
    }

    #[test]
    #[should_panic]
    fn test_get_genome_from_feature_id_genome_not_found() {
        let x = GenomeName::from("X");
        let y = GenomeName::from("Y");
        get_genome_from_feature_id("DEPRECATED_C", &[x.clone(), y.clone()]);
    }

    #[test]
    #[should_panic]
    fn test_get_genome_from_deprecated_feature_id_genome_not_found() {
        let x = GenomeName::from("X");
        let y = GenomeName::from("Y");
        get_genome_from_feature_id("DEPRECATED_C", &[x.clone(), y.clone()]);
    }

    #[test]
    #[should_panic]
    fn test_get_genome_from_feature_id_empty_genomes() {
        get_genome_from_feature_id("A_B_C", &[]);
    }

    const HEADER: &str = "id,name,read,pattern,sequence,feature_type";
    const ROW: &str =
        "CD3,CD3_TotalB,R2,5PNNNNNNNNNN(BC)NNNNNNNNN,AACAAGACCCTTGAG,Antibody Capture";
    const CRISPR_NT_ROW: &str =
        "NT_01,NT_01,R2,(BC)GTTTAAGAGCTAAGCTGGAA,GGCGAGTTCGACCCTAAAAG,CRISPR Guide Capture";

    fn parse_feature_csv(csv: &[u8]) -> Result<FeatureReference> {
        FeatureReference::new(&[], None, Some(csv), None, None, None, None)
    }

    #[test]
    fn test_invalid_feature_references() {
        let invalid_utf8 = b"id,name,read,pattern,sequence,feature_type\n\
                             CD3,C\xff3,R2,(BC),ACGT,Antibody Capture\n";
        let cases: Vec<(&str, Vec<u8>, &str)> = vec![
            (
                "non-ascii name",
                format!("{HEADER}\nCD3,Cñ3_TotalB,R2,5PNNNNNNNNNN(BC)NNNNNNNNN,AACAAGACCCTTGAG,Antibody Capture\n")
                    .into_bytes(),
                "contains non-ascii characters on line 2.\n\nRow:\nCD3,Cñ3_TotalB,R2,",
            ),
            (
                "non-ascii header",
                format!("id,näme,read,pattern,sequence,feature_type\n{ROW}\n").into_bytes(),
                "contains non-ascii characters on line 1.",
            ),
            (
                "invalid utf-8",
                invalid_utf8.to_vec(),
                "invalid utf-8 characters on line 2",
            ),
            ("empty file", Vec::new(), "The feature reference csv file has no data."),
            (
                "tab in name",
                format!("{HEADER}\nCD3,CD3\tTotalB,R2,5PNNNNNNNNNN(BC)NNNNNNNNN,AACAAGACCCTTGAG,Antibody Capture\n")
                    .into_bytes(),
                "Feature name field cannot contain tabs: 'CD3\tTotalB'",
            ),
            (
                "duplicate column",
                format!("{HEADER},name\n{ROW},x\n").into_bytes(),
                "duplicated column: name",
            ),
            (
                "reserved column",
                format!("{HEADER},genome\n{ROW},GRCh38\n").into_bytes(),
                "Found invalid column name \"genome.\"",
            ),
            (
                "isotype_control value",
                format!("{HEADER},isotype_control\n{ROW},maybe\n").into_bytes(),
                "isotype_control should be TRUE or FALSE, but has unexpected value: maybe",
            ),
            (
                "too many fields",
                format!("{HEADER}\n{ROW},extra\n").into_bytes(),
                "more columns than the header on line 2",
            ),
            (
                "too few fields",
                format!("{HEADER}\nCD3,CD3_TotalB,R2\n").into_bytes(),
                "missing fields on line 2",
            ),
            (
                "non-targeting name spelling",
                format!(
                    "{HEADER},target_gene_id,target_gene_name\n{CRISPR_NT_ROW},Non-Targeting,Non-targeting\n"
                )
                .into_bytes(),
                "'Non-targeting' was specified as the target_gene_name for the feature NT_01",
            ),
            (
                "non-targeting id spelling",
                format!(
                    "{HEADER},target_gene_id,target_gene_name\n{CRISPR_NT_ROW},NonTargeting,Non-Targeting\n"
                )
                .into_bytes(),
                "'NonTargeting' was specified as the target_gene_id for the feature NT_01",
            ),
            (
                "unknown feature type",
                format!("{HEADER}\nCD3,CD3,R2,(BC),ACGT,Gene Expression\n").into_bytes(),
                "Unknown feature_type 'Gene Expression'",
            ),
            (
                "whitespace in id",
                format!("{HEADER}\nC D3,CD3,R2,(BC),ACGT,Antibody Capture\n").into_bytes(),
                "Feature id field cannot contain whitespace",
            ),
        ];
        for (case, csv, expected) in cases {
            let err = parse_feature_csv(&csv).expect_err(case).to_string();
            assert!(
                err.starts_with(&format!("{FEATURE_REF_ERROR_CODE}: ")),
                "{case}: {err}"
            );
            assert!(err.contains(expected), "{case}: {err}");
            assert!(err.ends_with(crate::ERROR_CODE_INFO), "{case}: {err}");
        }
    }

    #[test]
    fn test_valid_feature_references() {
        let ok = |csv: String| parse_feature_csv(csv.as_bytes()).unwrap().num_features();
        // A header with no rows is a valid, empty feature reference.
        assert_eq!(ok(format!("{HEADER}\n")), 0);
        // Tag columns, a repeated empty column name, and a lowercase boolean are accepted. The
        // target gene tags of a non-CRISPR feature are not checked.
        assert_eq!(
            ok(format!(
                "{HEADER},isotype_control,target_gene_id,target_gene_name,,\n{ROW},true,non-targeting,non-targeting,,\n"
            )),
            1
        );
        // The exact spelling of the non-targeting control is accepted.
        assert_eq!(
            ok(format!(
                "{HEADER},target_gene_id,target_gene_name\n{CRISPR_NT_ROW},Non-Targeting,Non-Targeting\n"
            )),
            1
        );
    }
}
