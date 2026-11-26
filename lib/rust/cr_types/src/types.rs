//! cr_types::types

use crate::rna_read::RnaLibraryInfo;
use crate::sample_def::FastqMode;
use crate::{AggrLibraryInfo, FeatureReference};
use anyhow::{Context, Result, bail, ensure};
use barcode::{Barcode, BarcodeConstruct, BarcodeFromString, BcSegSeq};
use itertools::Itertools;
use martian::{AsMartianPrimaryType, MartianFileType, MartianPrimaryType};
use martian_derive::{MartianStruct, MartianType};
use martian_filetypes::FileTypeRead;
use martian_filetypes::bin_file::BinaryFormat;
use martian_filetypes::json_file::{JsonFile, JsonFormat};
use metric::{AsMetricPrefix, JsonReport, SimpleHistogram, TxHashMap, TxHashSet, TxHasher};
use rust_htslib::bam::{Header, HeaderView};
use serde::de::{IgnoredAny, SeqAccess, Visitor};
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use serde_with::{DeserializeFromStr, SerializeDisplay};
use shardio::SortKey;
use std::borrow::{Borrow, Cow};
use std::convert::TryFrom;
use std::fmt::{self, Display, Formatter};
use std::fs::read_to_string;
use std::hash::Hash;
use std::path::PathBuf;
use std::str::FromStr;
use strum::{Display, EnumString, IntoStaticStr};
use umi::UmiType;

/// Sentinel value indicating a UMI count does not come from a probe
/// in datasets that are mixed probe/no-probe (e.g. RTL + FB).
pub const PROBE_IDX_SENTINEL_VALUE: i32 = -1;

/// Define a newtype wrapping a [`universal_io::UniversalPath`] with the given file
/// extension as its MRO type. It derefs to `UniversalPath`, not `Path`, so every
/// read must go through `UniversalPath`.
macro_rules! martian_universal_path_type {
    ($(#[$attr:meta])* $vis:vis $name:ident, $ext:literal) => {
        $(#[$attr])*
        #[derive(
            ::std::clone::Clone,
            ::std::cmp::Eq,
            ::std::cmp::PartialEq,
            ::serde::Deserialize,
            ::serde::Serialize,
        )]
        #[serde(transparent)]
        $vis struct $name(::universal_io::UniversalPath);

        impl $name {
            /// The file extension associated with this path type.
            pub const EXTENSION: &'static str = $ext;
        }

        impl ::std::ops::Deref for $name {
            type Target = ::universal_io::UniversalPath;

            fn deref(&self) -> &Self::Target {
                &self.0
            }
        }

        impl ::std::convert::AsRef<::universal_io::UniversalPath> for $name {
            fn as_ref(&self) -> &::universal_io::UniversalPath {
                &self.0
            }
        }

        impl ::std::fmt::Debug for $name {
            fn fmt(&self, f: &mut ::std::fmt::Formatter<'_>) -> ::std::fmt::Result {
                ::std::fmt::Debug::fmt(&self.0, f)
            }
        }

        impl ::std::fmt::Display for $name {
            fn fmt(&self, f: &mut ::std::fmt::Formatter<'_>) -> ::std::fmt::Result {
                ::std::fmt::Display::fmt(&self.0, f)
            }
        }

        impl ::martian::AsMartianPrimaryType for $name {
            fn as_martian_primary_type() -> ::martian::MartianPrimaryType {
                ::martian::MartianPrimaryType::FileType(Self::EXTENSION.to_string())
            }
        }

        impl<T> ::std::convert::From<T> for $name
        where
            ::universal_io::UniversalPath: ::std::convert::From<T>,
        {
            /// Construct a new path without modifying the file extension.
            fn from(source: T) -> Self {
                Self(source.into())
            }
        }
    };
}

pub(crate) use martian_universal_path_type;

// File Types

#[expect(missing_docs)]
mod filetypes {
    use martian_derive::martian_filetype;
    use serde::{Deserialize, Serialize};

    martian_filetype!(AlignShardFile, "asf");
    martian_filetype!(BarcodeSetFile, "blf");
    martian_filetype!(BcSegmentCountFile, "bsc");
    martian_filetype!(CountShardFile, "csf");
    martian_filetype!(FastaFile, "fa");
    martian_filetype!(FeatureCountFile, "fbc");
    martian_filetype!(FeatureReferenceFile, "frf");
    martian_filetype!(H5File, "h5");
    martian_filetype!(Mtx, "mtx");
    martian_filetype!(SamHeaderFile, "sam");
    martian_filetype!(Vcf, "vcf");
}

pub use filetypes::{
    AlignShardFile, BarcodeSetFile, BcSegmentCountFile, CountShardFile, FeatureCountFile, H5File,
    Mtx, SamHeaderFile, Vcf,
};

/// Binary format for barcode segment counts.
pub type BcSegmentCountFormat = BinaryFormat<
    BcSegmentCountFile,
    TxHashMap<LibraryType, BarcodeConstruct<SimpleHistogram<BcSegSeq>>>,
>;

/// Binary format for feature counts.
pub type FeatureCountFormat = BinaryFormat<FeatureCountFile, Vec<i64>>;

/// JSON format for barcode sets.
pub type BarcodeSetFormat = JsonFormat<BarcodeSetFile, TxHashSet<Barcode>>;

/// Binary format for feature references.
pub type FeatureReferenceFormat = BinaryFormat<filetypes::FeatureReferenceFile, FeatureReference>;

// End File Types

/// A feature ID.
pub type FeatureID = String;

/// A feature name.
pub type FeatureName = String;

/// A genome name.
#[derive(
    Clone,
    Debug,
    Default,
    Hash,
    Eq,
    PartialEq,
    Ord,
    PartialOrd,
    Serialize,
    Deserialize,
    derive_more::Deref,
    derive_more::Display,
)]
#[deref(forward)]
pub struct GenomeName(Box<str>);

impl GenomeName {
    /// Return this genome name as a string slice.
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl AsRef<[u8]> for GenomeName {
    fn as_ref(&self) -> &[u8] {
        self.0.as_bytes()
    }
}

impl Borrow<str> for GenomeName {
    fn borrow(&self) -> &str {
        &self.0
    }
}

impl From<String> for GenomeName {
    fn from(value: String) -> Self {
        GenomeName(Box::from(value))
    }
}

impl From<&str> for GenomeName {
    fn from(value: &str) -> Self {
        GenomeName(Box::from(value))
    }
}

impl AsMetricPrefix for GenomeName {
    fn as_metric_prefix(&self) -> Option<&str> {
        Some(&self.0)
    }
}

impl AsMartianPrimaryType for GenomeName {
    fn as_martian_primary_type() -> MartianPrimaryType {
        MartianPrimaryType::Str
    }
}

/// Count of the number of UMIs observed for one feature in one barcode.  Corresponds
/// to a single entry in the feature x barcode matrix.
#[derive(Serialize, Deserialize, Debug, Clone, Copy, Ord, PartialOrd, Eq, PartialEq)]
pub struct FeatureBarcodeCount {
    /// The barcode.
    pub barcode: Barcode,
    /// Index of the feature.
    pub feature_idx: u32,
    /// Number of UMIs.
    pub umi_count: u32,
}

/// Sort by barcode and then by feature.
pub struct BarcodeThenFeatureOrder;

impl SortKey<FeatureBarcodeCount> for BarcodeThenFeatureOrder {
    type Key = (Barcode, u32);

    fn sort_key(fbc: &FeatureBarcodeCount) -> Cow<'_, Self::Key> {
        Cow::Owned((fbc.barcode, fbc.feature_idx))
    }
}

/// Count of the number of UMIs observed for one probe in one barcode.  Corresponds
/// to a single entry in the probe x barcode matrix.
#[derive(Serialize, Deserialize, Clone, Ord, PartialOrd, Eq, PartialEq)]
pub struct ProbeBarcodeCount {
    /// The barcode.
    pub barcode: Barcode,
    /// Index of the probe.
    pub probe_idx: u32,
    /// Number of UMIs.
    pub umi_count: u32,
}

/// A single UMI count - corresponds to a single entry
/// in the `molecule_info.h5` file. Must be be nested
/// inside a `BcUmiInfo` to know the barcode associated
/// with this count.
#[derive(Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Serialize, Deserialize, Debug)]
pub struct UmiCount {
    /// Index of the library.
    pub library_idx: u16,
    /// Index of the feature.
    pub feature_idx: u32,
    /// The UMI sequence encoded as an integer.
    pub umi: u32,
    /// Number of reads supporting this UMI.
    pub read_count: u32,
    /// Type of UMI (transcriptomic, non-transcriptomic, etc.).
    pub utype: UmiType,
    /// Index of the probe, if applicable.
    pub probe_idx: Option<i32>,
}

impl UmiCount {
    /// Return `true` if this UMI has at least `min_reads_per_umi` supporting reads.
    pub fn has_enough_reads(&self, min_reads_per_umi: usize) -> bool {
        self.read_count as usize >= min_reads_per_umi
    }
}

/// UMI count information for one barcode
#[derive(Serialize, Deserialize, Debug)]
pub struct BcUmiInfo {
    /// The barcode.
    pub barcode: Barcode,
    /// List of UMI counts for this barcode.
    pub umi_counts: Vec<UmiCount>,
}

impl SortKey<BcUmiInfo> for BcUmiInfo {
    type Key = Barcode;

    fn sort_key(bc_info: &BcUmiInfo) -> Cow<'_, Self::Key> {
        Cow::Owned(bc_info.barcode)
    }
}

impl BcUmiInfo {
    /// Convert a `BcUmiInfo`, which contains one entry per UMI, into a FeatureBarcodeCount
    /// which contains one entry per non-zero feature.
    pub fn feature_counts(&self) -> impl Iterator<Item = FeatureBarcodeCount> + '_ {
        self.umi_counts
            .iter()
            .map(|c| c.feature_idx)
            .counts_with_hasher(TxHasher)
            .into_iter()
            .map(|(feature_idx, umi_count)| FeatureBarcodeCount {
                barcode: self.barcode,
                umi_count: u32::try_from(umi_count).unwrap(),
                feature_idx,
            })
    }

    /// Convert a `BcUmiInfo`, which contains one entry per UMI, into a `ProbeBarcodeCount`
    /// which contains one entry per non-zero probe.
    pub fn probe_counts(&self) -> impl Iterator<Item = ProbeBarcodeCount> + '_ {
        self.umi_counts
            .iter()
            .filter_map(|x| match x.probe_idx {
                None | Some(PROBE_IDX_SENTINEL_VALUE) => None,
                Some(probe_index) => Some(u32::try_from(probe_index).unwrap()),
            })
            .counts_with_hasher(TxHasher)
            .into_iter()
            .map(|(probe_idx, umi_count)| ProbeBarcodeCount {
                barcode: self.barcode,
                umi_count: u32::try_from(umi_count).unwrap(),
                probe_idx,
            })
    }
}

/// File or inline bytes.
#[expect(missing_docs)]
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, MartianStruct)]
pub struct FileOrBytes {
    #[mro_type = "file"]
    pub file: Option<PathBuf>,
    pub bytes: Option<String>,
}

/// Macro to create string-backed enums with serde and strum derives.
#[macro_export]
macro_rules! enum_maker {
    ($(#[$meta:meta])* $name:ident, $( ($field:ident, $lit: literal $(, $alias: literal)*) ),*) => {
        #[derive(
            Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize, Deserialize,
            EnumString, IntoStaticStr,
        )]
        $(#[$meta])*
        pub enum $name {
            $(
                #[doc = $lit]
                #[serde(rename = $lit)]
                #[strum(to_string = $lit)]
                $(
                    #[serde(alias = $alias)]
                    #[strum(serialize = $alias)]
                )*
                $field,
            )*
        }

        impl $name {
            /// Return the string representation of this variant.
            pub fn as_str(&self) -> &'static str {
                self.into()
            }
        }
    };
}

/// A sample barcode ID string
pub type SampleBarcodeID = String;

/// A sample ID string
pub type SampleId = String;

/// A SampleAssignment refers to the sample assignment status of a barcode or group of barcodes:
/// - `Unassigned`: not assigned to any sample
/// - `Assigned(String)`: assigned to the specified sample_id (a string)
#[derive(Debug, Clone, PartialEq, Eq, Hash, Ord, PartialOrd)]
pub enum SampleAssignment {
    /// Not multiplexed.
    NonMultiplexed,
    /// Unassigned to any sample.
    Unassigned,
    /// Assigned to the specified sample.
    Assigned(SampleId),
}

impl SampleAssignment {
    /// Return the string representation of this assignment.
    pub fn as_str(&self) -> &str {
        match self {
            SampleAssignment::NonMultiplexed => "non_multiplexed",
            SampleAssignment::Unassigned => "unassigned",
            SampleAssignment::Assigned(sample_id) => sample_id.as_str(),
        }
    }
}

impl From<String> for SampleAssignment {
    fn from(s: String) -> Self {
        match s.as_str() {
            "unassigned" | "Unassigned" => SampleAssignment::Unassigned,
            "non_multiplexed" | "Non_multiplexed" => SampleAssignment::NonMultiplexed,
            _ => SampleAssignment::Assigned(s),
        }
    }
}

impl AsMartianPrimaryType for SampleAssignment {
    fn as_martian_primary_type() -> MartianPrimaryType {
        MartianPrimaryType::Str
    }
}

impl Display for SampleAssignment {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl Serialize for SampleAssignment {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        match self {
            SampleAssignment::Assigned(sample) => serializer.serialize_str(sample),
            SampleAssignment::Unassigned => serializer.serialize_str("unassigned"),
            SampleAssignment::NonMultiplexed => serializer.serialize_str("non_multiplexed"),
        }
    }
}

impl<'de> Deserialize<'de> for SampleAssignment {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        struct SampleAssignmentVisitor;
        impl Visitor<'_> for SampleAssignmentVisitor {
            type Value = SampleAssignment;
            fn expecting(&self, f: &mut Formatter<'_>) -> fmt::Result {
                f.write_str(
                    "A string of either the assigned sample ID, \"unassigned\", or \"non_multiplexed\"",
                )
            }

            fn visit_str<E: serde::de::Error>(self, s: &str) -> Result<Self::Value, E> {
                Ok(SampleAssignment::from(s.to_string()))
            }
        }
        deserializer.deserialize_any(SampleAssignmentVisitor)
    }
}

/// File type for sample barcodes JSON.
pub type SampleBarcodesFile = JsonFile<SampleBarcodes>;

/// A map of sample IDs to their barcodes.
#[derive(Debug, Eq, PartialEq)]
pub struct SampleBarcodes(TxHashMap<SampleAssignment, Vec<Barcode>>);

impl SampleBarcodes {
    /// Count barcode memberships per assignment without retaining barcode strings.
    pub fn read_counts(path: &SampleBarcodesFile) -> Result<TxHashMap<SampleAssignment, usize>> {
        struct Count(usize);
        impl<'de> Deserialize<'de> for Count {
            fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
                struct CountVisitor;
                impl<'de> Visitor<'de> for CountVisitor {
                    type Value = Count;
                    fn expecting(&self, f: &mut Formatter<'_>) -> fmt::Result {
                        f.write_str("an array of barcodes")
                    }
                    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Count, A::Error> {
                        let mut count = 0;
                        while seq.next_element::<IgnoredAny>()?.is_some() {
                            count += 1;
                        }
                        Ok(Count(count))
                    }
                }
                deserializer.deserialize_seq(CountVisitor)
            }
        }
        let reader = std::io::BufReader::new(std::fs::File::open(path)?);
        let counts: TxHashMap<SampleAssignment, Count> = serde_json::from_reader(reader)?;
        Ok(counts
            .into_iter()
            .map(|(sample, Count(n))| (sample, n))
            .collect())
    }

    /// Read a sample barcodes JSON file and return the samples.
    pub fn read_samples(
        sample_barcodes_json: Option<&SampleBarcodesFile>,
    ) -> Result<Vec<SampleAssignment>> {
        let Some(sample_barcodes_json) = sample_barcodes_json else {
            return Ok(vec![SampleAssignment::NonMultiplexed]);
        };

        let f: JsonFile<TxHashMap<SampleAssignment, IgnoredAny>> =
            JsonFile::from_path(sample_barcodes_json);
        Ok(f.read()?.into_keys().collect())
    }

    /// Read a sample barcodes JSON file and return the samples and NonMultiplexed.
    pub fn read_samples_with_unassigned(
        sample_barcodes_json: Option<&SampleBarcodesFile>,
    ) -> Result<Vec<SampleAssignment>> {
        if sample_barcodes_json.is_none() {
            return Ok(vec![SampleAssignment::NonMultiplexed]);
        };

        let mut samples = SampleBarcodes::read_samples(sample_barcodes_json)?;
        samples.push(SampleAssignment::Unassigned);
        Ok(samples)
    }

    /// Read a sample barcodes JSON file.
    pub fn read_from_json(sample_barcodes_json: Option<&SampleBarcodesFile>) -> Result<Self> {
        let Some(sample_barcodes_json) = sample_barcodes_json else {
            return Ok(Self(TxHashMap::default()));
        };

        let loaded: TxHashMap<SampleAssignment, Vec<BarcodeFromString>> = serde_json::from_str(
            &read_to_string(sample_barcodes_json)
                .with_context(|| sample_barcodes_json.display().to_string())?,
        )?;

        let sample_to_barcodes = loaded
            .into_iter()
            .map(|(sample, barcodes)| (sample, barcodes.into_iter().map(Barcode::from).collect()))
            .collect();
        Ok(SampleBarcodes(sample_to_barcodes))
    }

    /// Return whether this analysis is multiplexed.
    /// "multiplexed" in this context describes any multi run where we are writing a per-sample
    /// molecule info/bams/etc rather than the count or raw (uber) versions of files even if it's
    /// "non-multiplexed" multi run, that single sample is treated like a single muxed sample for
    /// simplicity internally.
    pub fn is_multiplexed(&self) -> bool {
        !self.0.is_empty()
    }

    /// Return the barcodes for one sample.
    pub fn get_barcodes(&self, sample: &SampleAssignment) -> Option<&[Barcode]> {
        if self.is_multiplexed() {
            Some(self.0[sample].as_slice())
        } else {
            None
        }
    }

    /// Return the barcodes for one sample.
    pub fn into_barcodes(mut self, sample: &SampleAssignment) -> Option<Vec<Barcode>> {
        if self.is_multiplexed() {
            let barcodes = self.0.remove(sample);
            assert!(barcodes.is_some());
            barcodes
        } else {
            None
        }
    }

    /// Return the samples.
    pub fn get_samples(&self) -> Vec<&SampleAssignment> {
        if self.is_multiplexed() {
            self.0.keys().sorted().collect()
        } else {
            vec![&SampleAssignment::NonMultiplexed]
        }
    }

    /// Return the samples and Unassigned.
    pub fn get_samples_with_unassigned(&self) -> Vec<&SampleAssignment> {
        if self.is_multiplexed() {
            let mut samples = self.get_samples();
            samples.push(&SampleAssignment::Unassigned);
            samples
        } else {
            vec![&SampleAssignment::NonMultiplexed]
        }
    }
}

impl IntoIterator for SampleBarcodes {
    type Item = (SampleAssignment, Vec<Barcode>);
    type IntoIter = std::collections::hash_map::IntoIter<SampleAssignment, Vec<Barcode>>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

/// A map of barcodes to sample assignments.
pub struct BarcodeToSample<'a> {
    barcode_to_sample: Option<TxHashMap<&'a Barcode, &'a SampleAssignment>>,
}

impl BarcodeToSample<'_> {
    /// Construct a map of barcodes to samples.
    pub fn construct(sample_barcodes: &SampleBarcodes) -> BarcodeToSample<'_> {
        if !sample_barcodes.is_multiplexed() {
            return BarcodeToSample {
                barcode_to_sample: None,
            };
        }

        let barcode_to_sample = sample_barcodes
            .0
            .iter()
            .flat_map(|(sample, barcodes)| barcodes.iter().map(move |barcode| (barcode, sample)))
            .collect();
        BarcodeToSample {
            barcode_to_sample: Some(barcode_to_sample),
        }
    }

    /// Return the sample assignment of a barcode.
    pub fn get_sample(&self, barcode: &Barcode) -> &SampleAssignment {
        let Some(barcode_to_sample) = &self.barcode_to_sample else {
            return &SampleAssignment::NonMultiplexed;
        };
        barcode_to_sample
            .get(barcode)
            .unwrap_or(&&SampleAssignment::Unassigned)
    }
}

enum_maker! {
    /// Type of targeting
    #[derive(MartianType)]
    TargetingMethod,
    (HybridCapture, "hybrid_capture"),
    (TemplatedLigation, "templated_ligation")
}

enum_maker! {
    /// Multiplexing information encoded at the level of reads.
    ReadLevel,
    (RTL, "RTL"),
    (OH, "OH"),
    (CMX,"CMX")
}

enum_maker! {
    /// Multiplexing information encoded at the level of cells.
    CellLevel,
    (CMO, "CMO"),
    (Hashtag, "Hashtag")
}

/// Barcode multiplexing type.
#[derive(Debug, PartialEq, Eq, Clone, Copy, Ord, PartialOrd, Hash, Serialize, Deserialize)]
#[serde(untagged)]
pub enum BarcodeMultiplexingType {
    /// Cell-level multiplexing.
    CellLevel(CellLevel),
    /// Read-level multiplexing.
    ReadLevel(ReadLevel),
}

impl BarcodeMultiplexingType {
    /// CMO multiplexing constant.
    pub const CMO: Self = Self::CellLevel(CellLevel::CMO);
    /// Hashtag multiplexing constant.
    #[expect(non_upper_case_globals)]
    pub const Hashtag: Self = Self::CellLevel(CellLevel::Hashtag);
    /// RTL multiplexing constant.
    pub const RTL: Self = Self::ReadLevel(ReadLevel::RTL);
    /// OH multiplexing constant.
    pub const OH: Self = Self::ReadLevel(ReadLevel::OH);
    /// CMX multiplexing constant.
    pub const CMX: Self = Self::ReadLevel(ReadLevel::CMX);

    /// Return the string representation.
    pub fn as_str(&self) -> &'static str {
        match self {
            BarcodeMultiplexingType::CellLevel(cl) => cl.as_str(),
            BarcodeMultiplexingType::ReadLevel(rl) => rl.as_str(),
        }
    }

    /// Check if this is RTL multiplexing.
    pub fn is_rtl(&self) -> bool {
        *self == Self::RTL
    }

    /// Check if this is OH multiplexing.
    pub fn is_oh(&self) -> bool {
        *self == Self::OH
    }

    /// Check if this is CMX multiplexing.
    pub fn is_cmx(&self) -> bool {
        *self == Self::CMX
    }

    /// Check if this is CMO multiplexing.
    pub fn is_cmo(&self) -> bool {
        *self == Self::CMO
    }

    /// Check if this is Hashtag multiplexing.
    pub fn is_hashtag(&self) -> bool {
        *self == Self::Hashtag
    }
}

impl AsMartianPrimaryType for BarcodeMultiplexingType {
    fn as_martian_primary_type() -> MartianPrimaryType {
        MartianPrimaryType::Str
    }
}

enum_maker! {
    /// VDJ chain type.
    #[derive(MartianType)]
    VdjChainType,
    (VdjT, "VDJ-T"),
    (VdjB, "VDJ-B"),
    (VdjTGD, "VDJ-T-GD"),
    (Auto, "VDJ")
}

#[expect(clippy::derivable_impls)]
impl Default for VdjChainType {
    fn default() -> Self {
        VdjChainType::Auto
    }
}

enum_maker! {
    /// Feature barcode type.
    #[derive(strum::Display, strum::EnumIter)]
    FeatureBarcodeType,
    (Antibody, "Antibody Capture"),
    (Antigen, "Antigen Capture"),
    (Crispr, "CRISPR Guide Capture"),
    (Multiplexing, "Multiplexing Capture", "FEATURETEST", "Multiplexing Tag Capture"),
    (Custom, "Custom")
}

impl FeatureBarcodeType {
    const ANTIBODY_SNAKE_CASE: &'static str = "antibody_capture";
    const ANTIGEN_SNAKE_CASE: &'static str = "antigen_capture";
    const CRISPR_SNAKE_CASE: &'static str = "crispr_guide_capture";
    const MUTLIPLEXING_SNAKE_CASE: &'static str = "multiplexing_capture";
    const CUSTOM_SNAKE_CASE: &'static str = "custom";

    /// Return a snake_case representation of this feature barcode type.
    pub fn as_snake_case(&self) -> &'static str {
        match self {
            Self::Antibody => Self::ANTIBODY_SNAKE_CASE,
            Self::Antigen => Self::ANTIGEN_SNAKE_CASE,
            Self::Crispr => Self::CRISPR_SNAKE_CASE,
            Self::Multiplexing => Self::MUTLIPLEXING_SNAKE_CASE,
            Self::Custom => Self::CUSTOM_SNAKE_CASE,
        }
    }

    /// Parse a snake-case representation of this feature barcode type.
    pub fn from_snake_case(s: &str) -> Result<Self> {
        Ok(match s {
            Self::ANTIBODY_SNAKE_CASE => Self::Antibody,
            Self::ANTIGEN_SNAKE_CASE => Self::Antigen,
            Self::CRISPR_SNAKE_CASE => Self::Crispr,
            Self::MUTLIPLEXING_SNAKE_CASE => Self::Multiplexing,
            Self::CUSTOM_SNAKE_CASE => Self::Custom,
            _ => {
                bail!("unable to parse '{s}' as a feature barcode type");
            }
        })
    }

    /// Return the metric prefix for this feature barcode type as a static str.
    pub fn as_metric_prefix_static(&self) -> Option<&'static str> {
        match self {
            Self::Antibody => Some("ANTIBODY"),
            Self::Antigen => Some("ANTIGEN"),
            Self::Crispr => Some("CRISPR"),
            Self::Custom => Some("Custom"),
            Self::Multiplexing => Some("MULTIPLEXING"),
        }
    }
}

impl AsMetricPrefix for FeatureBarcodeType {
    /// Return the metric prefix for this feature barcode type.
    fn as_metric_prefix(&self) -> Option<&str> {
        self.as_metric_prefix_static()
    }
}

/// An enum which encapsulates both a library type and all the features
/// associated with it. All the gem wells in a single multi run should have
/// an identical set of `LibraryType`
#[derive(
    Debug, Default, Copy, Clone, PartialOrd, Ord, PartialEq, Eq, Hash, Serialize, DeserializeFromStr,
)]
#[serde(into = "&str")]
pub enum LibraryType {
    /// Gene expression library.
    #[default]
    GeneExpression,
    /// VDJ library.
    Vdj(VdjChainType),
    /// Feature barcoding library.
    FeatureBarcodes(FeatureBarcodeType),
    /// ATAC library.
    Atac,
}

impl Display for LibraryType {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl From<LibraryType> for &'static str {
    fn from(library_type: LibraryType) -> &'static str {
        library_type.as_str()
    }
}

impl FromStr for LibraryType {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Ok(match s {
            Self::GENE_EXPRESSION_STR => Self::GeneExpression,
            Self::ATAC_STR => Self::Atac,
            _ => {
                if let Ok(fb) = FeatureBarcodeType::from_str(s) {
                    Self::FeatureBarcodes(fb)
                } else if let Ok(ct) = VdjChainType::from_str(s) {
                    Self::Vdj(ct)
                } else {
                    bail!("unable to parse {s} as LibraryType");
                }
            }
        })
    }
}

impl AsMartianPrimaryType for LibraryType {
    fn as_martian_primary_type() -> MartianPrimaryType {
        MartianPrimaryType::Str
    }
}

impl From<FeatureBarcodeType> for LibraryType {
    fn from(feature_type: FeatureBarcodeType) -> LibraryType {
        LibraryType::FeatureBarcodes(feature_type)
    }
}

#[expect(non_upper_case_globals)]
impl LibraryType {
    /// Alias for GeneExpression.
    pub const Gex: Self = Self::GeneExpression;
    /// Alias for antibody capture.
    pub const Antibody: Self = Self::FeatureBarcodes(FeatureBarcodeType::Antibody);
    /// Alias for antigen capture.
    pub const Antigen: Self = Self::FeatureBarcodes(FeatureBarcodeType::Antigen);
    /// Alias for CRISPR guide capture.
    pub const Crispr: Self = Self::FeatureBarcodes(FeatureBarcodeType::Crispr);
    /// Alias for cell multiplexing.
    pub const Cellplex: Self = Self::FeatureBarcodes(FeatureBarcodeType::Multiplexing);
    /// Alias for custom feature barcoding.
    pub const Custom: Self = Self::FeatureBarcodes(FeatureBarcodeType::Custom);
    /// Alias for VDJ Auto chain.
    pub const VdjAuto: Self = Self::Vdj(VdjChainType::Auto);

    const GENE_EXPRESSION_STR: &'static str = "Gene Expression";
    const ATAC_STR: &'static str = "Chromatin Accessibility";

    /// Return true if this is a gene expression library.
    pub fn is_gex(&self) -> bool {
        *self == Self::GeneExpression
    }

    /// Return true if this is a VDJ library.
    pub fn is_vdj(&self) -> bool {
        matches!(self, Self::Vdj(_))
    }

    /// Return true if this is a feature barcoding library.
    pub fn is_fb(&self) -> bool {
        matches!(self, Self::FeatureBarcodes(_))
    }

    /// Return true if this library type is feature barcoding of the specified type.
    pub fn is_fb_type(self, feature_barcode_type: FeatureBarcodeType) -> bool {
        self.feature_barcode_type() == Some(feature_barcode_type)
    }

    /// Return the feature barcoding type, if this is a feature barcoding library.
    pub fn feature_barcode_type(&self) -> Option<FeatureBarcodeType> {
        match self {
            Self::FeatureBarcodes(fb) => Some(*fb),
            Self::GeneExpression | Self::Vdj(_) | Self::Atac => None,
        }
    }

    /// Return the VDJ chain type, if this is a VDJ library.
    pub fn vdj_chain_type(&self) -> Option<VdjChainType> {
        match self {
            Self::Vdj(ct) => Some(*ct),
            Self::GeneExpression | Self::FeatureBarcodes(_) | Self::Atac => None,
        }
    }

    /// Return the string representation of this library type.
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::GeneExpression => Self::GENE_EXPRESSION_STR,
            Self::Atac => Self::ATAC_STR,
            Self::FeatureBarcodes(x) => x.as_str(),
            Self::Vdj(x) => x.as_str(),
        }
    }

    /// Return the metrix prefix for this library type as a static str.
    pub fn as_metric_prefix_static(&self) -> Option<&'static str> {
        match self {
            Self::GeneExpression => None,
            Self::FeatureBarcodes(fbt) => fbt.as_metric_prefix_static(),
            Self::Vdj(_) => Some("VDJ"),
            Self::Atac => Some("atac"),
        }
    }
}

impl AsMetricPrefix for LibraryType {
    fn as_metric_prefix(&self) -> Option<&str> {
        self.as_metric_prefix_static()
    }
}

/// Sequencing platform.
#[derive(
    Debug,
    Default,
    Copy,
    Clone,
    PartialOrd,
    Ord,
    PartialEq,
    Eq,
    Hash,
    SerializeDisplay,
    DeserializeFromStr,
    Display,
    EnumString,
    MartianType,
)]
pub enum SequencingPlatform {
    /// Illumina sequencing.
    #[default]
    #[strum(serialize = "ilmn")]
    Illumina,
    /// Oxford Nanopore sequencing.
    #[strum(serialize = "ont")]
    OxfordNanopore,
    /// PacBio sequencing.
    #[strum(serialize = "pb")]
    PacBio,
    /// Sbx sequencing.
    #[strum(serialize = "sbx")]
    Sbx,
    /// Ultima sequencing.
    #[strum(serialize = "ult")]
    Ultima,
}

impl JsonReport for SequencingPlatform {
    fn to_json_reporter(&self) -> metric::JsonReporter {
        self.to_string().to_json_reporter()
    }
}

/// Reports the sequencing platform the user explicitly declared, under the
/// `config_declared_platform` key. Reports nothing when no platform was declared.
#[derive(Clone, Copy, Debug)]
pub struct PlatformMetric {
    /// The user-declared platform, if any.
    pub config_declared_platform: Option<SequencingPlatform>,
}

impl JsonReport for PlatformMetric {
    fn to_json_reporter(&self) -> metric::JsonReporter {
        self.config_declared_platform
            .to_json_reporter()
            .add_prefix("config_declared_platform")
    }
}

impl SequencingPlatform {
    /// Map a sequencing platform to its default `FastqMode`.
    pub fn fastq_mode(self) -> FastqMode {
        match self {
            SequencingPlatform::Illumina => FastqMode::ILMN_BCL2FASTQ,
            SequencingPlatform::OxfordNanopore => FastqMode::ONT,
            SequencingPlatform::PacBio => FastqMode::PACBIO,
            SequencingPlatform::Sbx => FastqMode::SBX,
            SequencingPlatform::Ultima => unreachable!(),
        }
    }

    /// Whether Q30 base-quality metrics/alerts are meaningful and should be shown for a library.
    ///
    /// `declared` is the platform from the multi-config (`Library.platform`); `inferred` is the
    /// platform guessed from FASTQ header shape (see `SequencerPlatformMetrics::from_fastq_id`).
    /// `LibrariesCsvFormat::DefaultCs` has no way to specify a platform and always declares
    /// `Illumina`; an explicit non-Illumina declaration is trusted outright, and only the
    /// `Illumina` case is cross-checked against the header-inferred platform, to catch data that
    /// rides through as Illumina but isn't (e.g. Ultima headers).
    pub fn display_q30_scores(declared: Self, inferred: Option<Self>) -> bool {
        match declared {
            SequencingPlatform::Sbx => false,
            SequencingPlatform::Ultima
            | SequencingPlatform::OxfordNanopore
            | SequencingPlatform::PacBio => true,
            SequencingPlatform::Illumina => inferred == Some(SequencingPlatform::Illumina),
        }
    }
}

/// Entries with the same `library_name` must be from the same physical sequencing
/// library, and must have been configured with the same `gem_well`, `library_type`,
/// and `feature_types`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LibraryDef {
    /// Identifier for the physical library.
    pub physical_library_id: String,
    /// Type of library.
    pub library_type: LibraryType,
}

/// Cells assigned to a particular sample or untagged cells.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Fingerprint {
    /// All the cells that are not tagged with a sample barcode.
    Untagged,
    /// Cells that are tagged with a particular sample barcode.
    Tagged {
        /// Name of the tag.
        tag_name: SampleBarcodeID,
        /// Sample barcodes that were dynamically translated into this tag.
        translated_tag_names: Vec<SampleBarcodeID>,
        /// Type of barcode multiplexing.
        barcode_multiplexing_type: BarcodeMultiplexingType,
    },
}

impl Fingerprint {
    /// Return a tagged fingerprint for a particular sample barcode.
    pub fn tagged(
        tag_name: SampleBarcodeID,
        translated_tag_names: Vec<SampleBarcodeID>,
        barcode_multiplexing_type: BarcodeMultiplexingType,
    ) -> Self {
        Self::Tagged {
            tag_name,
            translated_tag_names,
            barcode_multiplexing_type,
        }
    }

    /// Return true if this fingerprint is tagged.
    fn is_tagged(&self) -> bool {
        match *self {
            Fingerprint::Untagged => false,
            Fingerprint::Tagged { .. } => true,
        }
    }

    /// Return an iterator over all tag names.
    pub fn tag_names(&self) -> Box<dyn Iterator<Item = &SampleBarcodeID> + '_> {
        match self {
            Fingerprint::Untagged => Box::new(std::iter::empty()),
            Fingerprint::Tagged {
                tag_name,
                translated_tag_names,
                ..
            } => Box::new(std::iter::once(tag_name).chain(translated_tag_names)),
        }
    }

    /// Return the barcode multiplexing type if this fingerprint is tagged.
    pub fn barcode_multiplexing_type(&self) -> Option<BarcodeMultiplexingType> {
        match self {
            Fingerprint::Untagged => None,
            Fingerprint::Tagged {
                barcode_multiplexing_type: cell_multiplexing_type,
                ..
            } => Some(*cell_multiplexing_type),
        }
    }

    /// Return true if this fingerprint is CMO multiplexed.
    pub fn is_cmo_multiplexed(&self) -> bool {
        self.barcode_multiplexing_type() == Some(BarcodeMultiplexingType::CellLevel(CellLevel::CMO))
    }

    /// Return true if this fingerprint is Hashtag multiplexed.
    pub fn is_hashtag_multiplexed(&self) -> bool {
        self.barcode_multiplexing_type()
            == Some(BarcodeMultiplexingType::CellLevel(CellLevel::Hashtag))
    }

    /// Return true if this fingerprint is RTL multiplexed.
    pub fn is_rtl_multiplexed(&self) -> bool {
        self.barcode_multiplexing_type() == Some(BarcodeMultiplexingType::ReadLevel(ReadLevel::RTL))
    }

    /// Return true if this fingerprint is Overhang multiplexed.
    pub fn is_overhang_multiplexed(&self) -> bool {
        self.barcode_multiplexing_type() == Some(BarcodeMultiplexingType::ReadLevel(ReadLevel::OH))
    }
}

/// A sample definition.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Sample {
    /// Unique identifier for the sample.
    pub sample_id: String,
    /// Description of the sample.
    pub description: String,
    /// Set of places where I can find cells for this sample.
    /// It is invalid to have an empty fingerprint.
    /// In 4.0, either all the fingerprints are untagged or all are cmo tagged.
    /// No two samples can share the same fingerprint.
    pub fingerprints: Vec<Fingerprint>,
}

impl Sample {
    /// Returns the cell multiplexing type in use.
    /// Panics if more than one is found, which should be impossible.
    pub fn barcode_multiplexing_type(&self) -> Option<BarcodeMultiplexingType> {
        self.fingerprints
            .iter()
            .map(Fingerprint::barcode_multiplexing_type)
            .dedup()
            .exactly_one()
            .unwrap()
    }

    /// Return an iterator over all tag names in this sample.
    pub fn tag_names(&self) -> impl Iterator<Item = &SampleBarcodeID> {
        self.fingerprints.iter().flat_map(Fingerprint::tag_names)
    }
}

/// Incrementally construct the `CrMultiGraph` while tracking metadata to
/// perform validations as new entries as added.
pub struct CrMultiGraphBuilder {
    libraries: TxHashMap<String, LibraryDef>,
    samples: TxHashMap<String, Sample>,
    fingerprints: TxHashSet<Fingerprint>,
}

impl CrMultiGraphBuilder {
    /// Create a new builder.
    pub fn new() -> Self {
        CrMultiGraphBuilder {
            libraries: TxHashMap::default(),
            samples: TxHashMap::default(),
            fingerprints: TxHashSet::default(),
        }
    }

    /// Add a library to the graph.
    pub fn push_library(
        &mut self,
        physical_library_id: String,
        library_type: LibraryType,
    ) -> Result<()> {
        match self.libraries.entry(physical_library_id.clone()) {
            std::collections::hash_map::Entry::Vacant(e) => {
                e.insert(LibraryDef {
                    physical_library_id,
                    library_type,
                });
            }
            std::collections::hash_map::Entry::Occupied(mut e) => {
                let entry = e.get_mut();

                ensure!(
                    entry.library_type == library_type,
                    "You supplied two different 'feature_type' values for physical_library_id = {physical_library_id}.\n\
                     Each physical_library_id must be associated with a single 'feature_type'.",
                );
            }
        }
        Ok(())
    }

    /// Add a fingerprint to the graph.
    // This needs to be called after populating all the libraries. This could be enforced
    // by a simple state machine, but it is currently not.
    pub fn push_fingerprint(
        &mut self,
        sample_id: String,
        description: String,
        fingerprint: Fingerprint,
    ) -> Result<()> {
        ensure!(
            !self.fingerprints.contains(&fingerprint),
            "Sample with sample_id = '{sample_id}' contains duplicated multiplexing information in the [samples] section: {fingerprint:?}"
        );
        if fingerprint.is_tagged() {
            // TODO: Good error message
            // Check that all the fingerprints are cmo tagged
            assert!(self.fingerprints.iter().all(Fingerprint::is_tagged));

            if fingerprint.is_cmo_multiplexed() {
                ensure!(
                    self.libraries
                        .values()
                        .any(|lib| lib.library_type == LibraryType::Cellplex),
                    "Sample with sample_id = '{sample_id}' was declared as a multiplexed sample, \
                     but no 'Multiplexing Capture' library was provided in the [libraries] section",
                );
            }
        } else {
            // Check that either all the fingerprints are untagged
            assert!(self.fingerprints.iter().all(|fp| !fp.is_tagged()));
        }
        self.fingerprints.insert(fingerprint.clone());

        // TODO: Check that the description is consistent between two entries of a sample
        self.samples
            .entry(sample_id.clone())
            .or_insert(Sample {
                sample_id,
                description,
                fingerprints: Vec::new(),
            })
            .fingerprints
            .push(fingerprint);

        Ok(())
    }

    /// Build the graph.
    pub fn build(self) -> CrMultiGraph {
        CrMultiGraph {
            libraries: self
                .libraries
                .into_values()
                .sorted_by(|a, b| a.physical_library_id.cmp(&b.physical_library_id))
                .collect(),
            samples: self
                .samples
                .into_values()
                .sorted_by(|a, b| a.sample_id.cmp(&b.sample_id))
                .collect(),
        }
    }
}

impl Default for CrMultiGraphBuilder {
    fn default() -> Self {
        Self::new()
    }
}

/// Multi-run graph definition.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrMultiGraph {
    /// Incoming sequencing data.
    pub libraries: Vec<LibraryDef>,

    /// Sample metadata table.
    pub samples: Vec<Sample>,
}

impl CrMultiGraph {
    /// Return true if this analysis is using any form of multiplexing.
    pub fn is_multiplexed(&self) -> bool {
        self.barcode_multiplexing_type().is_some()
    }

    /// Return true if one or more libraries is of the specified type.
    pub fn has_library_type(&self, t: LibraryType) -> bool {
        self.libraries.iter().any(|lib| lib.library_type == t)
    }

    /// Return an iterator over all the library types in the experiment
    pub fn library_types(&self) -> impl Iterator<Item = LibraryType> + '_ {
        self.libraries.iter().map(|lib| lib.library_type)
    }

    /// Return the cell multiplexing type in use, if there is one.
    pub fn barcode_multiplexing_type(&self) -> Option<BarcodeMultiplexingType> {
        self.samples
            .iter()
            .map(Sample::barcode_multiplexing_type)
            .dedup()
            .exactly_one()
            .unwrap()
    }

    /// Returns if the multiplexing type is read-level or not.
    pub fn is_read_level_multiplexed(&self) -> bool {
        matches!(
            self.barcode_multiplexing_type(),
            Some(BarcodeMultiplexingType::ReadLevel(_))
        )
    }

    /// Returns if the multiplexing type is cell-level or not.
    pub fn is_cell_level_multiplexed(&self) -> bool {
        matches!(
            self.barcode_multiplexing_type(),
            Some(BarcodeMultiplexingType::CellLevel(_))
        )
    }

    /// Returns a map from demux tag name (e.g. OCM barcode ID or probe barcode ID) to sample ID information.
    pub fn get_tag_name_to_sample_id_map(&self) -> Result<TxHashMap<&str, (&str, &[String])>> {
        self.samples
            .iter()
            .flat_map(|sample| {
                sample.fingerprints.iter().map(|fingerprint| {
                    let Fingerprint::Tagged {
                        tag_name,
                        translated_tag_names,
                        ..
                    } = fingerprint
                    else {
                        bail!("found an untagged fingerprint when creating tag name map: {fingerprint:?}");
                    };
                    Ok((
                        tag_name.as_str(),
                        (sample.sample_id.as_str(), translated_tag_names.as_slice()),
                    ))
                })
            })
            .collect()
    }
}

/// Information about a library for either count or aggr runs.
#[derive(Deserialize, Serialize, Debug, PartialOrd, Ord, PartialEq, Eq)]
#[serde(untagged)]
pub enum LibraryInfo {
    /// Library info from a count run.
    Count(RnaLibraryInfo),
    /// Library info from an aggregation run.
    Aggr(AggrLibraryInfo),
}

impl From<AggrLibraryInfo> for LibraryInfo {
    fn from(v: AggrLibraryInfo) -> Self {
        LibraryInfo::Aggr(v)
    }
}

impl From<RnaLibraryInfo> for LibraryInfo {
    fn from(v: RnaLibraryInfo) -> Self {
        LibraryInfo::Count(v)
    }
}

impl TryFrom<LibraryInfo> for RnaLibraryInfo {
    type Error = anyhow::Error;

    fn try_from(value: LibraryInfo) -> Result<Self> {
        match value {
            LibraryInfo::Count(v) => Ok(v),
            LibraryInfo::Aggr(_) => todo!(),
        }
    }
}

impl TryFrom<LibraryInfo> for AggrLibraryInfo {
    type Error = anyhow::Error;

    fn try_from(value: LibraryInfo) -> Result<Self> {
        match value {
            LibraryInfo::Aggr(v) => Ok(v),
            LibraryInfo::Count(_) => todo!(),
        }
    }
}

/// The aligner used to align the reads to the reference.
#[derive(
    Clone, Copy, Debug, PartialEq, Eq, Hash, MartianType, EnumString, Deserialize, Serialize,
)]
#[serde(rename_all = "snake_case")]
#[strum(serialize_all = "snake_case")]
pub enum AlignerParam {
    /// 10x probe aligner used for RTL chemistries
    Hurtle,
    /// STAR (Spliced Transcripts Alignment to a Reference)
    Star,
    /// Minimap2
    Minimap2,
}

impl AlignerParam {
    /// The minimum MAPQ threshold for a confidently-mapped read.
    pub fn high_conf_mapq(&self) -> u8 {
        match self {
            AlignerParam::Hurtle => 255,
            AlignerParam::Star => 255,
            AlignerParam::Minimap2 => 60,
        }
    }
}

/// Supported Minimap2 -x Preset options
#[derive(
    Clone,
    Copy,
    Debug,
    PartialEq,
    Eq,
    MartianType,
    Serialize,
    Deserialize,
    strum::Display,
    EnumString,
)]
pub enum MinimapPreset {
    /// Long-read spliced alignment (splice)
    #[serde(rename = "splice")]
    #[strum(to_string = "splice")]
    Splice,
    /// Spliced alignment for iso-seq reads (splice:hq)
    #[serde(rename = "splice:hq")]
    #[strum(to_string = "splice:hq")]
    SpliceHq,
    /// Spliced alignment for short RNA-seq reads (splice:sr)
    #[serde(rename = "splice:sr")]
    #[strum(to_string = "splice:sr")]
    SpliceSr,
}

/// Resolved aligner configuration for a count gem well.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, MartianStruct)]
pub struct AlignerSettings {
    /// The chosen aligner.
    pub aligner: AlignerParam,
    /// The Minimap2 preset (only meaningful when `aligner == Minimap2`).
    pub minimap_preset: Option<MinimapPreset>,
    /// True if the chosen aligner is anything other than Minimap2.
    pub no_minimap: bool,
}

/// GeneticDemuxParams struct
#[derive(Clone, Serialize, Deserialize, MartianStruct, Debug)]
pub struct GeneticDemuxParams {
    /// The number of samples to demux into
    pub num_clusters: usize,
    /// Candidate SNP VCF file
    pub candidate_snps: Vcf,
    /// known genotypes
    pub known_genotypes: Option<KnownGenotypes>,
    /// The minimum number of UMIs supporting the reference allele
    pub min_ref_umi: Option<usize>,
    /// The minimum number of UMIs supporting the alternate allele
    pub min_alt_umi: Option<usize>,
    /// The minimum number of cells containing ref allele for the variant to be used for clustering
    pub min_ref_cells: Option<usize>,
    /// The minimum number of cells containing alt allele for the variant to be used for clustering
    pub min_alt_cells: Option<usize>,
    /// The number of random seedings
    pub restarts: Option<usize>,
}

/// Known genotype information
#[derive(Clone, Serialize, Deserialize, MartianStruct, Debug)]
pub struct KnownGenotypes {
    /// Known genotypes VCF file
    pub vcf: Vcf,
    /// Sample names
    pub sample_names: Vec<String>,
}

/// BAM contig information.
pub struct BamContigInfo {
    /// Contig name.
    pub name: String,
    /// Contig target ID (0-based index in the BAM header).
    pub tid: u32,
    /// Contig length.
    pub length: u64,
}

impl SamHeaderFile {
    /// Return a BAM header view.
    fn read_header_view(&self) -> Result<HeaderView> {
        Ok(HeaderView::from_bytes(
            &std::fs::read(self).with_context(|| self.display().to_string())?,
        ))
    }

    /// Return a BAM header.
    pub fn read_header(&self) -> Result<Header> {
        Ok(Header::from_template(&self.read_header_view()?))
    }

    /// Get a vector of contig information
    fn contig_info(&self) -> Vec<BamContigInfo> {
        let header = self.read_header_view().unwrap();
        header
            .target_names()
            .into_iter()
            .map(|name_bytes| {
                let tid = header.tid(name_bytes).unwrap();
                let name = str::from_utf8(name_bytes).unwrap().to_string();
                let length = header.target_len(tid).unwrap();
                BamContigInfo { name, tid, length }
            })
            .collect()
    }

    /// Get a map of each contig name to its target ID and length
    pub fn contig_info_by_name(&self) -> TxHashMap<String, BamContigInfo> {
        self.contig_info()
            .into_iter()
            .map(|info| (info.name.clone(), info))
            .collect()
    }

    /// Get a map of each target ID to contig name and length
    pub fn contig_info_by_tid(&self) -> TxHashMap<u32, BamContigInfo> {
        self.contig_info()
            .into_iter()
            .map(|info| (info.tid, info))
            .collect()
    }
}

/// Wrap around API calls to read/write/parse
impl Vcf {
    // TODO: Implement parse/read/write functions
}

/// Wrap around API calls to read/write/parse
impl Mtx {
    // TODO: Implement parse/read/write functions
}

#[cfg(test)]
mod tests {
    use super::*;
    use barcode::BcSeq;
    use insta::assert_json_snapshot;
    use tempfile::NamedTempFile;

    fn barcode(seq: &[u8]) -> Barcode {
        Barcode::with_seq(1, BcSeq::from_bytes(seq), true)
    }

    #[test]
    /// Test SampleBarcodes::read_from_json
    fn test_sample_barcodes_read_from_json() {
        let tempfile = NamedTempFile::with_suffix(".json").unwrap();
        let file_path = tempfile.path();
        let json_string = r#"{
            "Sample1": [
                "AAACTGGGTAAAGGCCATCCCAAC-1",
                "AAAGCGAAGACCATGGATCCCAAC-1"
            ],
            "Sample2": [
                "TTGAGCGAGTCAACTTAACGCCGA-1",
                "TTGAGGTAGGGATGAAAACGCCGA-1",
                "TTGAGGAGTTAGTGAGAACGCCGA-1"
            ]
        }"#;
        std::fs::write(file_path, json_string).unwrap();

        let sample_barcode_expected = SampleBarcodes(TxHashMap::from_iter([
            (
                SampleAssignment::from("Sample1".to_string()),
                vec![
                    barcode(b"AAACTGGGTAAAGGCCATCCCAAC"),
                    barcode(b"AAAGCGAAGACCATGGATCCCAAC"),
                ],
            ),
            (
                SampleAssignment::from("Sample2".to_string()),
                vec![
                    barcode(b"TTGAGCGAGTCAACTTAACGCCGA"),
                    barcode(b"TTGAGGTAGGGATGAAAACGCCGA"),
                    barcode(b"TTGAGGAGTTAGTGAGAACGCCGA"),
                ],
            ),
        ]));

        assert_eq!(
            SampleBarcodes::read_from_json(Some(&SampleBarcodesFile::from(file_path))).unwrap(),
            sample_barcode_expected,
        );
    }

    #[test]
    fn test_sample_barcode_membership_counts() -> Result<()> {
        let file = NamedTempFile::with_suffix(".json")?;
        let path = SampleBarcodesFile::from(file.path());
        let value = serde_json::json!({
            "s1": ["AAAAAAAAAAAAAAAA-1", "AAAAAAAAAAAAAAAC-1"],
            "s2": ["AAAAAAAAAAAAAAAC-1"],
            "empty": [], "unassigned": ["AAAAAAAAAAAAAAAG-1"]
        });
        for text in [
            serde_json::to_string(&value)?,
            serde_json::to_string_pretty(&value)?,
        ] {
            std::fs::write(&path, text)?;
            let counts = SampleBarcodes::read_counts(&path)?;
            let parsed: TxHashMap<_, _> = SampleBarcodes::read_from_json(Some(&path))?
                .into_iter()
                .map(|(key, barcodes)| (key, barcodes.len()))
                .collect();
            assert_eq!(counts, parsed);
            assert_eq!(counts[&SampleAssignment::from("s1".to_string())], 2);
            assert_eq!(counts[&SampleAssignment::from("s2".to_string())], 1);
            assert_eq!(counts[&SampleAssignment::from("empty".to_string())], 0);
            assert_eq!(counts[&SampleAssignment::from("unassigned".to_string())], 1);
        }
        Ok(())
    }

    fn untagged_single_gw_graph() -> Result<CrMultiGraph> {
        // 1 sample, 1 gem well, GEX + VDJ + Ab, 1 sequencing per library
        let mut builder = CrMultiGraphBuilder::new();
        builder.push_library("GEX_LIB".into(), LibraryType::Gex)?;

        builder.push_library("VDJ_LIB".into(), LibraryType::VdjAuto)?;

        builder.push_library("AB_LIB".into(), LibraryType::Antibody)?;

        builder.push_fingerprint(
            "PBMC".into(),
            "10k Human PBMC".into(),
            Fingerprint::Untagged,
        )?;

        Ok(builder.build())
    }

    fn tagged_multi_gw_graph() -> Result<CrMultiGraph> {
        // 2 samples, 1 tag per sample, GEX + CMO
        let mut builder = CrMultiGraphBuilder::new();
        builder.push_library("GEX_LIB_1".into(), LibraryType::Gex)?;
        builder.push_library("CMO_LIB_1".into(), LibraryType::Cellplex)?;

        builder.push_fingerprint(
            "PBMC_donor_A".into(),
            "Human PBMC from donor A".into(),
            Fingerprint::tagged(
                "CMO500".into(),
                Vec::default(),
                BarcodeMultiplexingType::CellLevel(CellLevel::CMO),
            ),
        )?;

        builder.push_fingerprint(
            "PBMC_donor_B".into(),
            "Human PBMC from donor B".into(),
            Fingerprint::tagged(
                "CMO501".into(),
                Vec::default(),
                BarcodeMultiplexingType::CellLevel(CellLevel::CMO),
            ),
        )?;

        Ok(builder.build())
    }

    #[test]
    fn test_py_api_graph_snapshots() {
        insta::with_settings!({snapshot_path => "snapshots/py_api"}, {
            assert_json_snapshot!("multi_graph_untagged", untagged_single_gw_graph().unwrap());
            assert_json_snapshot!("multi_graph_tagged", tagged_multi_gw_graph().unwrap());
        });
    }
}
