//! Load barcode whitelists, check barcodes against the whitelist,
//! and correct sequencing errors in barcodes.
#![deny(missing_docs)]

use self::BarcodeConstruct::{
    GelBeadAndProbe, GelBeadOnly, SegmentedGelBeadAndSample, SpatialSegmented,
};
use self::short_string::ShortString7;
use anyhow::{Result, anyhow, bail};
use arrayvec::ArrayVec;
use fastq_set::{SQualityGen, SSeqGen};
use itertools::{Itertools, chain};
use metric::{JsonReport, JsonReporter, Metric};
use serde::{Deserialize, Serialize};
use std::fmt::{Display, Formatter};
use std::iter::{Chain, FromIterator, Once, once};
use std::ops::Deref;
use std::str::FromStr;

mod binned;
mod cell_name;
mod correct_indel;
mod corrector;
mod short_string;
mod whitelist;

pub use self::binned::{SquareBinIndex, SquareBinRowOrColumnIndex};
pub use self::cell_name::CellId;
pub use self::correct_indel::{
    CorrectSubNotIndel, EditType, OneEditCandidate, enumerate_one_edit_candidates,
};
pub use self::corrector::{
    BarcodeCorrector, CorrectBarcode, Posterior, PosteriorCandidates, UniqueCorrection,
};
pub use self::whitelist::{
    BarcodeId, RTLMultiplexingBarcodeType, ReqStrand, Whitelist, WhitelistSource, WhitelistSpec,
    categorize_rtl_multiplexing_barcode_id,
};

/// The maximum supported barcode length
pub const MAX_BARCODE_LENGTH: usize = 32;

/// The maximum supported raw barcode length
pub const MAX_RAW_BARCODE_LENGTH: usize = 33;

/// The maximum length of a single barcode segment.
const MAX_BARCODE_SEGMENT_LENGTH: usize = 18;

/// The length of the GEM group suffix, for example `-1`.
const BARCODE_GG_SUFFIX_LENGTH: usize = 2;

/// The maximum length of a barcode including the GEM group suffix.
pub const MAX_BARCODE_AND_GEM_GROUP_LENGTH: usize = MAX_BARCODE_LENGTH + BARCODE_GG_SUFFIX_LENGTH;

/// The maximum number of barcode segments per barcode.
pub const MAX_SEGMENTS: usize = 4;

/// A barcode sequence
pub type BcSeq = SSeqGen<MAX_BARCODE_LENGTH>;

/// A raw barcode sequence
pub type RawBcSeq = SSeqGen<MAX_RAW_BARCODE_LENGTH>;

/// A barcode segment sequence
pub type BcSegSeq = SSeqGen<MAX_BARCODE_SEGMENT_LENGTH>;

/// A barcode quality
pub type BcQual = SQualityGen<MAX_BARCODE_LENGTH>;

/// A raw barcode quality
pub type RawBcQual = SQualityGen<MAX_RAW_BARCODE_LENGTH>;

/// A barcode segment quality
pub type BcSegQual = SQualityGen<MAX_BARCODE_SEGMENT_LENGTH>;

/// Type for storing barcode content which could be a sequence or a spatial index.
/// The spatial index flavor is used in Visium HD where we have a square grid of spots.
#[derive(Serialize, Deserialize, Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Hash, Debug)]
pub enum BarcodeContent {
    /// A DNA sequence barcode.
    Sequence(BcSeq),
    /// A spatial index for square bins in Visium HD.
    SpatialIndex(SquareBinIndex),
    /// A cell name identifier.
    CellName(CellId),
}

impl Display for BarcodeContent {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            BarcodeContent::Sequence(seq) => write!(f, "{seq}"),
            BarcodeContent::SpatialIndex(index) => write!(f, "{index}"),
            BarcodeContent::CellName(cell_id) => write!(f, "{cell_id}"),
        }
    }
}

impl FromStr for BarcodeContent {
    type Err = anyhow::Error;

    /// Parse a barcode from its string representation "AACCGGTT-1".
    fn from_str(content_str: &str) -> Result<BarcodeContent> {
        if content_str.starts_with(binned::SQUARE_BIN_PREFIX) {
            Ok(BarcodeContent::SpatialIndex(content_str.parse()?))
        } else if content_str.starts_with(cell_name::CELL_ID_PREFIX) {
            Ok(BarcodeContent::CellName(content_str.parse()?))
        } else {
            Ok(BarcodeContent::Sequence(BcSeq::from_bytes(
                content_str.as_bytes(),
            )))
        }
    }
}

impl BarcodeContent {
    /// Parse barcode content from bytes.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        std::str::from_utf8(bytes)?.parse()
    }

    /// The sequence of the barcode, if it has one. Panics for
    /// spatial index barcodes
    pub fn sequence(&self) -> &BcSeq {
        match self {
            BarcodeContent::Sequence(seq) => seq,
            BarcodeContent::SpatialIndex(_) => {
                panic!("Cannot get sequence from spatial barcode")
            }
            BarcodeContent::CellName(_) => {
                panic!("Cannot get sequence from segmented cell barcode")
            }
        }
    }
}

/* ---------------------------------------------------------------------------------------------- */
/// Represent a (possibly-corrected) 10x barcode sequence, and it's GEM group. If the barcode
/// contains multiple segments, the sequence will be the concatenation of sequences of individual
/// segments.
///
/// Note the natural sort order groups barcodes by GEM group, then whether they valid, then
/// by the barcode sequence.
#[derive(Serialize, Deserialize, Copy, Clone, PartialOrd, Ord, PartialEq, Eq, Hash, Debug)]
pub struct Barcode {
    /// The GEM group identifier.
    pub gem_group: u16,
    /// Whether the barcode is valid.
    pub valid: bool,
    /// The barcode content (sequence, spatial index, or cell name).
    pub content: BarcodeContent,
}

impl Barcode {
    /// Return true if the barcode is valid.
    pub fn is_valid(self) -> bool {
        self.valid
    }

    /// Return true if the barcode is a spatial index barcode.
    pub fn is_spatial(self) -> bool {
        matches!(self.content, BarcodeContent::SpatialIndex(_))
    }

    /// Parse a barcode from bytes in the format "AACCGGTT-1".
    pub fn from_bytes(seq_gg: &[u8]) -> Result<Self> {
        std::str::from_utf8(seq_gg)?.parse()
    }

    /// Create a barcode with the given sequence.
    pub fn with_seq(gem_group: u16, sequence: BcSeq, valid: bool) -> Self {
        Barcode {
            gem_group,
            content: BarcodeContent::Sequence(sequence),
            valid,
        }
    }

    /// Create a barcode with a spatial index. A barcode with a spatial index is a valid barcode
    pub fn with_square_bin_index(gem_group: u16, index: SquareBinIndex) -> Self {
        Barcode {
            gem_group,
            content: BarcodeContent::SpatialIndex(index),
            valid: true,
        }
    }

    /// Create a barcode with a cell ID. A barcode with a spatial index is a valid barcode
    pub fn with_cell_id(gem_group: u16, id: u32) -> Self {
        Barcode {
            gem_group,
            content: BarcodeContent::CellName(CellId { id }),
            valid: true,
        }
    }

    /// Create a barcode with the given content.
    pub fn with_content(gem_group: u16, content: BarcodeContent, valid: bool) -> Self {
        Barcode {
            gem_group,
            valid,
            content,
        }
    }

    /// Return the GEM group of this barcode.
    pub fn gem_group(self) -> u16 {
        self.gem_group
    }

    /// The sequence of the barcode, if it has one. Panics for
    /// spatial index barcodes
    pub fn sequence(&self) -> &BcSeq {
        self.content.sequence()
    }

    /// The sequence of the barcode as byte slice, if it has one. Panics for
    /// spatial index barcodes
    pub fn sequence_bytes(&self) -> &[u8] {
        self.sequence().as_bytes()
    }

    /// Return the barcode content.
    pub fn content(&self) -> &BarcodeContent {
        &self.content
    }

    /// The spatial index of the barcode, if it has one. Panics otherwise
    pub fn spatial_index(&self) -> SquareBinIndex {
        match self.content {
            BarcodeContent::Sequence(_) => {
                panic!("Cannot get spatial index from sequence barcode")
            }
            BarcodeContent::SpatialIndex(index) => index,
            BarcodeContent::CellName(_) => {
                panic!("Cannot get spatial index from segmented cell barcode")
            }
        }
    }

    /// ASCII string of corrected, GEM group appended form of
    /// barcode, suitable for use in BAM files (CB or BX tags)
    /// For example: "AGCCGATA-1"
    pub fn to_corrected_bytes(self) -> Vec<u8> {
        self.to_string().into_bytes()
    }
}

impl Display for Barcode {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}-{}", self.content, self.gem_group)
    }
}

impl FromStr for Barcode {
    type Err = anyhow::Error;

    /// Parse a barcode from its string representation "AACCGGTT-1".
    fn from_str(seq_gg: &str) -> Result<Barcode> {
        let Some((content_str, gem_group_str)) = seq_gg.split_once('-') else {
            bail!("invalid barcode: '{seq_gg}'")
        };
        let gem_group: u16 = gem_group_str.parse()?;
        Ok(Barcode {
            gem_group,
            valid: true,
            content: content_str.parse()?,
        })
    }
}

impl From<&str> for Barcode {
    /// Parse a barcode from its string representation "AACCGGTT-1", and panic if it fails.
    fn from(seq_gg: &str) -> Self {
        seq_gg.parse().unwrap()
    }
}

/// Deserialize a Barcode from its string representation, "AACCGGTT-1".
#[derive(Deserialize, Serialize)]
#[serde(from = "&str")]
pub struct BarcodeFromString(pub Barcode);

impl Deref for BarcodeFromString {
    type Target = Barcode;

    fn deref(&self) -> &Barcode {
        &self.0
    }
}

impl From<&str> for BarcodeFromString {
    /// Convert a String to a BarcodeFromString.
    fn from(barcode_gg: &str) -> BarcodeFromString {
        BarcodeFromString(Barcode::from(barcode_gg))
    }
}

impl From<BarcodeFromString> for Barcode {
    /// Convert a BarcodeFromString to a Barcode.
    fn from(barcode: BarcodeFromString) -> Barcode {
        barcode.0
    }
}

/// Serialize and deserialize a Barcode, for use with `#[serde(with = "barcode_string")]`.
pub mod barcode_string {
    use crate::Barcode;
    use serde::de::Error;
    use serde::{Deserialize, Deserializer, Serializer};

    /// Deserialize a Barcode from its string representation, "AACCGGTT-1".
    pub fn deserialize<'de, D: Deserializer<'de>>(deserializer: D) -> Result<Barcode, D::Error> {
        <&str>::deserialize(deserializer)?
            .parse()
            .map_err(D::Error::custom)
    }

    /// Serialize a Barcode to its string representation, "AACCGGTT-1".
    pub fn serialize<S: Serializer>(barcode: &Barcode, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_str(barcode)
    }
}

/* ---------------------------------------------------------------------------------------------- */
/// Different states a barcode segment could be in.
#[derive(Serialize, Deserialize, Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Hash, Debug)]
pub enum BarcodeSegmentState {
    /// The sequence is not checked against any whitelist
    NotChecked,
    /// The sequence exists in the whitelist
    ValidBeforeCorrection,
    /// The sequence exists in the whitelist after correction
    ValidAfterCorrection,
    /// The sequence does not exist in the whitelist
    Invalid,
    /// The sequence is not corrected, because multiple corrections are possible.
    InvalidAmbiguous,
    /// The sequence is not corrected, because it is an indel.
    InvalidIndel,
    /// The sequence is not corrected, because the molecule has unusual structure.
    InvalidStructure,
}

impl BarcodeSegmentState {
    fn is_valid(self) -> bool {
        match self {
            BarcodeSegmentState::ValidBeforeCorrection
            | BarcodeSegmentState::ValidAfterCorrection => true,
            BarcodeSegmentState::NotChecked
            | BarcodeSegmentState::Invalid
            | BarcodeSegmentState::InvalidAmbiguous
            | BarcodeSegmentState::InvalidIndel
            | BarcodeSegmentState::InvalidStructure => false,
        }
    }

    /// Change the state given the evidence on whether the sequence is in the whitelist
    fn change(&mut self, is_in_whitelist: bool) {
        *self = match self {
            BarcodeSegmentState::NotChecked => {
                if is_in_whitelist {
                    BarcodeSegmentState::ValidBeforeCorrection
                } else {
                    BarcodeSegmentState::Invalid
                }
            }
            BarcodeSegmentState::Invalid => {
                if is_in_whitelist {
                    BarcodeSegmentState::ValidAfterCorrection
                } else {
                    BarcodeSegmentState::Invalid
                }
            }
            s => panic!("Cannot transition from state {s:?}"),
        }
    }
}

/* ---------------------------------------------------------------------------------------------- */
/// A container to store objects associated with a segmented gel bead barcode and a probe barcode.
#[derive(Deserialize, Serialize, Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct SegmentedGelBeadAndSampleConstruct<G> {
    /// The three gel bead barcode segments.
    pub gel_bead_segments: [G; 3],
    /// The sample barcode.
    pub sample_barcode: G,
}

impl<G: Metric> Metric for SegmentedGelBeadAndSampleConstruct<G> {
    fn merge(&mut self, other: Self) {
        for (segment, other_segment) in self
            .gel_bead_segments
            .iter_mut()
            .zip(other.gel_bead_segments)
        {
            segment.merge(other_segment);
        }
        self.sample_barcode.merge(other.sample_barcode);
    }
}

impl<G> SegmentedGelBeadAndSampleConstruct<G> {
    fn as_ref(&self) -> SegmentedGelBeadAndSampleConstruct<&G> {
        let [s1, s2, s3] = &self.gel_bead_segments;
        SegmentedGelBeadAndSampleConstruct {
            gel_bead_segments: [s1, s2, s3],
            sample_barcode: &self.sample_barcode,
        }
    }

    fn as_mut_ref(&mut self) -> SegmentedGelBeadAndSampleConstruct<&mut G> {
        let [s1, s2, s3] = &mut self.gel_bead_segments;
        SegmentedGelBeadAndSampleConstruct {
            gel_bead_segments: [s1, s2, s3],
            sample_barcode: &mut self.sample_barcode,
        }
    }

    /// Transform each element using a mapping function.
    pub fn map<F, K>(self, mut f: F) -> SegmentedGelBeadAndSampleConstruct<K>
    where
        F: FnMut(G) -> K + Copy,
    {
        SegmentedGelBeadAndSampleConstruct {
            gel_bead_segments: self.gel_bead_segments.map(f),
            sample_barcode: f(self.sample_barcode),
        }
    }

    /// Transform each element using a fallible mapping function.
    pub fn map_result<F, K>(self, mut f: F) -> Result<SegmentedGelBeadAndSampleConstruct<K>>
    where
        F: FnMut(G) -> Result<K>,
    {
        let [s1, s2, s3] = self.gel_bead_segments;
        Ok(SegmentedGelBeadAndSampleConstruct {
            gel_bead_segments: [f(s1)?, f(s2)?, f(s3)?],
            sample_barcode: f(self.sample_barcode)?,
        })
    }

    /// Zip two constructs together element-wise.
    pub fn zip<K>(
        self,
        other: SegmentedGelBeadAndSampleConstruct<K>,
    ) -> SegmentedGelBeadAndSampleConstruct<(G, K)> {
        let [s1, s2, s3] = self.gel_bead_segments;
        let [o1, o2, o3] = other.gel_bead_segments;
        SegmentedGelBeadAndSampleConstruct {
            gel_bead_segments: [(s1, o1), (s2, o2), (s3, o3)],
            sample_barcode: (self.sample_barcode, other.sample_barcode),
        }
    }
}

impl<G> IntoIterator for SegmentedGelBeadAndSampleConstruct<G> {
    type Item = G;
    type IntoIter = Chain<std::array::IntoIter<G, 3>, Once<G>>;

    fn into_iter(self) -> Self::IntoIter {
        chain(self.gel_bead_segments, once(self.sample_barcode))
    }
}

impl<T, U> SegmentedGelBeadAndSampleConstruct<(T, U)> {
    fn unzip(
        self,
    ) -> (
        SegmentedGelBeadAndSampleConstruct<T>,
        SegmentedGelBeadAndSampleConstruct<U>,
    ) {
        let [(s1t, s1u), (s2t, s2u), (s3t, s3u)] = self.gel_bead_segments;
        let (probe_t, probe_u) = self.sample_barcode;
        (
            SegmentedGelBeadAndSampleConstruct {
                gel_bead_segments: [s1t, s2t, s3t],
                sample_barcode: probe_t,
            },
            SegmentedGelBeadAndSampleConstruct {
                gel_bead_segments: [s1u, s2u, s3u],
                sample_barcode: probe_u,
            },
        )
    }
}

impl<G: JsonReport> JsonReport for SegmentedGelBeadAndSampleConstruct<G> {
    fn to_json_reporter(&self) -> JsonReporter {
        let [s1, s2, s3] = &self.gel_bead_segments;
        s1.to_json_reporter().add_prefix("gel_bead_segment1")
            + s2.to_json_reporter().add_prefix("gel_bead_segment2")
            + s3.to_json_reporter().add_prefix("gel_bead_segment3")
            + self.sample_barcode.to_json_reporter().add_prefix("probe")
    }
}

/* ---------------------------------------------------------------------------------------------- */
/// A container to store two objects associated with a gel bead barcode and a probe barcode.
#[derive(Deserialize, Serialize, Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct GelBeadAndProbeConstruct<G> {
    /// The gel bead barcode data.
    pub gel_bead: G,
    /// The probe barcode data.
    pub probe: G,
}

impl<G> GelBeadAndProbeConstruct<G> {
    fn as_ref(&self) -> GelBeadAndProbeConstruct<&G> {
        GelBeadAndProbeConstruct {
            gel_bead: &self.gel_bead,
            probe: &self.probe,
        }
    }

    fn as_mut_ref(&mut self) -> GelBeadAndProbeConstruct<&mut G> {
        GelBeadAndProbeConstruct {
            gel_bead: &mut self.gel_bead,
            probe: &mut self.probe,
        }
    }

    /// Transform each element using a mapping function.
    pub fn map<F, K>(self, f: F) -> GelBeadAndProbeConstruct<K>
    where
        F: FnOnce(G) -> K + Copy,
    {
        GelBeadAndProbeConstruct {
            gel_bead: f(self.gel_bead),
            probe: f(self.probe),
        }
    }

    /// Transform each element using a fallible mapping function.
    pub fn map_result<F, K>(self, f: F) -> Result<GelBeadAndProbeConstruct<K>>
    where
        F: FnOnce(G) -> Result<K> + Copy,
    {
        Ok(GelBeadAndProbeConstruct {
            gel_bead: f(self.gel_bead)?,
            probe: f(self.probe)?,
        })
    }

    /// Zip two constructs together element-wise.
    pub fn zip<K>(self, other: GelBeadAndProbeConstruct<K>) -> GelBeadAndProbeConstruct<(G, K)> {
        GelBeadAndProbeConstruct {
            gel_bead: (self.gel_bead, other.gel_bead),
            probe: (self.probe, other.probe),
        }
    }
}

impl<T, U> GelBeadAndProbeConstruct<(T, U)> {
    fn unzip(self) -> (GelBeadAndProbeConstruct<T>, GelBeadAndProbeConstruct<U>) {
        (
            GelBeadAndProbeConstruct {
                gel_bead: self.gel_bead.0,
                probe: self.probe.0,
            },
            GelBeadAndProbeConstruct {
                gel_bead: self.gel_bead.1,
                probe: self.probe.1,
            },
        )
    }
}

impl<G> IntoIterator for GelBeadAndProbeConstruct<G> {
    type Item = G;
    type IntoIter = Chain<Once<G>, Once<G>>;

    fn into_iter(self) -> Self::IntoIter {
        chain(once(self.gel_bead), once(self.probe))
    }
}

impl<G: Metric> Metric for GelBeadAndProbeConstruct<G> {
    fn merge(&mut self, other: Self) {
        self.gel_bead.merge(other.gel_bead);
        self.probe.merge(other.probe);
    }
}

impl<G: JsonReport> JsonReport for GelBeadAndProbeConstruct<G> {
    fn to_json_reporter(&self) -> JsonReporter {
        self.gel_bead.to_json_reporter().add_prefix("gel_bead")
            + self.probe.to_json_reporter().add_prefix("probe")
    }
}

/* ---------------------------------------------------------------------------------------------- */

/// Two barcode segments
type Segments<G> = [G; 2];

/// Defines the different flavors of 10x barcodes.
///
/// This is used as a container for storing information about barcode segments. For example
/// `BarcodeConstruct<Whitelist>` is the whitelist for all the segments in the barcode
#[derive(Serialize, Deserialize, Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Hash, Debug)]
pub enum BarcodeConstruct<G> {
    /// A single gel bead barcode.
    GelBeadOnly(G),
    /// A gel bead barcode combined with a probe barcode.
    GelBeadAndProbe(GelBeadAndProbeConstruct<G>),
    /// Two spatial barcode segments.
    SpatialSegmented(Segments<G>),
    /// A segmented gel bead barcode with a sample barcode.
    SegmentedGelBeadAndSample(SegmentedGelBeadAndSampleConstruct<G>),
}

impl<G> BarcodeConstruct<G> {
    /// Create a new gel bead and probe barcode construct.
    pub fn new_gel_bead_and_probe(gel_bead: G, probe: G) -> Self {
        GelBeadAndProbe(GelBeadAndProbeConstruct { gel_bead, probe })
    }

    /// Create a new segmented gel bead and sample barcode construct.
    pub fn new_segmented_gel_bead_and_sample(gel_bead_segments: [G; 3], sample_barcode: G) -> Self {
        SegmentedGelBeadAndSample(SegmentedGelBeadAndSampleConstruct {
            gel_bead_segments,
            sample_barcode,
        })
    }

    /// Transform each element using a fallible mapping function.
    pub fn map_result<F, K>(self, mut f: F) -> Result<BarcodeConstruct<K>>
    where
        F: FnMut(G) -> Result<K> + Copy,
    {
        Ok(match self {
            GelBeadOnly(g) => GelBeadOnly(f(g)?),
            GelBeadAndProbe(x) => GelBeadAndProbe(x.map_result(f)?),
            SpatialSegmented([x1, x2]) => SpatialSegmented([f(x1)?, f(x2)?]),
            SegmentedGelBeadAndSample(x) => SegmentedGelBeadAndSample(x.map_result(f)?),
        })
    }

    /// Transform each element using an optional mapping function.
    pub fn map_option<F, K>(self, f: F) -> Option<BarcodeConstruct<K>>
    where
        F: FnOnce(G) -> Option<K> + Copy,
    {
        self.map_result(|g| f(g).ok_or_else(|| anyhow!(""))).ok()
    }

    /// Transform each element using a mapping function.
    pub fn map<F, K>(self, mut f: F) -> BarcodeConstruct<K>
    where
        F: FnMut(G) -> K + Copy,
    {
        match self {
            GelBeadOnly(g) => GelBeadOnly(f(g)),
            GelBeadAndProbe(x) => GelBeadAndProbe(x.map(f)),
            SpatialSegmented(t) => SpatialSegmented(t.map(f)),
            SegmentedGelBeadAndSample(x) => SegmentedGelBeadAndSample(x.map(f)),
        }
    }

    /// Convert to an ArrayVec of all segments.
    pub fn array_vec(self) -> ArrayVec<G, MAX_SEGMENTS> {
        match self {
            GelBeadOnly(x) => ArrayVec::from_iter([x]),
            GelBeadAndProbe(x) => ArrayVec::from_iter(x),
            SpatialSegmented(x) => ArrayVec::from_iter(x),
            SegmentedGelBeadAndSample(x) => ArrayVec::from_iter(x),
        }
    }

    /// Iterate over all segments.
    pub fn iter(self) -> impl Iterator<Item = G> {
        self.into_iter()
    }

    /// Get the gel bead component, panicking if not present.
    pub fn gel_bead(self) -> G {
        self.option_gel_bead().unwrap()
    }

    /// Get the gel bead component if present.
    pub fn option_gel_bead(self) -> Option<G> {
        match self {
            GelBeadOnly(g) => Some(g),
            GelBeadAndProbe(x) => Some(x.gel_bead),
            SpatialSegmented(_) => None,
            SegmentedGelBeadAndSample(_x) => {
                panic!("cannot extract a unique gel bead construct component")
            }
        }
    }

    /// Get the probe component, panicking if not present.
    pub fn probe(self) -> G {
        self.option_probe().unwrap()
    }

    /// Get the probe component if present.
    pub fn option_probe(self) -> Option<G> {
        match self {
            GelBeadOnly(_) => None,
            GelBeadAndProbe(g) => Some(g.probe),
            SpatialSegmented(_) => None,
            SegmentedGelBeadAndSample(x) => Some(x.sample_barcode),
        }
    }

    /// Get the gel bead and probe components as a tuple.
    pub fn gel_bead_and_probe(self) -> (G, G) {
        let GelBeadAndProbe(GelBeadAndProbeConstruct { gel_bead, probe }) = self else {
            panic!("cannot unpack gel_bead_and_probe");
        };
        (gel_bead, probe)
    }

    /// Get the spatial segments if present.
    pub fn option_segments(self) -> Option<Segments<G>> {
        match self {
            GelBeadOnly(_) => None,
            GelBeadAndProbe(_) => None,
            SpatialSegmented(s) => Some(s),
            SegmentedGelBeadAndSample(_x) => None,
        }
    }

    /// Get the spatial segments, panicking if not present.
    pub fn segments(self) -> Segments<G> {
        self.option_segments().unwrap()
    }

    /// Get a reference to each element.
    pub fn as_ref(&self) -> BarcodeConstruct<&G> {
        match self {
            GelBeadOnly(g) => GelBeadOnly(g),
            GelBeadAndProbe(x) => GelBeadAndProbe(x.as_ref()),
            SpatialSegmented(x) => SpatialSegmented(x.each_ref()),
            SegmentedGelBeadAndSample(x) => SegmentedGelBeadAndSample(x.as_ref()),
        }
    }

    /// Get a mutable reference to each element.
    pub fn as_mut_ref(&mut self) -> BarcodeConstruct<&mut G> {
        match self {
            GelBeadOnly(g) => GelBeadOnly(g),
            GelBeadAndProbe(x) => GelBeadAndProbe(x.as_mut_ref()),
            SpatialSegmented(x) => SpatialSegmented(x.each_mut()),
            SegmentedGelBeadAndSample(x) => SegmentedGelBeadAndSample(x.as_mut_ref()),
        }
    }

    /// Zip two constructs together element-wise.
    pub fn zip<K>(self, other: BarcodeConstruct<K>) -> BarcodeConstruct<(G, K)> {
        match (self, other) {
            (GelBeadOnly(g1), GelBeadOnly(g2)) => GelBeadOnly((g1, g2)),
            (GelBeadAndProbe(x1), GelBeadAndProbe(x2)) => GelBeadAndProbe(x1.zip(x2)),
            (SpatialSegmented([x1, x2]), SpatialSegmented([y1, y2])) => {
                SpatialSegmented([(x1, y1), (x2, y2)])
            }
            (SegmentedGelBeadAndSample(x1), SegmentedGelBeadAndSample(x2)) => {
                SegmentedGelBeadAndSample(x1.zip(x2))
            }
            _ => unreachable!("Cannot zip incompatible BarcodeConstruct"),
        }
    }
}

impl<T, U> BarcodeConstruct<(T, U)> {
    /// Unzips a barcode construct containing a tuple of two types.
    pub fn unzip(self) -> (BarcodeConstruct<T>, BarcodeConstruct<U>) {
        match self {
            GelBeadOnly((t, u)) => (GelBeadOnly(t), GelBeadOnly(u)),
            GelBeadAndProbe(x) => {
                let (t, u) = x.unzip();
                (GelBeadAndProbe(t), GelBeadAndProbe(u))
            }
            SpatialSegmented([(x1, y1), (x2, y2)]) => {
                (SpatialSegmented([x1, x2]), SpatialSegmented([y1, y2]))
            }
            SegmentedGelBeadAndSample(x) => {
                let (t, u) = x.unzip();
                (SegmentedGelBeadAndSample(t), SegmentedGelBeadAndSample(u))
            }
        }
    }
}

impl<G> BarcodeConstruct<&G> {
    /// Return an owned version of this construct by cloning the contents.
    pub fn cloned(self) -> BarcodeConstruct<G>
    where
        G: Clone,
    {
        self.map(Clone::clone)
    }
}

impl<G> IntoIterator for BarcodeConstruct<G> {
    type Item = G;
    type IntoIter = arrayvec::IntoIter<G, MAX_SEGMENTS>;

    fn into_iter(self) -> Self::IntoIter {
        self.array_vec().into_iter()
    }
}

impl<G: IntoIterator<Item = T>, T> BarcodeConstruct<G> {
    /// Flatten nested iterators.
    pub fn flat_iter(self) -> impl Iterator<Item = T> {
        self.iter().flat_map(IntoIterator::into_iter)
    }
}

/// A thin wrapper around Option<BarcodeConstruct> to implement traits like
/// Metric and JsonReport
#[derive(Debug, Copy, Clone, Default, Serialize, Deserialize)]
pub struct BarcodeConstructMetric<M> {
    inner: Option<BarcodeConstruct<M>>,
}

impl<M> BarcodeConstructMetric<M> {
    /// Get the inner barcode construct.
    pub fn inner(self) -> Option<BarcodeConstruct<M>> {
        self.inner
    }
}

impl<M> From<BarcodeConstruct<M>> for BarcodeConstructMetric<M> {
    fn from(src: BarcodeConstruct<M>) -> Self {
        BarcodeConstructMetric { inner: Some(src) }
    }
}

impl<M> BarcodeConstructMetric<M> {
    /// Transform each element using a mapping function.
    pub fn map<F, K>(self, f: F) -> BarcodeConstructMetric<K>
    where
        F: FnMut(M) -> K + Copy,
    {
        BarcodeConstructMetric {
            inner: self.inner.map(|construct| construct.map(f)),
        }
    }
}

impl<M: Metric> Metric for BarcodeConstructMetric<M> {
    fn merge(&mut self, other: Self) {
        if let Some(other_inner) = other.inner {
            match self.inner.as_mut() {
                Some(construct) => match (construct, other_inner) {
                    (GelBeadOnly(x), GelBeadOnly(other)) => x.merge(other),
                    (GelBeadAndProbe(x), GelBeadAndProbe(other)) => x.merge(other),
                    (SpatialSegmented([x1, x2]), SpatialSegmented([y1, y2])) => {
                        x1.merge(y1);
                        x2.merge(y2);
                    }
                    (SegmentedGelBeadAndSample(x), SegmentedGelBeadAndSample(other)) => {
                        x.merge(other);
                    }
                    (_, _) => unreachable!("Cannot merge incompatible BarcodeConstruct"),
                },
                None => {
                    self.inner = Some(other_inner);
                }
            }
        }
    }
}

impl<M: JsonReport> JsonReport for BarcodeConstructMetric<M> {
    fn to_json_reporter(&self) -> JsonReporter {
        match self.inner.as_ref() {
            Some(GelBeadOnly(_x)) => JsonReporter::default(),
            Some(GelBeadAndProbe(x)) => x.to_json_reporter(),
            Some(SpatialSegmented([x1, x2])) => {
                x1.to_json_reporter().add_prefix("segment1")
                    + x2.to_json_reporter().add_prefix("segment2")
            }
            Some(SegmentedGelBeadAndSample(x)) => x.to_json_reporter(),
            None => JsonReporter::default(),
        }
    }
}

/// This enum represents the content of a barcode segment.
///
/// Each segment of the barcode can either be a sequence or a spatial index.
/// The spatial index flavor is used in Visium HD where we have a square grid of spots.
#[derive(Serialize, Deserialize, Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Hash, Debug)]
pub enum BarcodeSegmentContent {
    /// A DNA sequence barcode segment.
    Sequence(BcSegSeq),
    /// A spatial index barcode segment with sequence and index.
    SpatialIndex(BcSegSeq, SquareBinRowOrColumnIndex),
}

impl From<BcSegSeq> for BarcodeSegmentContent {
    fn from(seq: BcSegSeq) -> BarcodeSegmentContent {
        BarcodeSegmentContent::Sequence(seq)
    }
}

impl BarcodeSegmentContent {
    fn spatial_index(&self) -> SquareBinRowOrColumnIndex {
        match self {
            BarcodeSegmentContent::Sequence(_) => {
                panic!("Cannot get spatial index from sequence barcode")
            }
            BarcodeSegmentContent::SpatialIndex(_, index) => *index,
        }
    }
}

/* ---------------------------------------------------------------------------------------------- */
/// One segment of the entire barcode construct. A segment is a contiguous range of bases in the
/// read associated with a specific whitelist. Each segment has a state and a sequence.
#[derive(Serialize, Deserialize, Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Hash, Debug)]
pub struct BarcodeSegment {
    /// The validation state of this segment.
    pub state: BarcodeSegmentState,
    /// The content (sequence or spatial index) of this segment.
    pub content: BarcodeSegmentContent,
}

impl BarcodeSegment {
    /// Create a new barcode segment with the given content and state.
    pub fn new(content: BarcodeSegmentContent, state: BarcodeSegmentState) -> Self {
        BarcodeSegment { content, state }
    }

    /// Create a new barcode segment from a sequence and state.
    pub fn with_sequence(seq: &[u8], state: BarcodeSegmentState) -> Self {
        BarcodeSegment {
            content: BarcodeSegmentContent::Sequence(BcSegSeq::from_bytes(seq)),
            state,
        }
    }

    /// Create a new barcode segment from a sequence without validation.
    pub fn with_sequence_unchecked(seq: &[u8]) -> Self {
        BarcodeSegment {
            content: BarcodeSegmentContent::Sequence(BcSegSeq::from_bytes_unchecked(seq)),
            state: BarcodeSegmentState::NotChecked,
        }
    }

    /// Return true if this segment is valid.
    pub fn is_valid(self) -> bool {
        self.state.is_valid()
    }

    /// Whether this segment became valid through barcode correction.
    pub fn is_valid_after_correction(self) -> bool {
        matches!(self.state, BarcodeSegmentState::ValidAfterCorrection)
    }

    /// Get the sequence of this segment.
    pub fn sequence(&self) -> &BcSegSeq {
        match &self.content {
            BarcodeSegmentContent::Sequence(seq) => seq,
            BarcodeSegmentContent::SpatialIndex(seq, _) => seq,
        }
    }

    /// Get a mutable reference to the sequence.
    pub fn sequence_mut(&mut self) -> &mut BcSegSeq {
        match &mut self.content {
            BarcodeSegmentContent::Sequence(seq) => seq,
            BarcodeSegmentContent::SpatialIndex(_, _) => {
                unreachable!("Cannot get mutable sequence from spatial barcode")
            }
        }
    }
}

/* ---------------------------------------------------------------------------------------------- */
/// Collection of the individual segments that make up the Barcode.
///
/// IMPORTANT: We deliberately do not implement traits such as `PartialEq`, `Eq`, `PartialOrd`,
/// `Ord` and `Hash` for this struct to reduce errors when using this struct because a corrected
/// and an uncorrected barcode with the same sequence will not be equal. This struct is only
/// intended to be used in cases where you need to know about different segments of the barcodes,
/// which is typically only in the early part of the SLFE pipeline until barcode correction
#[derive(Serialize, Deserialize, Clone, Copy, Debug)]
pub struct SegmentedBarcode {
    gem_group: u16,
    segments: BarcodeConstruct<BarcodeSegment>,
}

impl SegmentedBarcode {
    /// Create a new segmented barcode.
    pub fn new(gem_group: u16, segments: BarcodeConstruct<BarcodeSegment>) -> SegmentedBarcode {
        SegmentedBarcode {
            gem_group,
            segments,
        }
    }

    /// Return true if this is a spatial barcode.
    pub fn is_spatial(self) -> bool {
        self.segments
            .iter()
            .all(|seg| matches!(seg.content, BarcodeSegmentContent::SpatialIndex(_, _)))
    }

    /// Create a gel bead only barcode.
    pub fn gel_bead_only(
        gem_group: u16,
        sequence: &[u8],
        state: BarcodeSegmentState,
    ) -> SegmentedBarcode {
        SegmentedBarcode {
            gem_group,
            segments: GelBeadOnly(BarcodeSegment::with_sequence(sequence, state)),
        }
    }

    /// Does this represent a valid whitelist barcode
    pub fn is_valid(self) -> bool {
        self.segments
            .map(BarcodeSegment::is_valid)
            .iter()
            .all(|valid| valid)
    }

    /// Does it represent a valid whitelist barcode with correction
    /// applied to **at least** one of the barcode segments
    pub fn is_valid_and_at_least_one_segment_corrected(self) -> bool {
        self.is_valid()
            && self
                .segments
                .iter()
                .any(BarcodeSegment::is_valid_after_correction)
    }

    /// Get the barcode segments.
    pub fn segments(self) -> BarcodeConstruct<BarcodeSegment> {
        self.segments
    }

    /// Get the validity state of each segment.
    pub fn segments_valid(self) -> BarcodeConstruct<bool> {
        self.segments.map(BarcodeSegment::is_valid)
    }

    /// Get the sequence of each segment as byte slices.
    pub fn sequence(&self) -> BarcodeConstruct<&[u8]> {
        self.segments.as_ref().map(|seg| seg.sequence().seq())
    }

    /// Get the sequence of each segment.
    pub fn sseq(self) -> BarcodeConstruct<BcSegSeq> {
        self.segments.map(|s| *s.sequence())
    }

    /// Get the GEM group.
    pub fn gem_group(self) -> u16 {
        self.gem_group
    }

    /// Get mutable references to the segments.
    pub fn segments_mut(&mut self) -> BarcodeConstruct<&mut BarcodeSegment> {
        self.segments.as_mut_ref()
    }
}

impl Display for SegmentedBarcode {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", Barcode::from(*self))
    }
}

impl From<SegmentedBarcode> for Barcode {
    fn from(src: SegmentedBarcode) -> Self {
        if src
            .segments
            .iter()
            .all(|seg| matches!(seg.content, BarcodeSegmentContent::SpatialIndex(_, _)))
        {
            let segments = src.segments.array_vec();
            Barcode {
                gem_group: src.gem_group,
                valid: src.is_valid(),
                content: BarcodeContent::SpatialIndex(SquareBinIndex {
                    // NOTE: The order of the segments is important here. The first segment
                    // is the X barcode (col) and the second segment is the Y barcode (row).
                    row: segments[1].content.spatial_index().index,
                    col: segments[0].content.spatial_index().index,
                    size_um: segments
                        .into_iter()
                        .map(|s| s.content.spatial_index().size_um)
                        .dedup()
                        .exactly_one()
                        .unwrap(),
                }),
            }
        } else {
            Barcode::with_seq(
                src.gem_group,
                {
                    let mut sequence = BcSeq::new();
                    for s in src.sequence() {
                        sequence.push_unchecked(s);
                    }
                    sequence
                },
                src.is_valid(),
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn barcode(seq: &[u8], valid: bool) -> Barcode {
        Barcode::with_seq(1, BcSeq::from_bytes(seq), valid)
    }

    #[test]
    fn test_plain_bc_parse() {
        assert_eq!(
            "TCTCAGAATGAGCCCA-1".parse::<Barcode>().unwrap(),
            barcode(b"TCTCAGAATGAGCCCA", true)
        );
        assert!("TCTCAGAATGAGCCCA".parse::<Barcode>().is_err());
    }

    #[test]
    fn test_plain_bc_display() {
        assert_eq!(
            barcode(b"TCTCAGAATGAGCCCA", true).to_string(),
            "TCTCAGAATGAGCCCA-1"
        );
    }

    #[test]
    fn test_barcode_to_barcode() {
        assert_eq!(
            Barcode::from(SegmentedBarcode {
                gem_group: 1,
                segments: GelBeadOnly(BarcodeSegment::with_sequence(
                    b"ACAGTCATGTCCAAAT",
                    BarcodeSegmentState::NotChecked,
                )),
            }),
            barcode(b"ACAGTCATGTCCAAAT", false)
        );

        assert_eq!(
            Barcode::from(SegmentedBarcode {
                gem_group: 1,
                segments: BarcodeConstruct::new_gel_bead_and_probe(
                    BarcodeSegment::with_sequence(
                        b"ACAGTCATGTCCAAAT",
                        BarcodeSegmentState::Invalid,
                    ),
                    BarcodeSegment::with_sequence(
                        b"CTGCCACT",
                        BarcodeSegmentState::ValidBeforeCorrection
                    )
                ),
            }),
            barcode(b"ACAGTCATGTCCAAATCTGCCACT", false)
        );

        assert_eq!(
            Barcode::from(SegmentedBarcode {
                gem_group: 1,
                segments: BarcodeConstruct::new_gel_bead_and_probe(
                    BarcodeSegment::with_sequence(
                        b"ACAGTCATGTCCAAAT",
                        BarcodeSegmentState::ValidBeforeCorrection,
                    ),
                    BarcodeSegment::with_sequence(
                        b"CTGCCA",
                        BarcodeSegmentState::ValidAfterCorrection
                    )
                ),
            }),
            barcode(b"ACAGTCATGTCCAAATCTGCCA", true)
        );

        assert_eq!(
            Barcode::from(SegmentedBarcode {
                gem_group: 1,
                segments: BarcodeConstruct::new_gel_bead_and_probe(
                    BarcodeSegment::with_sequence(
                        b"ACAGTCATGTCCAAAT",
                        BarcodeSegmentState::NotChecked,
                    ),
                    BarcodeSegment::with_sequence(b"CTGCCACT", BarcodeSegmentState::NotChecked),
                ),
            }),
            barcode(b"ACAGTCATGTCCAAATCTGCCACT", false)
        );
    }

    #[test]
    fn test_barcode_from_segmented_barcode() {
        let barcode = Barcode::from(SegmentedBarcode {
            gem_group: 1,
            segments: GelBeadOnly(BarcodeSegment::with_sequence(
                b"ACAGTCATGTCCAAAT",
                BarcodeSegmentState::Invalid,
            )),
        });
        assert_eq!(barcode.gem_group(), 1);
        assert_eq!(barcode.sequence_bytes(), b"ACAGTCATGTCCAAAT");
        assert!(!barcode.is_valid());

        let barcode = Barcode::from(SegmentedBarcode {
            gem_group: 1,
            segments: BarcodeConstruct::new_gel_bead_and_probe(
                BarcodeSegment::with_sequence(b"ACAGTCATGTCCAAAT", BarcodeSegmentState::Invalid),
                BarcodeSegment::with_sequence(
                    b"CTGCCACT",
                    BarcodeSegmentState::ValidBeforeCorrection,
                ),
            ),
        });
        assert_eq!(barcode.gem_group(), 1);
        assert_eq!(barcode.sequence_bytes(), b"ACAGTCATGTCCAAATCTGCCACT");
        assert!(!barcode.is_valid());

        let spatial_segment = |seq: &[u8], index: usize| {
            BarcodeSegmentContent::SpatialIndex(
                BcSegSeq::from_bytes(seq),
                SquareBinRowOrColumnIndex { index, size_um: 2 },
            )
        };

        let barcode = Barcode::from(SegmentedBarcode {
            gem_group: 1,
            segments: SpatialSegmented([
                BarcodeSegment {
                    state: BarcodeSegmentState::ValidBeforeCorrection,
                    content: spatial_segment(b"ACAGTCATGTCCAAAT", 2),
                },
                BarcodeSegment {
                    state: BarcodeSegmentState::ValidAfterCorrection,
                    content: spatial_segment(b"AAACCTGAGAACAACT", 4),
                },
            ]),
        });
        assert_eq!(barcode.gem_group(), 1);
        assert_eq!(barcode.to_string(), "s_002um_00004_00002-1");
        assert!(barcode.is_valid());

        let barcode = Barcode::from(SegmentedBarcode {
            gem_group: 1,
            segments: SpatialSegmented([
                BarcodeSegment::with_sequence(b"ACAGTCATGTCCAAAT", BarcodeSegmentState::Invalid),
                BarcodeSegment {
                    state: BarcodeSegmentState::ValidAfterCorrection,
                    content: spatial_segment(b"AAACCTGAGAACAAC", 4),
                },
            ]),
        });
        assert_eq!(barcode.gem_group(), 1);
        assert_eq!(barcode.to_string(), "ACAGTCATGTCCAAATAAACCTGAGAACAAC-1");
        assert!(!barcode.is_valid());
    }
}
