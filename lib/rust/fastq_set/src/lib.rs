//! Tools for working with groups FASTQ of files.
//! Major functionality includes:
//! * Find groups FASTQs (R1/R2/I1/I2) following Illumina filename conventions
//! * Parsing flowcell information from Illumina FASTQ headers
//! * High-speed FASTQ I/O (via the `fastq` crate), with careful validation of
//!   FASTQ correctness and good error message.
//! * Containers for FASTQ read-pairs (along with index reads), providing access
//!   to 'technical' read components like cell barcode and UMI sequences.
//! * Flexible read trimming inspired by `cutadapt`
#![deny(missing_docs)]

use serde::{Deserialize, Serialize};

mod adapter_trimmer;
mod adapters;
mod array;
mod background_iterator;
mod bam_read_iter;
mod bitap;
mod filenames;
mod illumina_header_info;
mod length_trim_iter;
mod long_read_adapter_trimmer;
mod read_pair;
mod read_pair_iter;
mod record_sampler;
mod sample_index_map;
mod squality;
mod sseq;

pub use self::adapter_trimmer::{
    Adapter, AdapterLoc, AdapterTrimmer, ReadAdapterCatalog, TrimResult, intersect_ranges,
};
pub use self::adapters::{
    AdapterKind, ILLUMINA_P5_RC, ILLUMINA_P7_RC, ILLUMINA_R1_RC, ILLUMINA_R2_RC, POLY_A, POLY_T,
    RT_PRIMER, RT_PRIMER_RC, SPACER, SPACER_RC, X12_CAPTURE_SEQ,
};
pub use self::background_iterator::{BackgroundIteratorExt, BackgroundIteratorScopedExt};
pub use self::bam_read_iter::BamReadMetrics;
pub use self::filenames::bcl_processor::SampleIndexSpec;
pub use self::filenames::bcl2fastq::SampleNameSpec;
pub use self::filenames::fastq_dir::{BclProcessorDir, FastqChecker};
pub use self::filenames::{LaneSpec, bcl_processor, bcl2fastq, ont, pacbio, sbx};
pub use self::length_trim_iter::{ReadPairLengthTrimmer, trim_read_lengths};
pub use self::long_read_adapter_trimmer::{
    AdapterLayout, DEFAULT_MAX_R2_LENGTH, InsertDefinition, LongReadTrimmer, NoOpVisitor,
    Orientation, ReadSplittingStrategy, TrimmedReadVisitor, TrimmerConfig,
};
pub use self::read_pair::{
    ReadHeader, ReadPair, ReadPairR1OnlyWrapper, ReadPairStorage, ReadPart, RpRange, TrimLengths,
    WhichRead,
};
pub use self::read_pair_iter::{FastqReadPairIter, FastqSet, ReadPairSourceIter, ReaderMode};
pub use self::sample_index_map::SAMPLE_INDEX_MAP;
pub use self::squality::SQualityGen;
pub use self::sseq::{
    HammingIterOpt, InsertionIterOpt, SSeq, SSeqChars, SSeqGen, SSeqOneHammingIter,
};

/// The offset used to convert between ASCII characters and quality scores in Illumina FASTQ files.
pub const ILLUMINA_QUAL_OFFSET: u8 = 33;

/// See this URL for more information on an error code.
pub const ERROR_CODE_INFO: &str = "For more information: https://10xgen.com/pipeline-error-codes";

/// The result of processing a read-pair.
pub enum ProcessResult<T> {
    /// A processed read
    Processed(T),
    /// An unprocessable read
    Unprocessed {
        /// The unprocessed read
        read: ReadPair,
        /// The reason the read was unprocessed
        reason: String,
    },
}

/// Which end of a transcript reads come from
#[derive(Serialize, Deserialize, Debug, Copy, Clone, PartialEq, Eq)]
pub enum WhichEnd {
    /// The 3' end of a transcript
    #[serde(rename = "three_prime")]
    ThreePrime,
    /// The 5' end of a transcript
    #[serde(rename = "five_prime")]
    FivePrime,
}
