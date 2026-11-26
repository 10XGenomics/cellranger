//! Definition of the proto file created by enclone and readers/writers for the proto file
#![deny(missing_docs)]

mod proto_io;
mod types;

pub use self::proto_io::{ClonotypeIter, ProtoReader, ProtoWriter, read_proto, write_proto};
pub use self::types::{
    Alignment, Clonotype, ClonotypeChain, DonorReference, DonorReferenceItem, EncloneOutputs,
    ExactSubClonotype, ExactSubClonotypeChain, ExactSubClonotypeChainInfo, GemWellInfo,
    InvariantTCellAnnotation, Metadata, Region, UniversalReference, UniversalReferenceItem,
};

/// Proto version
pub const PROTO_VERSION: &str = "1.0.0";
