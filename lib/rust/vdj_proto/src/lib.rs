//! vdj_proto
#![deny(missing_docs)]

mod adapters;
mod io;
#[expect(missing_docs)]
mod types;

pub use self::io::{PROTOBUF_VERSION, VdjProtoReader, VdjProtoWriter};
pub use self::types::{MetricsSummary, MultiplexingMethod, Receptor, VdjMetadata, VdjReferenceRaw};
