//! tx_annotation
#![deny(missing_docs)]

mod dup_input;
mod mark_dups;
mod read;
mod transcript;
mod visitor;

pub use self::dup_input::{DupInput, UmiCorrectionUnit};
pub use self::mark_dups::{BarcodeDupMarker, DupBuilder, DupInfo, UmiCorrection, UmiNeighborhood};
pub use self::read::{
    AnnotationFiles, AnnotationInfo, ReadAnnotations, ReadAnnotationsFormat, ReadAnnotator,
    RecordAnnotation,
};
pub use self::transcript::{AnnotationParams, AnnotationRegion, TranscriptAnnotator};
pub use self::visitor::{AnnotatedReadVisitor, walk_read_annotation};
