//! transcriptome
#![deny(missing_docs)]

mod bed12;
mod parse_gtf;
mod python_gene_index;
mod transcript_index;
mod transcript_sequence;
mod transcriptome;

pub use self::bed12::Bed12Format;
pub use self::python_gene_index::write_gene_index;
pub use self::transcript_index::{Gene, TranscriptIndex};
pub use self::transcriptome::{
    GeneIdx, Transcript, TranscriptIdx, Transcriptome, TranscriptomeGene,
};
