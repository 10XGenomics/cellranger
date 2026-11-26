//! Martian stage MAKE_EXACT_CLONOTYPES

use anyhow::Result;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeWrite;
use martian_filetypes::json_file::JsonFile;
use serde::{Deserialize, Serialize};
use vdj_ann::ContigAnnotation;
use vdj_asm_utils::{ExactClonotype, generate_exact_clonotypes};

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
#[expect(missing_docs)]
pub struct MakeExactClonotypesStageInputs {
    pub contig_annotations: JsonFile<Vec<ContigAnnotation>>,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct MakeExactClonotypesStageOutputs {
    pub exact_clonotypes: JsonFile<Vec<ExactClonotype>>,
}

/// Martian stage MAKE_EXACT_CLONOTYPES
pub struct MakeExactClonotypes;

#[make_mro(volatile = strict)]
impl MartianMain for MakeExactClonotypes {
    type StageInputs = MakeExactClonotypesStageInputs;
    type StageOutputs = MakeExactClonotypesStageOutputs;
    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let exact_clonotypes = generate_exact_clonotypes(args.contig_annotations.clone())?;
        let exact_clonotypes_fn: JsonFile<_> = rover.make_path("exact_clonotypes");
        exact_clonotypes_fn.write(&exact_clonotypes)?;

        Ok(MakeExactClonotypesStageOutputs {
            exact_clonotypes: exact_clonotypes_fn,
        })
    }
}
