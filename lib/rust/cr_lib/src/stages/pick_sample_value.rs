//! Martian stage PICK_SAMPLE_VALUE
//! Select the entry of one sample from a map keyed by sample.

use anyhow::Result;
use io::hard_link_martianfile;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// The Martian stage inputs.
#[derive(Clone, Deserialize, MartianStruct)]
pub struct PickSampleValueStageInputs {
    /// The JSON file of each sample.
    pub values: Option<HashMap<String, Option<JsonFile<()>>>>,
    pub sample: String,
}

/// The Martian stage outputs.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct PickSampleValueStageOutputs {
    /// The JSON file of `sample`, or null if it has none.
    pub value: Option<JsonFile<()>>,
}

/// Martian stage PICK_SAMPLE_VALUE
pub struct PickSampleValue;

#[make_mro(volatile = strict)]
impl MartianMain for PickSampleValue {
    type StageInputs = PickSampleValueStageInputs;
    type StageOutputs = PickSampleValueStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let value = args
            .values
            .and_then(|mut values| values.remove(&args.sample))
            .flatten()
            .map(|file| hard_link_martianfile(file, &rover))
            .transpose()?;
        Ok(Self::StageOutputs { value })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use martian::MartianFileType;

    fn run(
        values: Option<HashMap<String, Option<JsonFile<()>>>>,
        sample: &str,
    ) -> Result<Option<String>> {
        let tmp_dir = tempfile::tempdir()?;
        let run_dir = tmp_dir.path().join("run");
        std::fs::create_dir(&run_dir)?;
        let outs = PickSampleValue.test_run(
            &run_dir,
            PickSampleValueStageInputs {
                values,
                sample: sample.to_string(),
            },
        )?;
        outs.value
            .map(|file| Ok(std::fs::read_to_string(file)?))
            .transpose()
    }

    #[test]
    fn test_pick_sample_value() -> Result<()> {
        let tmp_dir = tempfile::tempdir()?;
        let mut values = HashMap::new();
        for sample in ["sample1", "sample2"] {
            let file = JsonFile::new(tmp_dir.path(), sample);
            std::fs::write(&file, format!("{{\"sample\": \"{sample}\"}}"))?;
            values.insert(sample.to_string(), Some(file));
        }
        values.insert("empty".to_string(), None);

        assert_eq!(
            run(Some(values.clone()), "sample2")?.as_deref(),
            Some("{\"sample\": \"sample2\"}")
        );
        assert_eq!(run(Some(values.clone()), "empty")?, None);
        assert_eq!(run(Some(values), "missing")?, None);
        assert_eq!(run(None, "sample1")?, None);
        Ok(())
    }
}
