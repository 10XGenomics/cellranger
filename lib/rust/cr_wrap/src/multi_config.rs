//! Loading the multi config CSV (for `cellranger count --config`) at the CLI boundary.

use anyhow::Result;
use base64::Engine;
use base64::prelude::BASE64_STANDARD;
use cr_types::FileOrBytes;
use multi::MultiConfigCsv;
use universal_io::UniversalPath;

/// A multi config CSV, read once and ready to hand to the pipeline.
pub struct MultiConfigInput {
    /// The full CSV text.
    pub text: String,
    /// The parsed multi config contents.
    pub parsed: MultiConfigCsv,
    /// How the pipeline receives the config. A local CSV is passed by path;
    /// a remote CSV is passed inline as base64 bytes, so no stage
    /// ever needs to read the config from a remote path.
    pub packed: FileOrBytes,
}

impl MultiConfigInput {
    /// Read the multi config CSV at `csv`, local or remote.
    pub fn load(csv: &UniversalPath) -> Result<Self> {
        let text = csv.read_to_string()?;
        let packed = match csv.local_path() {
            Some(local) => FileOrBytes {
                file: Some(local.to_path_buf()),
                bytes: None,
            },
            None => FileOrBytes {
                file: None,
                bytes: Some(BASE64_STANDARD.encode(&text)),
            },
        };
        let parsed = MultiConfigCsv::from_reader(text.as_bytes(), csv.to_string())?;
        Ok(Self {
            text,
            parsed,
            packed,
        })
    }

    /// Create from a in-memory-only string config.
    pub fn from_contents(text: String) -> Result<Self> {
        let packed = FileOrBytes {
            file: None,
            bytes: Some(BASE64_STANDARD.encode(&text)),
        };
        let parsed = MultiConfigCsv::from_reader(text.as_bytes(), "text")?;
        Ok(Self {
            text,
            parsed,
            packed,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use indoc::indoc;
    use std::path::PathBuf;
    use tempfile::TempDir;

    const CSV: &str = indoc! {"
        [gene-expression]
        reference,{dir}/tx
        create-bam,true

        [libraries]
        fastq_id,fastqs,feature_types
        sampleA,{dir}/fastqs,Gene Expression
    "};

    fn write_csv(dir: &TempDir) -> PathBuf {
        let path = dir.path().join("config.csv");
        std::fs::write(&path, CSV).unwrap();
        path
    }

    #[test]
    fn a_local_config_is_passed_by_path() {
        let dir = TempDir::new().unwrap();
        let path = write_csv(&dir);
        let loaded = MultiConfigInput::load(&path.clone().into()).unwrap();
        assert_eq!(loaded.text, CSV);
        assert_eq!(loaded.packed.file, Some(path));
        assert_eq!(loaded.packed.bytes, None);
    }

    #[test]
    fn a_remote_config_is_passed_inline_as_base64_bytes() {
        let dir = TempDir::new().unwrap();
        let path = write_csv(&dir);
        let uri: UniversalPath = format!("file://{}", path.display()).into();
        assert!(uri.is_remote());
        let loaded = MultiConfigInput::load(&uri).unwrap();
        assert_eq!(loaded.text, CSV);
        assert_eq!(loaded.packed.file, None);
        // Decoded the same way PARSE_MULTI_CONFIG and MULTI_PREFLIGHT do.
        let decoded = BASE64_STANDARD
            .decode(loaded.packed.bytes.unwrap())
            .unwrap();
        assert_eq!(decoded, CSV.as_bytes());
    }

    #[test]
    fn a_missing_config_is_an_error() {
        let dir = TempDir::new().unwrap();
        assert!(MultiConfigInput::load(&dir.path().join("absent.csv").into()).is_err());
    }
}
