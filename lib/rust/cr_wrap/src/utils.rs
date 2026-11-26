use crate::IntoExitCode;
use anyhow::{Context, Result, bail, ensure};
use clap::Parser;
use itertools::Itertools;
use serde::{Deserialize, Serialize};
use std::fmt::{Debug, Display, Formatter};
use std::ops::Deref;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};
use std::str::FromStr;

/// Convert an io::error to a string and strip "(os error 4)" from the end.
fn io_error_to_string(err: &std::io::Error) -> String {
    let s = err.to_string();
    s.strip_suffix(&format!(" (os error {})", err.raw_os_error().unwrap_or(0)))
        .unwrap_or(&s)
        .to_string()
}

/// Print an error chain.
pub fn print_error_chain(err: &anyhow::Error) {
    let error_chain = err.chain().join("\n\tCaused by: ");
    if let Some(io_err) = err.downcast_ref::<std::io::Error>() {
        let io_err_str = io_error_to_string(io_err);
        match err.chain().len() {
            1 => println!("ERROR: {io_err_str}"),
            2 => println!("ERROR: {io_err_str}: {err}"),
            _ => println!("ERROR: {error_chain}"),
        };
    } else {
        println!("ERROR: {error_chain}");
    };
}

/// Use this type for input paths that should
/// be canonicalized to a fully qualified path
/// before being passed to the MRO.
#[derive(Serialize, Deserialize, Clone, PartialEq, Eq)]
#[serde(transparent)]
pub struct CliPath {
    path: PathBuf,
}

impl From<PathBuf> for CliPath {
    fn from(path: PathBuf) -> Self {
        CliPath { path }
    }
}

impl From<&Path> for CliPath {
    fn from(path: &Path) -> Self {
        CliPath {
            path: path.to_path_buf(),
        }
    }
}

impl FromStr for CliPath {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<CliPath> {
        let path = PathBuf::from(s);
        match universal_io::UniversalPath::from(path.clone()).location() {
            // A remote path (e.g. `s3://...`) has no local filesystem entry
            // to canonicalize against or check existence of --
            // `Path::canonicalize` would always fail it with a confusing
            // local-filesystem error, so it is passed through as-is.
            // Whichever consumer this value reaches is responsible for its
            // own existence/validity checks, exactly as for a canonicalized
            // local path.
            universal_io::Location::Remote(_) => Ok(CliPath::from(path)),
            universal_io::Location::Local(_) => match path.canonicalize() {
                Ok(p) => Ok(CliPath::from(p)),
                Err(e) => bail!(io_error_to_string(&e)),
            },
        }
    }
}

impl Display for CliPath {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result<(), std::fmt::Error> {
        Display::fmt(&self.path.display(), f)
    }
}

impl Debug for CliPath {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result<(), std::fmt::Error> {
        Debug::fmt(&self.path, f)
    }
}

impl From<CliPath> for PathBuf {
    fn from(obj: CliPath) -> PathBuf {
        obj.path
    }
}

impl AsRef<Path> for CliPath {
    fn as_ref(&self) -> &Path {
        &self.path
    }
}

impl Deref for CliPath {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.path
    }
}

/// A subcommand that just passes through to an arbitrary command on the path
#[derive(Parser, Debug)]
#[clap(
    allow_hyphen_values = true,
    disable_help_flag = true,
    trailing_var_arg = true
)]
pub struct AllArgs {
    /// Arguments passed through to the subcommand
    pub input: Vec<String>,
}

/// Run an arbitrary command from the PATH
/// Pass the arguments after the subcommand to a subprocess `cmd`.
pub(crate) fn external_subcommand(cmd: &str, args: &AllArgs) -> Result<ExitCode> {
    let mut command = Command::new(cmd);

    for r in &args.input {
        command.arg(r);
    }

    Ok(command
        .status()
        .with_context(|| format!("Running {cmd}"))?
        .into_exit_code())
}

/// Parse and validate an identifier, for use with Clap's value_parser.
/// A valid indentifier contains only letters, digits, underscores, and dashes.
pub fn validate_ascii_identifier(id: &str) -> Result<String> {
    ensure!(
        id.chars()
            .all(|c| matches!(c, '0'..='9' | 'A'..='Z' | 'a'..='z' | '_' | '-')),
        "must contain only letters, digits, underscores, and dashes."
    );
    Ok(String::from(id))
}

/// Parse and validate a reference genome name, for use with Clap's value_parser.
/// Like `validate_ascii_identifier` but additionally allows `.` so that public
/// reference versions such as "mRatBN7.2" can be used directly as the genome
/// name. The name must not start with a `.` — this rejects path-traversal
/// special cases (`.`, `..`) as well as hidden-file names.
pub fn validate_ascii_identifier_with_dots(id: &str) -> Result<String> {
    ensure!(
        id.chars()
            .all(|c| matches!(c, '0'..='9' | 'A'..='Z' | 'a'..='z' | '_' | '-' | '.')),
        "must contain only letters, digits, underscores, dashes, and periods."
    );
    ensure!(!id.starts_with('.'), "must not start with a period.");
    Ok(String::from(id))
}

/// Max allowed length of the --id argument
const MAX_ID_LEN: usize = 64;

/// Parse and validate the --id argument, for use with Clap's value_parser.
pub fn validate_id(id: &str) -> Result<String> {
    ensure!(
        id.len() <= MAX_ID_LEN,
        "The --id parameter must be {MAX_ID_LEN} characters or less, please use a shorter string. \
         You can use the --description flag to store additional information.",
    );
    validate_ascii_identifier(id)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_validate_id() {
        for s in ["A-Z", "SAMPLE-123", "__SAMPLE-3", "__---00"] {
            assert!(validate_id(s).is_ok(), "{s} should be a valid ID");
        }
        for s in ["_A*S", "_SAMPLE/123", "(?:)", "ΔδΔ"] {
            assert!(validate_id(s).is_err(), "{s} should be an invalid ID");
        }
    }

    #[test]
    fn test_validate_ascii_identifier_with_dots() {
        // Public reference versions with dots (the motivating case: mRatBN7.2).
        for s in [
            "mRatBN7.2",
            "GRCh38.p14",
            "v1.2.3",
            "mm10",
            "GRCh38_and_mm10",
            "A-Z",
        ] {
            assert!(
                validate_ascii_identifier_with_dots(s).is_ok(),
                "{s} should be a valid genome name"
            );
        }
        // Path-traversal / hidden-file forms must still be rejected.
        for s in [".", "..", ".hidden", "_A*S", "foo/bar", "ΔδΔ"] {
            assert!(
                validate_ascii_identifier_with_dots(s).is_err(),
                "{s} should be an invalid genome name"
            );
        }
    }

    #[test]
    fn cli_path_passes_a_remote_path_through_uncanonicalized() {
        let path: CliPath = "s3://bucket/dir/reads".parse().unwrap();
        assert_eq!(path.to_string(), "s3://bucket/dir/reads");
    }

    #[test]
    fn cli_path_still_canonicalizes_and_requires_existence_locally() {
        assert!("/no/such/local/path".parse::<CliPath>().is_err());
        let dir = tempfile::TempDir::new().unwrap();
        let expected = dir.path().canonicalize().unwrap();
        let path: CliPath = dir.path().to_str().unwrap().parse().unwrap();
        assert_eq!(path.to_string(), expected.display().to_string());
    }
}
