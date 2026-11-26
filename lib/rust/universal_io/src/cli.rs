//! Parse a command-line argument directly into a [`UniversalPath`].

use crate::{Location, UniversalPath};
use anyhow::{Result, anyhow};
use serde::{Deserialize, Serialize};
use std::fmt::{Display, Formatter};
use std::path::PathBuf;
use std::str::FromStr;

/// A [`UniversalPath`] parsed from a command-line argument.
///
/// Use this as a `clap` argument type in place of parsing straight to
/// [`UniversalPath`]: a local path is canonicalized to an absolute path, the way
/// a shell command resolves `.`/`..` and symlinks before the current
/// directory can change underneath it, while a remote URI has no local
/// filesystem entry to canonicalize against, so it passes through unchanged.
/// Whichever consumer this value reaches is responsible for its own
/// existence/validity checks, exactly as for a canonicalized local path.
///
/// This mirrors `cr_wrap`'s `CliPath`, which does the same canonicalize-or-
/// pass-through parsing but produces a `PathBuf` and so cannot itself carry a
/// remote input past the CLI boundary.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct CliUniversalPath(UniversalPath);

impl CliUniversalPath {
    /// The parsed path.
    pub fn into_inner(self) -> UniversalPath {
        self.0
    }
}

impl From<CliUniversalPath> for UniversalPath {
    fn from(cli: CliUniversalPath) -> Self {
        cli.0
    }
}

/// Wrap an already-resolved local path, bypassing the canonicalize-or-
/// pass-through parsing `FromStr` does for a raw command-line argument.
///
/// Use this for paths a caller already built programmatically (e.g. relative
/// to a known build directory) rather than one parsed from a CLI argument;
/// mirrors `CliPath`'s equivalent `From<PathBuf>` impl.
impl From<PathBuf> for CliUniversalPath {
    fn from(path: PathBuf) -> Self {
        Self(UniversalPath::from(path))
    }
}

/// Wrap an already-resolved [`UniversalPath`], bypassing the canonicalize-or-
/// pass-through parsing `FromStr` does for a raw command-line argument.
///
/// Use this for a path a caller parsed from its own true origin (e.g.
/// directly from a string field in a CSV row, which may itself be a remote
/// URI) rather than one parsed from a CLI argument.
impl From<UniversalPath> for CliUniversalPath {
    fn from(path: UniversalPath) -> Self {
        Self(path)
    }
}

impl FromStr for CliUniversalPath {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self> {
        let path = UniversalPath::from(s);
        match path.location() {
            Location::Remote(url) => {
                crate::stores::supported_scheme(url)?;
                Ok(Self(path))
            }
            Location::Local(local) => {
                // Report the bare io error, e.g. "No such file or directory",
                // matching `cr_wrap`'s `CliPath`: clap prints only the
                // outermost error message, and the path is already in it.
                let canonical = local.canonicalize().map_err(|e| {
                    let msg = e.to_string();
                    let suffix = format!(" (os error {})", e.raw_os_error().unwrap_or(0));
                    anyhow!(msg.strip_suffix(&suffix).unwrap_or(&msg).to_string())
                })?;
                Ok(Self(UniversalPath::from(canonical)))
            }
        }
    }
}

impl Display for CliUniversalPath {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        Display::fmt(&self.0, f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use tempfile::TempDir;

    #[test]
    fn an_unsupported_scheme_is_rejected_at_parse_time() {
        let err = "ftp://host/x.fastq"
            .parse::<CliUniversalPath>()
            .unwrap_err();
        assert!(
            err.to_string().contains("unsupported URL scheme \"ftp\""),
            "{err}"
        );
    }

    #[test]
    fn a_remote_uri_passes_through_unchanged() {
        let cli: CliUniversalPath = "s3://bucket/dir/reads.fastq.gz".parse().unwrap();
        assert_eq!(cli.to_string(), "s3://bucket/dir/reads.fastq.gz");
        assert_eq!(
            UniversalPath::from(cli),
            UniversalPath::from("s3://bucket/dir/reads.fastq.gz")
        );
    }

    #[test]
    fn a_local_path_is_canonicalized() {
        let dir = TempDir::new().unwrap();
        std::fs::write(dir.path().join("f.csv"), b"x").unwrap();
        let relative = dir.path().join(".").join("f.csv");
        let cli: CliUniversalPath = relative.to_str().unwrap().parse().unwrap();
        assert_eq!(
            UniversalPath::from(cli),
            UniversalPath::from(dir.path().join("f.csv"))
        );
    }

    /// clap prefers a `From<String>` impl over `FromStr` for a field with no
    /// explicit `value_parser`, so this guards that a derived CLI argument
    /// actually goes through the canonicalizing `FromStr`.
    #[derive(clap::Parser)]
    struct Args {
        #[clap(long)]
        one: Option<CliUniversalPath>,
        #[clap(long, value_delimiter = ',')]
        many: Vec<CliUniversalPath>,
    }

    #[test]
    fn a_clap_argument_is_parsed_through_from_str() {
        use clap::Parser;

        // A `..` segment stands in for a relative path: it is only resolved if
        // the argument is canonicalized, and needs no assumptions about the
        // working directory the test runs from.
        let dir = TempDir::new().unwrap();
        std::fs::create_dir(dir.path().join("sub")).unwrap();
        std::fs::write(dir.path().join("f.csv"), b"x").unwrap();
        let unresolved = format!("{}/sub/../f.csv", dir.path().display());
        let resolved = UniversalPath::from(dir.path().canonicalize().unwrap().join("f.csv"));

        let args = Args::try_parse_from([
            "prog",
            "--one",
            &unresolved,
            "--many",
            &format!("{unresolved},{unresolved}"),
        ])
        .unwrap();
        assert_eq!(args.one.map(UniversalPath::from), Some(resolved.clone()));
        assert_eq!(
            args.many
                .into_iter()
                .map(UniversalPath::from)
                .collect::<Vec<_>>(),
            vec![resolved.clone(), resolved]
        );
        assert!(Args::try_parse_from(["prog", "--one", "no/such/file"]).is_err());
    }

    #[test]
    fn a_missing_local_path_is_an_error() {
        let err = "/no/such/path/at/all"
            .parse::<CliUniversalPath>()
            .unwrap_err();
        assert_eq!(err.to_string(), "No such file or directory");
    }

    #[test]
    fn a_missing_remote_path_is_not_an_error() {
        // Unlike a local path, a remote one is never canonicalized against
        // anything, so parsing does not itself check reachability.
        let cli: CliUniversalPath = "s3://bucket/no/such/key".parse().unwrap();
        assert!(UniversalPath::from(cli).is_remote());
    }

    #[test]
    fn round_trips_through_serde_as_a_plain_string() {
        for text in ["s3://bucket/key", "/mnt/refs/GRCh38"] {
            let cli = CliUniversalPath(UniversalPath::from(PathBuf::from(text)));
            let json = serde_json::to_string(&cli).unwrap();
            assert_eq!(json, format!("{text:?}"));
        }
    }
}
