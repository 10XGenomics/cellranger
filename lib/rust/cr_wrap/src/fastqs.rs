use anyhow::{Result, anyhow, bail, ensure};
use clap::Parser;
use clap::builder::NonEmptyStringValueParser;
use cr_types::{
    COUNT_HELP, DataType, Lanes, Library, LibraryType, SampleDef, SampleDefBuilder,
    SequencingPlatform, default_physical_library_id,
};
use fastq_set::FastqChecker;
use itertools::Itertools;
use metric::TxHashSet;
use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use universal_io::{CliUniversalPath, UniversalPath};

/// Resolve a set of already-located bcl2fastq output paths to the sample
/// names found in each, validating that every explicitly requested
/// `--sample` name was found in at least one path.
///
/// Shared by `get_sample_defs_with_platform` (Illumina branch) and
/// `FastqArgs::get_libraries` so the two can't drift on how sample names are
/// discovered/validated.
fn resolve_bcl2fastq_samples(
    fastq_paths: Vec<UniversalPath>,
    sample: Option<&[String]>,
    lanes: Option<&[usize]>,
) -> Result<Vec<(UniversalPath, Vec<String>)>> {
    let mut samples_found = TxHashSet::default();

    let resolved: Vec<_> = fastq_paths
        .into_iter()
        .map(|path| -> Result<_> {
            let sample_names: Vec<String> = FastqChecker::bcl2fastq_check_and_infer_sample_names(
                &path, sample, lanes, COUNT_HELP,
            )?
            .into_iter()
            .collect();
            samples_found.extend(sample_names.iter().cloned());
            Ok((path, sample_names))
        })
        .try_collect()?;

    if let Some(samples) = sample {
        let missing: Vec<_> = samples
            .iter()
            .filter(|&s| !samples_found.contains(s))
            .collect();
        ensure!(
            missing.is_empty(),
            "The following sample(s) were not found in any of the \
             fastq paths specified:\n{}",
            missing.iter().format("\n")
        );
    }

    Ok(resolved)
}

macro_rules! impl_get_sample_defs {
    ($name:ident) => {
        impl $name {
            /// Convert the command-line FASTQ finding arguments into SampleDefs
            /// (Illumina/bcl2fastq).
            pub fn get_sample_defs(&self, library_type: LibraryType) -> Result<Vec<SampleDef>> {
                self.get_sample_defs_with_platform(library_type, SequencingPlatform::Illumina, None)
            }

            /// Convert the command-line FASTQ finding arguments into SampleDefs
            /// for a specific sequencing platform.
            ///
            /// Spatial-only entry point. Illumina runs the bcl2fastq directory
            /// check + sample-name inference; non-Illumina platforms (ONT,
            /// PacBio, Sbx) produce a LongRead-style SampleDef (no
            /// sample_names, no sample_indices, no lanes) that mirrors
            /// `Library::to_sample_def`'s LongRead arm.
            ///
            /// `declared_platform` is recorded on each SampleDef; pass `None`
            /// when the user did not explicitly choose a platform.
            pub fn get_sample_defs_with_platform(
                &self,
                library_type: LibraryType,
                platform: SequencingPlatform,
                declared_platform: Option<SequencingPlatform>,
            ) -> Result<Vec<SampleDef>> {
                let mut sample_defs = Vec::new();

                // Get the FASTQs paths that are compatible with the given bcl2fastq project
                let fastq_paths = get_fastq_paths(&self.fastqs, self.project.as_deref())?;

                if platform == SequencingPlatform::Illumina {
                    for (path, sample_names) in resolve_bcl2fastq_samples(
                        fastq_paths,
                        self.sample.as_deref(),
                        self.lanes.as_deref(),
                    )? {
                        let mut builder = SampleDefBuilder::new(platform.fastq_mode(), path)
                            .library_type(library_type)
                            .declared_platform(declared_platform)
                            .sample_names(sample_names.into_iter().collect())
                            .sample_indices(vec!["any".to_string()]);
                        if let Some(lanes) = &self.lanes {
                            builder = builder.lanes(lanes.clone());
                        }
                        sample_defs.push(builder.build());
                    }
                } else {
                    // Non-Illumina rows mirror Library::to_sample_def's LongRead
                    // arm: no sample_names, no sample_indices, no lanes.
                    for path in fastq_paths {
                        sample_defs.push(
                            SampleDefBuilder::new(platform.fastq_mode(), path)
                                .library_type(library_type)
                                .declared_platform(declared_platform)
                                .build(),
                        );
                    }
                }

                Ok(sample_defs)
            }
        }
    };
}

/// FASTQ parameters
#[derive(Parser, Debug, Clone, PartialEq, Eq)]
pub struct FastqArgs {
    /// Path to input FASTQ data
    #[clap(
        long,
        conflicts_with = "libraries",
        value_delimiter = ',',
        value_name = "PATH"
    )]
    pub fastqs: Vec<CliUniversalPath>,

    /// Name of the project folder within a mkfastq or
    /// bcl2fastq-generated folder from which to pick FASTQs
    #[clap(long, conflicts_with = "libraries", value_name = "TEXT")]
    pub project: Option<String>,

    /// Prefix of the filenames of FASTQs to select
    #[clap(
        long,
        conflicts_with = "libraries",
        value_delimiter = ',',
        value_name = "PREFIX",
        value_parser = NonEmptyStringValueParser::new(),
    )]
    pub sample: Option<Vec<String>>,

    /// Only use FASTQs from selected lanes
    #[clap(
        long,
        conflicts_with = "libraries",
        value_delimiter = ',',
        value_name = "NUMS"
    )]
    pub lanes: Option<Vec<usize>>,
}
impl_get_sample_defs!(FastqArgs);

/// Resolve fastq-finding args directly to `[libraries]` rows, one row per
/// discovered sample name, all sharing
/// `default_physical_library_id(feature_type)`.
///
/// Illumina/bcl2fastq only, mirroring `get_sample_defs`'s default platform;
/// unlike `get_sample_defs` this never routes through `SampleDef` (a pooled
/// `--sample a,b,c` legitimately discovers multiple sample names for one
/// `--fastqs` invocation, and a `[libraries]` row can only hold one
/// `fastq_id`, so going through `SampleDef` would just be a lossy
/// pass-through to undo).
fn fastq_libraries(
    fastqs: &[CliUniversalPath],
    project: Option<&str>,
    sample: Option<&[String]>,
    lanes: Option<&[usize]>,
    feature_type: LibraryType,
) -> Result<Vec<Library>> {
    let physical_library_id = default_physical_library_id(feature_type);
    let fastq_paths = get_fastq_paths(fastqs, project)?;
    let lanes_spec = lanes.map_or(Lanes::Any, |l| Lanes::Lanes(l.to_vec()));

    let mut libraries = Vec::new();
    for (path, sample_names) in resolve_bcl2fastq_samples(fastq_paths, sample, lanes)? {
        for fastq_id in sample_names {
            libraries.push(Library {
                physical_library_id: physical_library_id.clone(),
                feature_type,
                subsample_rate: None,
                chemistry: None,
                read_path: path.clone(),
                platform: SequencingPlatform::Illumina,
                data_type: DataType::Bcl2Fastq {
                    fastq_id,
                    lanes: lanes_spec.clone(),
                    ilmn_fastq_id: None,
                },
            });
        }
    }
    Ok(libraries)
}

macro_rules! impl_get_libraries {
    ($name:ident) => {
        impl $name {
            /// Resolve these fastq-finding args directly to `[libraries]`
            /// rows; see `fastq_libraries`.
            pub fn get_libraries(&self, feature_type: LibraryType) -> Result<Vec<Library>> {
                fastq_libraries(
                    &self.fastqs,
                    self.project.as_deref(),
                    self.sample.as_deref(),
                    self.lanes.as_deref(),
                    feature_type,
                )
            }
        }
    };
}

impl_get_libraries!(FastqArgs);

/// FASTQ parameters
#[derive(Parser, Debug, Clone)]
pub struct FastqArgsNoLibraries {
    /// Path to input FASTQ data
    #[clap(long, required = true, value_delimiter = ',', value_name = "PATH")]
    pub fastqs: Vec<CliUniversalPath>,

    /// Name of the project folder within a mkfastq or
    /// bcl2fastq-generated folder to pick FASTQs from.
    #[clap(
        long,
        value_name = "TEXT",
        value_parser = NonEmptyStringValueParser::new(),
    )]
    pub project: Option<String>,

    /// Prefix of the filenames of FASTQs to select.
    #[clap(
        long,
        value_delimiter = ',',
        value_name = "PREFIX",
        value_parser = NonEmptyStringValueParser::new(),
    )]
    pub sample: Option<Vec<String>>,

    /// Only use FASTQs from selected lanes
    #[clap(long, value_delimiter = ',', value_name = "NUMS")]
    pub lanes: Option<Vec<usize>>,
}
impl_get_sample_defs!(FastqArgsNoLibraries);
impl_get_libraries!(FastqArgsNoLibraries);

/// Convert an input FASTQ paths to a 'project' fastq paths.
pub fn get_fastq_paths(
    input_paths: &[CliUniversalPath],
    project: Option<&str>,
) -> Result<Vec<UniversalPath>> {
    let outputs: Vec<_> = input_paths
        .iter()
        .filter_map(|path| get_output_path(&UniversalPath::from(path.clone()), project).transpose())
        .try_collect()?;
    match project {
        Some(project) if outputs.is_empty() => {
            bail!("Could not find any paths that matched --project value: {project}")
        }
        _ => Ok(outputs),
    }
}

///If the path contains a pipestance or bcl2fastq output in a
///known location, return the path to the bcl2fastq output
///root.
/// - path: The FASTQ input path.
/// - project: The supplied project field.
///
/// Returns the FASTQ path that is legal for a downstream run
/// Returns Err if the path/project path is illegal
fn get_bcl2fastq_output_folder(path: &Path) -> Option<PathBuf> {
    let link = path.join("outs/fastq_path");
    if link.exists() {
        return Some(link);
    }

    let link = path.join("fastq_path");
    if link.exists() {
        return Some(link);
    }

    if path.join("Reports").exists() || path.join("Stats").exists() {
        return Some(path.to_path_buf());
    }

    None
}

/// Get the bcl2fastq output dirs corresponding to bcl2fastq projects
fn get_projects(bcl2fastq_path: &Path) -> Result<Vec<String>> {
    let mut projects = Vec::new();

    for entry in std::fs::read_dir(bcl2fastq_path)? {
        let entry = entry?;
        let path = entry.path();
        // JAG-1314: added `Logs` to the deny list of project folders
        if path.is_dir()
            && path.file_name() != Some(OsStr::new("Reports"))
            && path.file_name() != Some(OsStr::new("Stats"))
            && path.file_name() != Some(OsStr::new("Logs"))
        {
            let project = path.file_name().unwrap().to_str().unwrap();
            projects.push(project.to_string());
        }
    }

    Ok(projects)
}

fn get_output_path(
    fastq_path: &UniversalPath,
    project: Option<&str>,
) -> Result<Option<UniversalPath>> {
    let Some(fastq_path) = fastq_path.local_path() else {
        // Tilde expansion, canonicalization, and bcl2fastq project-folder
        // auto-detection are all local-filesystem conventions with no
        // equivalent object-store prefix-listing implementation here. A
        // remote --fastqs value is used exactly as given; the user must
        // point it directly at the actual sample/flowcell directory.
        return Ok(Some(fastq_path.clone()));
    };

    let path = &expand_tilde(fastq_path)
        .ok_or_else(|| anyhow!("Can't expand '~' in fastq path. No home directory is known"))?;
    ensure!(
        fastq_path.exists(),
        "FASTQ path doesn't exist: {}",
        path.display()
    );
    ensure!(
        path.is_dir(),
        "FASTQ path is not a directory: {}",
        path.display()
    );

    let bcl_output_folder = get_bcl2fastq_output_folder(&path.canonicalize()?);
    if bcl_output_folder.is_none() {
        return Ok(Some(fastq_path.into()));
    }

    let mut bcl_output_folder = bcl_output_folder.unwrap();

    let projects = get_projects(&bcl_output_folder)?;

    if projects.is_empty() {
        return Ok(Some(bcl_output_folder.into()));
    }

    if let Some(p) = project {
        if projects.iter().any(|x| x == p) {
            bcl_output_folder.push(p);
            Ok(Some(bcl_output_folder.into()))
        } else {
            Ok(None)
        }
    } else if projects.len() > 1 {
        bail!(
            "The --project argument must be specified if BCLs were demultiplexed into multiple project folders. Options:\n{}",
            projects.join("\n")
        )
    } else {
        assert!(projects.len() == 1);
        bcl_output_folder.push(&projects[0]);
        Ok(Some(bcl_output_folder.into()))
    }
}

/// Expand a `~` to the current users home dir.
fn expand_tilde(path: &Path) -> Option<PathBuf> {
    if path.starts_with("~") {
        if path == Path::new("~") {
            dirs::home_dir()
        } else {
            dirs::home_dir().map(|mut h| {
                if h == Path::new("/") {
                    // Corner case: `h` root directory;
                    // don't prepend extra `/`, just drop the tilde.
                    path.strip_prefix("~").unwrap().to_path_buf()
                } else {
                    h.push(path.strip_prefix("~/").unwrap());
                    h
                }
            })
        }
    } else {
        Some(path.to_path_buf())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A remote `--fastqs` value is used exactly as given: no tilde
    /// expansion, existence check, canonicalization, or bcl2fastq
    /// project-folder auto-detection.
    #[test]
    fn get_output_path_uses_a_remote_path_as_is() {
        let remote_path = "s3://bucket/run/sample_dir".into();
        let path = get_output_path(&remote_path, None).unwrap().unwrap();
        assert_eq!(path, remote_path);
    }

    /// `--project` is meaningless for a remote path (there is no
    /// prefix-listing auto-detection to apply it to) and is silently
    /// ignored rather than erroring.
    #[test]
    fn get_output_path_ignores_project_for_a_remote_path() {
        let remote_path = "s3://bucket/run/sample_dir".into();
        let path = get_output_path(&remote_path, Some("proj1"))
            .unwrap()
            .unwrap();
        assert_eq!(path, remote_path);
    }

    #[test]
    fn get_output_path_still_requires_a_local_path_to_exist() {
        let remote_path = "/no/such/local/fastqs".into();
        let err = get_output_path(&remote_path, None).unwrap_err();
        assert!(err.to_string().contains("doesn't exist"), "{err}");
    }

    #[test]
    fn get_output_path_rejects_a_local_file_but_accepts_a_directory() {
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("reads.fastq");
        std::fs::File::create(&file).unwrap();

        let err = get_output_path(&file.clone().into(), None).unwrap_err();
        assert!(err.to_string().contains("is not a directory"), "{err}");
        assert!(!err.to_string().contains("doesn't exist"), "{err}");

        assert!(
            get_output_path(&dir.path().to_path_buf().into(), None)
                .unwrap()
                .is_some()
        );
    }

    fn touch(dir: &Path, name: &str) {
        std::fs::File::create(dir.join(name)).unwrap();
    }

    #[test]
    fn get_libraries_single_sample() {
        let dir = tempfile::tempdir().unwrap();
        touch(dir.path(), "sampleA_S1_L001_R1_001.fastq.gz");
        touch(dir.path(), "sampleA_S1_L001_R2_001.fastq.gz");

        let args = FastqArgs {
            fastqs: vec![CliUniversalPath::from(dir.path().to_path_buf())],
            project: None,
            sample: None,
            lanes: None,
        };
        let libs = args.get_libraries(LibraryType::Gex).unwrap();
        assert_eq!(libs.len(), 1);
        assert_eq!(libs[0].physical_library_id, "GEX_1");
        assert_eq!(libs[0].feature_type, LibraryType::Gex);
        let DataType::Bcl2Fastq {
            fastq_id, lanes, ..
        } = &libs[0].data_type
        else {
            panic!("expected Bcl2Fastq data_type");
        };
        assert_eq!(fastq_id, "sampleA");
        assert_eq!(*lanes, Lanes::Any);
    }

    #[test]
    fn get_libraries_pooled_samples_share_physical_library_id() {
        let dir = tempfile::tempdir().unwrap();
        touch(dir.path(), "sampleA_S1_L001_R1_001.fastq.gz");
        touch(dir.path(), "sampleA_S1_L001_R2_001.fastq.gz");
        touch(dir.path(), "sampleB_S2_L001_R1_001.fastq.gz");
        touch(dir.path(), "sampleB_S2_L001_R2_001.fastq.gz");

        let args = FastqArgs {
            fastqs: vec![CliUniversalPath::from(dir.path().to_path_buf())],
            project: None,
            sample: Some(vec!["sampleA".to_string(), "sampleB".to_string()]),
            lanes: None,
        };
        let libs = args.get_libraries(LibraryType::Gex).unwrap();
        assert_eq!(libs.len(), 2);
        assert!(libs.iter().all(|l| l.physical_library_id == "GEX_1"));

        let mut fastq_ids: Vec<String> = libs
            .iter()
            .map(|l| match &l.data_type {
                DataType::Bcl2Fastq { fastq_id, .. } => fastq_id.clone(),
                _ => panic!("expected Bcl2Fastq data_type"),
            })
            .collect();
        fastq_ids.sort();
        assert_eq!(
            fastq_ids,
            vec!["sampleA".to_string(), "sampleB".to_string()]
        );
    }

    #[test]
    fn get_libraries_lanes_filter() {
        let dir = tempfile::tempdir().unwrap();
        touch(dir.path(), "sampleA_S1_L001_R1_001.fastq.gz");
        touch(dir.path(), "sampleA_S1_L002_R1_001.fastq.gz");

        let args = FastqArgs {
            fastqs: vec![CliUniversalPath::from(dir.path().to_path_buf())],
            project: None,
            sample: None,
            lanes: Some(vec![1]),
        };
        let libs = args.get_libraries(LibraryType::Gex).unwrap();
        assert_eq!(libs.len(), 1);
        let DataType::Bcl2Fastq { lanes, .. } = &libs[0].data_type else {
            panic!("expected Bcl2Fastq data_type");
        };
        assert_eq!(*lanes, Lanes::Lanes(vec![1]));
    }

    #[test]
    fn get_libraries_missing_requested_sample_errors() {
        let dir = tempfile::tempdir().unwrap();
        touch(dir.path(), "sampleA_S1_L001_R1_001.fastq.gz");

        let args = FastqArgs {
            fastqs: vec![CliUniversalPath::from(dir.path().to_path_buf())],
            project: None,
            sample: Some(vec!["nope".to_string()]),
            lanes: None,
        };
        assert!(args.get_libraries(LibraryType::Gex).is_err());
    }

    #[test]
    fn get_libraries_no_libraries_args() {
        let dir = tempfile::tempdir().unwrap();
        touch(dir.path(), "sampleV_S1_L001_R1_001.fastq.gz");

        let args = FastqArgsNoLibraries {
            fastqs: vec![CliUniversalPath::from(dir.path().to_path_buf())],
            project: None,
            sample: None,
            lanes: None,
        };
        let libs = args.get_libraries(LibraryType::VdjAuto).unwrap();
        assert_eq!(libs.len(), 1);
        assert_eq!(libs[0].physical_library_id, "VDJ_1");
        assert_eq!(libs[0].feature_type, LibraryType::VdjAuto);
    }
}
