//! cellranger command-line executable

use anyhow::{Context, Result, anyhow, bail, ensure};
use clap::{Args, Parser};
use cr_types::{
    CellAnnotationModel, DEFAULT_MIN_CRISPR_UMI_THRESHOLD, DataType, FASTQ_ID, FEATURE_TYPES,
    FileOrBytes, LANES, Lanes, Library, LibraryType, PHYSICAL_LIBRARY_ID, SampleDef,
};
use cr_wrap::{
    AllArgs, AnnotateMro, BuildrefCmd, CliPath, CollectTelemetry, CreateBam, FastqArgs,
    FastqArgsNoLibraries, HiddenCmd, Initialize, Mkgtf, Mkref, Mkvdjref, MrpArgs, MultiConfigInput,
    PkgEnv, SENTIRA_DEPRECATION_MESSAGE, SharedCmd, deprecation_warning, execute, get_version,
    make_mro, make_mro_with_comment, print_error_chain, run_buildref, run_cloud, run_deprecated,
    run_deprecated_sentira, run_hidden, run_mkfastq, run_mkgtf, run_mkref, run_mkvdjref,
    run_shared, validate_chemistry, validate_id,
};
use itertools::Itertools;
use multi::{
    ChemistryParam, FEATURE, GENE_EXPRESSION, LIBRARIES, StaticPipelineConfig, VDJ,
    feature_config_keys, gex_config_keys, vdj_config_keys,
};
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::fs::read_to_string;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::str::FromStr;
use universal_io::{CliUniversalPath, UniversalPath};

const CMD: &str = "cellranger";

#[derive(Debug, Serialize, Clone, Copy, PartialEq, Eq)]
struct ForceCells(usize);

// NOTE: This is duplicated in cr_lib/src/parse_multi_config.rs and the value 10 is written out in
// the help text explicitly
const MIN_FORCE_CELLS: usize = 10;

impl FromStr for ForceCells {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<ForceCells> {
        let Ok(val) = s.parse() else {
            bail!("Expecting a positive integer here.");
        };
        ensure!(
            val >= MIN_FORCE_CELLS,
            "Needs to be at least {MIN_FORCE_CELLS}. The value you have specified is {val} \
             which is too low."
        );
        Ok(ForceCells(val))
    }
}

/// Process 10x Genomics Gene Expression, Feature Barcode, and Immune Profiling data
#[derive(Parser, Debug)]
#[clap(name = CMD, version = get_version(), before_help = format!("{CMD} {}", get_version()))]
struct CellRanger {
    #[clap(subcommand)]
    subcmd: SubCommand,

    /// Provide a path to the environment definition json for the build
    #[clap(long, hide = true)]
    env_json: Option<PathBuf>,
}

impl Initialize for CellRanger {
    fn override_env_json(&self) -> Option<&Path> {
        self.env_json.as_deref()
    }
}

impl CollectTelemetry for CellRanger {
    fn should_collect_telemetry(&self) -> bool {
        !matches!(
            self.subcmd,
            SubCommand::Shared(SharedCmd::Telemetry(_)) | SubCommand::Hidden(HiddenCmd::OsCheck(_))
        )
    }
}

#[expect(clippy::large_enum_variant)]
#[derive(Parser, Debug)]
enum SubCommand {
    /// Count and analyze gene expression, immune profiling, and/or feature barcode data from
    /// single sample or multiplexed experiments.
    #[clap(name = "count")]
    Count(Count),

    /// Deprecated: `cellranger count --config` runs a multi config CSV.
    #[clap(name = "multi", hide = true)]
    Multi(AllArgs),

    /// Deprecated: `cellranger multi-template` no longer generates a template.
    #[clap(name = "multi-template", hide = true)]
    MultiTemplate(AllArgs),

    /// [Deprecated] Assembles single-cell VDJ receptor sequences from 10x Immune Profiling libraries.
    #[clap(name = "vdj", display_order = 1000)]
    Vdj(Vdj),

    /// [Deprecated] Aggregate data from multiple Cell Ranger runs.
    #[clap(
        name = "aggr",
        display_order = 1001,
        before_help = deprecation_warning("cellranger aggr", SENTIRA_DEPRECATION_MESSAGE)
    )]
    Aggr(Aggr),

    /// [Deprecated] Annotate cell-types from outputs of a Cell Ranger run.
    #[clap(
        name = "annotate",
        display_order = 1002,
        before_help = deprecation_warning("cellranger annotate", SENTIRA_DEPRECATION_MESSAGE)
    )]
    Annotate(Annotate),

    /// [Deprecated] Re-run secondary analysis (dimensionality reduction, clustering, etc).
    #[clap(
        name = "reanalyze",
        display_order = 1003,
        before_help = deprecation_warning("cellranger reanalyze", SENTIRA_DEPRECATION_MESSAGE)
    )]
    Reanalyze(Reanalyze),

    /// Build a reference for use with 10x analysis software (gex, vdj, gtf).
    #[clap(name = "buildref", subcommand)]
    Buildref(BuildrefCmd),

    /// Deprecated: use `cellranger buildref gex`.
    #[clap(
        name = "mkref",
        hide = true,
        before_help = deprecation_warning("cellranger mkref", "Use `cellranger buildref gex` instead.")
    )]
    Mkref(Mkref),

    /// Deprecated: use `cellranger buildref vdj`.
    #[clap(
        name = "mkvdjref",
        hide = true,
        before_help = deprecation_warning("cellranger mkvdjref", "Use `cellranger buildref vdj` instead.")
    )]
    Mkvdjref(Mkvdjref),

    /// Deprecated: use `cellranger buildref gtf`.
    #[clap(
        name = "mkgtf",
        hide = true,
        before_help = deprecation_warning("cellranger mkgtf", "Use `cellranger buildref gtf` instead.")
    )]
    Mkgtf(Mkgtf),

    /// Obsolete: `cellranger mat2csv` has been removed.
    #[clap(name = "mat2csv", hide = true)]
    Mat2csv(AllArgs),

    /// Run Illumina demultiplexer on sample sheets that contain 10x-specific
    /// sample index sets.
    #[clap(name = "mkfastq", hide = true)]
    Mkfastq(AllArgs),

    /// Execute the 'count' pipeline on a small test dataset
    #[clap(name = "testrun")]
    Testrun(Testrun),

    /// Invoke cloud commands
    #[clap(name = "cloud")]
    Cloud(AllArgs),

    /// Commands to transmit metadata to 10x Genomics
    #[clap(flatten)]
    Shared(SharedCmd),

    /// Not user facing
    #[clap(flatten)]
    Hidden(HiddenCmd),
}

/// A subcommand for controlling testing
///
/// `--config` replaces the individual arguments in `LegacyArgs`, so `Count::validate`
/// rejects any of them given with it.
#[derive(Parser, Debug, Clone)]
#[clap(
    override_usage = "cellranger count --id <ID> --config <CSV> [OPTIONS]\n       cellranger count --id <ID> --fastqs <PATH> --transcriptome <PATH> [OPTIONS]"
)]
#[clap(mut_arg("create_bam", |a| a.required(false)))]
struct Count {
    /// A unique run id and output folder name [a-zA-Z0-9_-]+.
    #[clap(long, value_name = "ID", value_parser = validate_id, required = true)]
    id: String,

    /// Sample description to embed in output files.
    #[clap(long, default_value = "", value_name = "TEXT")]
    description: String,

    /// Path of CSV file enumerating input libraries and analysis parameters.
    /// Cannot be combined with other analysis arguments.
    // Required unless the individual arguments are used, so that a bare `count`
    // is told to provide --config rather than the arguments it replaces.
    #[clap(
        long,
        visible_alias = "csv",
        value_name = "CSV",
        required_unless_present_any = ["fastqs", "libraries"]
    )]
    config: Option<CliUniversalPath>,

    /// Do not execute the pipeline.
    /// Generate a pipeline invocation (.mro) file and stop.
    #[clap(long, help_heading = "Pipeline options")]
    dry: bool,

    #[clap(flatten, next_help_heading = "Pipeline options")]
    mrp: MrpArgs,

    #[clap(
        flatten,
        next_help_heading = "Individual arguments (cannot be combined with --config)"
    )]
    legacy: LegacyArgs,
}

/// The arguments that `--config` replaces.
///
/// Nothing here may have a clap default or be required by clap: the default
/// value of this struct must be exactly what is parsed when none of them is
/// given, which is how `Count::validate` tells whether any was. What
/// `--fastqs` or `--libraries` additionally need is checked in
/// `LegacyArgs::validate`, since a clap `requires` would pre-empt the
/// "cannot be mixed" error when `--config` is also given.
#[derive(Args, Debug, Clone, Default, PartialEq, Eq)]
struct LegacyArgs {
    /// Path of folder containing 10x-compatible transcriptome reference.
    #[clap(long, value_name = "PATH")]
    transcriptome: Option<CliPath>,

    // Arguments for specify fastq data -- should be shared across most pipelines.
    #[clap(flatten)]
    fastqs: Option<FastqArgs>,

    /// CSV file declaring input library data sources.
    #[clap(long, value_name = "CSV")]
    libraries: Option<CliPath>,

    /// Feature reference CSV file, declaring Feature Barcode
    /// constructs and associated barcodes.
    #[clap(long, value_name = "CSV")]
    feature_ref: Option<CliPath>,

    /// Expected number of recovered cells, used as input to cell calling algorithm.
    #[clap(long, value_name = "NUM")]
    expect_cells: Option<usize>,

    /// Force pipeline to use this number of cells, bypassing cell calling algorithm. [MINIMUM: 10]
    #[clap(long, value_name = "NUM")]
    force_cells: Option<ForceCells>,

    #[clap(flatten)]
    create_bam: Option<CreateBam>,

    /// Enable t-SNE projection
    #[clap(long = "enable-tsne", value_name = "true|false", hide = true)]
    enable_tsne: Option<bool>,

    /// Disable secondary analysis, e.g. clustering. Optional.
    #[clap(long = "nosecondary")]
    no_secondary_analysis: bool,

    ///  Hard trim the input Read 1 to this length before
    /// analysis.
    #[clap(long, value_name = "NUM")]
    r1_length: Option<usize>,

    ///  Hard trim the input Read 2 to this length before
    /// analysis.
    #[clap(long, value_name = "NUM")]
    r2_length: Option<usize>,

    /// Include intronic reads in count [default: true]
    #[clap(long, value_name = "true|false")]
    include_introns: Option<bool>,

    /// Assay configuration. NOTE: by default the assay
    /// configuration is detected automatically, which is
    /// the recommended mode. You usually will not need to
    /// specify a chemistry. Options are: 'auto' for
    /// autodetection, 'threeprime' for Single Cell 3',
    /// 'fiveprime' for  Single Cell 5', 'SC3Pv1' or
    /// 'SC3Pv2' or 'SC3Pv3' or 'SC3Pv4' for Single Cell 3' v1/v2/v3/v4,
    /// 'SC3Pv3HT' for Single Cell 3' v3 HT,
    /// 'SC5P-PE' or 'SC5P-PE-v3' or 'SC5P-R2' or 'SC5P-R2-v3' for Single Cell 5',
    /// paired-end/R2-only, 'SC-FB' for Single Cell
    /// Antibody-only 3' v2 or 5'. To analyze the GEX portion
    /// of multiome data, chemistry must be set to 'ARC-v1' [default: auto]
    #[clap(long, value_name = "CHEM", value_parser = validate_chemistry)]
    chemistry: Option<ChemistryParam>,

    /// Proceed with processing using a --feature-ref but no
    /// Feature Barcode libraries specified with the
    /// 'libraries' flag.
    #[clap(long)]
    no_libraries: bool,

    /// Whether to check for barcode compatibility between libraries. [default: true]
    #[clap(long, value_name = "true|false")]
    check_library_compatibility: Option<bool>,

    /// The path to the 10x Cloud Analysis user token used to enable cell annotation.
    /// If not provided, will default to the location stored through cellranger cloud auth setup.
    #[clap(long = "tenx-cloud-token-path", value_name = "PATH")]
    tenx_cloud_token_path: Option<CliUniversalPath>,

    /// Cell annotation model to use. Valid model names can be viewed by running
    /// `cellranger cloud annotation models` or on the 10x Genomics Support site
    /// (https://www.10xgenomics.com/support).
    /// If omitted or set to "auto", uses the default model for the species.
    #[clap(long = "cell-annotation-model", value_name = "MODEL")]
    cell_annotation_model: Option<CellAnnotationModel>,

    /// Disable cell type annotation
    #[clap(
        long = "disable-cell-annotation",
        value_name = "true|false",
        default_value = "false"
    )]
    skip_cell_annotation: bool,

    /// Enable or disable antibody and antigen aggregate filtering during cell calling.
    #[clap(long, value_name = "true|false", hide = true)]
    filter_aggregates: Option<bool>,

    /// Minimum CRISPR UMI threshold [default: 3]
    #[clap(long = "min-crispr-umi", value_name = "NUM")]
    min_crispr_umi_threshold: Option<usize>,
}

impl LegacyArgs {
    /// The FASTQ arguments, which clap requires unless `--libraries` or `--config` is given.
    fn fastqs(&self) -> Result<&FastqArgs> {
        self.fastqs.as_ref().context("--fastqs is required")
    }

    /// Whether to create a BAM, which `LegacyArgs::validate` requires unless `--config` is given.
    fn create_bam(&self) -> Result<bool> {
        self.create_bam
            .as_ref()
            .context("--create-bam is required")?
            .validated()
    }

    /// Check the combinations of arguments that clap cannot express.
    fn validate(&self) -> Result<()> {
        // Worded like clap's own error, which lists these once --fastqs or
        // --libraries has been given.
        let mut missing = Vec::new();
        if self.transcriptome.is_none() && self.feature_ref.is_none() {
            missing.push("--transcriptome <PATH>");
        }
        if self.create_bam.is_none() {
            missing.push("--create-bam <true|false>");
        }
        ensure!(
            missing.is_empty(),
            "the following required arguments were not provided:\n  {}",
            missing.join("\n  ")
        );

        let has_gex_library = if self.fastqs.is_some() {
            true
        } else if let Some(libraries_csv) = &self.libraries {
            cr_types::parse_legacy_libraries_csv(libraries_csv)?
                .iter()
                .any(|x| x.library_type == LibraryType::GeneExpression)
        } else {
            unreachable!("clap ensures one of --fastqs or --libraries is present without --config");
        };
        if has_gex_library {
            ensure!(
                self.transcriptome.is_some(),
                "A reference transcriptome is required to analyze a Gene Expression library."
            );
        }

        // If --feature-ref is provided, require --libraries or --no-libraries.
        //
        // --no-libraries historically was used to allow a feature reference to be added to
        // pre-feature-barcoding GEX data in order to allow aggr of that data w/ GEX+FB
        // libraries by specifying an (unused, but compatible) feature reference for the
        // GEX-only run.
        //
        ensure!(
            self.feature_ref.is_none() || self.libraries.is_some() || self.no_libraries,
            "You specified --feature-ref, but not --libraries. Did you mean to input feature barcode libraries?
If you have 1 or more feature barcode libraries:
    Use --libraries to specify your input FASTQs and the associated library types.
If you want to proceed with a feature barcode reference, but no feature barcode data:
    Add the --no-libraries flag."
        );
        Ok(())
    }
}

impl Count {
    /// Check the combinations of arguments that clap cannot express.
    ///
    /// The multi config validates its own contents, so for `--config` only its
    /// mixing with the arguments it replaces is checked.
    fn validate(&self) -> Result<()> {
        if self.config.is_none() {
            return self.legacy.validate();
        }
        ensure!(
            self.legacy == LegacyArgs::default(),
            "`cellranger count` takes either --config or individual command-line arguments, \
             and they cannot be mixed. --config was given together with arguments that the \
             config CSV replaces.\n\
             To use a config CSV, put these settings in the CSV and run:\n    \
             {CMD} count --id=<ID> --config=<CSV>\n\
             Otherwise, remove --config and provide the inputs as command-line arguments:\n    \
             {CMD} count --id=<ID> --transcriptome=<PATH> --fastqs=<PATH> --create-bam=<true|false>\n\
             Only --id, --description, --dry and the options for running the pipeline \
             (such as --jobmode and --localcores) can be used with --config."
        );
        Ok(())
    }

    /// Create the multi config and pipeline invocation for this collection of inputs.
    pub fn into_multi(self) -> Result<(MultiCsMro, MultiConfigInput)> {
        let Self {
            id,
            description,
            mrp,
            config,
            legacy: c,
            ..
        } = self;

        // Existing config was provided - use it.
        if let Some(config) = &config {
            return multi_config_to_mro(config, id, description, mrp.nopreflight);
        }

        if c.skip_cell_annotation {
            ensure!(
                c.cell_annotation_model.is_none() && c.tenx_cloud_token_path.is_none(),
                "When using --disable-cell-annotation do not provide --cell-annotation-model or --tenx-cloud-token-path."
            );
        }

        let mut libraries = Vec::new();
        if let Some(ref libraries_csv) = c.libraries {
            let rows = cr_types::parse_legacy_libraries_csv(libraries_csv)?;
            for row in rows {
                let fq = FastqArgs {
                    fastqs: vec![CliUniversalPath::from(row.fastqs)],
                    project: row.project,
                    sample: Some(vec![row.sample]),
                    lanes: None,
                };
                libraries.extend(fq.get_libraries(row.library_type)?);
            }
        } else {
            libraries.extend(c.fastqs()?.get_libraries(LibraryType::Gex)?);
        }

        let mut tenx_cloud_token_path = c.tenx_cloud_token_path.clone().map(UniversalPath::from);
        if tenx_cloud_token_path.is_none() && c.cell_annotation_model.is_some() {
            if let Ok(default_token_path) = cloud_utils::default_token_path() {
                tenx_cloud_token_path = Some(UniversalPath::from(default_token_path));
            } else {
                eprintln!("{}", cloud_utils::cell_annotation_homedir_msg());
            }
        }
        let cell_annotation_model = if c.cell_annotation_model.is_none()
            && !c.skip_cell_annotation
            && c.tenx_cloud_token_path.is_none()
        {
            None
        } else {
            c.cell_annotation_model
                .as_ref()
                .and_then(CellAnnotationModel::to_pipeline_inputs)
        };

        // Like count's disable_ab_aggregate_detection, this only affects
        // antibody/antigen aggregate filtering; count never disables
        // high-occupancy GEM detection, so filter-high-occupancy-gems is left
        // at its default.
        let filter_aggregates = c.filter_aggregates.unwrap_or(true);

        let mut gex_section = format!("[{GENE_EXPRESSION}]\n");
        write_kv_opt(
            &mut gex_section,
            gex_config_keys::REFERENCE,
            c.transcriptome.as_ref(),
        );
        write_kv_opt(&mut gex_section, gex_config_keys::R1_LENGTH, c.r1_length);
        write_kv_opt(&mut gex_section, gex_config_keys::R2_LENGTH, c.r2_length);
        if let Some(chemistry) = c
            .chemistry
            .filter(|chem| !chem.to_string().eq_ignore_ascii_case("auto"))
        {
            write_kv(&mut gex_section, gex_config_keys::CHEMISTRY, chemistry);
        }
        write_kv_opt(
            &mut gex_section,
            gex_config_keys::EXPECT_CELLS,
            c.expect_cells,
        );
        write_kv_opt(
            &mut gex_section,
            gex_config_keys::FORCE_CELLS,
            c.force_cells.map(|fc| fc.0),
        );
        write_kv(
            &mut gex_section,
            gex_config_keys::CREATE_BAM,
            c.create_bam()?,
        );
        if c.enable_tsne == Some(true) {
            write_kv(&mut gex_section, gex_config_keys::ENABLE_TSNE, true);
        }
        if c.no_secondary_analysis {
            write_kv(
                &mut gex_section,
                gex_config_keys::NO_SECONDARY_ANALYSIS,
                true,
            );
        }
        if c.include_introns == Some(false) {
            write_kv(&mut gex_section, gex_config_keys::INCLUDE_INTRONS, false);
        }
        if c.check_library_compatibility == Some(false) {
            write_kv(
                &mut gex_section,
                gex_config_keys::CHECK_LIBRARY_COMPATIBILITY,
                false,
            );
        }
        write_kv_opt(
            &mut gex_section,
            gex_config_keys::CELL_ANNOTATION_MODEL,
            cell_annotation_model.as_ref(),
        );
        if c.skip_cell_annotation {
            write_kv(
                &mut gex_section,
                gex_config_keys::SKIP_CELL_ANNOTATION,
                true,
            );
        }
        write_kv_opt(
            &mut gex_section,
            gex_config_keys::TENX_CLOUD_TOKEN_PATH,
            tenx_cloud_token_path.as_ref(),
        );

        let mut feature_section = String::new();
        if let Some(feature_ref) = &c.feature_ref {
            feature_section.push_str(&format!("[{FEATURE}]\n"));
            write_kv(
                &mut feature_section,
                feature_config_keys::REFERENCE,
                feature_ref,
            );
            if let Some(threshold) = c
                .min_crispr_umi_threshold
                .filter(|&threshold| threshold != DEFAULT_MIN_CRISPR_UMI_THRESHOLD)
            {
                write_kv(
                    &mut feature_section,
                    feature_config_keys::MIN_CRISPR_UMI,
                    threshold,
                );
            }
            if !filter_aggregates {
                write_kv(
                    &mut feature_section,
                    feature_config_keys::FILTER_AGGREGATES,
                    false,
                );
            }
        }

        let libraries_section = write_libraries_section(&libraries)?;

        let config_text = [gex_section, feature_section, libraries_section]
            .into_iter()
            .filter(|section| !section.is_empty())
            .join("\n");
        let input = MultiConfigInput::from_contents(config_text)?;

        let mro_args = multi_cs_mro(id, description, &input, mrp.nopreflight);

        Ok((mro_args, input))
    }
}
#[derive(Serialize)]
struct MultiCsMro {
    sample_id: String,
    sample_desc: String,
    config: FileOrBytes,
    config_hash: String,
    no_preflight: bool,
    static_config: StaticPipelineConfig,
}

/// Build a `MultiCsMro` from the multi config.
///
/// The contents is passed in separately to avoid the need to potentially read
/// it from disk again.
/// Append one `key,value` row (with the multi config CSV's row terminator)
/// to a section's text buffer.
fn write_kv(buf: &mut String, key: &str, value: impl std::fmt::Display) {
    buf.push_str(&format!("{key},{value}\n"));
}

/// `write_kv`, but only when `value` is `Some` -- the common
/// "CLI arg unset means omit the key, let the parser default it" case.
fn write_kv_opt(buf: &mut String, key: &str, value: Option<impl std::fmt::Display>) {
    if let Some(value) = value {
        write_kv(buf, key, value);
    }
}

/// Render the `[libraries]` section for `Bcl2Fastq`-sourced libraries, as
/// produced by `FastqArgs::get_libraries`/`FastqArgsNoLibraries::get_libraries`.
///
/// Always uses the older format with no `platform` column: the legacy CLI
/// args cannot declare a platform, and the multi parser (and telemetry) treats
/// a `platform` column as the user explicitly declaring one.
fn write_libraries_section(libraries: &[Library]) -> Result<String> {
    let mut section =
        format!("[{LIBRARIES}]\n{FASTQ_ID},fastqs,{FEATURE_TYPES},{PHYSICAL_LIBRARY_ID},{LANES}\n");
    for lib in libraries {
        let DataType::Bcl2Fastq {
            fastq_id, lanes, ..
        } = &lib.data_type
        else {
            bail!("into_multi only produces Bcl2Fastq-sourced libraries");
        };
        let lanes_str = match lanes {
            Lanes::Any => String::new(),
            Lanes::Lanes(nums) => nums.iter().map(ToString::to_string).join("|"),
        };
        section.push_str(&format!(
            "{},{},{},{},{}\n",
            fastq_id, lib.read_path, lib.feature_type, lib.physical_library_id, lanes_str,
        ));
    }
    Ok(section)
}

/// Build a `MultiCsMro` from either an on-disk config path or in-memory
/// config text, sharing the hash derivation.
///
/// In-memory text is passed as `FileOrBytes::bytes`, which the pipeline
/// stages base64-decode, so it is base64-encoded here. The hash is always of
/// the raw config text, so a file and identical text hash the same.
fn multi_cs_mro(
    sample_id: String,
    sample_desc: String,
    input: &MultiConfigInput,
    no_preflight: bool,
) -> MultiCsMro {
    let config_hash = {
        let mut hasher = Sha256::new();
        hasher.update(input.text.as_bytes());
        hex::encode(hasher.finalize())
    };
    let static_config = input.parsed.static_pipeline_config();
    MultiCsMro {
        sample_id,
        sample_desc,
        config: input.packed.clone(),
        config_hash,
        no_preflight,
        static_config,
    }
}

/// Load and validate the multi config CSV at `csv` and build the
/// `SC_MULTI_CS` pipeline args from it, returning them with the config text
/// (which doubles as the MRO comment).
fn multi_config_to_mro(
    csv: &CliUniversalPath,
    id: String,
    description: String,
    no_preflight: bool,
) -> Result<(MultiCsMro, MultiConfigInput)> {
    let input = MultiConfigInput::load(&csv.clone().into_inner())?;

    let mro_args = multi_cs_mro(id, description, &input, no_preflight);
    Ok((mro_args, input))
}

/// Aggregates the feature/cell count data
/// generated from multiple runs of the 'cellranger count' pipeline.
// To run this pipeline, supply a CSV that enumerates the paths to the
// molecule_info.h5 files produced by 'cellranger count'.
#[derive(Parser, Debug, Clone, Serialize)]
struct Aggr {
    /// A unique run id and output folder name [a-zA-Z0-9_-]+.
    #[clap(long = "id", value_name = "ID", value_parser = validate_id, required = true)]
    sample_id: String,

    /// Sample description to embed in output files.
    #[clap(long = "description", default_value = "", value_name = "TEXT")]
    sample_desc: String,

    /// Path of CSV file enumerating 'cellranger count' outputs.
    #[clap(long = "csv", value_name = "CSV")]
    aggregation_csv: CliPath,

    /// Library depth normalization mode.
    #[clap(
        long = "normalize",
        default_value = "mapped",
        value_name = "MODE",
        value_parser = ["mapped", "none"],
    )]
    normalization_mode: String,

    /// Disable secondary analysis, e.g. clustering.
    #[clap(long = "nosecondary")]
    no_secondary_analysis: bool,

    /// Do not execute the pipeline.
    /// Generate a pipeline invocation (.mro) file and stop.
    #[serde(skip)]
    #[clap(long)]
    dry: bool,

    /// Minimum CRISPR UMI threshold
    #[clap(
        long = "min-crispr-umi",
        default_value = "3",
        value_name = "NUM",
        value_parser=clap::value_parser!(usize)
    )]
    min_crispr_umi_threshold: usize,

    /// Enable t-SNE projection
    #[clap(
        long = "enable-tsne",
        default_value = "false",
        value_name = "true|false",
        hide = true
    )]
    enable_tsne: Option<bool>,

    // not a cmd-line arg -- should be filled in with the working dir
    #[clap(hide = true, default_value = ".")]
    pipestance_root: PathBuf,

    #[serde(skip)]
    #[clap(flatten)]
    mrp: MrpArgs,
}

/// Performs cell type annotation on the feature-barcode matrix
/// generated from a run of the Cell Ranger 'count' pipeline.
/// To run this pipeline, filtered_matrix.h5 files produced by
/// 'count', a cell annotation token, and a cloupe file
/// (optional) are required.
#[derive(Parser, Debug, Clone, Serialize)]
struct Annotate {
    /// A unique run id and output folder name [a-zA-Z0-9_-]+.
    #[clap(long = "id", value_name = "ID", value_parser = validate_id, required = true)]
    sample_id: String,

    /// Sample description to embed in output files.
    #[clap(long = "description", default_value = "", value_name = "TEXT")]
    sample_desc: String,

    /// Path to 10x Cloud cell annotation token file.
    #[clap(long = "tenx-cloud-token-path", value_name = "PATH")]
    tenx_cloud_token_path: Option<CliUniversalPath>,

    /// Cell annotation model to use.
    #[clap(long = "cell-annotation-model")]
    cell_annotation_model: Option<CellAnnotationModel>,

    /// Cloupe file to use.
    #[clap(long = "cloupe", value_name = "CLOUPE")]
    sample_cloupe: Option<CliPath>,

    /// Name of track to add onto the cloupe file.
    #[clap(
        long = "cloupe-group-name",
        requires = "sample_cloupe",
        value_name = "TEXT"
    )]
    cas_track_name: Option<String>,

    /// A feature-barcode matrix containing data for one genome.
    /// Should be the filtered version.
    #[clap(long = "matrix", value_name = "MATRIX_H5", required = true)]
    filtered_matrix: CliPath,

    /// Do not execute the pipeline.
    /// Generate a pipeline invocation (.mro) file and stop.
    #[serde(skip)]
    #[clap(long)]
    dry: bool,

    #[serde(skip)]
    #[clap(flatten)]
    mrp: MrpArgs,
}

impl Annotate {
    // set the default token path if necessary
    fn with_default_cas_token(&self) -> AnnotateMro {
        let a = self.clone();
        let mut tenx_cloud_token_path = a.tenx_cloud_token_path.map(UniversalPath::from);
        if tenx_cloud_token_path.is_none() {
            if let Ok(default_token_path) = cloud_utils::default_token_path() {
                tenx_cloud_token_path = Some(UniversalPath::from(default_token_path));
            } else {
                eprintln!("{}", cloud_utils::cell_annotation_homedir_msg());
            }
        }
        AnnotateMro {
            sample_id: a.sample_id,
            sample_desc: a.sample_desc,
            tenx_cloud_token_path,
            cell_annotation_model: a
                .cell_annotation_model
                .as_ref()
                .and_then(CellAnnotationModel::to_pipeline_inputs),
            sample_cloupe: a.sample_cloupe,
            cas_track_name: a.cas_track_name,
            filtered_matrix: a.filtered_matrix,
            pipestance_type: "CELLRANGER_ANNOTATE_CS".to_string(),
            aggregate_and_annotate: false,
        }
    }
}

#[derive(Parser, Debug, Clone, Serialize)]
struct Reanalyze {
    /// A unique run id and output folder name [a-zA-Z0-9_-]+.
    #[clap(long = "id", value_name = "ID", value_parser = validate_id, required = true)]
    sample_id: String,

    /// Sample description to embed in output files.
    #[clap(long = "description", default_value = "", value_name = "TEXT")]
    sample_desc: String,

    /// A feature-barcode matrix containing data for one genome.
    /// Should be the filtered version, unless using --force-cells.
    #[clap(long = "matrix", value_name = "MATRIX_H5")]
    filtered_matrices_h5: CliPath,

    /// A CSV file specifying analysis parameters. Optional.
    #[clap(long = "params", value_name = "PARAMS_CSV")]
    params_csv: Option<CliPath>,

    /// A CSV file containing a list of cell barcodes to use for
    /// reanalysis, e.g. barcodes exported from Loupe Browser. Optional.
    #[clap(long = "barcodes", value_name = "BARCODES_CSV")]
    barcodes_csv: Option<CliPath>,

    /// A CSV file containing a list of feature IDs to use for
    /// reanalysis. For gene expression, this should
    /// correspond to the gene_id field in the reference GTF
    /// should be \(e.g. ENSG... for ENSEMBL-based
    /// references\). Optional.
    #[clap(long = "genes", value_name = "GENES_CSV")]
    genes_csv: Option<CliPath>,

    /// A CSV file containing a list of feature IDs to exclude
    /// from reanalysis. For gene expression, this should
    /// correspond to the gene_id field in the reference GTF
    /// \(e.g., ENSG... for ENSEMBL-based references\). The
    /// exclusion is applied after --genes. Optional.
    #[clap(long = "exclude-genes", value_name = "GENES_CSV")]
    exclude_genes_csv: Option<CliPath>,

    /// If the input matrix was produced by 'aggr',
    /// you may pass the same aggregation CSV in order to
    /// retain per-library tag information in the resulting
    /// .cloupe file.  This argument is required to enable
    /// chemistry batch correction. Optional.
    #[clap(long = "agg", value_name = "AGGREGATION_CSV")]
    aggregation_csv: Option<CliPath>,

    /// Force pipeline to use this number of cells, bypassing cell calling algorithm. [MINIMUM: 10]
    #[clap(long = "force-cells", value_name = "NUM")]
    force_cells: Option<ForceCells>,

    /// Enable t-SNE projection
    #[clap(
        long = "enable-tsne",
        default_value = "false",
        value_name = "true|false",
        hide = true
    )]
    enable_tsne: Option<bool>,

    /// Do not execute the pipeline.
    /// Generate a pipeline invocation (.mro) file and stop.
    #[serde(skip)]
    #[clap(long)]
    dry: bool,

    #[serde(skip)]
    #[clap(flatten)]
    mrp: MrpArgs,
}

// TODO(CELLRANGER-7889) collapse this with the other VDJ chain type types
#[derive(Serialize, Debug, Clone, Copy)]
enum VdjChainType {
    TR,
    IG,
    #[serde(rename = "auto")]
    Auto,
}

impl FromStr for VdjChainType {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<VdjChainType> {
        Ok(match s {
            "TR" => VdjChainType::TR,
            "IG" => VdjChainType::IG,
            "auto" => VdjChainType::Auto,
            "TR_GD" => {
                bail!("Please use `cellranger count --config` to run Gamma/Delta TCR datasets.")
            }
            _ => bail!("unknown chain type \"{s}\""),
        })
    }
}

/// A subcommand for controlling testing
#[derive(Serialize, Parser, Debug)]
struct Vdj {
    /// A unique run id and output folder name [a-zA-Z0-9_-]+.
    #[clap(long = "id", value_name = "ID", value_parser = validate_id, required = true)]
    sample_id: String,

    /// Sample description to embed in output files.
    #[clap(long = "description", default_value = "", value_name = "TEXT")]
    sample_desc: String,

    /// Path of folder containing 10x-compatible VDJ reference.
    /// Optional if '--denovo' is specified.
    #[clap(long = "reference", value_name = "PATH")]
    vdj_reference_path: Option<CliPath>,

    // Arguments for specify fastq data -- should be shared across most pipelines.
    #[clap(flatten)]
    #[serde(skip)]
    fastqs: FastqArgsNoLibraries,

    // Sample defs -- this will be filled in based on fastqs field above
    #[clap(skip)]
    sample_def: Vec<SampleDef>,

    /// Run in reference-free mode (do not use annotations).
    #[clap(long)]
    denovo: bool,

    /// Disable clonotyping.
    #[clap(long, hide = true)]
    skip_clonotyping: bool,

    /// Chain type to display metrics for: 'TR' for T cell receptors,
    /// 'IG' for B cell receptors, or 'auto' to autodetect.
    #[clap(long = "chain", default_value = "auto", value_name = "CHAIN_SPEC")]
    chain_type: VdjChainType,

    /// If inner enrichment primers other than those provided in
    /// the 10x kits are used, they need to be specified
    /// here as a textfile with one primer per line.
    /// Disable secondary analysis, e.g. clustering.
    #[clap(long, value_name = "PATH")]
    inner_enrichment_primers: Option<CliPath>,

    /// Do not execute the pipeline.
    /// Generate a pipeline invocation (.mro) file and stop.
    #[clap(long)]
    dry: bool,

    #[serde(skip)]
    #[clap(flatten)]
    mrp: MrpArgs,
}

impl VdjChainType {
    fn to_library_type(self) -> LibraryType {
        LibraryType::Vdj(match self {
            VdjChainType::TR => cr_types::VdjChainType::VdjT,
            VdjChainType::IG => cr_types::VdjChainType::VdjB,
            VdjChainType::Auto => cr_types::VdjChainType::Auto,
        })
    }
}

impl Vdj {
    /// Convert this `vdj` invocation to the equivalent `multi` invocation:
    /// the generated `[vdj]`/`[libraries]` config CSV text (which doubles as
    /// the MRO comment) and the `MultiCsMro` pipeline args built from it,
    /// entirely in memory, like `Count::into_multi`.
    ///
    /// `--chain` is carried by the `[libraries]` feature type (`VDJ`,
    /// `VDJ-T`, `VDJ-B`). The VDJ reference is not validated here; the multi
    /// preflight checks it, including remote references.
    pub fn into_multi(self) -> Result<(MultiCsMro, MultiConfigInput)> {
        let v = self;

        ensure!(
            v.denovo || v.vdj_reference_path.is_some(),
            "--reference is required unless --denovo is specified."
        );
        ensure!(
            v.vdj_reference_path.is_some() || v.inner_enrichment_primers.is_some(),
            "--inner-enrichment-primers is required when running --denovo without --reference."
        );
        ensure!(
            v.vdj_reference_path.is_some() || !matches!(v.chain_type, VdjChainType::Auto),
            "--chain TR or --chain IG is required when running --denovo without --reference."
        );

        let feature_type = v.chain_type.to_library_type();
        let libraries = v.fastqs.get_libraries(feature_type)?;

        let mut vdj_section = format!("[{VDJ}]\n");
        write_kv_opt(
            &mut vdj_section,
            vdj_config_keys::REFERENCE,
            v.vdj_reference_path.as_ref(),
        );
        if v.denovo {
            write_kv(&mut vdj_section, vdj_config_keys::DENOVO, true);
        }
        write_kv_opt(
            &mut vdj_section,
            vdj_config_keys::INNER_ENRICHMENT_PRIMERS,
            v.inner_enrichment_primers.as_ref(),
        );
        if v.skip_clonotyping {
            write_kv(&mut vdj_section, vdj_config_keys::SKIP_CLONOTYPING, true);
        }

        let libraries_section = write_libraries_section(&libraries)?;
        let config_text = format!("{vdj_section}\n{libraries_section}");
        let input = MultiConfigInput::from_contents(config_text)?;

        let mro_args = multi_cs_mro(v.sample_id, v.sample_desc, &input, v.mrp.nopreflight);

        Ok((mro_args, input))
    }
}

#[derive(Parser, Debug, Clone)]
struct Testrun {
    /// A unique run id and output folder name [a-zA-Z0-9_-]+.
    #[clap(long, value_name = "ID", required = true, value_parser = validate_id)]
    id: String,

    /// Sample description to embed in output files.
    #[clap(long, value_name = "TEXT")]
    description: Option<String>,

    /// Do not execute the pipeline.
    /// Generate a pipeline invocation (.mro) file and stop.
    #[clap(long)]
    dry: bool,

    #[clap(flatten)]
    mrp: MrpArgs,
}

/// The multi config for the tiny dataset bundled under `files_path`
/// (the build's `external` directory).
fn testrun_config_text(files_path: &Path) -> String {
    let reference = files_path.join("cellranger_tiny_ref");
    let fastqs = files_path.join("cellranger_tiny_fastq");
    format!(
        "[{GENE_EXPRESSION}]\n\
         {reference_key},{reference}\n\
         {chemistry_key},SC3Pv3\n\
         {create_bam_key},true\n\
         {include_introns_key},false\n\
         {skip_cell_annotation_key},true\n\
         \n\
         [{LIBRARIES}]\n\
         {FASTQ_ID},fastqs,{FEATURE_TYPES}\n\
         tinygex,{fastqs},Gene Expression\n",
        reference_key = gex_config_keys::REFERENCE,
        reference = reference.display(),
        chemistry_key = gex_config_keys::CHEMISTRY,
        create_bam_key = gex_config_keys::CREATE_BAM,
        include_introns_key = gex_config_keys::INCLUDE_INTRONS,
        skip_cell_annotation_key = gex_config_keys::SKIP_CELL_ANNOTATION,
        fastqs = fastqs.display(),
    )
}

impl Testrun {
    /// Create the multi config and pipeline invocation for the bundled tiny dataset.
    fn into_multi(self, pkg_env: &PkgEnv) -> Result<(MultiCsMro, MultiConfigInput)> {
        let input = MultiConfigInput::from_contents(testrun_config_text(
            &pkg_env.build_path.join("external"),
        ))?;
        let mro_args = multi_cs_mro(
            self.id,
            self.description.unwrap_or_default(),
            &input,
            self.mrp.nopreflight,
        );
        Ok((mro_args, input))
    }
}

fn inner_main() -> Result<ExitCode> {
    let (opts, pkg_env, mut telemetry) = CellRanger::initialize()?;

    match opts.subcmd {
        SubCommand::Count(c) => {
            c.validate()?;
            let (id, mrp, dry) = (c.id.clone(), c.mrp.clone(), c.dry);
            let (mro_args, input) = c.into_multi()?;
            // The collector cannot read a remote config itself, so give it the
            // text we loaded.
            telemetry.set_stdin_document(input.text.as_bytes());
            let mro = make_mro_with_comment(
                "SC_MULTI_CS",
                &mro_args,
                "rna/sc_multi_cs.mro",
                &input.text,
            )?;
            execute(&id, &mro, &mrp, dry, &mut telemetry)
        }

        SubCommand::Multi(_) => Err(anyhow!("{CMD} multi is obsolete. Use: {CMD} count")),

        SubCommand::MultiTemplate(_) => Err(anyhow!(
            "{CMD} multi-template is obsolete. Check: {CMD} count --help"
        )),

        SubCommand::Aggr(mut aggr) => {
            run_deprecated_sentira("cellranger aggr", || {
                // Custom validation

                // fill in pipestance_root
                aggr.pipestance_root = std::env::current_dir()?;
                let mro = make_mro_with_comment(
                    "SC_RNA_AGGREGATOR_CS",
                    &aggr,
                    "rna/sc_rna_aggregator_cs.mro",
                    &read_to_string(&aggr.aggregation_csv)
                        .with_context(|| aggr.aggregation_csv.to_string())?,
                )?;
                execute(&aggr.sample_id, &mro, &aggr.mrp, aggr.dry, &mut telemetry)
            })
        }

        SubCommand::Annotate(annotate) => run_deprecated_sentira("cellranger annotate", || {
            let acopy = annotate.with_default_cas_token();
            let mro = make_mro(
                "CELLRANGER_ANNOTATE_CS",
                &acopy,
                "rna/cell_annotation_service.mro",
            )?;
            execute(
                &annotate.sample_id,
                &mro,
                &annotate.mrp,
                annotate.dry,
                &mut telemetry,
            )
        }),

        SubCommand::Reanalyze(ra) => {
            run_deprecated_sentira("cellranger reanalyze", || {
                // Custom validation
                let mro = make_mro("SC_RNA_REANALYZER_CS", &ra, "rna/sc_rna_reanalyzer_cs.mro")?;
                execute(&ra.sample_id, &mro, &ra.mrp, ra.dry, &mut telemetry)
            })
        }

        SubCommand::Vdj(vdj) => {
            run_deprecated("cellranger vdj", "Use: cellranger count --config", || {
                let (id, mrp, dry) = (vdj.sample_id.clone(), vdj.mrp.clone(), vdj.dry);
                let (mro_args, input) = vdj.into_multi()?;
                let mro = make_mro_with_comment(
                    "SC_MULTI_CS",
                    &mro_args,
                    "rna/sc_multi_cs.mro",
                    &input.text,
                )?;
                execute(&id, &mro, &mrp, dry, &mut telemetry)
            })
        }

        SubCommand::Buildref(cmd) => run_buildref(&pkg_env, cmd, &mut telemetry),
        SubCommand::Mkfastq(m) => run_mkfastq(&m, "_cellranger_internal"),
        SubCommand::Mkref(args) => run_deprecated(
            "cellranger mkref",
            "Use `cellranger buildref gex` instead.",
            || run_mkref(&pkg_env, args, &mut telemetry),
        ),
        SubCommand::Mkvdjref(args) => run_deprecated(
            "cellranger mkvdjref",
            "Use `cellranger buildref vdj` instead.",
            || run_mkvdjref(&pkg_env, args, &mut telemetry),
        ),
        SubCommand::Mkgtf(args) => run_deprecated(
            "cellranger mkgtf",
            "Use `cellranger buildref gtf` instead.",
            || run_mkgtf(&pkg_env, &args),
        ),
        SubCommand::Mat2csv(_) => Err(anyhow!(
            "{CMD} mat2csv is obsolete. Please see the 10x Genomics support site \
             (https://www.10xgenomics.com/support) for more details."
        )),
        SubCommand::Testrun(t) => {
            let (id, mrp, dry) = (t.id.clone(), t.mrp.clone(), t.dry);
            let (mro_args, input) = t.into_multi(&pkg_env)?;
            let mro = make_mro_with_comment(
                "SC_MULTI_CS",
                &mro_args,
                "rna/sc_multi_cs.mro",
                &input.text,
            )?;
            execute(&id, &mro, &mrp, dry, &mut telemetry)
        }

        SubCommand::Cloud(args) => run_cloud(&pkg_env, &args),
        SubCommand::Shared(args) => run_shared(&pkg_env, args),
        SubCommand::Hidden(args) => run_hidden(args),
    }
}

fn main() -> ExitCode {
    match inner_main() {
        Ok(exit_code) => exit_code,
        Err(err) => {
            print_error_chain(&err);
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use base64::Engine;
    use base64::prelude::BASE64_STANDARD;
    use clap::CommandFactory;
    use indoc::indoc;
    use multi::MultiConfigCsv;
    use pretty_assertions::assert_eq;
    use std::fs::{self, File};
    use std::path::Path;

    /// A temp dir laid out from a list of relative paths (a trailing `/`
    /// makes a directory, anything else an empty file). `{dir}` in CLI args,
    /// file contents and expected configs expands to the dir's canonical path,
    /// which is what `CliPath` resolves arguments to.
    struct Fixture {
        _tmp: tempfile::TempDir,
        root: String,
    }

    impl Fixture {
        fn new(paths: &[&str]) -> Self {
            let tmp = tempfile::tempdir().unwrap();
            let root = tmp.path().canonicalize().unwrap();
            for p in paths {
                let path = root.join(p.trim_end_matches('/'));
                if p.ends_with('/') {
                    fs::create_dir_all(&path).unwrap();
                } else {
                    fs::create_dir_all(path.parent().unwrap()).unwrap();
                    File::create(&path).unwrap();
                }
            }
            let root = root.to_str().unwrap().to_string();
            Self { _tmp: tmp, root }
        }

        fn expand(&self, s: &str) -> String {
            s.replace("{dir}", &self.root)
        }

        fn write(&self, name: &str, contents: &str) {
            fs::write(Path::new(&self.root).join(name), self.expand(contents)).unwrap();
        }

        fn run<C: IntoMulti>(&self, cli: &str) -> Result<(MultiCsMro, MultiConfigInput)> {
            let args = std::iter::once("cellranger".to_string())
                .chain(cli.split_whitespace().map(|a| self.expand(a)));
            C::try_parse_from(args)?.into_multi()
        }

        /// Assert that `cli` converts to exactly `expected`, and that the
        /// result is a config multi accepts and is what the MRO args carry.
        fn assert_multi<C: IntoMulti>(&self, cli: &str, expected: &str) {
            let (mro_args, input) = self.run::<C>(cli).unwrap();
            assert_eq!(input.text, self.expand(expected));
            assert_eq!(inline_config(&mro_args.config), input.text);
            let config = MultiConfigCsv::from_reader(input.text.as_bytes(), "test.csv").unwrap();
            // The CLI args cannot declare a platform, so the config must not
            // claim one was declared.
            for library_type in config.library_types() {
                assert_eq!(config.declared_library_platform(library_type), None);
            }
        }

        fn assert_rejects<C: IntoMulti>(&self, cli: &str, msg: &str) {
            let Err(err) = self.run::<C>(cli) else {
                panic!("expected {cli:?} to be rejected");
            };
            let err = err.to_string();
            assert!(
                err.contains(msg),
                "expected error containing {msg:?}, got {err:?}"
            );
        }
    }

    trait IntoMulti: Parser {
        fn into_multi(self) -> Result<(MultiCsMro, MultiConfigInput)>;
    }

    impl IntoMulti for Vdj {
        fn into_multi(self) -> Result<(MultiCsMro, MultiConfigInput)> {
            Vdj::into_multi(self)
        }
    }

    impl IntoMulti for Count {
        fn into_multi(self) -> Result<(MultiCsMro, MultiConfigInput)> {
            Count::into_multi(self)
        }
    }

    /// The config text carried inline in `FileOrBytes::bytes`, decoded the
    /// way `MULTI_PREFLIGHT`/`PARSE_MULTI_CONFIG` decode it.
    fn inline_config(config: &FileOrBytes) -> String {
        assert_eq!(config.file, None);
        let bytes = BASE64_STANDARD
            .decode(config.bytes.as_ref().expect("inline config bytes"))
            .unwrap();
        String::from_utf8(bytes).unwrap()
    }

    #[test]
    fn multi_cs_mro_file_and_text_agree() {
        let dir = tempfile::tempdir().unwrap();
        let csv_path = dir.path().join("config.csv");
        let text = "[gene-expression]\nreference,/ref\ncreate-bam,true\nalign-first,true\n\n\
                     [libraries]\nfastq_id,fastqs,feature_types\ns1,/fastqs,Gene Expression\n";
        fs::write(&csv_path, text).unwrap();

        let from_file = multi_cs_mro(
            "id".to_string(),
            "desc".to_string(),
            &MultiConfigInput::load(&csv_path.clone().into()).unwrap(),
            false,
        );
        let from_bytes = multi_cs_mro(
            "id".to_string(),
            "desc".to_string(),
            &MultiConfigInput::from_contents(text.to_string()).unwrap(),
            false,
        );

        assert_eq!(from_file.config_hash, from_bytes.config_hash);
        assert_eq!(
            from_file.config,
            FileOrBytes {
                file: Some(csv_path),
                bytes: None
            }
        );
        assert_eq!(inline_config(&from_bytes.config), text);
    }

    #[test]
    fn testrun_config_is_a_valid_multi_config() {
        let f = Fixture::new(&[
            "external/cellranger_tiny_ref/",
            "external/cellranger_tiny_fastq/",
        ]);
        let text = testrun_config_text(&Path::new(&f.root).join("external"));
        assert_eq!(
            text,
            f.expand(indoc! {"
                [gene-expression]
                reference,{dir}/external/cellranger_tiny_ref
                chemistry,SC3Pv3
                create-bam,true
                include-introns,false
                skip-cell-annotation,true

                [libraries]
                fastq_id,fastqs,feature_types
                tinygex,{dir}/external/cellranger_tiny_fastq,Gene Expression
            "}),
        );
        let input = MultiConfigInput::from_contents(text).unwrap();
        assert_eq!(inline_config(&input.packed), input.text);
    }

    #[test]
    fn count_into_multi_plain_fastqs() {
        let f = Fixture::new(&[
            "tx/",
            "fastqs/sampleA_S1_L001_R1_001.fastq.gz",
            "fastqs/sampleA_S1_L001_R2_001.fastq.gz",
        ]);
        f.assert_multi::<Count>(
            "--id t1 --transcriptome {dir}/tx --fastqs {dir}/fastqs --create-bam true",
            indoc! {"
                [gene-expression]
                reference,{dir}/tx
                create-bam,true

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleA,{dir}/fastqs,Gene Expression,GEX_1,
            "},
        );
    }

    #[test]
    fn count_into_multi_libraries_csv_with_feature_ref() {
        let f = Fixture::new(&[
            "tx/",
            "feature_ref.csv",
            "gex/sampleA_S1_L001_R1_001.fastq.gz",
            "crispr/sampleC_S1_L001_R1_001.fastq.gz",
        ]);
        f.write(
            "libraries.csv",
            indoc! {"
                fastqs,sample,library_type
                {dir}/gex,sampleA,Gene Expression
                {dir}/crispr,sampleC,CRISPR Guide Capture
            "},
        );
        f.assert_multi::<Count>(
            "--id t2 --transcriptome {dir}/tx --libraries {dir}/libraries.csv \
             --feature-ref {dir}/feature_ref.csv --create-bam true --min-crispr-umi 5",
            indoc! {"
                [gene-expression]
                reference,{dir}/tx
                create-bam,true

                [feature]
                reference,{dir}/feature_ref.csv
                min-crispr-umi,5

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleA,{dir}/gex,Gene Expression,GEX_1,
                sampleC,{dir}/crispr,CRISPR Guide Capture,CGC_1,
            "},
        );
    }

    #[test]
    fn count_into_multi_libraries_csv_repeated_feature_type() {
        let f = Fixture::new(&[
            "tx/",
            "gex1/sampleA_S1_L001_R1_001.fastq.gz",
            "gex2/sampleA_S1_L001_R1_001.fastq.gz",
        ]);
        f.write(
            "libraries.csv",
            indoc! {"
                fastqs,sample,library_type
                {dir}/gex1,sampleA,Gene Expression
                {dir}/gex2,sampleA,Gene Expression
            "},
        );
        f.assert_multi::<Count>(
            "--id t4 --transcriptome {dir}/tx --libraries {dir}/libraries.csv --create-bam true",
            indoc! {"
                [gene-expression]
                reference,{dir}/tx
                create-bam,true

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleA,{dir}/gex1,Gene Expression,GEX_1,
                sampleA,{dir}/gex2,Gene Expression,GEX_1,
            "},
        );
    }

    #[test]
    fn count_into_multi_tsne_and_filter_aggregates() {
        let f = Fixture::new(&[
            "tx/",
            "feature_ref.csv",
            "gex/sampleA_S1_L001_R1_001.fastq.gz",
            "abc/sampleB_S1_L001_R1_001.fastq.gz",
        ]);
        f.write(
            "libraries.csv",
            indoc! {"
                fastqs,sample,library_type
                {dir}/gex,sampleA,Gene Expression
                {dir}/abc,sampleB,Antibody Capture
            "},
        );
        // --filter-aggregates only reaches [feature]; count never disables
        // high-occupancy GEM detection.
        f.assert_multi::<Count>(
            "--id t5 --transcriptome {dir}/tx --libraries {dir}/libraries.csv \
             --feature-ref {dir}/feature_ref.csv --create-bam true \
             --enable-tsne true --filter-aggregates false",
            indoc! {"
                [gene-expression]
                reference,{dir}/tx
                create-bam,true
                enable-tsne,true

                [feature]
                reference,{dir}/feature_ref.csv
                filter-aggregates,false

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleA,{dir}/gex,Gene Expression,GEX_1,
                sampleB,{dir}/abc,Antibody Capture,ABC_1,
            "},
        );
    }

    const VDJ_FASTQS: &[&str] = &[
        "vdj_ref/",
        "primers.txt",
        "fastqs/sampleV_S1_L001_R1_001.fastq.gz",
        "fastqs/sampleV_S1_L001_R2_001.fastq.gz",
    ];

    #[test]
    fn vdj_into_multi_auto_chain() {
        Fixture::new(VDJ_FASTQS).assert_multi::<Vdj>(
            "--id v1 --fastqs {dir}/fastqs --reference {dir}/vdj_ref",
            indoc! {"
                [vdj]
                reference,{dir}/vdj_ref

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleV,{dir}/fastqs,VDJ,VDJ_1,
            "},
        );
    }

    #[test]
    fn vdj_into_multi_remote_reference() {
        Fixture::new(VDJ_FASTQS).assert_multi::<Vdj>(
            "--id v1 --fastqs {dir}/fastqs --reference s3://bucket/vdj_ref",
            indoc! {"
                [vdj]
                reference,s3://bucket/vdj_ref

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleV,{dir}/fastqs,VDJ,VDJ_1,
            "},
        );
    }

    #[test]
    fn vdj_into_multi_tr_chain_skip_clonotyping() {
        Fixture::new(VDJ_FASTQS).assert_multi::<Vdj>(
            "--id v1 --fastqs {dir}/fastqs --reference {dir}/vdj_ref --chain TR --skip-clonotyping",
            indoc! {"
                [vdj]
                reference,{dir}/vdj_ref
                skip-clonotyping,true

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleV,{dir}/fastqs,VDJ-T,VDJT_1,
            "},
        );
    }

    #[test]
    fn vdj_into_multi_ig_chain_lanes() {
        Fixture::new(VDJ_FASTQS).assert_multi::<Vdj>(
            "--id v1 --fastqs {dir}/fastqs --reference {dir}/vdj_ref --chain IG --lanes 1",
            indoc! {"
                [vdj]
                reference,{dir}/vdj_ref

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleV,{dir}/fastqs,VDJ-B,VDJB_1,1
            "},
        );
    }

    #[test]
    fn vdj_into_multi_denovo() {
        Fixture::new(VDJ_FASTQS).assert_multi::<Vdj>(
            "--id v1 --fastqs {dir}/fastqs --denovo --chain TR \
             --inner-enrichment-primers {dir}/primers.txt",
            indoc! {"
                [vdj]
                denovo,true
                inner-enrichment-primers,{dir}/primers.txt

                [libraries]
                fastq_id,fastqs,feature_types,physical_library_id,lanes
                sampleV,{dir}/fastqs,VDJ-T,VDJT_1,
            "},
        );
    }

    #[test]
    fn vdj_into_multi_rejects() {
        let f = Fixture::new(VDJ_FASTQS);
        f.assert_rejects::<Vdj>("--id v1 --fastqs {dir}/fastqs", "--reference is required");
        f.assert_rejects::<Vdj>(
            "--id v1 --fastqs {dir}/fastqs --denovo --chain TR",
            "--inner-enrichment-primers is required",
        );
        f.assert_rejects::<Vdj>(
            "--id v1 --fastqs {dir}/fastqs --denovo --inner-enrichment-primers {dir}/primers.txt",
            "--chain TR or --chain IG is required",
        );
    }

    const COUNT_CONFIG: &str = indoc! {"
        [gene-expression]
        reference,{dir}/tx
        create-bam,true

        [libraries]
        fastq_id,fastqs,feature_types
        sampleA,{dir}/fastqs,Gene Expression
    "};

    fn count_config_fixture() -> Fixture {
        let f = Fixture::new(&["tx/", "fastqs/sampleA_S1_L001_R1_001.fastq.gz"]);
        f.write("config.csv", COUNT_CONFIG);
        f
    }

    #[test]
    fn count_config_and_csv_alias_are_identical() {
        let f = count_config_fixture();
        let (via_config, input) = f.run::<Count>("--id t1 --config {dir}/config.csv").unwrap();
        let (via_csv, _) = f.run::<Count>("--id t1 --csv {dir}/config.csv").unwrap();
        assert_eq!(input.text, f.expand(COUNT_CONFIG));
        assert_eq!(
            serde_json::to_value(&via_config).unwrap(),
            serde_json::to_value(&via_csv).unwrap()
        );
        assert_eq!(
            via_config.config.file,
            Some(Path::new(&f.root).join("config.csv"))
        );
    }

    #[test]
    fn count_config_replaces_the_required_args() {
        let f = count_config_fixture();
        // None of --transcriptome, --fastqs/--libraries or --create-bam is
        // needed alongside --config. Without it, a bare `count` is only told
        // about --config, and the rest are required once --fastqs or
        // --libraries is given.
        let config = f.expand("{dir}/config.csv");
        assert!(Count::try_parse_from(["cellranger", "--id", "t1", "--config", &config]).is_ok());
        let without_config = |args: &str| check_count(&f, args).expect_err(args).to_string();
        let bare = without_config("");
        // The usage footer names the individual arguments; only the list of
        // missing ones above it must be limited to --config.
        let missing = bare.split("Usage:").next().unwrap();
        assert!(missing.contains("--config"), "{bare}");
        for replaced in ["--transcriptome", "--fastqs", "--libraries", "--create-bam"] {
            assert!(!missing.contains(replaced), "{replaced}: {bare}");
        }
        let no_inputs = without_config("--transcriptome {dir}/tx --create-bam true");
        assert!(no_inputs.contains("--config"), "{no_inputs}");

        let no_bam = without_config("--transcriptome {dir}/tx --fastqs {dir}/fastqs");
        assert!(no_bam.contains("--create-bam"), "{no_bam}");
        let no_tx = without_config("--fastqs {dir}/fastqs --create-bam true");
        assert!(no_tx.contains("--transcriptome"), "{no_tx}");
        let libraries_only = check_count(&mixing_fixture(), "--libraries {dir}/libraries.csv")
            .unwrap_err()
            .to_string();
        assert!(libraries_only.contains("--create-bam"), "{libraries_only}");
        assert!(
            libraries_only.contains("--transcriptome"),
            "{libraries_only}"
        );
    }

    #[test]
    fn count_config_is_validated_like_multi() {
        let f = count_config_fixture();
        f.write("empty.csv", "");
        f.assert_rejects::<Count>("--id t1 --config {dir}/empty.csv", "failed to parse CSV");
        f.assert_rejects::<Count>("--id t1 --config {dir}/missing.csv", "missing.csv");
    }

    /// Parse and validate `cellranger count {args}` as the executable does.
    fn check_count(f: &Fixture, args: &str) -> Result<()> {
        let args = ["cellranger", "count", "--id", "t1"]
            .into_iter()
            .map(str::to_string)
            .chain(args.split_whitespace().map(|a| f.expand(a)));
        match CellRanger::try_parse_from(args)?.subcmd {
            SubCommand::Count(count) => count.validate(),
            _ => unreachable!("parsed a count command"),
        }
    }

    fn mixing_fixture() -> Fixture {
        let f = Fixture::new(&["tx/", "fastqs/", "libraries.csv", "features.csv"]);
        f.write("config.csv", COUNT_CONFIG);
        f
    }

    #[test]
    fn count_config_cannot_be_mixed_with_other_arguments() {
        let f = mixing_fixture();
        for mixed in [
            "--fastqs {dir}/fastqs",
            "--project p",
            "--sample s",
            "--lanes 1",
            "--libraries {dir}/libraries.csv",
            "--transcriptome {dir}/tx",
            "--feature-ref {dir}/features.csv",
            "--expect-cells 1000",
            "--force-cells 1000",
            "--create-bam true",
            "--nosecondary",
            "--r1-length 20",
            "--r2-length 20",
            "--include-introns false",
            "--chemistry SC3Pv3",
            "--no-libraries",
            "--check-library-compatibility false",
            "--disable-cell-annotation",
            "--min-crispr-umi 5",
        ] {
            for config_flag in ["--config", "--csv"] {
                let err = check_count(&f, &format!("{config_flag} {{dir}}/config.csv {mixed}"))
                    .expect_err(mixed)
                    .to_string();
                assert!(
                    err.contains("cannot be mixed")
                        && err.contains("cellranger count --id=<ID> --config=<CSV>"),
                    "{config_flag} {mixed}: {err}"
                );
            }
        }
    }

    #[test]
    fn count_config_given_twice_is_left_to_clap() {
        let f = mixing_fixture();
        let err = check_count(&f, "--config {dir}/config.csv --csv {dir}/config.csv")
            .unwrap_err()
            .to_string();
        assert!(!err.contains("cannot be mixed"), "{err}");
    }

    /// Every default-valued argument is only "given" when set explicitly, so
    /// passing its default value alongside `--config` is still a mix.
    #[test]
    fn count_config_rejects_explicitly_given_default_values() {
        let f = mixing_fixture();
        for mixed in [
            "--chemistry auto",
            "--include-introns true",
            "--min-crispr-umi 3",
            "--enable-tsne false",
            "--filter-aggregates true",
        ] {
            let err = check_count(&f, &format!("--config {{dir}}/config.csv {mixed}"))
                .expect_err(mixed)
                .to_string();
            assert!(err.contains("cannot be mixed"), "{mixed}: {err}");
        }
    }

    /// A clap default on a `LegacyArgs` argument would make `--config` alone look mixed.
    #[test]
    fn count_config_alone_leaves_legacy_args_at_default() {
        let f = mixing_fixture();
        let config = f.expand("{dir}/config.csv");
        let count =
            Count::try_parse_from(["cellranger", "--id", "t1", "--config", &config]).unwrap();
        assert_eq!(count.legacy, LegacyArgs::default());
    }

    #[test]
    fn count_config_allows_naming_and_run_options() {
        let f = mixing_fixture();
        check_count(
            &f,
            "--config {dir}/config.csv --description d --dry --jobmode=local --localcores 2 \
             --localmem 4 --nopreflight --output-dir out",
        )
        .unwrap();
    }

    #[test]
    fn count_without_config_is_unrestricted() {
        let f = mixing_fixture();
        check_count(
            &f,
            "--fastqs {dir}/fastqs --transcriptome {dir}/tx --create-bam true \
             --chemistry SC3Pv3 --expect-cells 1000",
        )
        .unwrap();
    }

    #[test]
    fn count_help_lists_config_with_csv_alias() {
        let help = Count::command().render_long_help().to_string();
        assert!(help.contains("--config <CSV>"), "{help}");
        assert!(help.contains("[alias: --csv]"), "{help}");
    }
}
