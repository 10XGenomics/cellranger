//! Martian stage PARSE_MULTI_CONFIG

use super::setup_reference_info::get_reference_info;
use crate::preflight::hostname;
use crate::{MultiParams, index_schemes_to_custom_chemistry_defs};
use anyhow::{Result, anyhow, bail, ensure};
use base64::Engine;
use base64::prelude::BASE64_STANDARD;
use cr_types::{
    AutoChemistryName, AutoOrRefinedChemistry, CellAnnotationModel, ChemistryDef, ChemistryDefs,
    ChemistryName, ChemistrySpecs, DEFAULT_MIN_CRISPR_READS_PER_UMI, FeatureConfig,
    FeatureReferencePath, FileOrBytes, GeneticDemuxParams, GenomeName, LibraryType,
    ProbeSetReferenceMetadata, ReferenceGenomes, ReferenceInfo, SampleDef, TargetSetPath,
    TargetingMethod, VdjChainType, localize_dir, localize_file, merge_probe_set_csvs,
};
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use metric::TxHashMap;
use multi::{
    CellCallingMode, GeneExpressionParams, MultiConfigCsvFile, SampleAssignmentCsv, SamplesCsv,
    StaticPipelineConfig, build_feature_reference_with_cmos, create_feature_config,
};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use transcriptome::Transcriptome;
use universal_io::UniversalPath;

/// Default VDJ `min-contig-length` for Universal assays.
const DEFAULT_MIN_CONTIG_LENGTH_UNIVERSAL: usize = 300;

/// Default VDJ `min-contig-length` for Flex (RTL) assays.
const DEFAULT_MIN_CONTIG_LENGTH_FLEX: usize = 150;

/// Default VDJ `min-junction-umis` for Universal assays.
const DEFAULT_MIN_JUNCTION_UMIS_UNIVERSAL: usize = 2;

/// Default VDJ `min-junction-umis` for Flex (RTL) assays.
const DEFAULT_MIN_JUNCTION_UMIS_FLEX: usize = 1;

/// Default VDJ `min-assembled-umis` for Universal assays.
const DEFAULT_MIN_ASSEMBLED_UMIS_UNIVERSAL: usize = 3;

/// Default VDJ `min-assembled-umis` for Flex (RTL) assays.
const DEFAULT_MIN_ASSEMBLED_UMIS_FLEX: usize = 1;

/// Return the VDJ `min-contig-length`: the configured value if set, otherwise
/// the default for the assay (Flex or Universal).
fn resolve_min_contig_length(configured: Option<usize>, is_rtl: bool) -> usize {
    configured.unwrap_or(if is_rtl {
        DEFAULT_MIN_CONTIG_LENGTH_FLEX
    } else {
        DEFAULT_MIN_CONTIG_LENGTH_UNIVERSAL
    })
}

/// Return the VDJ min-junction-umis threshold for this assay.
///
/// Uses the configured value when set. Otherwise Universal is 2 and Flex (RTL) is 1.
fn resolve_min_junction_umis(configured: Option<usize>, is_rtl: bool) -> usize {
    configured.unwrap_or(if is_rtl {
        DEFAULT_MIN_JUNCTION_UMIS_FLEX
    } else {
        DEFAULT_MIN_JUNCTION_UMIS_UNIVERSAL
    })
}

/// Return the VDJ min-assembled-umis threshold for this assay.
///
/// Uses the configured value when set. Otherwise Universal is 3 and Flex (RTL) is 1.
fn resolve_min_assembled_umis(configured: Option<usize>, is_rtl: bool) -> usize {
    configured.unwrap_or(if is_rtl {
        DEFAULT_MIN_ASSEMBLED_UMIS_FLEX
    } else {
        DEFAULT_MIN_ASSEMBLED_UMIS_UNIVERSAL
    })
}

/// Return whether to skip VDJ clonotyping: the configured `skip-clonotyping`
/// value if set, otherwise true for Flex (RTL) and false for Universal.
fn resolve_skip_clonotyping(configured: Option<bool>, is_rtl: bool) -> bool {
    configured.unwrap_or(is_rtl)
}

#[derive(Clone, Deserialize, MartianStruct)]
pub struct ParseMultiConfigStageInputs {
    pub sample_id: String,
    pub sample_desc: String,
    pub config: FileOrBytes,
    pub params: Option<MultiParams>,
    pub is_pd: bool,
    /// Disable flags precomputed from the same config by the invocation's
    /// producer; must match the config.
    pub static_config: StaticPipelineConfig,
}

/// The `per_gem_well` parameter is applied at the library-level (CMO-multiplexing, standard GEX).
/// The `per_sample` field is only valid in case of RTL multiplexed inputs.
/// The fields `per_gem_well` and `per_sample` are mutually exclusive.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct CellCallingParam {
    pub per_gem_well: Option<f64>,
    pub per_sample: Option<TxHashMap<String, Option<f64>>>,
}

impl CellCallingParam {
    // Return total values for parameters that can be input either at the per_gem_well or per_sample level
    pub fn sum(&self) -> Option<f64> {
        match (self.per_gem_well, self.per_sample.as_ref()) {
            (Some(x), Some(xs)) => {
                assert!(xs.values().all(Option::is_none));
                Some(x)
            }
            (Some(x), None) => Some(x),
            (None, Some(xs)) => xs.values().try_fold(0.0, |acc, x| match (acc, x) {
                (acc, Some(x)) => Some(acc + x),
                _ => None,
            }),
            (None, None) => None,
        }
    }
}

/// Carries options to customize the cell calling mode.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
#[expect(missing_docs)]
pub struct CellCalling {
    pub recovered_cells: CellCallingParam,
    pub force_cells: CellCallingParam,
    pub emptydrops_minimum_umis: CellCallingParam,
    pub global_minimum_umis: CellCallingParam,
    pub max_mito_percent: CellCallingParam,
    pub cell_barcodes: Option<JsonFile<()>>,
    pub override_mode: Option<CellCallingMode>,
    pub override_library_types: Option<Vec<String>>,
    pub disable_ab_aggregate_detection: bool,
    pub disable_high_occupancy_gem_detection: bool,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct CommonInputs {
    pub sample_id: String,
    pub sample_desc: String,
    pub multi_config_sha: String,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
#[expect(missing_docs)]
pub struct BarcodeAssignments {
    pub sample_barcodes: Option<JsonFile<()>>,
    pub non_singlet_barcodes: Option<JsonFile<()>>,
    pub cells_per_tag: Option<JsonFile<()>>,
}

/// CountInputs struct
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
#[expect(missing_docs)]
pub struct CountInputs {
    pub sample_def: Vec<SampleDef>,
    pub target_set: Option<TargetSetPath>,
    pub target_set_name: Option<String>,
    pub reference_info: Option<ReferenceInfo>,
    pub chemistry_specs: ChemistrySpecs,
    pub custom_chemistry_defs: ChemistryDefs,
    pub gene_index: Option<JsonFile<()>>,
    #[mro_type = "map[]"]
    pub primers: Vec<Value>,
    pub subsample_rate: Option<f64>,
    pub initial_reads: Option<usize>,
    pub primer_initial_reads: Option<usize>,
    pub special_genomic_regions: Option<Vec<String>>,
    pub r1_length: Option<usize>,
    pub r2_length: Option<usize>,
    pub trim_polya_min_score: Option<i64>,
    pub trim_tso_min_score: Option<i64>,
    /// This analysis is not multiplexed.
    /// Multiplexed with one sample is considered multiplexed.
    pub is_not_multiplexed: bool,
    pub no_secondary_analysis: bool,
    pub align_first: Option<bool>,
    pub filter_probes: Option<bool>,
    pub feature_reference: Option<FeatureReferencePath>,
    pub include_exons: bool,
    pub include_introns: bool,
    pub targeting_method: Option<TargetingMethod>,
    pub genetic_demux_params: Option<GeneticDemuxParams>,
    pub throughput: Option<String>,
    pub check_library_compatibility: bool,
    pub no_bam: bool,
    pub force_sample_barcodes: BarcodeAssignments,
    pub tenx_cmos: Option<bool>,
    pub min_assignment_confidence: Option<f64>,
    pub min_crispr_umi_threshold: Option<usize>,
    pub min_crispr_reads_per_umi: usize,
    pub annotations: Option<Vec<CsvFile<()>>>,
    pub cell_annotation_model: Option<String>,
    pub skip_cell_annotation: bool,
    pub tenx_cloud_token_path: Option<UniversalPath>,
    pub enable_tsne: bool,
    pub star_parameters: Option<String>,
    pub umi_min_read_length: Option<usize>,
}

impl CountInputs {
    /// Return the list of genomes
    pub fn get_genomes(&self) -> Option<&[GenomeName]> {
        if let Some(reference_info) = self.reference_info.as_ref() {
            Some(&reference_info.genomes)
        } else {
            None
        }
    }

    /// Return transcriptome reference_path
    pub fn get_reference_path(&self) -> Option<&Path> {
        self.reference_info
            .as_ref()
            .and_then(|x| x.get_reference_path())
    }
}

/// General VdjInputs which are not chain specific
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct VdjGenInputs {
    pub reference_path: Option<PathBuf>,
    pub vdj_reference_path: Option<PathBuf>,
    pub min_contig_length: usize,
    /// Junction UMIs required to keep a barcode with one good contig.
    pub min_junction_umis: usize,
    /// Surviving nonsolo UMIs required to call a cell.
    pub min_assembled_umis: usize,
    pub filter_flags: VdjFilterFlags,
    pub skip_clonotyping: bool,
    pub allow_partial_v: bool,
    /// Restrict VDJ cell calls to Gene Expression cell calls.
    pub restrict_to_gex_cells: bool,
    pub umi_min_read_length: Option<usize>,
}

#[derive(Default, Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct VdjFilterFlags {
    pub multiplet_filter: Option<bool>,
    pub shared_contig_filter: Option<bool>,
    pub umi_baseline_filter: Option<bool>,
}

/// VDJInputs struct
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct VdjInputs {
    pub sample_def: Vec<SampleDef>,
    pub chemistry_spec: AutoOrRefinedChemistry,
    pub custom_chemistry_def: Option<ChemistryDef>,
    #[mro_type = "map[]"]
    pub primers: Vec<Value>,
    pub subsample_rate: Option<f64>,
    pub initial_reads: Option<usize>,
    pub primer_initial_reads: Option<usize>,
    pub special_genomic_regions: Option<Vec<String>>,
    pub denovo: bool,
    pub r1_length: Option<usize>,
    pub r2_length: Option<usize>,
    pub inner_enrichment_primers: Option<PathBuf>,
    pub chain_type: Option<String>,
    pub physical_library_id: Option<String>,
    pub max_reads_per_barcode: Option<usize>,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct BasicPipelineConfig {
    pub disable_count: bool,
    pub disable_vdj: bool,
    /// boolean to disable stages that are only needed in the multi pipeline
    pub disable_multi: bool,
    /// boolean to disable stages that are only needed when count libraries are
    /// present in the multi pipeline
    pub disable_multi_count: bool,
    /// boolean to disable stages that are only needed when probes are present
    pub disable_rtl: bool,
    /// boolean to disable annotate stages
    pub disable_annotate: bool,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
#[cfg_attr(test, derive(Debug))]
pub struct ParseMultiConfigStageOutputs {
    pub common_input: CommonInputs,
    pub count_input: Option<CountInputs>,
    pub count_cell_calling_config: Option<CellCalling>,
    pub vdj_inputs: Vec<VdjInputs>, // or just JSON w/ outer array?
    pub vdj_gen_inputs: Option<VdjGenInputs>,
    pub basic_config: BasicPipelineConfig,
    pub config_file: MultiConfigCsvFile,
    pub feature_config: Option<FeatureConfig>,
    #[mro_retain]
    pub feature_ref: Option<FeatureReferencePath>,
    #[mro_retain]
    pub target_set: Option<TargetSetPath>,
    #[mro_retain]
    pub cell_barcodes: Option<JsonFile<()>>,
    #[mro_retain]
    pub sample_barcodes: Option<JsonFile<()>>,
    #[mro_retain]
    pub non_singlet_barcodes: Option<JsonFile<()>>,
    #[mro_retain]
    pub cells_per_tag: Option<JsonFile<()>>,
    #[mro_retain]
    pub barcode_sample_assignments: Option<CsvFile<()>>,
}

/// Martian stage PARSE_MULTI_CONFIG
pub struct ParseMultiConfig;

/// Ensure the transcriptome reference is available on local disk.
///
/// A local reference is passed through as-is. A remote one is downloaded into
/// this stage's outputs and its checksums are verified.
fn localize_reference(reference: &UniversalPath, rover: &MartianRover) -> Result<PathBuf> {
    let local = localize_dir(reference, rover, "reference")?;
    if reference.is_remote() {
        ReferenceInfo::from_reference_path(&local)?.validate()?;
    }
    Ok(local)
}

#[make_mro(mem_gb = 5, volatile = strict)]
impl MartianMain for ParseMultiConfig {
    type StageInputs = ParseMultiConfigStageInputs;
    type StageOutputs = ParseMultiConfigStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        // make a new chunk per sample_def to do chemistry detection
        let config_bytes = match args.config {
            FileOrBytes {
                file: None,
                bytes: Some(ref bytes),
            } => BASE64_STANDARD.decode(bytes)?,
            FileOrBytes {
                bytes: None,
                file: Some(ref file),
            } => {
                let mut bytes = vec![];
                let mut handle = File::open(file)?;
                let _ = handle.read_to_end(&mut bytes)?;
                bytes
            }
            _ => {
                bail!("exactly one of config file or config bytes must be provided");
            }
        };
        if !cfg!(test) {
            std::io::stdout().write_all(&config_bytes[..])?;
        }
        let config_file = {
            let file: MultiConfigCsvFile = rover.make_path("config");
            let mut writer = file.buf_writer()?;
            writer.write_all(&config_bytes[..])?;
            writer.flush()?;
            file
        };
        let cfg = config_file.read()?;
        let static_config = cfg.static_pipeline_config();
        ensure!(
            args.static_config == static_config,
            "The static_config supplied to the pipeline ({:?}) does not match the one \
             computed from the config CSV ({static_config:?}). The pipeline invocation \
             must be generated from the same config CSV.",
            args.static_config,
        );
        // The config keeps the reference the user asked for; everything
        // downstream reads this local directory via `ReferenceInfo`.
        let reference_path = cfg
            .gene_expression
            .as_ref()
            .and_then(GeneExpressionParams::user_provided_reference_path)
            .map(|reference| localize_reference(reference, &rover))
            .transpose()?;

        let MultiParams {
            initial_reads,
            subsample_rate,
            primers,
            index_schemes,
            barcode_whitelist,
            special_genomic_regions,
            genetic_demux_params,
        } = args.params.unwrap_or_default();

        let (
            count_input,
            count_cell_calling_config,
            feature_ref,
            cell_barcodes,
            sample_barcodes,
            non_singlet_barcodes,
            cells_per_tag,
            barcode_sample_assignments,
        ) = {
            // TODO: need to march over distinct GemWells --
            //   so I need to provide an API for that over on MultiConfigCsv,
            //   which is good, because I probably want it for validating [gem-wells]
            //   misc thought, do deep validation of libraries and gem-wells settings,
            //   e.g. vdj_force_cells vs (gex_)force_cells
            let mut sample_def =
                cfg.libraries
                    .libs
                    .iter()
                    .try_fold(Vec::new(), |mut acc, x| -> Result<_> {
                        if x.is_gex() || x.feature_type.is_fb() {
                            acc.push(x.to_sample_def());
                        }
                        Ok(acc)
                    })?;
            if sample_def.is_empty() {
                (None, None, None, None, None, None, None, None)
            } else {
                let gex = cfg.gene_expression.as_ref().ok_or_else(
                    #[cold]
                    || {
                        anyhow!(
                            "[gene-expression] section with a path to the transcriptome reference \
                             is a required input (even if only antibody-data is present)."
                        )
                    },
                )?;
                let feature = cfg.feature.as_ref();
                for sample in &mut sample_def {
                    if let Some(LibraryType::Gex) = sample.library_type {
                        sample.r1_length = gex.r1_length;
                        sample.r2_length = gex.r2_length;
                    } else {
                        sample.r1_length = feature.and_then(|f| f.r1_length);
                        sample.r2_length = feature.and_then(|f| f.r2_length);
                    }
                }

                let gene_index = if let Some(reference_path) = &reference_path {
                    let gene_index: JsonFile<()> = rover.make_path("gene_index");
                    transcriptome::write_gene_index(reference_path, &gene_index)?;
                    Some(gene_index)
                } else {
                    None
                };

                let (
                    cell_barcodes,
                    sample_barcodes,
                    non_singlet_barcodes,
                    cells_per_tag,
                    barcode_sample_assignments,
                ) = if let Some(bsa) = gex.barcode_sample_assignment.as_ref() {
                    let sample_assignments = SampleAssignmentCsv::from_file(bsa, &cfg)?;
                    let cell_barcodes: JsonFile<()> = rover.make_path("cell_barcodes");
                    let sample_barcodes: JsonFile<()> = rover.make_path("sample_barcodes");
                    let non_singlet_barcodes: JsonFile<()> =
                        rover.make_path("non_singlet_barcodes");
                    let cells_per_tag: JsonFile<()> = rover.make_path("cells_per_tag");
                    let barcode_sample_assignment_csv: CsvFile<()> =
                        rover.make_path("barcode_sample_assignment");

                    bsa.fetch_to_local(&barcode_sample_assignment_csv)?;
                    sample_assignments.to_cell_barcodes_json(&cell_barcodes)?;
                    sample_assignments.to_sample_barcodes_json(&sample_barcodes)?;
                    sample_assignments.to_non_singlet_barcodes_json(&non_singlet_barcodes)?;
                    let cells_per_tag =
                        if sample_assignments.to_cells_per_tag_json(&cells_per_tag)? {
                            Some(cells_per_tag)
                        } else {
                            None
                        };
                    (
                        Some(cell_barcodes),
                        Some(sample_barcodes),
                        Some(non_singlet_barcodes),
                        cells_per_tag,
                        Some(barcode_sample_assignment_csv),
                    )
                } else {
                    (None, None, None, None, None)
                };

                let cell_calling_config = CellCalling {
                    force_cells: CellCallingParam {
                        per_gem_well: gex.force_cells.map(|x| x as f64),
                        per_sample: cfg.samples.as_ref().map(SamplesCsv::get_force_cells),
                    },
                    recovered_cells: CellCallingParam {
                        per_gem_well: gex.expect_cells.map(|x| x as f64),
                        per_sample: cfg.samples.as_ref().map(SamplesCsv::get_expect_cells),
                    },
                    emptydrops_minimum_umis: CellCallingParam {
                        per_gem_well: gex.emptydrops_minimum_umis.map(|x| x as f64),
                        per_sample: cfg
                            .samples
                            .as_ref()
                            .map(SamplesCsv::get_emptydrops_minimum_umis),
                    },
                    global_minimum_umis: CellCallingParam {
                        per_gem_well: gex.global_minimum_umis.map(|x| x as f64),
                        per_sample: cfg
                            .samples
                            .as_ref()
                            .map(SamplesCsv::get_global_minimum_umis),
                    },
                    max_mito_percent: CellCallingParam {
                        per_gem_well: gex.max_mito_percent,
                        per_sample: cfg.samples.as_ref().map(SamplesCsv::get_max_mito_percent),
                    },
                    cell_barcodes: cell_barcodes.clone(),
                    override_mode: gex.cell_calling_mode,
                    override_library_types: None,
                    disable_ab_aggregate_detection: feature
                        .is_some_and(|feat| !feat.filter_aggregates),
                    disable_high_occupancy_gem_detection: !gex.filter_high_occupancy_gems,
                };

                let (feature_reference_file, tenx_cmos) =
                    match build_feature_reference_with_cmos(&cfg, args.is_pd, &hostname())? {
                        (Some(_source), None) => {
                            let source = cfg
                                .feature
                                .as_ref()
                                .unwrap()
                                .reference_path
                                .as_ref()
                                .unwrap();
                            let dest: PathBuf = rover.make_path("feature_ref.csv");
                            std::io::copy(
                                &mut source.open_maybe_compressed()?,
                                &mut BufWriter::new(File::create(&dest)?),
                            )?;
                            (Some(FeatureReferencePath::from(dest)), None)
                        }
                        (Some(source), Some(tenx_cmos)) => {
                            let dest: PathBuf = rover.make_path("feature_ref.csv");
                            source.to_csv(&mut BufWriter::new(File::create(&dest)?))?;
                            (Some(FeatureReferencePath::from(dest)), Some(tenx_cmos))
                        }
                        (None, None) => (None, None),
                        (None, Some(_)) => unreachable!(),
                    };

                let custom_chemistry_defs = index_schemes_to_custom_chemistry_defs(
                    &index_schemes,
                    barcode_whitelist.as_deref(),
                )?;

                let chemistry_specs = cfg.chemistry_specs()?;
                let has_gex_library = chemistry_specs
                    .iter()
                    .any(|(lib_type, _)| lib_type.is_gex());

                let (target_set, target_set_name) =
                    if has_gex_library && let Some(gex) = &cfg.gene_expression {
                        match gex.probe_set() {
                            [] => None,
                            [probe_set] => {
                                let name = ProbeSetReferenceMetadata::load_from(probe_set)?
                                    .panel_name()
                                    .to_string();
                                let is_local_csv = probe_set
                                    .local_path()
                                    .is_some_and(|p| p.extension().is_some_and(|e| e == "csv"));
                                if is_local_csv {
                                    Some((probe_set.clone(), name))
                                } else {
                                    // Localize and decompress a remote or compressed probe set,
                                    // so downstream stages always read a local, plain CSV.
                                    let target_set: PathBuf = rover.make_path("probe_set.csv");
                                    std::io::copy(
                                        &mut probe_set.open_maybe_compressed()?,
                                        &mut BufWriter::new(File::create(&target_set)?),
                                    )?;
                                    Some((TargetSetPath::from(target_set), name))
                                }
                            }
                            probe_sets => {
                                let target_set: PathBuf = rover.make_path("probe_set.csv");
                                let reference = reference_path
                                    .as_deref()
                                    .map(|path| -> Result<_> {
                                        Ok((
                                            Transcriptome::from_reference_path(path)?,
                                            ReferenceGenomes::from_reference_path(&path.into())?,
                                        ))
                                    })
                                    .transpose()?;
                                let name = merge_probe_set_csvs(
                                    probe_sets,
                                    BufWriter::new(File::create(&target_set)?),
                                    reference.as_ref().map(|(t, g)| (t, g)),
                                )?;
                                Some((TargetSetPath::from(target_set), name))
                            }
                        }
                    } else {
                        None
                    }
                    .unzip();
                let reference_info =
                    get_reference_info(reference_path.as_deref(), target_set.as_ref())?;

                let count_input = Some(CountInputs {
                    reference_info: Some(reference_info),
                    // Filter the VDJ libraries out of this collection since VDJ
                    // chemistry is handled separately.
                    chemistry_specs: chemistry_specs
                        .into_iter()
                        .filter(|(lib_type, _)| !lib_type.is_vdj())
                        .collect(),
                    target_set,
                    target_set_name,
                    sample_def,
                    custom_chemistry_defs,
                    gene_index,
                    primers: primers.clone(),
                    subsample_rate,
                    initial_reads,
                    primer_initial_reads: Some(1000000),
                    special_genomic_regions: special_genomic_regions.clone(),
                    r1_length: None,
                    r2_length: None,
                    trim_polya_min_score: None,
                    trim_tso_min_score: None,
                    is_not_multiplexed: cfg.samples.is_none(),
                    no_secondary_analysis: gex.no_secondary_analysis,
                    align_first: gex.align_first,
                    filter_probes: gex.filter_probes,
                    feature_reference: feature_reference_file.clone(),
                    include_exons: true,
                    include_introns: gex.include_introns,
                    targeting_method: gex.targeting_method(),
                    genetic_demux_params,
                    throughput: None,
                    check_library_compatibility: gex.check_library_compatibility,
                    no_bam: !gex.create_bam,
                    force_sample_barcodes: BarcodeAssignments {
                        sample_barcodes: sample_barcodes.clone(),
                        non_singlet_barcodes: non_singlet_barcodes.clone(),
                        cells_per_tag: cells_per_tag.clone(),
                    },
                    tenx_cmos,
                    min_assignment_confidence: gex.min_assignment_confidence,
                    min_crispr_umi_threshold: cfg.feature.as_ref().map(|x| x.min_crispr_umi),
                    min_crispr_reads_per_umi: cfg
                        .feature
                        .as_ref()
                        .map_or(DEFAULT_MIN_CRISPR_READS_PER_UMI, |x| {
                            x.min_crispr_reads_per_umi
                        }),
                    annotations: None,
                    skip_cell_annotation: gex.skip_cell_annotation,
                    cell_annotation_model: if gex.cell_annotation_model.is_none()
                        && !gex.skip_cell_annotation
                        && gex.tenx_cloud_token_path.is_none()
                    {
                        None
                    } else {
                        gex.cell_annotation_model
                            .as_ref()
                            .and_then(CellAnnotationModel::to_pipeline_inputs)
                    },
                    // this will return a default token path if not supplied
                    tenx_cloud_token_path: gex.get_tenx_cloud_token_path(),
                    enable_tsne: gex.enable_tsne,
                    star_parameters: gex.star_parameters.clone(),
                    umi_min_read_length: gex.umi_min_read_length,
                });

                (
                    count_input,
                    Some(cell_calling_config),
                    feature_reference_file,
                    cell_barcodes,
                    sample_barcodes,
                    non_singlet_barcodes,
                    cells_per_tag,
                    barcode_sample_assignments,
                )
            }
        };
        let (vdj_inputs, vdj_gen_inputs) = {
            let mut per_lib_vdj_sample_def = BTreeMap::new();
            for lib in &cfg.libraries.libs {
                // TODO: Pass only a single VdjInput with all sample_defs and
                // vector-types for other per-chain configurables
                if lib.is_vdj() {
                    per_lib_vdj_sample_def
                        .entry((lib.physical_library_id.as_str(), lib.feature_type))
                        .or_insert_with(Vec::new)
                        .push(lib.to_sample_def());
                }
            }
            if per_lib_vdj_sample_def.len() > 3 {
                // TODO: This needs to be relaxed with multi gem well
                bail!(
                    "Found {} VDJ libraries, but we expect at most 3 libraries",
                    per_lib_vdj_sample_def.len()
                );
            }
            // TODO: we need to partition sample_def by gem-well and vdj_b or vdj_t,
            // but only know the first now...
            if per_lib_vdj_sample_def.is_empty() {
                (vec![], None)
            } else {
                let vdj = cfg.vdj.as_ref().ok_or_else(
                    #[cold]
                    || anyhow!("missing [vdj] table for VDJ libraries"),
                )?;
                // Downstream stages read the primers by local path, so localize remote ones.
                let inner_enrichment_primers = vdj
                    .inner_enrichment_primers
                    .as_ref()
                    .map(|primers| localize_file(primers, &rover, "inner_enrichment_primers.txt"))
                    .transpose()?;
                // VDJ stages read the reference by local path, so localize a remote one.
                let vdj_reference_path = vdj
                    .reference_path
                    .as_ref()
                    .map(|reference| localize_dir(reference, &rover, "vdj_reference"))
                    .transpose()?;
                let mut vdj_inputs = Vec::new();
                for ((physical_library_id, feature_type), sample_def) in per_lib_vdj_sample_def {
                    let chain_type = if let Some(ct) = feature_type.vdj_chain_type() {
                        match ct {
                            VdjChainType::VdjT => Some("TR"),
                            VdjChainType::VdjTGD => {
                                // In gamma/delta mode we need inner-enrichment-primers to be present in multi config
                                ensure!(
                                    vdj.inner_enrichment_primers.is_some(),
                                    "VDJ-T-GD library requires inner enrichment primers to be \
                                     specified in the config file."
                                );
                                Some("TR_GD")
                            }
                            VdjChainType::VdjB => Some("IG"),
                            VdjChainType::Auto => None,
                        }
                    } else {
                        None
                    }
                    .map(ToString::to_string);

                    let (chemistry_spec, custom_chemistry_def) =
                        if let Some(index_scheme) = index_schemes.get(&feature_type) {
                            let custom_def = index_scheme.clone().into_chemistry_def(
                                barcode_whitelist.as_ref().ok_or_else(|| {
                                    anyhow!("Barcode Set is required for custom chemistry")
                                })?,
                            )?;
                            (
                                AutoOrRefinedChemistry::Refined(ChemistryName::Custom),
                                Some(custom_def),
                            )
                        } else {
                            (AutoOrRefinedChemistry::Auto(AutoChemistryName::Vdj), None)
                        };

                    vdj_inputs.push(VdjInputs {
                        chemistry_spec,
                        sample_def,
                        custom_chemistry_def,
                        primers: primers.clone(),
                        subsample_rate,
                        initial_reads,
                        primer_initial_reads: Some(1000000),
                        special_genomic_regions: special_genomic_regions.clone(),
                        denovo: vdj.denovo.unwrap_or_default(),
                        r1_length: vdj.r1_length,
                        r2_length: vdj.r2_length,
                        inner_enrichment_primers: inner_enrichment_primers.clone(),
                        chain_type,
                        physical_library_id: Some(physical_library_id.to_string()),
                        max_reads_per_barcode: vdj.max_reads_per_barcode,
                    });
                }
                let vdj_gen_inputs = VdjGenInputs {
                    reference_path: reference_path.clone(),
                    vdj_reference_path,
                    min_contig_length: resolve_min_contig_length(
                        vdj.min_contig_length,
                        cfg.is_rtl(),
                    ),
                    min_junction_umis: resolve_min_junction_umis(
                        vdj.min_junction_umis,
                        cfg.is_rtl(),
                    ),
                    min_assembled_umis: resolve_min_assembled_umis(
                        vdj.min_assembled_umis,
                        cfg.is_rtl(),
                    ),
                    filter_flags: VdjFilterFlags {
                        multiplet_filter: vdj.multiplet_filter,
                        shared_contig_filter: vdj.shared_contig_filter,
                        umi_baseline_filter: vdj.umi_baseline_filter,
                    },
                    skip_clonotyping: resolve_skip_clonotyping(vdj.skip_clonotyping, cfg.is_rtl()),
                    // Flex VDJ contigs begin at the V primer, so they usually lack the V start.
                    allow_partial_v: cfg.is_rtl(),
                    restrict_to_gex_cells: cfg.is_rtl(),
                    umi_min_read_length: cfg
                        .gene_expression
                        .as_ref()
                        .and_then(|gex| gex.umi_min_read_length),
                };
                (vdj_inputs, Some(vdj_gen_inputs))
            }
        };
        let basic_config = BasicPipelineConfig {
            disable_count: count_input.is_none(),
            disable_vdj: vdj_inputs.is_empty(),
            disable_multi: false,
            disable_multi_count: count_input.is_none(),
            disable_rtl: count_input.as_ref().is_none_or(|c| c.target_set.is_none()),
            disable_annotate: count_input.as_ref().is_none_or(|c| c.skip_cell_annotation),
        };
        // The pipeline prunes with `static_config` where it could gate on `basic_config`,
        // so the two must agree.
        ensure!(
            basic_config.disable_count == static_config.disable_count
                && basic_config.disable_multi_count == static_config.disable_count
                && basic_config.disable_vdj == static_config.disable_vdj
                && basic_config.disable_rtl == static_config.disable_rtl,
            "The pipeline config (disable_count={}, disable_vdj={}, disable_rtl={}) does not \
             match the static config (disable_count={}, disable_vdj={}, disable_rtl={}) \
             computed from the config CSV.",
            basic_config.disable_count,
            basic_config.disable_vdj,
            basic_config.disable_rtl,
            static_config.disable_count,
            static_config.disable_vdj,
            static_config.disable_rtl,
        );

        ensure!(
            basic_config.disable_annotate == static_config.disable_cell_annotation,
            "basic_config.disable_annotate ({}) does not match static_config.disable_cell_annotation ({}).",
            basic_config.disable_annotate,
            static_config.disable_cell_annotation,
        );

        let common_input = CommonInputs {
            sample_id: args.sample_id,
            sample_desc: args.sample_desc,
            multi_config_sha: format!(
                "{:02x}",
                Sha256::digest(&std::fs::read(&config_file)?)
                    .iter()
                    .format("")
            ),
        };

        let feature_config = create_feature_config(
            cfg.antigen_specificity.as_ref(),
            cfg.functional_map.as_ref(),
            cfg.libraries.beam_mode(),
            cfg.samples.as_ref(),
        );

        // Create feature reference object to make sure features are contiguous
        // And validate feature ref if beam mode can be deciphered (VDJ chain type provided)
        if let Some(ref feature_ref) = feature_ref {
            let feature_reference = feature_ref.read(feature_config.as_ref())?;
            if let Some(beam_mode) = feature_config.as_ref().and_then(|c| c.beam_mode) {
                feature_reference.validate_beam_feature_ref(beam_mode)?;
            }
        }

        Ok(ParseMultiConfigStageOutputs {
            common_input,
            target_set: count_input.as_ref().and_then(|c| c.target_set.clone()),
            count_input,
            count_cell_calling_config,
            vdj_inputs,
            vdj_gen_inputs,
            basic_config,
            config_file,
            feature_config,
            feature_ref,
            cell_barcodes,
            sample_barcodes,
            non_singlet_barcodes,
            cells_per_tag,
            barcode_sample_assignments,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use insta::{assert_snapshot, assert_yaml_snapshot};
    use multi::{MultiConfigCsv, ProbeBarcodeIterationMode};
    use std::collections::HashMap;
    use std::path::Path;

    /// Return the static config of the multi config CSV at `path`, or the default
    /// if it does not parse (the stage fails before using it).
    fn static_config_of_file(path: &Path) -> StaticPipelineConfig {
        MultiConfigCsvFile::from(path)
            .read()
            .map(|cfg| cfg.static_pipeline_config())
            .unwrap_or_default()
    }

    fn test_run_stage_is_pd(
        csv_file: impl AsRef<Path>,
        sample_id: &str,
        is_pd: bool,
    ) -> Result<ParseMultiConfigStageOutputs> {
        ParseMultiConfig.test_run_tmpdir(ParseMultiConfigStageInputs {
            sample_id: sample_id.into(),
            sample_desc: String::new(),
            config: FileOrBytes {
                bytes: None,
                file: Some(csv_file.as_ref().into()),
            },
            params: None,
            is_pd,
            static_config: static_config_of_file(csv_file.as_ref()),
        })
    }

    fn test_run_stage(
        csv_file: impl AsRef<Path>,
        sample_id: &str,
    ) -> Result<ParseMultiConfigStageOutputs> {
        test_run_stage_is_pd(csv_file, sample_id, false)
    }

    #[test]
    fn test_static_config_mismatch() {
        let csv_file = Path::new("test/multi/vdj_micro.csv");
        let correct = static_config_of_file(csv_file);
        let wrong = StaticPipelineConfig {
            disable_vdj: !correct.disable_vdj,
            ..correct
        };
        let err = ParseMultiConfig
            .test_run_tmpdir(ParseMultiConfigStageInputs {
                sample_id: "test".into(),
                sample_desc: String::new(),
                config: FileOrBytes {
                    bytes: None,
                    file: Some(csv_file.into()),
                },
                params: None,
                is_pd: false,
                static_config: wrong,
            })
            .err()
            .unwrap();
        assert!(err.to_string().contains("does not match"), "{err:#}");
    }

    fn insta_settings(test_csv: &str) -> insta::Settings {
        use insta::dynamic_redaction;
        let replace_if_not_none = |value, key| {
            if matches!(value, insta::internals::Content::None) {
                value
            } else {
                format!("[{key}:redacted]").into()
            }
        };
        let mut settings = insta::Settings::clone_current();
        settings.add_redaction(".config_file", test_csv);
        settings.add_redaction(
            ".count_input.gene_index",
            dynamic_redaction(move |value, _| replace_if_not_none(value, "gene_index")),
        );
        settings.add_redaction(
            ".count_input.feature_reference",
            dynamic_redaction(move |value, _| replace_if_not_none(value, "feature_reference")),
        );
        settings.add_redaction(
            ".feature_ref",
            dynamic_redaction(move |value, _| replace_if_not_none(value, "feature_ref")),
        );
        settings.add_redaction(".multi_graph", "[multi_graph:redacted]");
        settings.set_sort_maps(true);
        settings
    }

    fn yaml_snapshot(sample_id: &str) {
        let test_csv = &format!("test/multi/{sample_id}.csv");
        insta_settings(test_csv).bind(|| {
            let outs = test_run_stage(test_csv, sample_id).unwrap();
            assert_yaml_snapshot!(sample_id, &outs);
        });
    }

    const TINY_REFERENCE: &str = "../dui_tests/test_resources/reference/GRCh38-2020-A-chrM";

    /// Run the stage in `run_dir` on a GEX config whose reference is `reference`.
    fn run_with_reference(run_dir: &Path, reference: &str) -> ParseMultiConfigStageOutputs {
        let csv = format!(
            "[gene-expression]\nref,{reference}\ncreate-bam,true\n\n\
             [libraries]\nfastq_id,fastqs,feature_types\nmygex,/path/to/fastqs,Gene Expression\n"
        );
        run_with_config(run_dir, csv)
    }

    /// Run the stage in `run_dir` on the multi config `csv`.
    fn run_with_config(run_dir: &Path, csv: String) -> ParseMultiConfigStageOutputs {
        ParseMultiConfig
            .test_run(
                run_dir,
                ParseMultiConfigStageInputs {
                    sample_id: "reference".into(),
                    sample_desc: String::new(),
                    static_config: MultiConfigCsv::from_reader(csv.as_bytes(), "test")
                        .unwrap()
                        .static_pipeline_config(),
                    config: FileOrBytes {
                        bytes: Some(BASE64_STANDARD.encode(csv)),
                        file: None,
                    },
                    params: None,
                    is_pd: false,
                },
            )
            .unwrap()
    }

    #[test]
    fn a_local_reference_is_used_in_place() {
        let run_dir = tempfile::tempdir().unwrap();
        let outs = run_with_reference(run_dir.path(), TINY_REFERENCE);
        let count_input = outs.count_input.unwrap();
        assert_eq!(
            count_input.get_reference_path(),
            Some(Path::new(TINY_REFERENCE))
        );
        assert_eq!(
            outs.vdj_gen_inputs.and_then(|v| v.reference_path),
            None,
            "no VDJ libraries"
        );
    }

    #[test]
    fn a_remote_reference_is_localized() {
        let source = std::fs::canonicalize(TINY_REFERENCE).unwrap();
        let run_dir = tempfile::tempdir().unwrap();
        let outs = run_with_reference(run_dir.path(), &format!("file://{}", source.display()));
        let count_input = outs.count_input.unwrap();
        let localized = count_input.get_reference_path().unwrap();
        assert!(localized.starts_with(run_dir.path()));
        assert_ne!(localized, source);
        for file in [
            "reference.json",
            "fasta/genome.fa",
            "genes/genes.gtf.gz",
            "star/SA",
        ] {
            assert_eq!(
                std::fs::read(localized.join(file)).unwrap(),
                std::fs::read(source.join(file)).unwrap(),
                "{file}"
            );
        }
        assert!(count_input.gene_index.is_some());
        // The config output keeps the reference the user asked for.
        let config = std::fs::read_to_string(&outs.config_file).unwrap();
        assert!(config.contains(&format!("ref,file://{}", source.display())));
    }

    #[test]
    fn remote_inner_enrichment_primers_are_localized() {
        let source = std::fs::canonicalize("test/preflight/vdj_human_t_inner_primers.txt").unwrap();
        let run_dir = tempfile::tempdir().unwrap();
        let csv = format!(
            "[vdj]\nref,../dui_tests/test_resources/reference/vdj_GRCh38_alts_ensembl-4.0.0\n\
             inner-enrichment-primers,file://{}\n\n\
             [libraries]\nfastq_id,fastqs,feature_types\nmyvdj,/path/to/fastqs,VDJ-T\n",
            source.display()
        );
        let outs = run_with_config(run_dir.path(), csv);
        let primers = outs.vdj_inputs[0].inner_enrichment_primers.clone().unwrap();
        assert!(primers.starts_with(run_dir.path()));
        assert_eq!(
            std::fs::read(&primers).unwrap(),
            std::fs::read(&source).unwrap()
        );
    }

    #[test]
    fn a_remote_vdj_reference_is_localized() {
        let source = std::fs::canonicalize(
            "../dui_tests/test_resources/reference/vdj_GRCh38_alts_ensembl-4.0.0",
        )
        .unwrap();
        let run_dir = tempfile::tempdir().unwrap();
        let csv = format!(
            "[vdj]\nref,file://{}\n\n\
             [libraries]\nfastq_id,fastqs,feature_types\nmyvdj,/path/to/fastqs,VDJ-T\n",
            source.display()
        );
        let outs = run_with_config(run_dir.path(), csv);
        let localized = outs.vdj_gen_inputs.unwrap().vdj_reference_path.unwrap();
        assert!(localized.starts_with(run_dir.path()));
        for file in ["reference.json", "fasta/regions.fa"] {
            assert_eq!(
                std::fs::read(localized.join(file)).unwrap(),
                std::fs::read(source.join(file)).unwrap(),
                "{file}"
            );
        }
    }

    #[test]
    fn test_parse_cmos() {
        let cfg = MultiConfigCsvFile::new("test/multi", "gex_multi_cmos.csv")
            .read()
            .unwrap();
        let cmos = cfg.sample_barcode_ids_used_in_experiment(ProbeBarcodeIterationMode::All);
        assert_eq!(cmos.len(), 3);
        assert!(cmos.contains("CMO1"));
        assert!(cmos.contains("CMO2"));
        assert!(cmos.contains("CMO3"));

        assert!(
            cfg.samples
                .unwrap()
                .get_translated_probe_barcodes()
                .is_empty()
        );
    }

    #[test]
    fn test_parse_probe_barcode_ids() {
        let cfg = MultiConfigCsvFile::new("test/multi", "mfrp_multi.csv")
            .read()
            .unwrap();
        let probe_barcode_ids =
            cfg.sample_barcode_ids_used_in_experiment(ProbeBarcodeIterationMode::All);
        assert_eq!(probe_barcode_ids.len(), 2);
        assert!(probe_barcode_ids.contains("BC001"));
        assert!(probe_barcode_ids.contains("BC002"));
    }

    #[test]
    fn test_parse_mapped_probe_barcode_ids() {
        let cfg = MultiConfigCsvFile::from("test/multi/mfrp_ab_multi.csv")
            .read()
            .unwrap();
        let probe_barcode_ids =
            cfg.sample_barcode_ids_used_in_experiment(ProbeBarcodeIterationMode::All);
        assert_eq!(probe_barcode_ids.len(), 4);
        assert!(probe_barcode_ids.contains("BC001"));
        assert!(probe_barcode_ids.contains("BC002"));
        assert!(probe_barcode_ids.contains("AB002"));
        assert!(probe_barcode_ids.contains("BC004"));
        let probe_barcode_ids =
            cfg.sample_barcode_ids_used_in_experiment(ProbeBarcodeIterationMode::Mapped);
        assert_eq!(probe_barcode_ids.len(), 3);
        assert!(probe_barcode_ids.contains("BC001"));
        assert!(probe_barcode_ids.contains("BC002"));
        assert!(probe_barcode_ids.contains("BC004"));
    }

    #[test]
    fn test_vdj_internal() {
        yaml_snapshot("vdj_micro");
    }

    #[test]
    fn test_vdj_gd_missing_primers() {
        let outs = test_run_stage(
            "test/multi/invalid_csvs/vdj_micro_gd_no_primer.csv",
            "vdj_micro_gd_noprimer",
        );
        assert_snapshot!(&outs.unwrap_err());
    }

    #[test]
    fn test_vdj_gex_internal() {
        yaml_snapshot("vdj_gex_micro");
    }

    #[test]
    fn test_gex_fbc_internal() {
        yaml_snapshot("gex_fbc_micro");
    }

    #[test]
    fn test_gex_fbc_dos_internal() {
        yaml_snapshot("gex_fbc_micro_dos");
    }

    #[test]
    fn test_gex_fbc_dos_utf8_internal() {
        yaml_snapshot("gex_fbc_micro_dos_utf8");
    }

    #[test]
    fn test_gex_fbc_mac_utf8_internal() {
        yaml_snapshot("gex_fbc_micro_mac_utf8");
    }

    #[test]
    fn test_fb_only_missing_gex_section() {
        let outs = test_run_stage(
            "test/multi/invalid_csvs/fb_only_missing_gex_section.csv",
            "fb",
        );
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn test_gex_missing_gex_section() {
        let outs = test_run_stage("test/multi/invalid_csvs/gex_missing_gex_section.csv", "gex");
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn test_gex_vdj_beamab_internal() {
        yaml_snapshot("beamab_vdj_gex");
    }

    #[test]
    fn test_gex_vdj_beamt_internal() {
        yaml_snapshot("beamt_vdj_gex");
    }

    #[test]
    fn test_gex_vdj_beamab_with_antigen_specificity_internal() {
        yaml_snapshot("beamab_vdj_gex_antigen_spec");
    }

    #[test]
    fn test_non_contiguous_feature_ref() {
        let outs = test_run_stage(
            "test/multi/non_contiguous_feature_ref.csv",
            "non_contiguous_feature_ref",
        );
        assert_snapshot!(outs.unwrap_err());
    }

    #[test]
    fn test_vdj_filters() {
        yaml_snapshot("vdj_micro_filters");
    }

    #[test]
    fn min_contig_length_defaults_by_assay() {
        assert_eq!(resolve_min_contig_length(None, false), 300);
        assert_eq!(resolve_min_contig_length(None, true), 150);
    }

    #[test]
    fn min_contig_length_override_wins_in_both_assays() {
        assert_eq!(resolve_min_contig_length(Some(200), false), 200);
        assert_eq!(resolve_min_contig_length(Some(200), true), 200);
    }

    #[test]
    fn min_junction_umis_defaults_by_assay() {
        assert_eq!(resolve_min_junction_umis(None, false), 2);
        assert_eq!(resolve_min_junction_umis(None, true), 1);
    }

    #[test]
    fn min_junction_umis_override_wins_in_both_assays() {
        assert_eq!(resolve_min_junction_umis(Some(0), false), 0);
        assert_eq!(resolve_min_junction_umis(Some(0), true), 0);
        assert_eq!(resolve_min_junction_umis(Some(1), false), 1);
        assert_eq!(resolve_min_junction_umis(Some(1), true), 1);
        assert_eq!(resolve_min_junction_umis(Some(2), false), 2);
        assert_eq!(resolve_min_junction_umis(Some(2), true), 2);
    }

    #[test]
    fn check_min_assembled_umis_defaults_by_assay() {
        assert_eq!(resolve_min_assembled_umis(None, false), 3);
        assert_eq!(resolve_min_assembled_umis(None, true), 1);
    }

    #[test]
    fn check_min_assembled_umis_override_wins_in_both_assays() {
        assert_eq!(resolve_min_assembled_umis(Some(1), false), 1);
        assert_eq!(resolve_min_assembled_umis(Some(5), true), 5);
        assert_eq!(resolve_min_assembled_umis(Some(0), false), 0);
    }

    #[test]
    fn skip_clonotyping_defaults_by_assay() {
        assert!(!resolve_skip_clonotyping(None, false));
        assert!(resolve_skip_clonotyping(None, true));
    }

    #[test]
    fn skip_clonotyping_override_wins_in_both_assays() {
        assert!(resolve_skip_clonotyping(Some(true), false));
        assert!(resolve_skip_clonotyping(Some(true), true));
        assert!(!resolve_skip_clonotyping(Some(false), false));
        assert!(!resolve_skip_clonotyping(Some(false), true));
    }

    #[test]
    fn partial_v_is_allowed_for_flex_vdj_without_gex() {
        let csv_file = "test/multi/vdj_flex_no_gex.csv";
        let cfg = MultiConfigCsvFile::from(csv_file).read().unwrap();
        assert!(cfg.is_rtl());
        // The static config reports no RTL without a GEX library, so it cannot be used to
        // decide this.
        assert!(cfg.static_pipeline_config().disable_rtl);

        let outs = test_run_stage(csv_file, "vdj_flex_no_gex").unwrap();
        let gen_inputs = outs.vdj_gen_inputs.unwrap();
        assert!(gen_inputs.allow_partial_v);
        assert!(gen_inputs.skip_clonotyping);
        assert!(gen_inputs.restrict_to_gex_cells);
        assert_eq!(gen_inputs.min_junction_umis, 1);
        assert_eq!(gen_inputs.min_assembled_umis, 1);
    }

    #[test]
    fn partial_v_is_not_allowed_for_universal_vdj() {
        let outs = test_run_stage("test/multi/vdj_micro.csv", "vdj_micro").unwrap();
        let gen_inputs = outs.vdj_gen_inputs.unwrap();
        assert!(!gen_inputs.allow_partial_v);
        assert_eq!(gen_inputs.min_junction_umis, 2);
        assert_eq!(gen_inputs.min_assembled_umis, 3);
    }

    #[test]
    fn test_vdj_custom_chemistry() {
        let mut index_schemes = HashMap::new();
        index_schemes.insert(
            LibraryType::Vdj(VdjChainType::Auto),
            serde_json::from_value(serde_json::json!({
                "name": "SC5P-R2-v3",
                "read_defs": {
                    "barcode_read_length": 16,
                    "barcode_read_offset": 0,
                    "barcode_read_type": "R1",
                    "endedness": "five_prime",
                    "rna_read_offset": 0,
                    "rna_read_type": "R2",
                    "strand": "-",
                    "umi_read_length": 12,
                    "umi_read_offset": 16,
                    "umi_read_type": "R1"
                }
            }))
            .unwrap(),
        );

        let outs = ParseMultiConfig
            .test_run_tmpdir(ParseMultiConfigStageInputs {
                sample_id: "test".into(),
                sample_desc: String::new(),
                config: FileOrBytes {
                    bytes: None,
                    file: Some("test/multi/vdj_micro.csv".into()),
                },
                params: Some(MultiParams {
                    index_schemes,
                    barcode_whitelist: Some("737K-fixed-rna-profiling".to_string()),
                    ..Default::default()
                }),
                is_pd: false,
                static_config: static_config_of_file(Path::new("test/multi/vdj_micro.csv")),
            })
            .unwrap();

        assert_eq!(
            outs.vdj_inputs[0].chemistry_spec,
            AutoOrRefinedChemistry::Refined(ChemistryName::Custom)
        );
        assert!(outs.vdj_inputs[0].custom_chemistry_def.is_some());
    }
}
