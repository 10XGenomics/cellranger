//! Martian stage WRITE_MOLECULE_INFO

use super::parse_multi_config::CellCalling;
use crate::BcUmiInfoShardFile;
use crate::probe_barcode_matrix::ProbeCounts;
use crate::stages::SampleMetrics;
use crate::stages::parse_multi_config::CellCallingParam;
use crate::utils::get_total_barcodes_detected;
use anyhow::Result;
use barcode::Barcode;
use cr_h5::{BarcodeInfo, COLUMN_CHUNK_SZ, MOL_INFO_BUFFER_SZ, RetainedMoleculeInfoWriter};
use cr_types::{
    AlignerParam, BarcodeToSample, BarcodesFormat, BcUmiInfo, ChemistryDefs, ChemistryDefsExt,
    FeatureReference, FeatureReferenceFormat, FilteredBarcodesCsv, FilteredBarcodesCsvRow,
    GenomeName, H5File, MetricsFile, Probe, ReferenceInfo, RnaChunk, RnaLibraryInfo,
    SampleAssignment, SampleBarcodes, SampleBarcodesFile, TargetPanelSummary,
    TargetPanelSummaryFormat, make_library_info,
};
use itertools::Itertools;
use json_report_derive::JsonReport;
use martian::{MartianRover, MartianStage, MartianVoid, Resource, StageDef};
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::tabular_file::CsvFile;
use martian_filetypes::{FileTypeRead, LazyFileTypeIO};
use metric::{CountMetric, JsonReport, PercentMetric, TxHashMap, TxHashSet, join_metric_name};
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};
use shardio::ShardReader;
use std::collections::HashMap;
use std::iter::{Peekable, successors};
use strum::IntoStaticStr;

/// Describes whether a molecule info is raw (uber), sample, or count.
/// Stored in molecule info metrics and used to set aggr preflights.
#[derive(Clone, Copy, IntoStaticStr)]
#[strum(serialize_all = "snake_case")]
pub enum MoleculeInfoType {
    Raw,
    PerSample,
    Count,
}

/// Target number of molecules buffered across all per-sample writers, before clamping each
/// writer's buffer to `[COLUMN_CHUNK_SZ, MOL_INFO_BUFFER_SZ]`.
const TOTAL_BUFFER_MOLECULES: usize = 1 << 24;

/// Bytes of column buffer per buffered molecule, including the probe index column.
const BUFFER_BYTES_PER_MOLECULE: usize = 32;

/// Join memory reserved per open molecule info writer beyond its column buffers,
/// for HDF5 file metadata and the single uncompressed chunk cached per column.
const WRITER_OVERHEAD_BYTES: usize = 4 << 20;

const _: () = assert!(COLUMN_CHUNK_SZ <= MOL_INFO_BUFFER_SZ);

/// Return the number of molecules each of `num_samples` concurrently open writers buffers.
///
/// Divides `TOTAL_BUFFER_MOLECULES` among the writers, clamped to at least one HDF5 column chunk
/// and at most `MOL_INFO_BUFFER_SZ`, and rounded down to a whole number of chunks. Above
/// `TOTAL_BUFFER_MOLECULES / COLUMN_CHUNK_SZ` samples the one-chunk floor applies, so the total
/// buffered exceeds `TOTAL_BUFFER_MOLECULES`. A whole number of chunks makes every flush end on a
/// chunk boundary, so a column's single cached chunk is complete when it is evicted.
fn per_sample_buffer_size(num_samples: usize) -> usize {
    let size =
        (TOTAL_BUFFER_MOLECULES / num_samples.max(1)).clamp(COLUMN_CHUNK_SZ, MOL_INFO_BUFFER_SZ);
    size - size % COLUMN_CHUNK_SZ
}

/// Martian stage WRITE_MOLECULE_INFO
pub struct WriteMoleculeInfo;

#[derive(Clone, Deserialize, MartianStruct)]
pub struct WriteMoleculeInfoStageInputs {
    pub chemistry_defs: ChemistryDefs,
    pub counts_bc_order: Vec<BcUmiInfoShardFile>,
    pub reference_info: Option<ReferenceInfo>,
    pub read_chunks: JsonFile<Vec<RnaChunk>>,
    pub feature_reference_binary: FeatureReferenceFormat,
    pub filtered_barcodes: FilteredBarcodesCsv,
    pub per_probe_metrics: Option<CsvFile<ProbeCounts>>,
    pub target_panel_summary: Option<TargetPanelSummaryFormat>,
    pub matrix_computer_summary: MetricsFile,
    pub include_introns: bool,
    pub cell_calling_config: CellCalling,
    pub filter_probes: Option<bool>,
    pub multi_config_sha: Option<String>,
    pub sample_barcodes: Option<SampleBarcodesFile>,
    pub per_sample_metrics: Option<Vec<SampleMetrics>>,
    pub barcode_index: BarcodesFormat,
    pub slide_serial_capture_area: Option<String>,
}

#[derive(Serialize, MartianStruct)]
pub struct SampleMoleculeInfo {
    pub sample: SampleAssignment,
    pub h5_file: H5File,
    pub summary: MetricsFile, // molecule info metrics summary
}

#[derive(Serialize, MartianStruct)]
pub struct WriteMoleculeInfoStageOutputs {
    pub single_mol_info: Option<SampleMoleculeInfo>,
    pub multi_mol_info: Option<Vec<SampleMoleculeInfo>>,
}

/// A JSON object, the inner type of serde_json::Value::Object
type JMap = Map<String, Value>;

/// Convert value to a JSON object, and panic if serialization fails or does not produce an Object.
fn to_object(value: impl Serialize) -> JMap {
    if let Value::Object(map) = serde_json::to_value(value).unwrap() {
        map
    } else {
        panic!("Argument of to_object is not a JSON object");
    }
}

/// Calculate the metric frac_usable_confidently_mapped_reads_on_target.
/// Return None if there is no targeted gene expression library.
fn calculate_frac_usable_confidently_mapped_reads_on_target(metrics: &Value) -> Option<f64> {
    metrics[LIBRARIES_METRIC]
        .as_object()
        .unwrap()
        .values()
        .find_map(|library_metrics| {
            library_metrics.get(ON_TARGET_USABLE_READS_METRIC).map(|x| {
                let on_target_usable_read_pairs = x.as_i64().unwrap();
                let raw_read_pairs = library_metrics[TOTAL_READS_METRIC].as_i64().unwrap();
                PercentMetric::from_parts(on_target_usable_read_pairs, raw_read_pairs)
                    .fraction()
                    .unwrap_or(f64::NAN)
            })
        })
}

/// Return the index of the specified barcode.
/// Skip barcodes until the desired barcode is found. The iterator must be sorted.
fn get_barcode_index(
    barcode_index_iter: &mut Peekable<impl Iterator<Item = (usize, Barcode)>>,
    barcode: &Barcode,
) -> usize {
    let _skipped = barcode_index_iter
        .peeking_take_while(|(_idx, x)| x < barcode)
        .count();
    let &(barcode_idx, indexed_barcode) = barcode_index_iter
        .peek()
        .unwrap_or_else(|| panic!("expected {barcode}"));
    assert_eq!(&indexed_barcode, barcode);
    barcode_idx
}

#[make_mro(volatile = strict)]
impl MartianStage for WriteMoleculeInfo {
    type StageInputs = WriteMoleculeInfoStageInputs;
    type ChunkInputs = MartianVoid;
    type ChunkOutputs = MartianVoid;
    type StageOutputs = WriteMoleculeInfoStageOutputs;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        let barcodes_count = get_total_barcodes_detected(&args.matrix_computer_summary.read()?);
        // One molecule info writer per sample is open while molecules are streamed.
        let num_samples = SampleBarcodes::read_samples(args.sample_barcodes.as_ref())?
            .len()
            .max(1);
        let writer_bytes =
            BUFFER_BYTES_PER_MOLECULE * per_sample_buffer_size(num_samples) + WRITER_OVERHEAD_BYTES;
        let mem_gib = if args.sample_barcodes.is_some() {
            // For MULTI_WRITE_PER_SAMPLE_MOLECULE_INFO
            14
        } else {
            // For WRITE_MOLECULE_INFO
            2
        } + (300 * barcodes_count + num_samples * writer_bytes)
            .div_ceil(1024 * 1024 * 1024);
        println!("barcode_count={barcodes_count},num_samples={num_samples},mem_gib={mem_gib}");
        Ok(StageDef::with_join_resource(
            Resource::with_mem_gb(mem_gib as isize).vmem_gb(10 + mem_gib as isize),
        ))
    }

    fn main(
        &self,
        _args: Self::StageInputs,
        _chunk_args: MartianVoid,
        _rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        unreachable!()
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<MartianVoid>,
        _chunk_outs: Vec<MartianVoid>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        let read_chunks = args.read_chunks.read()?;
        let target_panel_summary = args
            .target_panel_summary
            .as_ref()
            .map(TargetPanelSummaryFormat::read)
            .transpose()?;
        let target_panel_summary = target_panel_summary.as_ref();

        let library_info = make_library_info(
            &read_chunks,
            target_panel_summary.map(|x| x.target_panel_name.as_str()),
        );

        let feature_reference = args.feature_reference_binary.read()?;
        let targets_per_lib = load_targets_per_lib(&feature_reference, &library_info);

        let (probes, filtered_probes) =
            if let Some(per_probe_metrics_path) = &args.per_probe_metrics {
                let per_probe_metrics = per_probe_metrics_path.read()?;
                let filtered_probes: Vec<bool> =
                    per_probe_metrics.iter().map(|x| x.pass_filter).collect();
                let probes: Vec<Probe> = per_probe_metrics.into_iter().map_into().collect();
                (Some(probes), Some(filtered_probes))
            } else {
                (None, None)
            };

        let sample_to_metrics: TxHashMap<&SampleAssignment, &MetricsFile> =
            if let Some(sample_metrics_lst) = &args.per_sample_metrics {
                sample_metrics_lst
                    .iter()
                    .map(|x| (&x.sample, &x.summary))
                    .collect()
            } else {
                TxHashMap::default()
            };

        let library_filtered_genome_barcodes = args.filtered_barcodes.read()?;
        // We are not using reference_info.genomes list because antibody can run without a reference
        // transcriptome and without a probe set with listed genomes
        let genomes: Vec<GenomeName> = library_filtered_genome_barcodes
            .iter()
            .map(|x| &x.genome)
            .unique()
            .sorted()
            .cloned()
            .collect();
        let library_filtered_barcodes: TxHashSet<&Barcode> = library_filtered_genome_barcodes
            .iter()
            .map(|x| &x.barcode as &Barcode)
            .collect();

        // Open and stream the per-sample writers in their own scope, so that they, the shard reader
        // and the barcode lookups are released afterwards.
        let (multi_mol_info, is_multiplexed) = {
            // This function call take a long time and can consume a lot of memory
            // TODO: Look for optimizations
            let reader = ShardReader::<BcUmiInfo, BcUmiInfo>::open_set(&args.counts_bc_order)?;

            let barcode_index: Vec<Barcode> = args.barcode_index.read_all()?;
            let sample_barcodes = SampleBarcodes::read_from_json(args.sample_barcodes.as_ref())?;
            let barcode_to_sample = BarcodeToSample::construct(&sample_barcodes);

            let molecule_info_type = if sample_barcodes.is_multiplexed() {
                // "multiplexed" in this context describes any multi run
                // where we are writing a per-sample molecule info rather than a count or raw mol info
                // even if it's "non-multiplexed" multi run, that single sample is treated like a single muxed sample internally
                MoleculeInfoType::PerSample
            } else {
                // if not multiplexed, it's either a count molecule info or an raw (uber) molecule info from multi.
                // if it's a multi run then the multi_config_sha will be something but it'll be None for Count runs
                if args.multi_config_sha.is_some() {
                    MoleculeInfoType::Raw
                } else {
                    MoleculeInfoType::Count
                }
            };
            // for each sample in the multiplex experiment, create a mol info file, visitor, and writer
            let mut multi_tmp = HashMap::new();
            let mut multi_visitor = HashMap::new();
            let mut multi_writer = HashMap::new();
            let library_info: Vec<_> = library_info
                .into_iter()
                .map(cr_types::LibraryInfo::Count)
                .collect();

            let buffer_size = per_sample_buffer_size(sample_barcodes.get_samples().len());
            for sample in sample_barcodes.get_samples() {
                let h5_path: H5File = rover.make_path(format!("molecule_info_{sample}"));
                let sample_filtered_barcodes = match sample_barcodes.get_barcodes(sample) {
                    Some(barcodes) => barcodes
                        .iter()
                        .filter(|barcode| library_filtered_barcodes.contains(barcode))
                        .collect(),
                    None => library_filtered_barcodes.clone(),
                };

                // pass_filter table of molecule_info
                let barcode_info_pass_filter = build_barcode_info(
                    &library_filtered_genome_barcodes,
                    &library_info,
                    &barcode_index,
                    &sample_filtered_barcodes,
                    &genomes,
                );
                // Each file keeps only a small subset of the barcodes.
                let writer = RetainedMoleculeInfoWriter::new(
                    &h5_path,
                    &feature_reference,
                    probes.as_deref(),
                    filtered_probes.as_deref(),
                    &library_info,
                    BarcodeInfo {
                        pass_filter: barcode_info_pass_filter,
                        genomes: genomes.clone(),
                    },
                    buffer_size,
                )?;
                multi_tmp.insert(sample.clone(), h5_path);
                multi_writer.insert(sample.clone(), writer);
                multi_visitor.insert(
                    sample,
                    MoleculeInfoVisitor {
                        sample_filtered_barcodes,
                        targets_per_lib: targets_per_lib.as_deref(),
                        metrics: MoleculeInfoMetrics::default(),
                    },
                );
            }

            // for each barcode, write to the appropriate sample molecule info
            // The barcode_index_iter and bc_umi_info must both be sorted by barcode.
            let mut barcode_index_iter = barcode_index.iter().copied().enumerate().peekable();
            for bc_umi_info in reader.iter()? {
                let bc_umi_info = bc_umi_info?;
                let sample = barcode_to_sample.get_sample(&bc_umi_info.barcode);
                if sample != &SampleAssignment::Unassigned {
                    let barcode_idx =
                        get_barcode_index(&mut barcode_index_iter, &bc_umi_info.barcode);
                    multi_visitor.get_mut(sample).unwrap().visit(&bc_umi_info);
                    multi_writer
                        .get_mut(sample)
                        .unwrap()
                        .fill(barcode_idx as u64, &bc_umi_info)?;
                }
            }

            // for each sample, write metrics summary to file and molecule info h5
            let multi_mol_info_iter = sample_barcodes.get_samples().into_iter().map(|sample| {
                // safe to unwrap, sample_assignments is the set of keys used to populate these
                let visitor = multi_visitor.get_mut(sample).unwrap();
                let mut writer = multi_writer.remove(sample).unwrap();
                let h5_file = multi_tmp[sample].clone();

                // various metrics dumped into molecule_info.h5 to support aggr
                // if this is non-multiplexed, should use the raw metrics
                // otherwise use sliced metrics
                let per_sample_metrics_json = if sample_barcodes.is_multiplexed() {
                    sample_to_metrics
                        .get(sample)
                        .expect("Sample did not have per-sample metrics JSON.")
                } else {
                    &args.matrix_computer_summary
                };

                let metrics = get_molecule_info_metrics(
                    &args,
                    per_sample_metrics_json,
                    &visitor.metrics,
                    molecule_info_type,
                    args.reference_info.as_ref(),
                    target_panel_summary,
                )?;
                writer.write_metrics(&serde_json::to_string(&metrics)?)?;
                writer.finish(|barcode_idx| *barcode_index[barcode_idx].content())?;

                // Write the SAMPLE_summary.json.
                let summary: MetricsFile = rover.make_path(format!("{sample}_summary"));
                let mut reporter = visitor.metrics.to_json_reporter();
                if let Some(x) = calculate_frac_usable_confidently_mapped_reads_on_target(&metrics)
                {
                    reporter.insert("frac_usable_confidently_mapped_reads_on_target", x);
                }
                reporter.report(&summary)?;

                anyhow::Ok(SampleMoleculeInfo {
                    sample: sample.clone(),
                    h5_file,
                    summary,
                })
            });
            let multi_mol_info: Vec<_> = multi_mol_info_iter.try_collect()?;
            (multi_mol_info, sample_barcodes.is_multiplexed())
        };

        Ok(if is_multiplexed {
            Self::StageOutputs {
                single_mol_info: None,
                multi_mol_info: Some(multi_mol_info),
            }
        } else {
            // legacy output, for convenience with martian until it's not needed
            Self::StageOutputs {
                single_mol_info: Some(multi_mol_info.into_iter().next().unwrap()),
                multi_mol_info: None,
            }
        })
    }
}

const REFERENCE_METRICS: &[&str] = &[
    "reference_mkref_version",
    "reference_fasta_hash",
    "reference_gtf_hash",
    "reference_gtf_hash.gz",
];

fn get_library_metrics(
    read_chunks: &[RnaChunk],
    summary: &JMap,
    metrics: &MoleculeInfoMetrics,
    target_set_name: Option<&str>,
) -> JMap {
    // Get the library info for unique libraries
    let library_info = make_library_info(read_chunks, target_set_name);

    // Ensure that there is at most one gene expression library.
    let number_of_gene_expression_libraries = library_info
        .iter()
        .filter(|x| x.library_type.is_gex())
        .count();
    assert!(number_of_gene_expression_libraries <= 1);

    // Get the total reads per library metric for each library
    let mut lib_metrics = JMap::new();
    for (lib_idx, lib) in library_info.iter().enumerate() {
        let lib_idx = &(lib_idx as u16);

        let mut lm = JMap::new();
        lm.insert(
            TOTAL_READS_METRIC.to_string(),
            summary[&join_metric_name(lib.library_type, "total_read_pairs")].clone(),
        );

        // total_read_pairs_in_filtered_barcodes (same as above but restricted to molecules associated with cell barcodes)
        // not always present in metrics, so only put into molecule info file if present
        let total_read_pairs_in_filtered_barcodes = summary.get(&join_metric_name(
            lib.library_type,
            "total_read_pairs_in_filtered_barcodes",
        ));
        if let Some(value) = total_read_pairs_in_filtered_barcodes {
            lm.insert(
                TOTAL_READS_IN_FILTERED_BARCODES_METRIC.to_string(),
                value.clone(),
            );
        }

        // usable reads -- computed in this stage.
        lm.insert(
            USABLE_READS_METRIC.to_string(),
            metrics
                .usable_read_pairs
                .get(lib_idx)
                .map_or(0, |x| x.count())
                .into(),
        );

        // feature reads -- also computed in this stage
        lm.insert(
            FEATURE_READS_METRIC.to_string(),
            metrics
                .feature_read_pairs
                .get(lib_idx)
                .map_or(0, |x| x.count())
                .into(),
        );

        if target_set_name.is_some() {
            lm.insert(
                ON_TARGET_USABLE_READS_METRIC.to_string(),
                metrics
                    .on_target_usable_read_pairs
                    .get(lib_idx)
                    .map_or(0, |x| x.count())
                    .into(),
            );
        }

        lib_metrics.insert(lib.library_id.to_string(), Value::Object(lm));
    }

    lib_metrics
}

const GEM_GROUPS_METRIC: &str = "gem_groups";
const LIBRARIES_METRIC: &str = "libraries";
const GG_RECOVERED_CELLS_METRIC: &str = "recovered_cells";
const GG_FORCE_CELLS_METRIC: &str = "force_cells";
const SLIDE_SERIAL_CAPTURE_AREA: &str = "slide_serial_capture_area";

const TOTAL_READS_METRIC: &str = "raw_read_pairs";
const TOTAL_READS_IN_FILTERED_BARCODES_METRIC: &str = "raw_read_pairs_in_filtered_barcodes";
const USABLE_READS_METRIC: &str = "usable_read_pairs";
const FEATURE_READS_METRIC: &str = "feature_read_pairs";
const ON_TARGET_USABLE_READS_METRIC: &str = "on_target_usable_read_pairs";

const ANALYSIS_PARAMETERS_METRIC: &str = "analysis_parameters";

#[derive(Serialize)]
pub struct AnalysisParameters {
    include_introns: Option<bool>,
    filter_probes: Option<bool>,
    filter_aggregates: bool,
    filter_high_occupancy_gems: bool,
}

// assemble a collection of metrics that go into the molecule_info.h5 to support aggr.
fn get_gem_group_metrics(
    force_cells: Option<&CellCallingParam>,
    recovered_cells: Option<&CellCallingParam>,
) -> JMap {
    let recovered_cells = recovered_cells.and_then(CellCallingParam::sum);
    let force_cells = force_cells.and_then(CellCallingParam::sum);
    JMap::from_iter([(
        "1".to_string(),
        json!({
            GG_RECOVERED_CELLS_METRIC: recovered_cells,
            GG_FORCE_CELLS_METRIC: force_cells,
        }),
    )])
}

// get_molecule_info_metrics needs both the sliced and unsliced
// metrics because the sliced metrics don't have cellranger_version
// and alignment_aligner
fn get_molecule_info_metrics(
    args: &WriteMoleculeInfoStageInputs,
    sample_metrics_json: &MetricsFile,
    metrics: &MoleculeInfoMetrics,
    molecule_info_type: MoleculeInfoType,
    ref_info: Option<&ReferenceInfo>,
    target_panel_summary: Option<&TargetPanelSummary>,
) -> Result<Value> {
    let gem_well_summary_map: JMap = args.matrix_computer_summary.read()?;

    let aligner: AlignerParam = gem_well_summary_map["alignment_aligner"]
        .as_str()
        .unwrap()
        .parse()?;

    let mut final_metrics = JMap::default();

    if let Some(ref_info) = ref_info {
        final_metrics.extend(
            ref_info
                .to_json_reporter()
                .into_iter()
                .filter(|(k, _)| REFERENCE_METRICS.contains(&k.as_str())),
        );
    };

    final_metrics.insert(
        "cellranger_version".to_string(),
        gem_well_summary_map["cellranger_version"].clone(),
    );

    final_metrics.extend(args.chemistry_defs.primary().to_json_reporter());
    final_metrics.insert(
        "chemistry_defs".to_string(),
        serde_json::to_value(&args.chemistry_defs).unwrap(),
    );

    // insert the molecule info type into the metrics
    final_metrics.insert(
        "molecule_info_type".to_string(),
        <&str>::from(molecule_info_type).into(),
    );

    // Include information about the the target set.
    if let Some(target_panel_summary) = target_panel_summary {
        final_metrics.extend(to_object(target_panel_summary));
    }

    let read_chunks = args.read_chunks.read()?;
    let sample_summary_map: JMap = sample_metrics_json.read()?;
    let lib_metrics = get_library_metrics(
        &read_chunks,
        &sample_summary_map,
        metrics,
        target_panel_summary.map(|x| x.target_panel_name.as_str()),
    );
    final_metrics.insert(LIBRARIES_METRIC.to_string(), Value::Object(lib_metrics));

    let gg_metrics = get_gem_group_metrics(
        Some(&args.cell_calling_config.force_cells),
        Some(&args.cell_calling_config.recovered_cells),
    );
    final_metrics.insert(GEM_GROUPS_METRIC.to_string(), Value::Object(gg_metrics));

    // analysis parameters metrics could come from either sample or gem-well
    final_metrics.insert(
        ANALYSIS_PARAMETERS_METRIC.to_string(),
        serde_json::to_value(AnalysisParameters {
            include_introns: (aligner == AlignerParam::Star).then_some(args.include_introns),
            filter_probes: args.filter_probes,
            filter_aggregates: !args.cell_calling_config.disable_ab_aggregate_detection,
            filter_high_occupancy_gems: !args
                .cell_calling_config
                .disable_high_occupancy_gem_detection,
        })
        .unwrap(),
    );

    if let Some(slide_serial_capture_area) = &args.slide_serial_capture_area {
        final_metrics.insert(
            SLIDE_SERIAL_CAPTURE_AREA.to_string(),
            Value::String(slide_serial_capture_area.clone()),
        );
    }

    if let Some(sha) = args.multi_config_sha.as_deref() {
        final_metrics.insert("multi_config_sha".to_string(), sha.into());
    }

    Ok(Value::Object(final_metrics))
}

fn load_targets_per_lib(
    feature_reference: &FeatureReference,
    library_info: &[RnaLibraryInfo],
) -> Option<Vec<TxHashSet<u32>>> {
    let Some(target_set) = &feature_reference.target_set else {
        return None;
    };
    let target_indices = target_set.feature_indices();
    let mut targets_per_lib = Vec::new();
    for l in library_info {
        let targets = match &l.target_set_name {
            Some(_) => target_indices.clone(),
            None => TxHashSet::default(),
        };
        targets_per_lib.push(targets);
    }
    Some(targets_per_lib)
}

pub struct MoleculeInfoVisitor<'a> {
    sample_filtered_barcodes: TxHashSet<&'a Barcode>,
    targets_per_lib: Option<&'a [TxHashSet<u32>]>,
    metrics: MoleculeInfoMetrics,
}

#[derive(Default, JsonReport)]
pub struct MoleculeInfoMetrics {
    usable_read_pairs: TxHashMap<u16, CountMetric>,
    feature_read_pairs: TxHashMap<u16, CountMetric>,
    on_target_usable_read_pairs: TxHashMap<u16, CountMetric>,
}

impl MoleculeInfoVisitor<'_> {
    fn visit(&mut self, bc_umi_info: &BcUmiInfo) {
        let is_cell_barcode = self.sample_filtered_barcodes.contains(&bc_umi_info.barcode);

        for c in &bc_umi_info.umi_counts {
            // everything is "feature"
            self.metrics
                .feature_read_pairs
                .entry(c.library_idx)
                .or_default()
                .increment_by(c.read_count);

            if is_cell_barcode {
                self.metrics
                    .usable_read_pairs
                    .entry(c.library_idx)
                    .or_default()
                    .increment_by(c.read_count);

                if let Some(targets) = self.targets_per_lib {
                    let lib_targets = &targets[c.library_idx as usize];

                    if lib_targets.contains(&c.feature_idx) {
                        self.metrics
                            .on_target_usable_read_pairs
                            .entry(c.library_idx)
                            .or_default()
                            .increment_by(c.read_count);
                    }
                }
            }
        }
    }
}

/// Return the index of the specified barcode in the sorted barcode index.
/// Search forward from `start`: double the step until it passes the barcode, and then binary
/// search the last step. The cost is logarithmic in the distance from `start` to the barcode,
/// about twice the comparisons of a binary search of that distance. Barcodes that are close
/// together cost about one comparison each, and a sample with few barcodes does not walk the
/// index of all the others.
/// `start`: an index not after the barcode
fn find_barcode_index(barcode_index: &[Barcode], start: usize, barcode: &Barcode) -> usize {
    let tail = &barcode_index[start..];
    let step = successors(Some(1usize), |&step| step.checked_mul(2))
        .find(|&step| step >= tail.len() || &tail[step] >= barcode)
        .unwrap_or(tail.len());
    let (lo, hi) = (step / 2, tail.len().min(step + 1));
    let position = tail[lo..hi]
        .binary_search(barcode)
        .unwrap_or_else(|_| panic!("expected {barcode}"));
    start + lo + position
}

/// Return the /barcode_info/pass_filter and /barcode_info/genomes datasets.
/// pass_filter has three columns: barcode, library, genome.
/// `barcode_index`: the barcodes in increasing order
fn build_barcode_info(
    library_filtered_genome_barcodes: &[FilteredBarcodesCsvRow],
    library_info: &[cr_types::LibraryInfo],
    barcode_index: &[Barcode],
    sample_filtered_barcodes: &TxHashSet<&Barcode>,
    genomes: &[GenomeName],
) -> ndarray::Array2<u64> {
    let genome_to_idx: HashMap<&GenomeName, usize> = genomes
        .iter()
        .enumerate()
        .map(|(genome_idx, genome)| (genome, genome_idx))
        .collect();

    let gem_group_to_libraries: HashMap<u16, Vec<usize>> = library_info
        .iter()
        .enumerate()
        .map(|(lib_idx, library)| match library {
            cr_types::LibraryInfo::Aggr(_) => unimplemented!(),
            cr_types::LibraryInfo::Count(library) => (library.gem_group, lib_idx),
        })
        .into_group_map();

    // The barcodes are in increasing order, so each search starts at the previous barcode.
    let mut start = 0;
    let barcode_library_genomes: Vec<[u64; 3]> = library_filtered_genome_barcodes
        .iter()
        .filter(|x| sample_filtered_barcodes.contains(&x.barcode))
        .map(|FilteredBarcodesCsvRow { genome, barcode }| (barcode, genome))
        .sorted()
        .flat_map(|(barcode, genome)| {
            let barcode_idx = find_barcode_index(barcode_index, start, barcode);
            start = barcode_idx;
            let genome_idx = genome_to_idx[genome];
            gem_group_to_libraries[&barcode.gem_group()]
                .iter()
                .map(move |&lib_idx| [barcode_idx as u64, lib_idx as u64, genome_idx as u64])
        })
        .sorted()
        .collect();
    ndarray::Array2::from(barcode_library_genomes)
}

#[cfg(test)]
mod tests {
    use super::*;
    use barcode::BarcodeContent;
    use rand::rngs::SmallRng;
    use rand::{RngExt, SeedableRng};

    #[test]
    fn test_per_sample_buffer_size() {
        // Zero samples is treated as one rather than dividing by zero.
        assert_eq!(per_sample_buffer_size(0), MOL_INFO_BUFFER_SZ);
        // Few samples: the even share exceeds the cap, so each writer gets the cap.
        assert_eq!(per_sample_buffer_size(1), MOL_INFO_BUFFER_SZ);
        // The largest sample count whose even share (2^24 / 16 = 2^20) still reaches the cap.
        assert_eq!(per_sample_buffer_size(16), MOL_INFO_BUFFER_SZ);
        // The even share (986,895) is rounded down to a whole number of chunks.
        assert_eq!(per_sample_buffer_size(17), 15 * COLUMN_CHUNK_SZ);
        // The even share is exactly four chunks.
        assert_eq!(per_sample_buffer_size(64), 4 * COLUMN_CHUNK_SZ);
        // Many samples: the even share falls below one chunk, so the one-chunk floor applies and
        // the total buffered exceeds TOTAL_BUFFER_MOLECULES.
        assert_eq!(per_sample_buffer_size(384), COLUMN_CHUNK_SZ);
        assert_eq!(per_sample_buffer_size(10_000), COLUMN_CHUNK_SZ);
    }

    /// Check `find_barcode_index` and `build_barcode_info` against the position of each barcode in
    /// the index, on random inputs of sparse and dense sets of barcodes.
    #[test]
    fn test_build_barcode_info_matches_position_in_barcode_index() {
        let mut rng = SmallRng::seed_from_u64(11);
        let genomes = [GenomeName::from("GRCh38"), GenomeName::from("mm10")];
        // Libraries 0 and 1 are in gem group 1, and library 2 is in gem group 2.
        let library_info: Vec<_> = [(0, 1), (1, 1), (2, 2)]
            .into_iter()
            .map(|(library_id, gem_group)| {
                cr_types::LibraryInfo::Count(RnaLibraryInfo {
                    library_id,
                    library_type: cr_types::LibraryType::Gex,
                    gem_group,
                    target_set_name: None,
                })
            })
            .collect();
        for _ in 0..200 {
            let barcode_index: Vec<Barcode> = (0..rng.random_range(1..60))
                .map(|_| {
                    let sequence: String = (0..8)
                        .map(|_| ["A", "C", "G", "T"][rng.random_range(0..4)])
                        .collect();
                    Barcode::with_content(
                        rng.random_range(1..=2),
                        BarcodeContent::from_bytes(sequence.as_bytes()).unwrap(),
                        true,
                    )
                })
                .sorted()
                .dedup()
                .collect();
            let density = [0.05, 0.5, 1.0][rng.random_range(0..3)];
            let filtered_rows: Vec<FilteredBarcodesCsvRow> = barcode_index
                .iter()
                .filter_map(|&barcode| {
                    if rng.random_bool(density) {
                        Some(FilteredBarcodesCsvRow {
                            genome: genomes[rng.random_range(0..genomes.len())].clone(),
                            barcode,
                        })
                    } else {
                        None
                    }
                })
                .collect();
            let sample_barcodes: TxHashSet<&Barcode> = filtered_rows
                .iter()
                .map(|row| &row.barcode)
                .filter(|_| rng.random_bool(0.7))
                .collect();

            for (i, barcode) in barcode_index.iter().enumerate() {
                for start in [0, i / 2, i] {
                    assert_eq!(i, find_barcode_index(&barcode_index, start, barcode));
                }
            }

            let actual = build_barcode_info(
                &filtered_rows,
                &library_info,
                &barcode_index,
                &sample_barcodes,
                &genomes,
            );

            let expected: Vec<[u64; 3]> = filtered_rows
                .iter()
                .filter(|row| sample_barcodes.contains(&row.barcode))
                .flat_map(|row| {
                    let barcode_idx = barcode_index
                        .iter()
                        .position(|barcode| barcode == &row.barcode)
                        .unwrap();
                    let genome_idx = genomes.iter().position(|x| x == &row.genome).unwrap();
                    let libraries: &[usize] = if row.barcode.gem_group() == 1 {
                        &[0, 1]
                    } else {
                        &[2]
                    };
                    libraries.iter().map(move |&lib_idx| {
                        [barcode_idx as u64, lib_idx as u64, genome_idx as u64]
                    })
                })
                .sorted()
                .collect();
            assert_eq!(ndarray::Array2::from(expected), actual);
        }
    }
}
