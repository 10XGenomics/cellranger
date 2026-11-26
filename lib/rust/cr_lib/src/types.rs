use crate::BamFile;
use crate::aligner::BarcodeSummary;
use crate::barcode_sort::ReadTrimmingMetrics;
use crate::probe_barcode_matrix::ProbeCounts;
use anyhow::{Error, Result};
use barcode::{Barcode, barcode_string};
use cr_h5::CountMatrixFile;
use cr_types::{
    AlignShardFile, ChemistryDef, CountShardFile, FeatureReferenceFormat, FilteredBarcodesCsv,
    GeneticDemuxParams, IndexScheme, LibraryType, PerLibrarySortedBarcodeCounts, RnaRead,
    SamHeaderFile, SampleAssignment,
};
use io::hard_link_martianfile;
use itertools::Itertools;
use json_report_derive::JsonReport;
use martian::MartianRover;
use martian_derive::{MartianStruct, MartianType};
use martian_filetypes::bin_file::BinaryFormat;
use martian_filetypes::json_file::{JsonFile, JsonFormat};
use martian_filetypes::tabular_file::CsvFile;
use metric::{PercentMetric, TxHashMap};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::HashMap;
use std::path::PathBuf;
use tx_annotation::AnnotationFiles;

/// Shared multi configuration parameters propagated between pipeline stages.
#[derive(Clone, Default, Serialize, Deserialize, MartianType)]
pub struct MultiParams {
    #[serde(default)]
    pub(crate) initial_reads: Option<usize>,
    #[serde(default)]
    pub(crate) subsample_rate: Option<f64>,
    #[serde(default)]
    pub(crate) primers: Vec<Value>,
    #[serde(default)]
    pub(crate) index_schemes: HashMap<LibraryType, IndexScheme>,
    #[serde(default)]
    pub(crate) barcode_whitelist: Option<String>,
    #[serde(default)]
    pub(crate) special_genomic_regions: Option<Vec<String>>,
    #[serde(default)]
    pub(crate) genetic_demux_params: Option<GeneticDemuxParams>,
}

/// Build the map of custom chemistry definitions, keyed by library type,
/// from the user-supplied index schemes and barcode whitelist.
pub(crate) fn index_schemes_to_custom_chemistry_defs(
    index_schemes: &HashMap<LibraryType, IndexScheme>,
    barcode_whitelist: Option<&str>,
) -> Result<HashMap<LibraryType, ChemistryDef>> {
    index_schemes
        .iter()
        .map(|(&lib_type, index_scheme)| {
            anyhow::Ok((
                lib_type,
                index_scheme.clone().into_chemistry_def(
                    barcode_whitelist.expect("Barcode Set is required for custom chemistry"),
                )?,
            ))
        })
        .try_collect()
}

impl MultiParams {
    pub(crate) fn to_custom_chemistry_defs(&self) -> Result<HashMap<LibraryType, ChemistryDef>> {
        index_schemes_to_custom_chemistry_defs(
            &self.index_schemes,
            self.barcode_whitelist.as_deref(),
        )
    }
}

/// A named primer sequence.
#[derive(Serialize, Deserialize, Clone, MartianType)]
pub struct Primer {
    /// The primer name.
    pub name: String,
    /// The primer nucleotide sequence.
    pub seq: String,
}

/// Aggregate barcode metrics for one barcode: aggregate_barcodes.csv
#[derive(Deserialize)]
pub struct AggregateBarcode {
    #[serde(with = "barcode_string")]
    pub(super) barcode: Barcode,
    pub(super) library_type: LibraryType,
    #[expect(dead_code)]
    umis: u64,
    #[expect(dead_code)]
    umi_corrected_reads: u64,
    #[expect(dead_code)]
    frac_corrected_reads: f64,
    #[expect(dead_code)]
    frac_total_reads: f64,
    pub(super) frac_sample_reads: f64,
}

/// Produced by MULTI_WRITE_PER_SAMPLE_MATRICES, and consumed by STRUCTIFY_PER_SAMPLE_OUTS.
#[derive(Serialize, Deserialize, Clone, MartianStruct, Debug)]
pub struct SampleMatrices {
    pub sample: SampleAssignment,
    pub filtered_matrix_h5: CountMatrixFile,
    pub filtered_matrix_mex: PathBuf,
    pub raw_matrix_h5: CountMatrixFile,
    pub raw_matrix_mex: PathBuf,
    pub filtered_barcodes: FilteredBarcodesCsv,
    pub aggregate_barcodes: Option<CsvFile<AggregateBarcode>>,
}

/// Produced by STRUCTIFY_PER_SAMPLE_PROBE_FILES, and consumed by STRUCTIFY_PER_SAMPLE_OUTS.
#[derive(Serialize, Deserialize, Clone, MartianStruct, Debug)]
pub struct SampleProbeFiles {
    pub sample: SampleAssignment,
    pub raw_probe_bc_matrix: Option<CountMatrixFile>,
    pub per_probe_metrics: Option<CsvFile<ProbeCounts>>,
}

/// Produced by SETUP_VDJ_DEMUX, and consumed by VDJ_ANALYSIS.
#[derive(Serialize, Deserialize, Clone, MartianStruct, Debug, Default)]
pub struct GexMatrices {
    pub filtered_matrix_h5: Option<CountMatrixFile>,
    pub raw_matrix_h5: Option<CountMatrixFile>,
    pub filtered_barcodes: Option<FilteredBarcodesCsv>,
}

impl GexMatrices {
    /// Hard-link matrix outputs into the current stage directory.
    pub fn hardlink(&self, rover: &MartianRover) -> Result<Self, Error> {
        let mut hardlinks = self.clone();
        if let Some(filtered_matrix_h5) = hardlinks.filtered_matrix_h5 {
            hardlinks.filtered_matrix_h5 = Some(hard_link_martianfile(filtered_matrix_h5, rover)?);
        }
        if let Some(raw_matrix_h5) = hardlinks.raw_matrix_h5 {
            hardlinks.raw_matrix_h5 = Some(hard_link_martianfile(raw_matrix_h5, rover)?);
        }
        if let Some(filtered_barcodes) = hardlinks.filtered_barcodes {
            hardlinks.filtered_barcodes = Some(hard_link_martianfile(filtered_barcodes, rover)?);
        }
        Ok(hardlinks)
    }
}

impl GexMatrices {
    /// Build GEX matrices from per-sample matrices.
    pub fn from_sample_matrices(value: SampleMatrices, read_level_multiplexing: bool) -> Self {
        GexMatrices {
            filtered_matrix_h5: Some(value.filtered_matrix_h5),
            raw_matrix_h5: read_level_multiplexing.then_some(value.raw_matrix_h5),
            filtered_barcodes: Some(value.filtered_barcodes),
        }
    }
}

/// Sequencing metrics for a specific FASTQ ID.
#[derive(Clone, Serialize, Deserialize, JsonReport)]
pub struct SequencingMetrics {
    /// The FASTQ identifier that produced these metrics.
    pub fastq_id: String,
    /// The total number of reads observed for the FASTQ.
    pub number_of_reads: usize,
    /// The number of reads left unprocessed.
    pub unprocessed_reads: usize,
    /// The fraction of barcode bases with Q30 quality or better.
    pub q30_barcode: Option<PercentMetric>,
    /// The fraction of GEM barcode bases with Q30 quality or better.
    pub q30_gem_barcode: Option<PercentMetric>,
    /// The fraction of sample barcode (e.g. probe barcode) bases with Q30 quality or better.
    pub q30_probe_barcode: Option<PercentMetric>,
    /// The fraction of UMI bases with Q30 quality or better.
    pub q30_umi: Option<PercentMetric>,
    /// The fraction of read 1 bases with Q30 quality or better.
    pub q30_read1: Option<PercentMetric>,
    /// The fraction of read 2 bases with Q30 quality or better.
    pub q30_read2: Option<PercentMetric>,
    /// The reported sequencing platform, when available.
    pub sequencing_platform: Option<String>,
    #[json_report(inline)]
    /// Read trimming metrics collected during barcode sorting.
    pub read_trimming_metrics: Option<ReadTrimmingMetrics>,
}

#[expect(missing_docs)]
mod filetypes {
    use martian_derive::martian_filetype;
    use serde::{Deserialize, Serialize};

    martian_filetype!(BarcodeMetricsShardFile, "bmsf");
    martian_filetype!(BcListFile, "bcl");
    martian_filetype!(BcUmiInfoShardFile, "bui");
    martian_filetype!(FastqFile, "fastq");
    martian_filetype!(HtmlFile, "html");
    martian_filetype!(ReadPrefixCountFile, "rpc");
    martian_filetype!(ReadShardFile, "shard");
    martian_filetype!(ReadSpillFile, "read.spill");
    martian_filetype!(SequencingMetricsFile, "smf");
    martian_filetype!(UmiCountFile, "umi");
}

pub use filetypes::{
    BarcodeMetricsShardFile, BcUmiInfoShardFile, FastqFile, HtmlFile, ReadPrefixCountFile,
    ReadShardFile, ReadSpillFile, UmiCountFile,
};

/// The shared output bundle from the sort-first and align-first read aligners.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct ReadAlignerOutputs {
    pub counts_bc_order: Vec<CountShardFile>,
    pub bc_umi_info: Vec<BcUmiInfoShardFile>,
    pub pos_sorted: Vec<AlignShardFile>,
    pub alignments: Vec<BamFile>,
    pub bam_header: Option<SamHeaderFile>,
    pub barcode_summary: Option<CsvFile<BarcodeSummary>>,
    pub annotation_files: Option<AnnotationFiles>,
    pub per_barcode_metrics: Vec<BarcodeMetricsShardFile>,
    pub probe_barcode_counts: Option<Vec<CountShardFile>>,
    pub no_tx_alignments: bool,
    pub per_read_gap_align: Vec<crate::parquet_file::ParquetFile>,
    pub feature_reference_binary: FeatureReferenceFormat,
    pub corrected_barcode_counts: PerLibrarySortedBarcodeCounts,
    pub make_shard_bc_counts: Option<PerLibrarySortedBarcodeCounts>,
    pub sequencing_metrics: SequencingMetricsFormat,
    pub read_subsample: Vec<crate::ReadSubsampleFile>,
    pub summary: JsonFile<crate::stages::AlignAndCountMetrics>,
}

pub(super) type ReadSpillFormat = BinaryFormat<ReadSpillFile, Vec<RnaRead>>;

pub(super) type PerLibrarySequencingMetrics = TxHashMap<LibraryType, Vec<SequencingMetrics>>;

pub(super) type SequencingMetricsFormat =
    JsonFormat<filetypes::SequencingMetricsFile, PerLibrarySequencingMetrics>;
