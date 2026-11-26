use crate::SequencingMetrics;
use crate::barcode_sort::ReadTrimmingMetrics;
use anyhow::Result;
use barcode::{BarcodeConstruct, BarcodeConstructMetric, BcSegSeq};
use cr_types::{
    ChemistryDef, FeatureExtractor, FeatureReference, LibraryType, RnaRead, SequencingPlatform,
    SortedCountsFile, SpillingHistogram, SpillingHistogramFactory, top_n_sorted_counts,
};
use fastq_set::{BamReadMetrics, ILLUMINA_QUAL_OFFSET, WhichRead};
use itertools::Itertools;
use json_report_derive::JsonReport;
use martian_derive::martian_filetype;
use metric::{
    CountMetric, Histogram, JsonReporter, Metric, PercentMetric, SimpleHistogram, TxHashMap,
};
use metric_derive::Metric;
use regex::bytes::Regex;
use serde::{Deserialize, Serialize};
use std::borrow::Borrow;
use std::convert::Into;
use std::path::{Path, PathBuf};
use std::sync::{Arc, LazyLock};

const HOMOPOLYMER_LENGTH: usize = 15;
const UMI_POLYT_SUFFIX_LENGTH: usize = 5;

/// Maximum number of unknown feature-barcode sequences reported per library.
pub const MAX_UNKNOWN_FBC_TO_REPORT: usize = 50;

/// Minimum fraction of a library's reads an unknown feature-barcode sequence
/// must account for to be reported.
pub const MIN_FRAC_READS_UNKNOWN_FBC: f64 = 0.001;

#[expect(non_snake_case)]
#[derive(Debug, Clone, Default, Serialize, Deserialize, Metric, JsonReport)]
#[json_report(extend = "extra_reports")]
pub struct MakeShardMetrics {
    pub bc_N_bases: PercentMetric,
    pub umi_N_bases: PercentMetric,
    pub read_N_bases: PercentMetric,
    pub read2_N_bases: Option<PercentMetric>,
    pub i1_N_bases: Option<PercentMetric>,
    pub i2_N_bases: Option<PercentMetric>,

    pub bc_bases_with_q30: PercentMetric,
    /// bc_bases_with_q30_in_gel_bead_frac and bc_bases_with_q30_in_probe_frac
    pub bc_bases_with_q30_in: BarcodeConstructMetric<PercentMetric>,
    pub umi_bases_with_q30: PercentMetric,
    pub read_bases_with_q30: PercentMetric,
    pub read2_bases_with_q30: Option<PercentMetric>,
    pub i1_bases_with_q30: Option<PercentMetric>,
    pub i2_bases_with_q30: Option<PercentMetric>,

    pub A_perfect_homopolymer: PercentMetric,
    pub C_perfect_homopolymer: PercentMetric,
    pub G_perfect_homopolymer: PercentMetric,
    pub T_perfect_homopolymer: PercentMetric,

    pub good_umi: PercentMetric,
    pub has_n_barcode_property: PercentMetric,
    pub has_n_umi_property: PercentMetric,
    pub homopolymer_barcode_property: PercentMetric,
    pub homopolymer_umi_property: PercentMetric,
    pub polyt_suffix_umi_property: PercentMetric,
    pub miss_whitelist_barcode_property: PercentMetric,

    /// If there are a total of `r1` read pairs in the input fastqs, we process `r2` read pairs
    /// through `MAKE_SHARD`. `r2` is the minimum of these numbers:
    /// - `r1` read pairs subsampled at a rate specified in the top level mro or `SampleDef` (PD)
    /// - `initial_reads` specified at the top level mro
    ///
    /// Among the `r2` read pairs, we end up carrying `r3` reads forward from `MAKE_SHARD`, where
    /// `r3` is the number of reads among `r2` which are valid `RnaRead`s. The reads which are
    /// ignored are the ones which are too short. Typically, for customer data, `r1 = r2 = r3`
    ///
    /// The metric name is probably a misnomer, but by `sequenced_reads`, here we mean `r3`. This
    /// appears under the key `sequenced_reads_count` with the appropriate library type prefix
    /// in the metrics summary json
    ///
    /// There is a related metric, `total_read_pairs` in the metrics summary json which we have
    /// used historically for `r3`. `total_read_pairs` metric was originally computed in this stage,
    /// but has been moved to `ALIGN_AND_COUNT` except for VDJ which is why we have a
    /// `vdj_total_read_pairs` metric in this struct. `total_read_pairs` = `sequenced_reads_count`.
    pub sequenced_reads: CountMetric,

    /// Number of read pairs skipped because it cannot be a valid RnaRead, typically due to
    /// insufficient length. Equal to r2 - r3 (see comment above)
    pub unprocessed_read_pairs: i64,

    /// See the comment on `sequenced_reads`. Only reported for VDJ library types
    #[json_report(skip)]
    pub vdj_total_read_pairs: i64,

    /// Total read pairs per library
    #[json_report(skip)]
    pub total_read_pairs_per_library: TxHashMap<u16, i64>,

    /// Fraction of outstanding unknown feature barcode sequences
    #[json_report(block)]
    pub unknown_feature_bcs: Option<TxHashMap<String, f64>>,

    /// Metrics collected from BAM reads.
    #[json_report(inline)]
    pub(crate) bam_metrics: Option<BamReadMetrics>,

    /// Metrics collected from trimming long reads.
    #[json_report(inline)]
    pub(crate) read_trimming_metrics: Option<ReadTrimmingMetrics>,

    /// Observed and inferred properties of the presumed sequencing platform.
    #[json_report(inline)]
    pub(super) platform: Option<SequencerPlatformMetrics>,
}

impl MakeShardMetrics {
    /// Emit total_read_pairs_per_library without the default _count suffix.
    fn extra_reports(&self) -> JsonReporter {
        let mut metrics: JsonReporter = self
            .total_read_pairs_per_library
            .iter()
            .map(|(library_id, count)| {
                (format!("{library_id}_total_read_pairs_per_library"), count)
            })
            .collect();

        if self.vdj_total_read_pairs > 0 {
            metrics.insert("total_read_pairs", self.vdj_total_read_pairs);
        }
        metrics
    }

    pub fn sequencing_metrics_for_fastq(&self, fastq_id: String) -> SequencingMetrics {
        // Only populate multi-part barcode metrics if both GEM and probe barcode are present
        let (q30_gem, q30_probe) = match self.bc_bases_with_q30_in.inner() {
            Some(BarcodeConstruct::GelBeadAndProbe(c)) => (Some(c.gel_bead), Some(c.probe)),
            _ => (None, None),
        };

        SequencingMetrics {
            fastq_id,
            number_of_reads: self.sequenced_reads.count() as usize,
            q30_barcode: Some(self.bc_bases_with_q30),
            q30_gem_barcode: q30_gem,
            q30_probe_barcode: q30_probe,
            q30_umi: Some(self.umi_bases_with_q30),
            q30_read1: Some(self.read_bases_with_q30),
            unprocessed_reads: self.unprocessed_read_pairs as usize,
            q30_read2: self.read2_bases_with_q30,
            sequencing_platform: None,
            read_trimming_metrics: self.read_trimming_metrics.clone(),
        }
    }
    /// Record unknown feature-barcode sequences that account for at least
    /// `min_frac` of a library's reads.
    ///
    /// `library_id` selects the read-pair denominator from
    /// `total_read_pairs_per_library`. When it matches no known library the
    /// call is a no-op apart from a diagnostic on stderr.
    pub fn report_unknown_fbc(
        &mut self,
        library_id: u16,
        hist: &SimpleHistogram<String>,
        min_frac: f64,
    ) {
        // Report unknown feature barcode sequences that represent a non-trivial fraction of reads per library.
        if let Some(total_read_pairs) = self.total_read_pairs_per_library.get(&library_id) {
            for (seq, read_count) in hist {
                let frac_reads: f64 = read_count.count() as f64 / *total_read_pairs as f64;
                if frac_reads >= min_frac {
                    self.unknown_feature_bcs
                        .get_or_insert_default()
                        .insert(seq.clone(), frac_reads);
                }
            }
        } else {
            eprintln!("No total read pairs data available for library: {library_id}");
        }
    }
}
#[derive(Clone, Debug, Default, Serialize, Deserialize, JsonReport)]
pub(super) struct SequencerPlatformMetrics {
    /// The number of :-separated components in the fastq ID header.
    fastq_id_components: usize,
    /// The sequencing platform, if we were able to uniquely infer it from headers.
    inferred_platform: Option<SequencingPlatform>,
}

impl SequencerPlatformMetrics {
    pub fn from_fastq_id(id: &[u8]) -> Self {
        let fastq_id_components = id.iter().filter(|&&c| c == b':').count() + 1;

        static ID_PATTERNS: LazyLock<Vec<(SequencingPlatform, Regex)>> = LazyLock::new(|| {
            vec![
                (
                    SequencingPlatform::Illumina,
                    // <instrument>:<run number>:<flowcell ID>:<lane>:<tile>:<x-pos>:<y-pos>
                    Regex::new(r"^[a-zA-Z0-9_]*:\d*:[a-zA-Z0-9]*:\d*:\d*:\d*:\d*(?: |$)").unwrap(),
                ),
                (
                    SequencingPlatform::Ultima,
                    // <instrument id>:<run id>:<wafer id>:<chuck>:<camera>:<ring>:<tile>:<x-pos>:<y-pos>:<segment-num>:<first-flow-signal>:<filtered>:RSQ
                    Regex::new(r"^[a-zA-Z0-9]*:\d*:[a-zA-Z0-9]*:\d*:\d*:\d*:\d*:\d*:\d*:\d*:\d*:[YN]:[0-9\.]*:[ACTG]*:[A-Z]*:\d*(?: |$)")
                        .unwrap(),
                ),
            ]
        });

        let inferred_platform = ID_PATTERNS
            .iter()
            .filter_map(|(platform, re)| re.is_match(id).then_some(*platform))
            .unique()
            .at_most_one()
            .ok() // if we matched more than one platform, return None
            .flatten();
        Self {
            fastq_id_components,
            inferred_platform,
        }
    }
}

impl Metric for SequencerPlatformMetrics {
    fn merge(&mut self, other: Self) {
        // Keep whichever FASTQ ID component count is higher.
        // TODO: this is arbitrary. It would be nice if we could report a value
        // per fastq, but telemetry does not support this currently.
        self.fastq_id_components = self.fastq_id_components.max(other.fastq_id_components);
        // We'll probably only ever have one of these...
        self.inferred_platform = self.inferred_platform.max(other.inferred_platform);
    }
}

/// Per-chunk histograms accumulated by the make-shard metrics visitor:
/// per-segment valid-barcode counts and R1 lengths. Both are bounded by the
/// barcode whitelists and read lengths, so merging them across chunks takes
/// bounded memory. `PartialEq` compares the underlying `SimpleHistogram`s by content
/// (order-independent `HashMap` equality), used by the align-first fidelity
/// guard to compare parallel-merged output logically.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MakeShardHistograms {
    pub(super) valid_bc_segment_counts: BarcodeConstruct<SimpleHistogram<BcSegSeq>>,
    pub(super) r1_lengths: SimpleHistogram<usize>,
}

impl MakeShardHistograms {
    /// Create empty histograms, shaped to the given barcode construct.
    pub fn new(barcode_construct: BarcodeConstruct<()>) -> Self {
        MakeShardHistograms {
            r1_lengths: SimpleHistogram::default(),
            valid_bc_segment_counts: barcode_construct.map(|()| SimpleHistogram::default()),
        }
    }

    /// Merge another instance into this one (per-key histogram sums).
    pub fn merge(&mut self, other: Self) {
        // NOTE: The functions new() and merge() look eerily similar to the
        // `Metric` trait. However` valid_bc_segment_counts` require a context
        // to define a `new()`. We expand the fields in the struct here explicitly
        // so that the compiler will remind you to update this function when
        // adding/removing fields from the struct.
        //
        // TODO: `Metric` can be defined for `Option<BarcodeConstruct<Metric>>`
        // in which case we can derive the trait
        let MakeShardHistograms {
            valid_bc_segment_counts,
            r1_lengths,
        } = other;
        self.r1_lengths.merge(r1_lengths);
        self.valid_bc_segment_counts
            .as_mut_ref()
            .zip(valid_bc_segment_counts)
            .iter()
            .for_each(|(this, that)| this.merge(that));
    }
    fn observe(&mut self, rna_read: &RnaRead) {
        if let Some(r1) = rna_read.seq(WhichRead::R1) {
            self.r1_lengths.observe(&r1.len());
        }
        rna_read
            .segmented_barcode
            .segments()
            .zip(self.valid_bc_segment_counts.as_mut_ref())
            .iter()
            .for_each(|(segment, hist)| {
                if segment.is_valid() {
                    hist.observe_owned(*segment.sequence());
                }
            });
    }
}

martian_filetype!(UnknownFbcCountsFile, "ufc");

/// Unknown feature-barcode sequence counts in ascending sequence order.
pub type UnknownFbcCountsFormat = SortedCountsFile<UnknownFbcCountsFile, String>;

/// Counts of unknown feature-barcode sequences, spilled to disk when large.
pub type UnknownFbcHistogram = SpillingHistogram<UnknownFbcCountsFile, String>;

/// Creates the [`UnknownFbcHistogram`]s of one chunk's workers.
pub type UnknownFbcHistogramFactory = SpillingHistogramFactory<UnknownFbcCountsFile, String>;

/// Number of distinct unknown feature-barcode sequences that each
/// [`MakeShardMetricsAccum`] holds in memory before writing them to disk.
const MAX_UNKNOWN_FBCS_IN_MEMORY: usize = 500_000;

/// Create the factory for one chunk's unknown feature-barcode histograms, whose
/// sorted runs are written to paths starting with `run_path_prefix`.
pub fn unknown_fbc_histogram_factory(run_path_prefix: PathBuf) -> UnknownFbcHistogramFactory {
    SpillingHistogramFactory::new(MAX_UNKNOWN_FBCS_IN_MEMORY, run_path_prefix)
}

/// Write the unknown feature-barcode counts to `path` in ascending sequence
/// order. Returns `None` without creating a file when there are no counts.
pub fn finish_unknown_fbc_counts(
    counts: UnknownFbcHistogram,
    path: &Path,
) -> Result<Option<UnknownFbcCountsFormat>> {
    if counts.is_empty() {
        return Ok(None);
    }
    counts.finish(path).map(Some)
}

/// Sum the unknown feature-barcode counts of each library type across the
/// chunk files and keep the `n` most common sequences per library type.
///
/// Each item is one chunk's library type and its file, `None` when the chunk
/// has no unknown sequences. Every library type present in `chunk_files` gets
/// an entry, which is empty when none of its chunks have a file. The result equals merging every
/// chunk into one `SimpleHistogram` per library type and calling `top_n(n)`,
/// including its tie-break towards the greater sequence. Memory is bounded by
/// the number of files and `n`, not by the number of distinct sequences.
pub fn top_unknown_fbcs_per_library(
    chunk_files: impl IntoIterator<Item = (LibraryType, Option<UnknownFbcCountsFormat>)>,
    n: usize,
) -> Result<TxHashMap<LibraryType, SimpleHistogram<String>>> {
    chunk_files
        .into_iter()
        .into_group_map()
        .into_iter()
        .map(|(library_type, files)| {
            let files: Vec<_> = files.into_iter().flatten().collect();
            let mut hist = SimpleHistogram::default();
            for (seq, count) in top_n_sorted_counts(&files, n)? {
                hist.insert(seq, count as i64);
            }
            Ok((library_type, hist))
        })
        .collect()
}

#[derive(Debug)]
pub struct MakeShardMetricsAccum {
    pub metrics: MakeShardMetrics,
    pub histograms: MakeShardHistograms,
    /// Counts of feature-barcode sequences that matched a feature pattern but
    /// no single feature. Unlike `histograms`, the number of distinct sequences
    /// is not bounded by a whitelist, so these counts spill to disk, are
    /// written per chunk with [`SpillingHistogram::finish`], and are reduced
    /// across chunks with [`top_unknown_fbcs_per_library`].
    pub unknown_feature_bcs: UnknownFbcHistogram,
    pub feature_counts: Vec<i64>,
    library_id: u16,
}

impl MakeShardMetricsAccum {
    /// Create an empty accumulator whose unknown feature-barcode histogram is
    /// created by `unknown_fbcs`. Accumulators that will be merged must share
    /// one factory.
    pub fn new(
        feature_count: usize,
        library_id: u16,
        chemistry_def: &ChemistryDef,
        unknown_fbcs: &UnknownFbcHistogramFactory,
    ) -> Self {
        let mut metrics = MakeShardMetrics::default();
        // Handle edge case where a library has no read counts (possibly because it wasn't sequenced
        // far enough to have a parseable read) and so would not be initialized with a count.
        metrics.total_read_pairs_per_library.insert(library_id, 0);
        Self {
            metrics,
            histograms: MakeShardHistograms::new(chemistry_def.barcode_construct().map(|_| ())),
            unknown_feature_bcs: unknown_fbcs.create(),
            feature_counts: vec![0i64; feature_count],
            library_id,
        }
    }

    pub fn merge(&mut self, rhs: Self) -> Result<()> {
        self.metrics.merge(rhs.metrics);
        self.histograms.merge(rhs.histograms);
        self.unknown_feature_bcs.merge(rhs.unknown_feature_bcs)?;
        self.feature_counts
            .iter_mut()
            .zip_eq(rhs.feature_counts)
            .for_each(|(x, y)| *x += y);
        assert_eq!(self.library_id, rhs.library_id);
        Ok(())
    }
}

impl par_proc::Merge for MakeShardMetricsAccum {
    fn merge(&mut self, other: Self) -> Result<()> {
        MakeShardMetricsAccum::merge(self, other)
    }
}

pub struct MakeShardMetricProc {
    feature_extractor: Option<Arc<FeatureExtractor>>,
    pub feature_count: usize,
}

/// Reports which canonical bases have a sufficiently long consecutive run.
///
/// A single traversal tracks the current run and records results in A/C/G/T
/// order.
#[inline]
fn homopolymer_flags(seq: &[u8]) -> [bool; 4] {
    let mut flags = [false; 4];
    let mut current_base = 0u8;
    let mut run_length = 0usize;

    for &base in seq {
        if base == current_base {
            run_length += 1;
        } else {
            current_base = base;
            run_length = 1;
        }

        if run_length >= HOMOPOLYMER_LENGTH {
            match base {
                b'A' => flags[0] = true,
                b'C' => flags[1] = true,
                b'G' => flags[2] = true,
                b'T' => flags[3] = true,
                _ => {}
            }
        }
    }

    flags
}

impl MakeShardMetricProc {
    pub fn new(reference: Option<FeatureReference>) -> Result<Self> {
        let feature_extractor = reference
            .map(|reference| FeatureExtractor::new(Arc::new(reference), None))
            .transpose()?
            .map(Arc::new);
        Ok(Self::with_extractor(feature_extractor))
    }

    /// Create a visitor that matches feature barcodes with `feature_extractor`,
    /// which may be shared with other users of the same feature reference.
    pub fn with_extractor(feature_extractor: Option<Arc<FeatureExtractor>>) -> Self {
        let feature_count = feature_extractor
            .as_ref()
            .map_or(0, |extractor| extractor.reference().feature_defs.len());
        MakeShardMetricProc {
            feature_extractor,
            feature_count,
        }
    }

    /// Accumulate the metrics of one processed read. Fails only if unknown
    /// feature-barcode counts cannot be written to disk.
    pub fn visit_processed_read(
        &self,
        rna_read: &RnaRead,
        accum: &mut MakeShardMetricsAccum,
    ) -> Result<()> {
        // Perfect-homopolymer flags for [A, C, G, T], present in R1 or R2.
        let homopolymer = {
            let mut flags = homopolymer_flags(rna_read.r1_seq());
            if let Some(r2) = rna_read.r2_seq() {
                let r2_flags = homopolymer_flags(r2);
                for i in 0..4 {
                    flags[i] |= r2_flags[i];
                }
            }
            flags
        };

        let read_metrics = MakeShardMetrics {
            bc_N_bases: frac_n_bases(rna_read.raw_bc_construct_seq().flat_iter()),
            umi_N_bases: frac_n_bases(rna_read.raw_umi_seq()),
            read_N_bases: frac_n_bases(rna_read.r1_seq()),
            read2_N_bases: rna_read.r2_seq().map(frac_n_bases),
            i1_N_bases: rna_read.raw_illumina_i1_seq().map(frac_n_bases),
            i2_N_bases: rna_read.raw_illumina_i2_seq().map(frac_n_bases),

            bc_bases_with_q30: frac_q30_bases(rna_read.raw_bc_construct_qual().flat_iter()),
            bc_bases_with_q30_in: rna_read.raw_bc_construct_qual().map(frac_q30_bases).into(),
            umi_bases_with_q30: frac_q30_bases(rna_read.raw_umi_qual()),
            read_bases_with_q30: frac_q30_bases(rna_read.r1_qual()),
            read2_bases_with_q30: rna_read.r2_qual().map(frac_q30_bases),
            i1_bases_with_q30: rna_read.raw_illumina_i1_qual().map(frac_q30_bases),
            i2_bases_with_q30: rna_read.raw_illumina_i2_qual().map(frac_q30_bases),

            A_perfect_homopolymer: homopolymer[0].into(),
            C_perfect_homopolymer: homopolymer[1].into(),
            G_perfect_homopolymer: homopolymer[2].into(),
            T_perfect_homopolymer: homopolymer[3].into(),

            good_umi: rna_read.umi().is_valid().into(),
            has_n_barcode_property: rna_read
                .raw_bc_construct_seq()
                .iter()
                .any(|s| s.has_n())
                .into(),
            has_n_umi_property: rna_read.umi().sseq().has_n().into(),
            homopolymer_barcode_property: rna_read
                .raw_bc_construct_seq()
                .iter()
                .any(|s| s.is_homopolymer())
                .into(),
            homopolymer_umi_property: rna_read.umi().sseq().is_homopolymer().into(),
            polyt_suffix_umi_property: rna_read
                .umi()
                .sseq()
                .has_polyt_suffix(UMI_POLYT_SUFFIX_LENGTH)
                .into(),
            miss_whitelist_barcode_property: (!rna_read.barcode_is_valid()).into(),
            sequenced_reads: 1.into(),
            vdj_total_read_pairs: i64::from(rna_read.library_type.is_vdj()),
            // Optimization - manually merge this below to avoid allocating a hashmap for every read.
            total_read_pairs_per_library: TxHashMap::default(),
            bam_metrics: None,
            read_trimming_metrics: None,
            unknown_feature_bcs: None,

            unprocessed_read_pairs: 0,
            platform: None,
        };
        accum.metrics.merge(read_metrics);
        *accum
            .metrics
            .total_read_pairs_per_library
            .get_mut(&accum.library_id)
            .unwrap() += 1;
        accum.histograms.observe(rna_read);

        // collect initial feature barcode counts
        if let Some(res) = self
            .feature_extractor
            .as_ref()
            .and_then(|e| e.match_read(rna_read))
        {
            if res.ids.len() == 1 {
                accum.feature_counts[res.ids[0].0] += 1;
            } else {
                let raw_feature_bc = String::from_utf8(res.barcode).unwrap();
                accum.unknown_feature_bcs.observe_owned(raw_feature_bc)?;
            }
        }
        Ok(())
    }
}

/// Compute the fraction of 'N' bases in the input sequence
/// as a PercentMetric
#[inline(always)]
fn frac_n_bases<C, D>(seq: D) -> PercentMetric
where
    C: Borrow<u8>,
    D: IntoIterator<Item = C>,
{
    let mut result = PercentMetric::default();
    for base in seq {
        result.increment(*base.borrow() == b'N');
    }
    result
}

/// Compute the fraction of Q30 bases in the input sequence
/// quality as a PercentMetric
/// Only bases with quality > 2 is counted in the denominator
fn frac_q30_bases<C, D>(qual: D) -> PercentMetric
where
    C: Borrow<u8>,
    D: IntoIterator<Item = C>,
{
    let mut num = 0;
    let mut den = 0;
    for q in qual {
        let q = *q.borrow();
        if q > 2 + ILLUMINA_QUAL_OFFSET {
            den += 1;
            if q >= 30 + ILLUMINA_QUAL_OFFSET {
                num += 1;
            }
        }
    }
    (num, den).into()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::barcode_sort::ReadTrimmingMetrics;
    #[test]
    fn test_sequencing_metrics_includes_trimming() {
        let m = MakeShardMetrics {
            read_trimming_metrics: Some(ReadTrimmingMetrics::default()),
            ..Default::default()
        };
        let seq = m.sequencing_metrics_for_fastq("test_fastq".to_string());
        assert!(seq.read_trimming_metrics.is_some());
    }

    fn unknown_fbc_hist(items: &[(&str, i64)]) -> SimpleHistogram<String> {
        let mut hist = SimpleHistogram::default();
        for &(seq, count) in items {
            hist.observe_by_owned(seq.to_string(), count);
        }
        hist
    }

    /// Write the counts in `hist` through a `SpillingHistogram` that spills
    /// every two distinct sequences, or nothing when `hist` is empty.
    fn write_unknown_fbc_counts_spilling(
        hist: &SimpleHistogram<String>,
        dir: &Path,
        name: &str,
    ) -> Result<Option<UnknownFbcCountsFormat>> {
        let mut spilling = SpillingHistogram::new(2, dir.join(format!("{name}_run")));
        for (seq, count) in hist.iter().sorted() {
            for _ in 0..count.count() {
                spilling.observe_owned(seq.clone())?;
            }
        }
        finish_unknown_fbc_counts(spilling, &dir.join(name))
    }

    #[test]
    fn test_finish_unknown_fbc_counts_empty_writes_nothing() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let counts = SpillingHistogram::new(2, dir.path().join("run"));
        assert!(finish_unknown_fbc_counts(counts, &dir.path().join("out"))?.is_none());
        assert_eq!(std::fs::read_dir(dir.path())?.count(), 0);
        Ok(())
    }

    #[test]
    fn test_top_unknown_fbcs_matches_in_memory_top_n() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let crispr = LibraryType::Crispr;
        let antibody = LibraryType::Antibody;
        let custom = LibraryType::Custom;
        // Sequences repeat across chunks so their counts must be summed before
        // ranking; "AAA" only reaches the top after summing. Several sequences
        // tie at the cut-off count, so the tie-break decides membership.
        let chunks = [
            (
                crispr,
                unknown_fbc_hist(&[("AAA", 2), ("CCC", 5), ("GGG", 3), ("TTT", 3)]),
            ),
            (
                crispr,
                unknown_fbc_hist(&[("AAA", 4), ("ACG", 3), ("GGG", 1), ("TGA", 3)]),
            ),
            (crispr, unknown_fbc_hist(&[])),
            (
                crispr,
                unknown_fbc_hist(&[("AAA", 1), ("CAT", 3), ("CCC", 1)]),
            ),
            (
                antibody,
                unknown_fbc_hist(&[("AAA", 9), ("GTA", 1), ("TTT", 1)]),
            ),
            (antibody, unknown_fbc_hist(&[("GTA", 1), ("CTA", 2)])),
            // A library type whose chunks have no unknown sequences still gets
            // an (empty) entry.
            (custom, unknown_fbc_hist(&[])),
            (custom, unknown_fbc_hist(&[])),
        ];

        let mut files = Vec::new();
        let mut expected: TxHashMap<LibraryType, SimpleHistogram<String>> = TxHashMap::default();
        for (i, (library_type, hist)) in chunks.iter().enumerate() {
            let file = write_unknown_fbc_counts_spilling(hist, dir.path(), &i.to_string())?;
            files.push((*library_type, file));
            expected
                .entry(*library_type)
                .or_default()
                .merge(hist.clone());
        }

        for n in [0, 1, 2, 3, 4, 5, 100] {
            let actual = top_unknown_fbcs_per_library(files.iter().cloned(), n)?;
            let expected: TxHashMap<_, _> =
                expected.iter().map(|(k, v)| (*k, v.top_n(n))).collect();
            assert_eq!(actual, expected, "n = {n}");
            assert!(actual[&custom].is_empty());
        }
        Ok(())
    }

    fn check_fastq_id(
        id: &[u8],
        expected_components: usize,
        expected_platform: Option<SequencingPlatform>,
    ) {
        let metrics = SequencerPlatformMetrics::from_fastq_id(id);
        assert_eq!(
            metrics.fastq_id_components,
            expected_components,
            "Header {:?}: expected {} ID components, got {}",
            String::from_utf8_lossy(id),
            expected_components,
            metrics.fastq_id_components
        );
        assert_eq!(
            metrics.inferred_platform,
            expected_platform,
            "Header {:?}: expected platform {:?}, got {:?}",
            String::from_utf8_lossy(id),
            expected_platform,
            metrics.inferred_platform
        );
    }

    #[test]
    fn test_from_fastq_header() {
        // Illumina headers
        check_fastq_id(
            b"D000684:840:HFCNFBCXY:1:1101:4266:2693",
            7,
            Some(SequencingPlatform::Illumina),
        );

        // Production Ultima headers
        check_fastq_id(
            b"V143:442353:442353:442353:0:2:1:187:11:1:990:N:0.872:CTCAGCATA:NA:1286",
            16,
            Some(SequencingPlatform::Ultima),
        );

        // Unrecognized formats
        check_fastq_id(b"UNKNOWN_FORMAT_READ_12345", 1, None);
        check_fastq_id(b"", 1, None);
        check_fastq_id(b"INST:1:FLOWCELL:1:2", 5, None);
        check_fastq_id(b"read.123.something/1", 1, None);
        check_fastq_id(b"A:B:C", 3, None);
    }
}
