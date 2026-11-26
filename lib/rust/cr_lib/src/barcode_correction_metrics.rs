use anyhow::Result;
use barcode::{BarcodeConstructMetric, BarcodeSegmentState, SegmentedBarcode};
use cr_types::{LibraryType, MetricsFile, PerLibrarySortedBarcodeCounts, RnaRead};
use itertools::Itertools;
use json_report_derive::JsonReport;
use martian::MartianRover;
use martian_derive::martian_filetype;
use martian_filetypes::bin_file::BinaryFormat;
use metric::{CountMetric, JsonReport as _, Metric, PercentMetric, TxHashMap};
use metric_derive::Metric;
use serde::{Deserialize, Serialize};
use stats::effective_diversity;

/// The metrics associated with BarcodeCorrection.
#[derive(Clone, Default, Serialize, Deserialize, Metric, JsonReport)]
pub struct InnerBarcodeCorrectionMetrics {
    /// Fraction of corrected barcodes.
    corrected_bc: PercentMetric,
    /// Fraction of corrected barcodes in each segment.
    corrected_bc_in: BarcodeConstructMetric<PercentMetric>,
    /// Fraction of good barcodes after correction.
    good_bc: PercentMetric,
    /// Fraction of good barcodes after correction in each segment.
    good_bc_in: BarcodeConstructMetric<PercentMetric>,
    /// Fraction of barcodes that could not be corrected, because the correction was ambiguous.
    ambiguous_bc_in: BarcodeConstructMetric<PercentMetric>,
    /// Fraction of barcodes that could not be corrected, because the correction was an indel.
    indel_bc_in: BarcodeConstructMetric<PercentMetric>,
    /// Fraction of barcodes that could not be corrected, because the molecule has unusual structure.
    unusual_bc_in: BarcodeConstructMetric<PercentMetric>,
}

impl InnerBarcodeCorrectionMetrics {
    /// Return a new BarcodeCorrectionMetrics initialized with the specified number of valid read pairs.
    pub fn with_valid(
        num_valid_read_pairs: i64,
        num_valid_segments: BarcodeConstructMetric<CountMetric>,
    ) -> Self {
        InnerBarcodeCorrectionMetrics {
            corrected_bc: (0, num_valid_read_pairs).into(),
            corrected_bc_in: num_valid_segments.map(|x| PercentMetric::from_parts(0.into(), x)),
            good_bc: (num_valid_read_pairs, num_valid_read_pairs).into(),
            good_bc_in: num_valid_segments.map(|x| PercentMetric::from_parts(x, x)),
            ambiguous_bc_in: num_valid_segments.map(|x| PercentMetric::from_parts(0.into(), x)),
            indel_bc_in: num_valid_segments.map(|x| PercentMetric::from_parts(0.into(), x)),
            unusual_bc_in: num_valid_segments.map(|x| PercentMetric::from_parts(0.into(), x)),
        }
    }
}

#[derive(Clone, Default, Serialize, Deserialize, Metric)]
pub struct BarcodeCorrectionMetrics(pub TxHashMap<LibraryType, InnerBarcodeCorrectionMetrics>);

impl BarcodeCorrectionMetrics {
    pub fn with_valid(
        library_type: LibraryType,
        num_valid_read_pairs: i64,
        num_valid_segments: BarcodeConstructMetric<CountMetric>,
    ) -> Self {
        let mut m = TxHashMap::default();
        m.insert(
            library_type,
            InnerBarcodeCorrectionMetrics::with_valid(num_valid_read_pairs, num_valid_segments),
        );
        BarcodeCorrectionMetrics(m)
    }

    /// Visit reads and record barcode correction metrics.
    ///
    /// This visitor visits only uncorrected invalid barcodes, so the barcode is
    /// valid now if and only if it was corrected. Every metric derives solely
    /// from the read's [`SegmentedBarcode`] state, so this delegates to
    /// [`Self::visit_corrected_barcode`].
    pub fn visit_processed_read(&mut self, read: &mut RnaRead) {
        self.visit_corrected_barcode(read.library_type, &read.segmented_barcode);
    }

    /// Record barcode-correction metrics from a post-correction
    /// [`SegmentedBarcode`].
    ///
    /// Every field derives solely from the barcode's per-segment
    /// [`BarcodeSegmentState`], so this is the shared implementation behind both
    /// entry points: [`Self::visit_processed_read`], which holds a full
    /// [`RnaRead`], and align-first's read-free rescue path, which reconstructs
    /// the corrected barcode from a count-free candidate list plus the count
    /// prior without ever materializing an [`RnaRead`].
    pub fn visit_corrected_barcode(
        &mut self,
        library_type: LibraryType,
        segmented_barcode: &SegmentedBarcode,
    ) {
        let metrics = InnerBarcodeCorrectionMetrics {
            corrected_bc: segmented_barcode.is_valid().into(),
            corrected_bc_in: segmented_barcode
                .segments()
                .map(|seg| {
                    PercentMetric::from(seg.state == BarcodeSegmentState::ValidAfterCorrection)
                })
                .into(),
            good_bc: segmented_barcode.is_valid().into(),
            good_bc_in: segmented_barcode
                .segments_valid()
                .map(PercentMetric::from)
                .into(),
            ambiguous_bc_in: segmented_barcode
                .segments()
                .map(|seg| PercentMetric::from(seg.state == BarcodeSegmentState::InvalidAmbiguous))
                .into(),
            indel_bc_in: segmented_barcode
                .segments()
                .map(|seg| PercentMetric::from(seg.state == BarcodeSegmentState::InvalidIndel))
                .into(),
            unusual_bc_in: segmented_barcode
                .segments()
                .map(|seg| PercentMetric::from(seg.state == BarcodeSegmentState::InvalidStructure))
                .into(),
        };

        self.0.entry(library_type).or_default().merge(metrics);
    }
}

martian_filetype! { BarcodeCorrectionMetricsFiletype, "bcm" }
pub type BarcodeCorrectionMetricsFormat =
    BinaryFormat<BarcodeCorrectionMetricsFiletype, BarcodeCorrectionMetrics>;

/// Barcode diversity metrics
#[derive(JsonReport)]
pub(super) struct BarcodeDiversityMetrics {
    /// Number of barcodes detected
    pub barcodes_detected: usize,

    /// Effective barcode diversity
    pub effective_barcode_diversity: f64,
}

/// Build the barcode-correction `summary` metrics file.
///
/// Given the merged per-library correction metrics (the valid-read seed folded
/// together with every chunk's invalid-read contributions) and the final corrected
/// barcode counts, emit the `summary` JSON: correction fractions keyed by
/// library-type prefix (VDJ as `vdj`) plus [`BarcodeDiversityMetrics`] over the
/// final barcode universe. Shared by `BARCODE_CORRECTION::join` (sort-first) and
/// `RESCUE_SHUNTED_READS::join` (align-first) so the metric keys, VDJ prefixing,
/// diversity calculation, and schema stay identical across correction modes.
pub(super) fn build_correction_summary(
    rover: &MartianRover,
    metrics: BarcodeCorrectionMetrics,
    corrected_barcode_counts: &PerLibrarySortedBarcodeCounts,
) -> Result<MetricsFile> {
    let keyed_metrics: TxHashMap<_, _> = metrics
        .0
        .into_iter()
        .map(|(lib_type, v)| {
            if lib_type.is_vdj() {
                (Some("vdj"), v)
            } else {
                (lib_type.as_metric_prefix_static(), v)
            }
        })
        .collect();

    let barcode_diversity_metrics: TxHashMap<_, _> = corrected_barcode_counts
        .iter_each_lib()?
        .into_iter()
        .map(|(lib_type, bc_counts)| {
            let mut barcodes_detected: usize = 0;
            let effective_barcode_diversity = bc_counts.process_results(|iter| {
                effective_diversity(iter.map(|(_bc, count)| {
                    barcodes_detected += 1;
                    count as f64
                }))
            })?;
            let key = if lib_type.is_vdj() {
                None
            } else {
                lib_type.as_metric_prefix_static()
            };
            anyhow::Ok((
                key,
                BarcodeDiversityMetrics {
                    barcodes_detected,
                    effective_barcode_diversity,
                },
            ))
        })
        .try_collect()?;

    MetricsFile::from_reporter(
        rover,
        "summary",
        &(keyed_metrics.to_json_reporter() + barcode_diversity_metrics.to_json_reporter()),
    )
}
