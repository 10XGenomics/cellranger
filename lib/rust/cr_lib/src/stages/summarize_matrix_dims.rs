//! Martian stage SUMMARIZE_MATRIX_DIMS
//! Summarize the dimensions of an H5 matrix.

use anyhow::Result;
use cr_h5::CountMatrixFile;
use cr_types::{
    FeatureDef, FeatureReferenceFormat, FeatureType, MetricsFile, PatternAnchoring, ProbeType,
    TargetSetPath,
};
use itertools::{Itertools, chain};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeRead;
use metric::{JsonReporter, join_metric_name};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use strum::IntoEnumIterator;

/// The Martian stage inputs.
#[derive(Clone, Deserialize, MartianStruct)]
pub struct SummarizeMatrixDimsStageInputs {
    /// Metric name prefix
    pub prefix: String,
    /// Feature-barcode matrix
    pub matrix: CountMatrixFile,
    /// Probe set reference CSV for counting gapfill probes
    pub probe_set: Option<TargetSetPath>,
    /// Feature reference used to count features by pattern anchoring
    pub feature_reference: Option<FeatureReferenceFormat>,
}

/// The Martian stage outputs.
#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct SummarizeMatrixDimsStageOutputs {
    /// JSON summary of matrix dimensions
    pub summary: MetricsFile,
}

/// Count features by pattern anchoring for each feature barcode type in the reference.
///
/// Every anchoring is reported for each barcode type present, with zero for those
/// with no matching feature.
fn count_pattern_anchorings(feature_defs: &[FeatureDef], prefix: &str) -> Vec<(String, usize)> {
    let barcode_types: BTreeSet<_> = feature_defs
        .iter()
        .filter_map(|def| match def.feature_type {
            FeatureType::Barcode(barcode_type) => Some(barcode_type),
            _ => None,
        })
        .collect();
    let counts = feature_defs
        .iter()
        .map(|def| (def.feature_type, def.pattern_anchoring()))
        .counts();
    barcode_types
        .into_iter()
        .flat_map(|barcode_type| {
            let feature_type = FeatureType::Barcode(barcode_type);
            PatternAnchoring::iter().map(move |anchoring| (feature_type, anchoring))
        })
        .map(|(feature_type, anchoring)| {
            let name = format!("{prefix}_feature_type_{}_count", anchoring.metric_name());
            let count = counts.get(&(feature_type, anchoring)).copied().unwrap_or(0);
            (join_metric_name(feature_type, &name), count)
        })
        .collect()
}

/// Martian stage SUMMARIZE_MATRIX_DIMS
pub struct SummarizeMatrixDims;

#[make_mro(mem_gb = 2, volatile = strict)]
impl MartianMain for SummarizeMatrixDims {
    type StageInputs = SummarizeMatrixDimsStageInputs;
    type StageOutputs = SummarizeMatrixDimsStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let dims = args.matrix.load_dimensions()?;
        let feature_type_counts = args.matrix.load_feature_type_counts()?;

        let prefix = &args.prefix;
        let gapfill_probes_count = if let Some(probe_set) = args.probe_set {
            assert_eq!(prefix, "raw_probe_matrix");
            let count = probe_set
                .read(None)?
                .into_iter()
                .filter(|x| {
                    matches!(
                        x.probe_type,
                        ProbeType::PairedGapAlign | ProbeType::UnpairedGapAlign
                    )
                })
                .count();
            Some((format!("{prefix}_gapfill_probes_count"), count))
        } else {
            None
        };
        let pattern_anchoring_counts = args
            .feature_reference
            .map(|feature_reference| -> Result<_> {
                Ok(count_pattern_anchorings(
                    &feature_reference.read()?.feature_defs,
                    prefix,
                ))
            })
            .transpose()?
            .unwrap_or_default();
        let metrics: JsonReporter = chain!(
            [
                (format!("{prefix}_features_count"), dims.num_features),
                (format!("{prefix}_barcodes_count"), dims.num_barcodes),
                (
                    format!("{prefix}_nonzero_entries_count"),
                    dims.num_non_zeros,
                ),
            ],
            feature_type_counts
                .into_iter()
                .filter(|(feature_type, _)| *feature_type != FeatureType::Peaks)
                .map(|(feature_type, count)| {
                    (
                        join_metric_name(feature_type, &format!("{prefix}_feature_type_count")),
                        count,
                    )
                }),
            gapfill_probes_count,
            pattern_anchoring_counts,
        )
        .collect();

        Ok(SummarizeMatrixDimsStageOutputs {
            summary: MetricsFile::from_reporter(&rover, "summary", &metrics)?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cr_types::FeatureBarcodeType;
    use fastq_set::WhichRead;
    use std::collections::HashMap;

    fn feature_def(feature_type: FeatureType, pattern: &str) -> FeatureDef {
        FeatureDef {
            index: 0,
            id: String::new(),
            name: String::new(),
            genome: "".into(),
            sequence: String::new(),
            pattern: pattern.to_string(),
            read: WhichRead::R2,
            feature_type,
            tags: HashMap::new(),
        }
    }

    #[test]
    fn test_count_pattern_anchorings() {
        let crispr = FeatureType::Barcode(FeatureBarcodeType::Crispr);
        let antibody = FeatureType::Barcode(FeatureBarcodeType::Antibody);
        let defs = [
            feature_def(crispr, "^(BC)"),
            feature_def(crispr, "^(BC)"),
            feature_def(crispr, "^AC(BC)"),
            feature_def(crispr, "TTCCAGCTTAGCTCTTAAAC(BC)"),
            feature_def(crispr, "(BC)T"),
            feature_def(crispr, "^(BC)x"),
            feature_def(antibody, "(BC)"),
            feature_def(antibody, "5P(BC)"),
            feature_def(FeatureType::Gene, "^(BC)"),
        ];
        let counts: HashMap<_, _> = count_pattern_anchorings(&defs, "raw_matrix")
            .into_iter()
            .collect();
        let expected = HashMap::from([
            ("CRISPR_raw_matrix_feature_type_5p_pos1_anchored_count", 2),
            (
                "CRISPR_raw_matrix_feature_type_5p_pos2plus_anchored_count",
                1,
            ),
            ("CRISPR_raw_matrix_feature_type_seq_anchored_count", 2),
            ("CRISPR_raw_matrix_feature_type_untethered_count", 0),
            ("CRISPR_raw_matrix_feature_type_other_count", 1),
            ("ANTIBODY_raw_matrix_feature_type_5p_pos1_anchored_count", 1),
            (
                "ANTIBODY_raw_matrix_feature_type_5p_pos2plus_anchored_count",
                0,
            ),
            ("ANTIBODY_raw_matrix_feature_type_seq_anchored_count", 0),
            ("ANTIBODY_raw_matrix_feature_type_untethered_count", 1),
            ("ANTIBODY_raw_matrix_feature_type_other_count", 0),
        ]);
        let expected: HashMap<_, _> = expected
            .into_iter()
            .map(|(name, count)| (name.to_string(), count))
            .collect();
        assert_eq!(counts, expected);
    }
}
