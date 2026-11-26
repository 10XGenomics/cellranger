//! barcode_extensions
#![deny(missing_docs)]

use barcode::{
    BarcodeConstruct, BarcodeCorrector, BcSegSeq, CorrectSubNotIndel, Posterior, Whitelist,
    WhitelistSpec,
};
use cr_types::BarcodeExtraction;
use metric::SimpleHistogram;
use std::ops::Range;

#[cfg(feature = "tenx_internal")]
mod internal;
#[cfg(feature = "tenx_source_available")]
mod stubs;

#[cfg(feature = "tenx_internal")]
pub use self::internal::*;
#[cfg(feature = "tenx_source_available")]
pub use self::stubs::*;

/// Gel-bead whitelist names whose correction uses the count-only
/// [`CorrectSubNotIndel`] strategy rather than the quality-weighted `Posterior`.
const FLEX_V2_GEL_BEAD_WHITELISTS: [&str; 2] = ["737K-flex-v2", "737K-flex-v2-pd1"];

/// Whether a gel-bead whitelist uses the count-only [`CorrectSubNotIndel`] strategy.
fn is_flex_v2_gel_bead(name: Option<&str>) -> bool {
    name.is_some_and(|n| FLEX_V2_GEL_BEAD_WHITELISTS.contains(&n))
}

/// Which kernel corrects a barcode segment's deferred (non-exact) candidates.
#[derive(Clone, Copy, PartialEq, Eq)]
enum CorrectionStrategy {
    /// Quality-weighted `Posterior` corrector.
    Posterior,
    /// Count-only one-edit [`CorrectSubNotIndel`] kernel.
    SubNotIndel,
}

/// The per-segment deferred-correction strategy for this configuration.
///
/// Single source of truth for the flex-v2 / variable-multiplexing-barcode dispatch
/// that both corrector construction ([`select_barcode_corrector_common`]) and the
/// align-first shunt bit ([`sub_not_indel_segments`]) derive from, so the two cannot
/// drift when a strategy changes. Uses corrector-construction semantics: the probe
/// segment carries [`CorrectSubNotIndel`] under a variable-multiplexing-barcode
/// extraction (matching the corrector actually built), and the segmented spatial
/// constructs are unreachable here.
fn correction_strategies(
    whitelist_spec: BarcodeConstruct<&WhitelistSpec>,
    barcode_extraction: Option<&BarcodeExtraction>,
) -> BarcodeConstruct<CorrectionStrategy> {
    use CorrectionStrategy::{Posterior, SubNotIndel};
    match whitelist_spec {
        BarcodeConstruct::GelBeadOnly(spec) => {
            BarcodeConstruct::GelBeadOnly(if is_flex_v2_gel_bead(spec.whitelist_name()) {
                SubNotIndel
            } else {
                Posterior
            })
        }
        BarcodeConstruct::GelBeadAndProbe(_) => {
            // Both segments share the extraction-driven strategy: a
            // variable-multiplexing-barcode extraction uses the count-only
            // `CorrectSubNotIndel` kernel; otherwise the quality-weighted `Posterior`.
            let strategy = match barcode_extraction {
                None => Posterior,
                Some(BarcodeExtraction::VariableMultiplexingBarcode { .. }) => SubNotIndel,
                Some(BarcodeExtraction::JointBc1Bc2 { .. }) => unreachable!(),
            };
            BarcodeConstruct::new_gel_bead_and_probe(strategy, strategy)
        }
        BarcodeConstruct::SegmentedGelBeadAndSample(_) => whitelist_spec.map(|_| Posterior),
        BarcodeConstruct::SpatialSegmented(_) => unreachable!(),
    }
}

/// Per-segment: is this segment's deferred correction the count-only
/// [`CorrectSubNotIndel`] one-edit kernel, rather than the quality-weighted
/// `Posterior`?
///
/// `ALIGN_FIRST_PROCESS_READS` shunts every non-exact-valid barcode as a read-free
/// candidate list; this bit only selects *which* kernel enumerates and later decides
/// that segment's candidates. The gel-bead bit comes from the shared
/// [`correction_strategies`] dispatch, so it cannot drift from the corrector
/// [`select_barcode_corrector_common`] builds.
///
/// The probe segment is always `false`: even under a variable-multiplexing-barcode
/// extraction (where its corrector is nominally [`CorrectSubNotIndel`]) the probe is
/// resolved by the variable-offset search rather than a single per-segment candidate
/// list, and a fixed-offset probe uses `Posterior`. The probe bit is unused — the
/// caller only consults the gel-bead bit.
pub fn sub_not_indel_segments(
    whitelist_spec: BarcodeConstruct<&WhitelistSpec>,
    barcode_extraction: Option<&BarcodeExtraction>,
) -> BarcodeConstruct<bool> {
    match whitelist_spec {
        BarcodeConstruct::GelBeadOnly(_) => BarcodeConstruct::GelBeadOnly(matches!(
            correction_strategies(whitelist_spec, barcode_extraction).gel_bead(),
            CorrectionStrategy::SubNotIndel
        )),
        BarcodeConstruct::GelBeadAndProbe(_) => {
            let gel_bead = matches!(
                correction_strategies(whitelist_spec, barcode_extraction).gel_bead(),
                CorrectionStrategy::SubNotIndel
            );
            BarcodeConstruct::new_gel_bead_and_probe(gel_bead, false)
        }
        BarcodeConstruct::SegmentedGelBeadAndSample(_) | BarcodeConstruct::SpatialSegmented(_) => {
            whitelist_spec.map(|_| false)
        }
    }
}

/// Return a basic barcode corrector.
fn basic_corrector(
    wl: Whitelist,
    bc_counts: SimpleHistogram<BcSegSeq>,
) -> (BarcodeCorrector, Option<Range<usize>>) {
    (
        BarcodeCorrector::new(wl, bc_counts, Posterior::default()),
        None,
    )
}

/// Select the appropriate barcode corrector for this configuration.
fn select_barcode_corrector_common(
    input: BarcodeConstruct<((&WhitelistSpec, Whitelist), SimpleHistogram<BcSegSeq>)>,
    barcode_extraction: Option<&BarcodeExtraction>,
    correction_map: Option<BarcodeConstruct<CorrectionMap>>,
) -> BarcodeConstruct<(BarcodeCorrector, Option<Range<usize>>)> {
    assert!(correction_map.is_none());
    if matches!(input, BarcodeConstruct::GelBeadOnly(_)) {
        assert!(barcode_extraction.is_none());
    }
    let strategies = correction_strategies(
        input.as_ref().map(|((spec, _whitelist), _counts)| *spec),
        barcode_extraction,
    );
    input
        .zip(strategies)
        .map(|(((_spec, whitelist), counts), strategy)| match strategy {
            CorrectionStrategy::Posterior => basic_corrector(whitelist, counts),
            CorrectionStrategy::SubNotIndel => (
                BarcodeCorrector::new(whitelist, counts, CorrectSubNotIndel),
                None,
            ),
        })
}
