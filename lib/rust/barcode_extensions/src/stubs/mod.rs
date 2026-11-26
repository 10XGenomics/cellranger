//! barcode_extensions::stubs

use crate::select_barcode_corrector_common;
use anyhow::Result;
use barcode::{BarcodeConstruct, BarcodeCorrector, BcSegSeq, Whitelist, WhitelistSpec};
use cr_types::BarcodeExtraction;
use metric::SimpleHistogram;
use std::ops::Range;

/// A barcode correction map (stub).
pub type CorrectionMap = ();

/// Builder for barcode correction maps (stub).
pub struct CorrectionMapBuilder;

impl CorrectionMapBuilder {
    /// Build a correction map from a barcode histogram.
    pub fn build(&self, _: &SimpleHistogram<BcSegSeq>) -> Result<CorrectionMap> {
        unimplemented!();
    }

    /// Create a new correction map builder from a whitelist.
    pub fn new(_: &Whitelist) -> Self {
        unimplemented!();
    }
}

/// Select the appropriate barcode corrector for this configuration.
pub fn select_barcode_corrector(
    input: BarcodeConstruct<((&WhitelistSpec, Whitelist), SimpleHistogram<BcSegSeq>)>,
    barcode_extraction: Option<&BarcodeExtraction>,
    correction_map: Option<BarcodeConstruct<CorrectionMap>>,
) -> BarcodeConstruct<(BarcodeCorrector, Option<Range<usize>>)> {
    select_barcode_corrector_common(input, barcode_extraction, correction_map)
}
