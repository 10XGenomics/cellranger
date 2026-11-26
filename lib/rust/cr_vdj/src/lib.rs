//! cr_vdj
#![deny(missing_docs)]

use serde::Serialize;

mod clonotype_hist;
mod clonotype_table;
mod copy_vdj_reference;
mod create_barcode_csv;
mod make_vdj_plots;
mod matrix;
mod summarize_insert_priming;
mod summarize_vdj_filters;

pub use self::clonotype_hist::{ClonotypeHist, ProportionsType};
pub use self::clonotype_table::{VdjAggrClonotypeRow, VdjAggrClonotypeTable};
pub use self::copy_vdj_reference::CopyVdjReference;
pub use self::create_barcode_csv::CreateBarcodeCsv;
pub use self::make_vdj_plots::MakeVdjPlots;
pub use self::summarize_insert_priming::SummarizeInsertPriming;
pub use self::summarize_vdj_filters::SummarizeVdjFilters;

/// Assert that two JSON values are equal
pub fn check_eq_json(j1: &str, j2: &str) {
    pretty_assertions::assert_eq!(
        serde_json::from_str::<serde_json::value::Value>(j1).unwrap(),
        serde_json::from_str::<serde_json::value::Value>(j2).unwrap()
    );
}

/// Test JSON round trip
pub fn test_json_roundtrip<T: Serialize + serde::de::DeserializeOwned>(json: &str) -> T {
    let parsed: T = serde_json::from_str(json).unwrap();
    let parsed_str = serde_json::to_string(&parsed).unwrap();
    check_eq_json(&parsed_str, json);
    parsed
}
