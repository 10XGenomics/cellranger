//! Module for filtering raw reads based on adapter configurations to determine
//! compatible chemistries and trimming parameters.
//!
//! This filter operates before the standard read loading process. It
//! determines which adapter layout
//! (if any) matches the raw reads. This result is used to provide the necessary
//! configuration to split/trim the raw reads into a format compatible with
//! downstream processing, and to winnow down the possible chemistries.

use crate::detect_chemistry::chemistry_filter::LoadedUnit;
use anyhow::{Result, bail, ensure};
use cr_types::{
    AdapterTrimmingParameters, LibraryType, layouts, trimmer_5p, trimmer_flex, trimmer_spatial,
};
use fastq_set::{AdapterLayout, ReadPair, ReadPart, TrimmerConfig, WhichRead};
use itertools::Itertools;

/// Threshold of the fraction of reads that need to be successfully trimmed.
///
/// An adapter configuration that produces at least this fraction of valid
/// trimmed reads will be included in further chemistry detection.
const MIN_FRAC_TRIMMABLE: f64 = 0.25;

/// Process all units for one library type using adapter trimming.
///
/// Determine which adapter trimmer to use, then re-load the reads using the
/// trimmer to filter the reads. Returns the filtered units and the selected
/// adapter layout.
pub(crate) fn preprocess_units(
    loaded_units: Vec<LoadedUnit>,
    params: &AdapterTrimmingParameters,
    library_type: LibraryType,
    sample_reads: usize,
    total_reads: usize,
    is_spatial: bool,
    forced_layout: Option<&AdapterLayout>,
) -> Result<(Vec<LoadedUnit>, AdapterLayout)> {
    let selected = match forced_layout {
        Some(layout) => forced_trimmer(params, library_type, is_spatial, layout)?,
        None => select_trimmer(params, library_type, &loaded_units, is_spatial)?,
    };
    let selected_layout = selected.layout.clone();
    let trimmer = selected.into_trimmer();
    let units = loaded_units
        .into_iter()
        .map(|(unit, _)| {
            let reads = unit.sampled_read_pairs(sample_reads, total_reads, Some(&trimmer))?;
            anyhow::Ok((unit, reads))
        })
        .try_collect()?;
    Ok((units, selected_layout))
}

/// Return the candidate trimmer for `layout` without scoring it against the
/// reads, for when the layout is implied by a user-specified chemistry.
fn forced_trimmer(
    params: &AdapterTrimmingParameters,
    library_type: LibraryType,
    is_spatial: bool,
    layout: &AdapterLayout,
) -> Result<TrimmerConfig> {
    let Some(trimmer) = get_trimmers_for_detect_chem(params, library_type, is_spatial)
        .into_iter()
        .find(|trimmer| &trimmer.layout == layout)
    else {
        bail!(
            "no candidate read trimmer for {library_type} matches adapter layout {}",
            layouts::describe(layout)
        );
    };
    Ok(trimmer)
}

/// Score the trimmers on the units in order. Return the first trimmer that
/// exceeds the success threshold.
fn select_trimmer(
    params: &AdapterTrimmingParameters,
    library_type: LibraryType,
    units: &[LoadedUnit],
    is_spatial: bool,
) -> Result<TrimmerConfig> {
    let trimmers = get_trimmers_for_detect_chem(params, library_type, is_spatial);
    ensure!(
        !trimmers.is_empty(),
        "unable to identify any candidate read trimmers for {library_type}"
    );
    let total_reads = units.iter().map(|(_unit, r)| r.len()).sum::<usize>();
    let mut bad_trims = vec![];
    for trimmer in trimmers {
        let count =
            count_trimmable_reads(trimmer.clone(), units.iter().flat_map(|(_, r)| r.iter()));
        let frac = count as f64 / total_reads as f64;
        println!("{frac} trimmable with {}", describe_trimmer(&trimmer));
        if frac >= MIN_FRAC_TRIMMABLE {
            return Ok(trimmer);
        }
        bad_trims.push((trimmer, frac));
    }

    bail!(
        "no trimmers handled more than {MIN_FRAC_TRIMMABLE} of reads:\n{}",
        bad_trims
            .into_iter()
            .map(|(trimmer, frac)| format!("{frac} trimmable with {}", describe_trimmer(&trimmer)))
            .format("\n")
    );
}

/// Describe a trimmer for log and error messages, naming its adapter layout
/// rather than printing the full layout struct.
fn describe_trimmer(trimmer: &TrimmerConfig) -> String {
    let TrimmerConfig {
        layout,
        splitting_strategy,
        allow_truncated_constructs,
        is_directional,
        max_r2_length,
    } = trimmer;
    format!(
        "TrimmerConfig {{ layout: {}, splitting_strategy: {splitting_strategy:?}, \
        allow_truncated_constructs: {allow_truncated_constructs}, \
        is_directional: {is_directional}, max_r2_length: {max_r2_length} }}",
        layouts::describe(layout)
    )
}

/// Get trimmers in priority order. Trimmers earlier in the list should take
/// precedence over trimmers later in the list (most to least specific).
fn get_trimmers_for_detect_chem(
    params: &AdapterTrimmingParameters,
    library_type: LibraryType,
    is_spatial: bool,
) -> Vec<TrimmerConfig> {
    if is_spatial {
        return trimmer_spatial(params, library_type);
    }
    let mut trimmers = trimmer_flex(params, library_type);
    if let Some(trimmer) = trimmer_5p(params, library_type) {
        trimmers.push(trimmer);
    }
    trimmers
}

/// Count the number of reads that can be successfully trimmed using this config.
fn count_trimmable_reads<'a>(
    search_config: TrimmerConfig,
    reads: impl Iterator<Item = &'a ReadPair>,
) -> usize {
    let trimmer = search_config.into_trimmer();
    reads
        .filter(|read| {
            let Some(seq) = read.get(WhichRead::R1, ReadPart::Seq) else {
                return false;
            };
            let (inserts, _, _) = trimmer.boundary_detection(seq);
            !inserts.is_empty()
        })
        .count()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detect_chemistry::chemistry_filter::{DetectChemistryUnit, detect_chemistry_units};
    use cr_types::{AlignerParam, FastqMode, SampleDefBuilder, layouts};
    use fastq_set::AdapterLayout;

    fn load_units(
        units: Vec<DetectChemistryUnit>,
        sample_reads: usize,
        total_reads: usize,
    ) -> Vec<LoadedUnit> {
        units
            .into_iter()
            .map(|u| {
                let reads = u
                    .sampled_read_pairs(sample_reads, total_reads, None)
                    .unwrap();
                (u, reads)
            })
            .collect()
    }

    /// Verify the preprocessing flow per library type:
    /// - We selected the right trimmer
    /// - Every returned read set has size that matches our regression expectation
    fn run_preprocess_units_test(
        path: &str,
        lib_type: LibraryType,
        expected_adapter_layout: AdapterLayout,
        expected_passing_reads: usize,
        is_spatial: bool,
    ) {
        const NUM_READS: usize = 16_000;
        const SAMPLE_READS: usize = 8_000;
        let sdef = SampleDefBuilder::new(FastqMode::SBX, path.into())
            .library_type(lib_type)
            .build();
        let units = detect_chemistry_units(&[sdef], None, None)
            .unwrap()
            .into_values()
            .exactly_one()
            .unwrap();
        let params = units[0]
            .fastq_mode
            .adapter_trimming_parameters(Some(AlignerParam::Star))
            .unwrap();
        let loaded_units = load_units(units, SAMPLE_READS, NUM_READS);

        let selected_trimmer =
            select_trimmer(&params, lib_type, &loaded_units, is_spatial).unwrap();
        assert_eq!(expected_adapter_layout, selected_trimmer.layout);
        let (reloaded_units, _) = preprocess_units(
            loaded_units,
            &params,
            lib_type,
            NUM_READS,
            NUM_READS,
            is_spatial,
            None,
        )
        .unwrap();
        let (_, filtered_reads) = reloaded_units.into_iter().exactly_one().unwrap();

        assert_eq!(expected_passing_reads, filtered_reads.len());
    }

    // 3' and 5' Gex for the purposes of chemistry detection can use the
    // same trimming strategy.

    #[test]
    fn test_preprocess_units_sbx_threeprime_fulllen() {
        run_preprocess_units_test(
            // test library generated from linear amp chemistry
            "test/fastq/sbx/sbx_threeprime_fulllen",
            LibraryType::Gex,
            layouts::UNIVERSAL_GEX,
            14490,
            false,
        );
    }

    // TODO: add UNIVERSAL_GEX_FRAG configuration and test it here instead
    #[test]
    fn test_preprocess_units_sbx_threeprime_frag() {
        run_preprocess_units_test(
            // test library generated from linear amp chemistry
            "test/fastq/sbx/sbx_threeprime_frag",
            LibraryType::Gex,
            layouts::UNIVERSAL_GEX,
            14305,
            false,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_fiveprime_fulllen() {
        run_preprocess_units_test(
            // test library generated from linear amp chemistry
            "test/fastq/sbx/sbx_fiveprime_fulllen",
            LibraryType::Gex,
            layouts::UNIVERSAL_GEX,
            14813,
            false,
        );
    }

    // TODO: add UNIVERSAL_GEX_FRAG configuration and test it here instead
    #[test]
    fn test_preprocess_units_sbx_fiveprime_frag() {
        run_preprocess_units_test(
            // test library generated from linear amp chemistry
            "test/fastq/sbx/sbx_fiveprime_frag",
            LibraryType::Gex,
            layouts::UNIVERSAL_GEX,
            14546,
            false,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_flex_v2_gex() {
        run_preprocess_units_test(
            // test library generated from linear amp chemistry
            "test/fastq/sbx/sbx_flex_v2_gex",
            LibraryType::Gex,
            layouts::FLEX_V2_GEX,
            12639,
            false,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_flex_ab() {
        run_preprocess_units_test(
            // test library generated from linear amp chemistry
            "test/fastq/sbx/sbx_flex_ab",
            LibraryType::Antibody,
            layouts::FLEX_ANTIBODY,
            12612,
            false,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_flex_v2_crispr() {
        run_preprocess_units_test(
            // test library generated from linear amp chemistry
            "test/fastq/sbx/sbx_flex_v2_crispr",
            LibraryType::Crispr,
            layouts::FLEX_CRISPR_TRUNCATED_R2,
            11893,
            false,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_flex_hybrid_crispr() {
        run_preprocess_units_test(
            // test library generated from linear amp chemistry
            "test/fastq/sbx/sbx_flex_hybrid_crispr",
            LibraryType::Crispr,
            layouts::FLEX_HYBRID_CRISPR_TRUNCATED_R2,
            12440,
            false,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_flex_v1_gex() {
        run_preprocess_units_test(
            // test library generated from chewback chemistry
            "test/fastq/sbx/sbx_flex_v1_gex",
            LibraryType::Gex,
            layouts::FLEX_V1_GEX,
            11606,
            false,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_flex_v1_crispr() {
        run_preprocess_units_test(
            // test library generated from chewback chemistry
            "test/fastq/sbx/sbx_flex_v1_crispr",
            LibraryType::Crispr,
            layouts::FLEX_HYBRID_CRISPR,
            10841,
            false,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_spatial_universal_gex() {
        run_preprocess_units_test(
            // test library generated from chewback chemistry
            "test/fastq/sbx/sbx_spatial_universal_gex",
            LibraryType::Gex,
            layouts::UNIVERSAL_GEX,
            15217,
            true,
        );
    }

    #[test]
    fn test_preprocess_units_sbx_spatial_flex_gex() {
        run_preprocess_units_test(
            // test library generated from chewback chemistry
            "test/fastq/sbx/sbx_spatial_flex_gex",
            LibraryType::Gex,
            layouts::FLEX_SPATIAL_GEX,
            11769,
            true,
        );
    }
}
