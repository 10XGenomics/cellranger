use super::{
    AntigenSpecificityRow, FunctionalMapRow, Library, MultiConfigCsv, ProbeBarcodeIterationMode,
    SampleBarcodeColumn, SampleRow, create_feature_config, libsconst, multiconst,
};
use crate::cmo_set::load_default_cmo_set;
use crate::config::{
    ChemistryParam, ChemistrySet, PROBE_BARCODE_ID_GROUPING, get_default_overhang_set,
};
use anyhow::{Context, Result, anyhow, bail, ensure};
use barcode::{BarcodeId, RTLMultiplexingBarcodeType, categorize_rtl_multiplexing_barcode_id};
use cr_types::{
    AutoOrRefinedChemistry, BarcodeMultiplexingType, BeamMode, CellLevel, ChemistryDef,
    ChemistryName, ERROR_CODE_INFO, FeatureBarcodeType, FeatureConfig, FeatureExtractor,
    FeatureReference, LibraryType, ReadLevel, SequencingPlatform, VdjChainType,
    validate_chemistry_for_platform, validate_gex_platforms_uniform,
    validate_platform_for_library_type,
};
use fastq_set::WhichRead;
use itertools::Itertools;
use metric::{TxHashMap, TxHashSet, set};
use std::collections::{HashMap, HashSet};
use std::fmt::{Display, Formatter};
use std::path::Path;
use std::sync::Arc;
use strsim::levenshtein;
use transcriptome::Transcriptome;
use universal_io::UniversalPath;
use vdj_reference::VdjReference;

/// Section context for preflight errors.
#[derive(Debug, Clone, Copy)]
pub struct SectionCtx {
    /// The section name.
    pub section: &'static str,
    /// The field name.
    pub field: &'static str,
}

impl Display for SectionCtx {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(f, "[{}] {}", self.section, self.field)
    }
}

/// Check for duplicate library definitions.
pub fn check_duplicate_libraries(libs: &[Library]) -> Result<()> {
    ensure!(
        !libs.is_empty(),
        "TXRNGR10070: [{}] is empty, no libraries provided! Please specify 1 or more libraries. \
         {ERROR_CODE_INFO}",
        multiconst::LIBRARIES
    );
    for i in 0..(libs.len() - 1) {
        for j in (i + 1)..libs.len() {
            ensure!(
                !libs[i].overlaps(&libs[j]),
                "TXRNGR10071: [{}] has overlapping library definitions between rows {} and \
                 {}. {ERROR_CODE_INFO}",
                multiconst::LIBRARIES,
                i + 1,
                j + 1
            );
        }
    }
    Ok(())
}

fn find_approximate_matches<'a>(
    input: &'a str,
    set: &'a TxHashSet<String>,
    max_distance: usize,
) -> impl Iterator<Item = &'a str> {
    set.iter()
        .map(String::as_str)
        .filter(move |item| levenshtein(input, item) <= max_distance)
}

struct InvalidIdsResult<'a> {
    invalid_ids: Vec<&'a str>,
    possible_typos: Vec<(&'a str, Vec<&'a str>)>,
}

fn get_invalid_id_entries<'a>(
    valid_options: &'a TxHashSet<String>,
    entries: impl IntoIterator<Item = &'a str>,
    search_for_typos: bool,
) -> InvalidIdsResult<'a> {
    let invalid_ids: Vec<&'a str> = entries
        .into_iter()
        .filter(|x| !valid_options.contains(*x))
        .collect();
    let mut possible_typos: Vec<_> = vec![];
    if search_for_typos {
        possible_typos = invalid_ids
            .iter()
            .filter_map(|word| {
                let approx: Vec<_> = find_approximate_matches(word, valid_options, 4).collect();
                (!approx.is_empty()).then_some((*word, approx))
            })
            .collect();
    }

    InvalidIdsResult {
        invalid_ids,
        possible_typos,
    }
}

fn test_reserved_words(words: &TxHashSet<String>) -> Vec<String> {
    words
        .iter()
        .filter(|word| {
            matches!(
                word.to_ascii_lowercase().as_str(),
                "blank" | "unassigned" | "multiplet"
            )
        })
        .cloned()
        .collect()
}

pub const MULTI_HELP: &str = r#"No input FASTQs were found for the requested parameters.

Please ensure the following for each entry in the [libraries] section of your config CSV:
 - Make sure you are specifying the correct `fastq_id`, i.e. matching the sample sheet
 - Make sure your files follow the correct naming convention, e.g. SampleName_S1_L001_R1_001.fastq.gz (and the R2 version)
 - Make sure your `fastqs` points to the correct location.
 - Make sure your `lanes`, if any, are correctly specified.

Refer to the "Specifying Input FASTQs" page at https://support.10xgenomics.com/ for more details.

"#;

/// Ensure that the library types are compatible with RTL.
pub fn check_libraries_rtl(cfg: &MultiConfigCsv) -> Result<()> {
    let unsupported: Vec<_> = cfg
        .libraries
        .library_types()
        .sorted()
        .dedup()
        .filter(|&library_type| {
            !matches!(
                library_type,
                LibraryType::Gex
                    | LibraryType::Antibody
                    | LibraryType::Crispr
                    | LibraryType::Custom
                    | LibraryType::Vdj(_)
            )
        })
        .collect();
    ensure!(
        unsupported.is_empty(),
        "TXRNGR10072: These library types are not compatible with Flex: {}. {ERROR_CODE_INFO}",
        unsupported.iter().format(", ")
    );
    Ok(())
}

/// Check that `read_path` exists, is a folder, and is not empty.
///
/// A local path gets each of these checked separately (and additionally
/// must be absolute), preserving four distinct, specific error messages. A
/// remote path has no separate "exists"/"is a directory"/"is non-empty"
/// checks to make: per [`universal_io::UniversalPath::is_dir`]'s own doc, a
/// prefix's existence and non-emptiness are the same question for an object
/// store (no distinct object marks an empty "directory"), and `is_absolute`
/// is meaningless for an `s3://` URI, so all of this collapses into the one
/// remote check below.
fn check_read_path(read_path: &UniversalPath, hostname: &str) -> Result<()> {
    match read_path.local_path() {
        Some(local) => {
            ensure!(
                local.is_absolute(),
                "TXRNGR10074: Specified sequencing data folder must be an absolute path: {}. \
                 {ERROR_CODE_INFO}",
                local.display(),
            );
            ensure!(
                local.exists(),
                "TXRNGR10075: On machine: {hostname}, specified sequencing data folder does not exist: \
                 {}. {ERROR_CODE_INFO}",
                local.display()
            );
            ensure!(
                local.is_dir(),
                "TXRNGR10076: Specified sequencing data directory is not a directory: {}. \
                 {ERROR_CODE_INFO}",
                local.display(),
            );

            ensure!(
                std::fs::read_dir(local)
                    .with_context(|| {
                        format!(
                            "On machine: {hostname}, permissions forbid opening specified \
                             sequencing data directory: {}",
                            local.display()
                        )
                    })?
                    .next()
                    .is_some(),
                "TXRNGR10077: Specified sequencing data directory is empty: {}. {ERROR_CODE_INFO}",
                local.display(),
            );
        }
        None => {
            ensure!(
                read_path.is_dir()?,
                "TXRNGR10089: On machine: {hostname}, specified sequencing data folder does \
                 not exist or is empty: {read_path}. {ERROR_CODE_INFO}",
            );
        }
    }
    Ok(())
}

/// Check libraries for errors.
pub fn check_libraries(
    cfg: &MultiConfigCsv,
    fref: Option<Arc<FeatureReference>>,
    is_pd: bool,
    hostname: &str,
) -> Result<()> {
    // Config-only checks run before any read_path is inspected.
    check_platform_chemistries(
        &cfg.libraries.libs,
        cfg.gene_expression.as_ref().and_then(|gex| gex.chemistry),
        is_pd,
    )?;

    for lib in &cfg.libraries.libs {
        // check read_path exists, is a folder, is not empty, and sample indices are valid
        check_read_path(&lib.read_path, hostname)?;

        // Make sure out reference actually contains this feature barcode type.
        if let Some(feature_type) = lib.feature_type.feature_barcode_type()
            && let Some(fref) = &fref
        {
            ensure!(
                fref.feature_maps.contains_key(&feature_type),
                "TXRNGR10014: You declared a library with feature_type = '{feature_type}', but \
                 there are no features with that feature_type in the feature reference. \
                 {ERROR_CODE_INFO}",
                feature_type = feature_type.as_str(),
            );
        }

        // traditionally, no error is thrown if feature reference is not provided
        lib.to_sample_def().check_input_reads(MULTI_HELP)?;

        ensure!(
            lib.chemistry != Some(AutoOrRefinedChemistry::Custom) || is_pd,
            "TXRNGR10078: Unknown chemistry {} in library {}. {ERROR_CODE_INFO}",
            ChemistryName::Custom,
            lib.physical_library_id,
        );
    }

    // Detect if we are in Beam-T or Beam-Ab mode
    let mut beam_mode: Option<BeamMode> = None;
    if cfg.libraries.has_antigen_capture() && cfg.libraries.has_vdj_t_or_gd() {
        beam_mode = Some(BeamMode::BeamT);
    } else if cfg.libraries.has_antigen_capture() && cfg.libraries.has_vdj_b() {
        beam_mode = Some(BeamMode::BeamAB);
    }

    if let Some(beam_mode) = beam_mode {
        fref.as_ref()
            .unwrap()
            .validate_beam_feature_ref(beam_mode)?;
    }

    // Ensure that we don't only have multiplexing libraries.
    let library_types: Vec<_> = cfg.libraries.library_types().unique().collect();
    ensure!(
        library_types.as_slice()
            != [LibraryType::FeatureBarcodes(
                FeatureBarcodeType::Multiplexing
            )],
        "TXRNGR10079: Only Multiplexing Capture feature libraries were provided. Please provide \
         additional non-Multiplexing Capture libraries. {ERROR_CODE_INFO}"
    );

    if cfg.is_rtl() {
        check_libraries_rtl(cfg)?;
    }
    if cfg.libraries.has_multiplexing() && cfg.libraries.has_vdj() {
        ensure!(
            is_pd,
            "TXRNGR10080: The combination of VDJ libraries and Multiplexing Capture libraries is \
             not supported. {ERROR_CODE_INFO}"
        );
    }
    check_cell_calling_libraries(cfg)?;

    Ok(())
}

/// Ensure that a Gene Expression or Antibody Capture library is present to call cells,
/// unless every library is VDJ.
fn check_cell_calling_libraries(cfg: &MultiConfigCsv) -> Result<()> {
    ensure!(
        cfg.libraries.library_types().all(|x| x.is_vdj())
            || cfg.libraries.has_gene_expression()
            || cfg.libraries.has_antibody_capture(),
        "TXRNGR10073: You must specify at least one input library with either \
         library_type == '{}' or library_type == '{}'. {ERROR_CODE_INFO}",
        LibraryType::Gex,
        LibraryType::Antibody,
    );
    Ok(())
}

/// Check sample definitions for errors.
pub fn check_samples(
    cfg: &MultiConfigCsv,
    fref: Option<Arc<FeatureReference>>,
    custom_chemistry_defs: &HashMap<LibraryType, ChemistryDef>,
) -> Result<()> {
    let Some(samples) = &cfg.samples else {
        return Ok(());
    };
    // Validate sample names against reserved words
    let sample_names: TxHashSet<_> = samples
        .rows
        .iter()
        .map(|sample| sample.sample_id.clone())
        .collect();
    let invalid_sample_names = test_reserved_words(&sample_names);
    ensure!(
        invalid_sample_names.is_empty(),
        "TXRNGR10081: Invalid sample_ids ('{}') provided, please ensure you are not using the \
         reserved words 'blank', 'multiplet', or 'unassigned'. {ERROR_CODE_INFO}",
        invalid_sample_names.into_iter().format("', '")
    );

    // Validate CMO IDs
    let multiplexing_ids = fref
        .as_ref()
        .map_or_else(TxHashSet::default, |x| x.multiplexing_ids());

    let invalid_multiplexing_ids = test_reserved_words(&multiplexing_ids);
    ensure!(
        invalid_multiplexing_ids.is_empty(),
        "TXRNGR10082: Invalid cmo_ids ('{}') provided, please ensure you are not using the \
         reserved words 'blank', 'multiplet', or 'unassigned'. {ERROR_CODE_INFO}",
        invalid_multiplexing_ids.into_iter().format("', '")
    );

    for sample in &samples.rows {
        let invalid_result = get_invalid_id_entries(
            &multiplexing_ids,
            sample.cmo_ids.iter().flatten().map(String::as_str),
            true,
        );
        ensure!(
            invalid_result.invalid_ids.is_empty(),
            "TXRNGR10083: Unknown cmo_ids ('{cmo_ids}') provided for sample '{sample_id}', \
             please ensure you are either using valid 10x CMO IDs or are providing the correct \
             [gene-expression] cmo-set.\n\
             Valid IDs are currently:\n\
             {valid_ids}\n\
             {suggestions}\
             {ERROR_CODE_INFO}",
            cmo_ids = invalid_result.invalid_ids.into_iter().format("', '"),
            sample_id = sample.sample_id,
            valid_ids = multiplexing_ids.iter().sorted().format("\n"),
            suggestions = if invalid_result.possible_typos.is_empty() {
                String::new()
            } else {
                format!(
                    "Did you perhaps mean any of the following? (Input -> Intended Value)?\n{}\n",
                    invalid_result.possible_typos.iter().format_with(
                        "\n",
                        |(input, intended), fmt| fmt(&format_args!(
                            "{input} -> {}",
                            intended.iter().format(" or ")
                        ))
                    )
                )
            }
        );
    }

    // Validate HASHTAG IDs
    if samples.multiplexing_type == BarcodeMultiplexingType::CellLevel(CellLevel::Hashtag) {
        let hashtag_ids: TxHashSet<String> = samples
            .rows
            .iter()
            .filter_map(|s| s.sample_barcode_ids(ProbeBarcodeIterationMode::All))
            .flatten()
            .map(ToString::to_string)
            .collect();
        let invalid_hashtag_ids = test_reserved_words(&hashtag_ids);
        ensure!(
            invalid_hashtag_ids.is_empty(),
            "TXRNGR10084: Invalid hashtag_ids ('{}') provided, please ensure you are not using \
             the reserved words 'blank', 'multiplet', or 'unassigned'. {ERROR_CODE_INFO}",
            invalid_hashtag_ids.into_iter().format("', '")
        );
        let antibody_ids = fref.map_or_else(TxHashSet::default, |x| x.antibody_ids());
        for sample in &samples.rows {
            let invalid_result = get_invalid_id_entries(
                &antibody_ids,
                sample.hashtag_ids.iter().flatten().map(String::as_str),
                false,
            );
            ensure!(
                invalid_result.invalid_ids.is_empty(),
                "TXRNGR10085: Unknown hashtag_ids ('{}') provided for sample '{}', please ensure \
                 that you are using IDs that correspond to a valid Antibody Capture feature. \
                 {ERROR_CODE_INFO}",
                invalid_result.invalid_ids.into_iter().format("', '"),
                sample.sample_id
            );
        }
    }

    // Validate probe barcode IDs
    if samples.multiplexing_type == BarcodeMultiplexingType::ReadLevel(ReadLevel::RTL) {
        let probe_barcode_whitelist_ids: Vec<BarcodeId> = cfg
            .chemistry_specs()?
            .into_iter()
            .flat_map(|(library_type, spec)| {
                match spec {
                    AutoOrRefinedChemistry::Refined(chem) => vec![chem],
                    AutoOrRefinedChemistry::Auto(_) => {
                        if library_type == LibraryType::Custom {
                            vec![
                                ChemistryName::MFRP_Ab,
                                ChemistryName::MFRP_CRISPR,
                                ChemistryName::Flex_v2_R1,
                            ]
                        } else {
                            vec![
                                ChemistrySet::Mfrp
                                    .chemistry_for_library_type(library_type)
                                    // Unclear if this should never fail at this point in validation,
                                    // so just use a default in case we have an invalid library type combination.
                                    .unwrap_or(ChemistryName::MFRP_RNA),
                                ChemistryName::Flex_v2_R1,
                            ]
                        }
                    }
                }
                .into_iter()
                .map(move |chem| (library_type, chem))
            })
            .map(|(library_type, chem)| {
                let named_chemistry;
                if chem == ChemistryName::Custom {
                    &custom_chemistry_defs[&library_type]
                } else {
                    named_chemistry = ChemistryDef::named(chem);
                    &named_chemistry
                }
                .barcode_whitelist_source()?
                .probe()
                .get_ids()
            })
            .flatten_ok()
            .try_collect()?;

        for sample in &samples.rows {
            {
                let valid_options: TxHashSet<_> = probe_barcode_whitelist_ids
                    .iter()
                    .map(ToString::to_string)
                    .collect();
                let invalid_result = get_invalid_id_entries(
                    &valid_options,
                    sample
                        .sample_barcode_ids(ProbeBarcodeIterationMode::All)
                        .unwrap(),
                    false,
                );
                ensure!(
                    invalid_result.invalid_ids.is_empty(),
                    "TXRNGR10086: Unknown probe_barcode_ids ('{}') provided for sample '{}', \
                     please ensure you are using IDs from the following list of valid 10x probe \
                     barcode IDs: {}. {ERROR_CODE_INFO}",
                    invalid_result.invalid_ids.into_iter().format("', '"),
                    sample.sample_id,
                    probe_barcode_whitelist_ids
                        .into_iter()
                        .sorted()
                        .dedup()
                        .format(", "),
                );
            }

            for grouping in sample
                .sample_barcode_id_groupings(ProbeBarcodeIterationMode::All)
                .unwrap()
            {
                check_probe_barcode_id_grouping(
                    &grouping,
                    cfg.libraries.has_gene_expression(),
                    cfg.libraries.has_antibody_capture(),
                    cfg.libraries.has_crispr_guide_capture(),
                    cfg.libraries.has_custom_capture(),
                )
                .with_context(|| {
                    format!(
                        "Invalid probe_barcode_ids grouping ('{}') provided for sample '{}'",
                        grouping.into_iter().format(PROBE_BARCODE_ID_GROUPING),
                        sample.sample_id
                    )
                })?;
            }
        }
    }

    // Validate OH IDs
    if samples.multiplexing_type == BarcodeMultiplexingType::ReadLevel(ReadLevel::OH) {
        // Overhang multiplexing requires an OCM chemistry. Auto detection is
        // resolved later, and custom chemistries define their own barcodes.
        for (library_type, spec) in cfg.chemistry_specs()? {
            if let AutoOrRefinedChemistry::Refined(chem) = spec {
                ensure!(
                    chem.is_ocm() || chem == ChemistryName::Custom,
                    "TXRNGR10138: [{samples_section}] Overhang (OCM) barcode IDs were provided, \
                     but the {chemistry} {chem} for {library_type} libraries is not an OCM \
                     chemistry. Please specify an OCM chemistry{hint} or set the {chemistry} \
                     to auto. {ERROR_CODE_INFO}",
                    samples_section = multiconst::SAMPLES,
                    chemistry = libsconst::CHEMISTRY,
                    hint = chem
                        .get_overhang_version()
                        .map_or_else(|_| String::new(), |ocm| format!(" (e.g. {ocm})")),
                );
            }
        }

        let valid_overhang_ids: TxHashSet<String> = if !custom_chemistry_defs.is_empty() {
            let mut ids = TxHashSet::default();
            for chem_def in custom_chemistry_defs.values() {
                if let Some(probe_spec) = chem_def.barcode_whitelist_spec().option_probe() {
                    ids.extend(
                        probe_spec
                            .as_source()?
                            .get_ids()?
                            .iter()
                            .map(ToString::to_string),
                    );
                }
            }
            ensure!(
                !ids.is_empty(),
                "Custom chemistry definition does not contain a probe barcode whitelist, \
                 which is required for OCM multiplexing."
            );
            ids
        } else {
            get_default_overhang_set()
                .iter()
                .map(ToString::to_string)
                .collect()
        };

        for sample in &samples.rows {
            let invalid_result = get_invalid_id_entries(
                &valid_overhang_ids,
                sample
                    .sample_barcode_ids(ProbeBarcodeIterationMode::All)
                    .unwrap(),
                true,
            );
            ensure!(
                invalid_result.invalid_ids.is_empty(),
                "TXRNGR10087: Unknown overhang_ids ('{}') provided for sample '{}'. \
                 {ERROR_CODE_INFO}",
                invalid_result.invalid_ids.into_iter().format("', '"),
                sample.sample_id
            );
        }
    }
    Ok(())
}

/// Validate that a probe barcode ID grouping is valid.
fn check_probe_barcode_id_grouping(
    barcode_ids: &[&str],
    has_gex_lib: bool,
    has_ab_lib: bool,
    has_crispr_lib: bool,
    has_custom_lib: bool,
) -> Result<()> {
    use RTLMultiplexingBarcodeType::{Antibody, Crispr, Gene};

    let barcode_types: Vec<_> = barcode_ids
        .iter()
        .map(|x| categorize_rtl_multiplexing_barcode_id(x))
        .collect();

    if barcode_types.contains(&None) {
        // Contains a Flex v2 barcode ID.
        let expected_library_types = if has_crispr_lib {
            [Crispr].as_slice()
        } else {
            [].as_slice()
        };
        if barcode_types
            .iter()
            .flatten()
            .all(|x| expected_library_types.contains(x))
        {
            return Ok(());
        }
    }

    let barcode_types: Vec<_> = barcode_types.into_iter().flatten().collect();
    let err = match (has_gex_lib, has_ab_lib, has_crispr_lib, has_custom_lib) {
        (false, false, false, false) => None,
        (true, false, false, false) => match_one(&barcode_types, Gene),
        (false, true, false, false) => match_one(&barcode_types, Antibody),
        (true, true, false, false) => match_two(&barcode_types, Gene, Antibody),
        (true, false, true, false) => match_two(&barcode_types, Gene, Crispr),
        (false, true, true, false) => match_two(&barcode_types, Antibody, Crispr),
        (true, true, true, false) => match barcode_types.as_slice() {
            // Can match one, two, or three.
            // Order should always be RTL+AB+CR
            [] => Some("no barcode ID provided".to_string()),
            [Gene] | [Gene, Antibody | Crispr] | [Gene, Antibody, Crispr] => None,
            [other_type] => Some(format!("expected a {Gene} barcode ID, not {other_type}")),
            anything_else => Some(format!(
                "expected either a single {Gene} barcode ID, or a pair of {Gene} + \
                 {Antibody} or {Gene} + {Crispr} barcode IDs, or a triple of {Gene} + \
                 {Antibody} + {Crispr} barcode IDs, not {}",
                anything_else.iter().format(" + "),
            )),
        },
        (true, _, _, true) => {
            if barcode_types.contains(&Gene) {
                None
            } else {
                Some(format!(
                    "expected at least a {Gene} barcode ID, not {}",
                    barcode_types.iter().format(" + "),
                ))
            }
        }
        (false, true, _, true) => {
            if barcode_types.contains(&Antibody) {
                None
            } else {
                Some(format!(
                    "expected at least an {Antibody} barcode ID, not {}",
                    barcode_types.iter().format(" + "),
                ))
            }
        }
        (false, false, _, _) => Some(
            "multiplexing a CRISPR Guide Capture or Custom library requires a Gene Expression \
             or Antibody Capture library"
                .to_string(),
        ),
    };
    if let Some(err) = err {
        bail!("TXRNGR10088: {err}: {ERROR_CODE_INFO}");
    }
    Ok(())
}

/// Match a single barcode of the provided type.
fn match_one(
    barcode_types: &[RTLMultiplexingBarcodeType],
    expected: RTLMultiplexingBarcodeType,
) -> Option<String> {
    match barcode_types {
        [] => Some("no barcode ID provided}".to_string()),
        &[one] if one == expected => None,
        [other_type] => Some(format!("expected {expected} barcode ID, not {other_type}")),
        too_many => Some(format!(
            "expected a single {expected} barcode ID, not {}",
            too_many.iter().format(" + "),
        )),
    }
}

/// Match a `primary` barcode, optionally followed by an `expected` barcode.
fn match_two(
    barcode_types: &[RTLMultiplexingBarcodeType],
    primary: RTLMultiplexingBarcodeType,
    expected: RTLMultiplexingBarcodeType,
) -> Option<String> {
    match barcode_types {
        [] => Some("no barcode ID provided".to_string()),
        &[one] if one == primary => None,
        [other_type] => Some(format!("expected a {primary} barcode ID, not {other_type}")),
        &[first, second] if first == primary && second == expected => None,
        &[first, second] if first == expected && second == primary => Some(format!(
            "when pairing {primary} and {expected} barcode IDs, provide the {primary} barcode ID \
             first"
        )),
        anything_else => Some(format!(
            "expected either a {primary} barcode ID or a pair of {primary} + {expected} barcode \
             IDs, not {}",
            anything_else.iter().format(" + "),
        )),
    }
}

/// Validate the [samples] section, check for re-used sample barcode IDs.
pub fn check_duplicate_sample_barcode_ids(
    samples: &[SampleRow],
    sample_barcode_column_name: SampleBarcodeColumn,
) -> Result<()> {
    // Check for duplicate sample barcode IDs.
    // doing this here instead of when building the MultiConfigCsv,
    // during which we try to construct a CrMultiGraph and enforce
    // any of its rules
    let mut used: TxHashMap<&str, &SampleRow> = TxHashMap::default();
    for sample in samples {
        if let Some(sample_barcode_ids) = sample.sample_barcode_ids(ProbeBarcodeIterationMode::All)
        {
            for sample_barcode_id in sample_barcode_ids {
                if let Some(orig) = used.insert(sample_barcode_id, sample) {
                    bail!(
                        "TXRNGR10098: Re-used {} ('{sample_barcode_id}') provided for sample '{}' (already \
                         provided for sample '{}'). {ERROR_CODE_INFO}",
                        sample_barcode_column_name.as_str(),
                        sample.sample_id,
                        orig.sample_id
                    );
                }
            }
        }
    }
    Ok(())
}

/// Validate the [samples] section. Check for duplicate sample_ids
pub fn check_duplicate_samples(samples: &[SampleRow]) -> Result<()> {
    check_unique(samples.iter().map(|s| &s.sample_id), "samples", "sample_id")?;
    Ok(())
}

fn check_unique<'a, T: 'static + Eq + Display>(
    vals: impl Iterator<Item = &'a T>,
    section: &str,
    field: &str,
) -> Result<()> {
    let mut seen_values = Vec::new();
    for v in vals {
        ensure!(
            !seen_values.contains(&v),
            "TXRNGR10099: In the [{section}] section, there are two different entries with \
             {field} = '{v}'. Please give each entry a unique value in the {field} column. If a \
             sample was tagged with multiple CMOs, these values should be entered as \
             pipe-separated entries in the config file (e.g. CMO1|CMO2). {ERROR_CODE_INFO}",
        );
        seen_values.push(v);
    }
    Ok(())
}

pub fn check_physical_library_ids(libs: &[Library]) -> Result<()> {
    use multiconst::LIBRARIES;

    let mut mapping = TxHashMap::default();
    let mut num_vdj_auto_libs = 0;
    for (i, lib) in libs.iter().enumerate() {
        if lib.feature_type == LibraryType::VdjAuto {
            num_vdj_auto_libs += 1;
            continue;
        }
        if let Some((j, pli)) = mapping.insert(lib.feature_type, (i, &lib.physical_library_id)) {
            ensure!(
                pli == &lib.physical_library_id,
                "TXRNGR10100: [{LIBRARIES}] invalid physical_library_id on row {row0}: \
                 '{library0}'. This feature_type '{library_type}' has already been given a \
                 physical_library_id: '{library1}' on row {row1}. {ERROR_CODE_INFO}",
                library_type = lib.feature_type,
                library0 = lib.physical_library_id,
                library1 = pli,
                row0 = i + 2,
                row1 = j + 2
            );
        }
    }
    ensure!(
        num_vdj_auto_libs <= 3,
        "TXRNGR10101: [{LIBRARIES}] invalid physical_library_id(s): found {num_vdj_auto_libs} \
         VDJ libraries, but we expect at most 3 VDJ libraries. {ERROR_CODE_INFO}",
    );
    Ok(())
}

const GEX_REF_FILES: &[&str; 2] = &["reference.json", "fasta/genome.fa"];
const GEX_STAR_FILES: &[&str; 8] = &[
    "star/chrLength.txt",
    "star/chrNameLength.txt",
    "star/chrName.txt",
    "star/chrStart.txt",
    "star/Genome",
    "star/genomeParameters.txt",
    "star/SA",
    "star/SAindex",
];

/// Check the gene expression reference directory, which may be remote.
///
/// A remote reference is checked in place, without downloading it, apart from
/// its GTF, which is streamed to build the returned [`Transcriptome`].
pub fn check_gex_reference<D: Display>(
    ref_ctx: &D,
    ref_path: &UniversalPath,
    hostname: &str,
) -> Result<Transcriptome> {
    for file in GEX_REF_FILES {
        check_readable(&ref_path.join(file)).map_err(|err| {
            anyhow!(
                "TXRNGR10102: Your {ref_ctx} does not contain the expected files, or they are \
                 not readable ({err:#}). Please check your reference folder on {hostname}. \
                 {ERROR_CODE_INFO}"
            )
        })?;
    }

    check_readable(&ref_path.join("genes/genes.gtf"))
        .or_else(|gtf_err| {
            check_readable(&ref_path.join("genes/genes.gtf.gz"))
                .map_err(|gz_err| anyhow!("{gtf_err:#}; {gz_err:#}"))
        })
        .map_err(|err| {
            anyhow!(
                "TXRNGR10103: Your {ref_ctx} is missing gene annotations that should be present \
                 at {ref_path}/genes/genes.gtf[.gz], or they are not readable ({err:#}). Please \
                 check your reference folder on {hostname}. {ERROR_CODE_INFO}"
            )
        })?;

    for file in GEX_STAR_FILES {
        check_readable(&ref_path.join(file)).map_err(|err| {
            anyhow!(
                "TXRNGR10104: Your {ref_ctx} does not appear to be indexed ({err:#}). Please \
                 rebuild the reference. {ERROR_CODE_INFO}"
            )
        })?;
    }

    if let Some(local) = ref_path.local_path() {
        return Transcriptome::from_reference_path(local);
    }
    // The check above guarantees that one of these two is readable.
    let gtf = ref_path.join("genes/genes.gtf");
    let gtf = if gtf.is_file()? {
        gtf
    } else {
        ref_path.join("genes/genes.gtf.gz")
    };
    Transcriptome::from_reader(gtf.open_maybe_compressed()?)
}

/// Check the feature reference file.
pub fn check_feature_reference<D: Display>(
    ref_ctx: &D,
    ref_path: &UniversalPath,
    hostname: &str,
    feature_config: Option<&FeatureConfig>,
) -> Result<Arc<FeatureReference>> {
    check_readable(ref_path).map_err(|err| {
        anyhow!(
            "TXRNGR10105: Your {ref_ctx} is either missing or not readable from {hostname}: \
             {err:#}. {ERROR_CODE_INFO}"
        )
    })?;
    let fref = Arc::new(FeatureReference::new(
        &[],
        None,
        Some(ref_path.open_maybe_compressed()?),
        None,
        None,
        None,
        feature_config,
    )?);
    let _ = FeatureExtractor::new(fref.clone(), None)?;
    Ok(fref)
}

/// Return a feature reference complete with CMOs, if needed for the analysis.
/// The boolean returned in second position is true if the feature reference
/// is using 10X internal CMOs.  If the analysis isn't using CMO multiplexing,
/// returns None in second position.
pub fn build_feature_reference_with_cmos(
    cfg: &MultiConfigCsv,
    is_pd: bool,
    hostname: &str,
) -> Result<(Option<Arc<FeatureReference>>, Option<bool>)> {
    let feature_reference = cfg
        .feature
        .as_ref()
        .and_then(|f| f.reference_path.as_ref())
        .map(|feature_reference_path| {
            check_feature_reference(
                &SectionCtx {
                    section: "feature",
                    field: "reference",
                },
                feature_reference_path,
                hostname,
                create_feature_config(
                    cfg.antigen_specificity.as_ref(),
                    cfg.functional_map.as_ref(),
                    cfg.libraries.beam_mode(),
                    cfg.samples.as_ref(),
                )
                .as_ref(),
            )
        })
        .transpose()?;

    let cmo_set = cfg
        .gene_expression
        .as_ref()
        .and_then(|gex| gex.cmo_set.as_ref())
        .map(|cmo_set| {
            check_cmo_set(
                &SectionCtx {
                    section: "gene-expression",
                    field: "cmo-set",
                },
                cmo_set,
                hostname,
            )
        })
        .transpose()?;

    if !cfg.libraries.has_multiplexing() && cmo_set.is_none() {
        // Not CMO multiplexed, return the provided feature reference.
        return Ok((feature_reference, None));
    }

    let (feature_reference, tenx_cmos) =
        validate_cmo_set(feature_reference, cmo_set)?.build_feature_reference(is_pd)?;
    Ok((Some(feature_reference), Some(tenx_cmos)))
}

fn check_cmo_set<D: Display>(
    ref_ctx: &D,
    ref_path: &UniversalPath,
    hostname: &str,
) -> Result<Arc<FeatureReference>> {
    let fref = check_feature_reference(ref_ctx, ref_path, hostname, None)?;
    ensure!(
        fref.feature_defs
            .iter()
            .all(|x| x.feature_type.is_multiplexing()),
        "TXRNGR10106: All CMO set definitions must be of feature_type 'Multiplexing Capture'. \
         {ERROR_CODE_INFO}"
    );
    Ok(fref)
}

/// The error code carried by every V(D)J reference content validation failure.
const VDJ_REFERENCE_ERROR_CODE: &str = "TXRNGR10140";

/// Check the VDJ reference directory.
///
/// The checks read the reference FASTA by local path, so a remote one is
/// fetched into `scratch_dir` first and removed once checked.
pub fn check_vdj_reference<D: Display>(
    ref_ctx: &D,
    ref_path: &UniversalPath,
    scratch_dir: &Path,
    hostname: &str,
) -> Result<VdjReference> {
    let path = ref_path.join("fasta/regions.fa");
    check_readable(&path).map_err(|err| {
        anyhow!(
            "TXRNGR10107: Your {ref_ctx} does not contain the expected file, or it is not \
             readable ({err:#}). Please check your reference folder on {hostname}. \
             {ERROR_CODE_INFO}"
        )
    })?;
    let local_ref = match ref_path.local_path() {
        Some(local_ref) => local_ref,
        None => {
            std::fs::create_dir_all(scratch_dir.join("fasta"))?;
            path.fetch_to_local(&scratch_dir.join("fasta/regions.fa"))?;
            scratch_dir
        }
    };
    let vdj_ref = VdjReference::check(local_ref)
        .map_err(|err| {
            // The fasta errors span several lines, so the code info goes on its own line.
            let err = format!("{err:#}");
            let err = err.trim_end();
            let sep = if err.contains('\n') { "\n" } else { ". " };
            anyhow!(
                "{VDJ_REFERENCE_ERROR_CODE}: Failed while verifying the contents of the V(D)J \
                 reference ({ref_ctx}) at {ref_path:?}: {err}{sep}{ERROR_CODE_INFO}"
            )
        })
        .and_then(|()| VdjReference::from_reference_folder(local_ref));
    if ref_path.is_remote() {
        std::fs::remove_dir_all(scratch_dir)?;
    }
    vdj_ref
}

/// Validates compatibility of sequencing platform and library type, and that
/// all Gene Expression libraries share a single platform.
///
/// Runs while parsing `[libraries]`, ahead of `check_physical_library_ids`
/// and the read_path checks in `check_libraries`, so a platform error is
/// reported instead of a less specific error from those checks, such as a
/// physical_library_id conflict or a long-read read_path with no BAMs.
pub(super) fn check_library_platforms(libraries: &[Library]) -> Result<()> {
    let mut gex_platforms = set![];
    for lib in libraries {
        validate_platform_for_library_type(lib.platform, lib.feature_type)?;
        if lib.is_gex() {
            gex_platforms.insert(lib.platform);
        }
    }
    validate_gex_platforms_uniform(&gex_platforms)
}

/// Validates compatibility of chemistry with sequencing platform.
///
/// `gex_chemistry` is the `[gene-expression]` section chemistry, used as a
/// fallback for libraries that don't specify their own `chemistry` column.
/// PD may run any chemistry on any platform; only CS runs are restricted to
/// the on-market supported chemistry/library-type pairs on SBX.
fn check_platform_chemistries(
    libraries: &[Library],
    gex_chemistry: Option<ChemistryParam>,
    is_pd: bool,
) -> Result<()> {
    if !is_pd {
        for lib in libraries {
            if lib.platform != SequencingPlatform::Sbx {
                continue;
            }
            // The per-row chemistry column wins; otherwise fall back to the
            // [gene-expression] section chemistry, which may be a
            // ChemistrySet that needs expanding for this library's type.
            let chemistry = match lib.chemistry {
                Some(chemistry) => chemistry,
                None => {
                    let Some(chemistry) = gex_chemistry else {
                        continue;
                    };
                    match chemistry {
                        ChemistryParam::AutoOrRefined(chemistry) => chemistry,
                        ChemistryParam::Set(set) => AutoOrRefinedChemistry::Refined(
                            set.chemistry_for_library_type(lib.feature_type)?,
                        ),
                    }
                }
            };
            validate_chemistry_for_platform(lib.platform, chemistry, lib.feature_type)?;
        }
    }

    Ok(())
}

pub(super) fn check_library_combinations(libraries: &[Library]) -> Result<()> {
    let mut has_vdj = false;
    let mut has_antigen = false;
    let mut has_gex = false;
    let mut has_crispr = false;
    let mut uniq_vdj_features: HashSet<VdjChainType> = HashSet::new();
    for lib in libraries {
        has_vdj |= lib.is_vdj();
        has_antigen |= lib.is_antigen();
        has_gex |= lib.is_gex();
        has_crispr |= lib.is_crispr();
        if let Some(vdj_chain_type) = lib.feature_type.vdj_chain_type() {
            uniq_vdj_features.insert(vdj_chain_type);
        }
    }
    ensure!(
        !has_antigen || (has_gex && has_vdj),
        "TXRNGR10110: [{}] Antigen Capture library requires paired VDJ and Gene Expression \
         libraries. {ERROR_CODE_INFO}",
        multiconst::LIBRARIES
    );
    ensure!(
        !has_antigen || uniq_vdj_features.len() <= 1,
        "TXRNGR10111: [{}] Antigen Capture library cannot be accompanied by more than one \
         VDJ feature type. {ERROR_CODE_INFO}",
        multiconst::LIBRARIES
    );
    ensure!(
        !has_antigen || !has_crispr,
        "TXRNGR10112: [{}] The combination of Antigen Capture and CRISPR libraries is not \
         supported. {ERROR_CODE_INFO}",
        multiconst::LIBRARIES
    );
    Ok(())
}

/// Enforce valid combinations of library chemistries.
/// Currently only Flex libraries can use this feature, so make sure that anything
/// specified here is a Flex chemistry.
pub fn check_library_chemistries(libraries: &[Library]) -> Result<()> {
    use cr_types::CHEMISTRY;
    use multiconst::LIBRARIES;

    let chems: Vec<_> = libraries.iter().filter_map(|l| l.chemistry).collect();

    // All None is valid.
    if chems.is_empty() {
        return Ok(());
    }

    // Auto chemistry is not supported in the libraries section.
    let auto_chems: Vec<_> = chems
        .iter()
        .filter_map(AutoOrRefinedChemistry::auto)
        .collect();
    ensure!(
        auto_chems.is_empty(),
        "TXRNGR10113: [{LIBRARIES}] Specifying auto chemistries at the library level is not \
         supported: ({}). {ERROR_CODE_INFO}",
        auto_chems.iter().format(", ")
    );

    // Ensure that if they provided one, they provided all.
    ensure!(
        chems.len() == libraries.len(),
        "TXRNGR10114: [{LIBRARIES}] A chemistry name must be provided for all libraries or \
         none. {ERROR_CODE_INFO}"
    );

    // Ensure that everything is a flex chemistry.
    let non_flex_chems: Vec<_> = chems
        .iter()
        .filter(|&&chem| chem.is_rtl() != Some(true) && chem != AutoOrRefinedChemistry::Custom)
        .collect();
    ensure!(
        non_flex_chems.is_empty(),
        "TXRNGR10115: [{LIBRARIES}] Only Flex assays may specify chemistry at the per-library \
         level; invalid chemistries: {}. {ERROR_CODE_INFO}",
        non_flex_chems.iter().unique().format(", "),
    );

    // Ensure that we have the same chemistry if multiple libraries are of the same type.
    for (lib_type, libs) in libraries
        .iter()
        .into_group_map_by(|lib| lib.feature_type)
        .into_iter()
        .sorted_by_key(|(lib_type, _libs)| *lib_type)
    {
        let unique_chems: Vec<_> = libs
            .into_iter()
            .filter_map(|l| l.chemistry)
            .unique()
            .collect();
        ensure!(
            unique_chems.len() <= 1,
            "TXRNGR10116: [{LIBRARIES}] Conflicting {CHEMISTRY} for {lib_type} libraries \
             ({chems}); manual chemistry must be the same for all libraries of the same type. \
             {ERROR_CODE_INFO}",
            chems = unique_chems.iter().format(", ")
        );

        if let Some(chem) = unique_chems.into_iter().at_most_one().unwrap() {
            // Already validated that this is a explicit chem.
            let chem = chem.refined().unwrap();
            ensure!(
                chem.compatible_with_library_type(lib_type),
                "TXRNGR10117: [{LIBRARIES}] The {CHEMISTRY} {chem} is not valid for the feature \
                 type {lib_type}. {ERROR_CODE_INFO}",
            );
        }
    }
    Ok(())
}

pub fn check_antigen_specificity(controls: &[AntigenSpecificityRow]) -> Result<()> {
    let mut control_ids = TxHashSet::default();
    for control in controls {
        // If the set did have this value present, insert returns false
        ensure!(
            control_ids.insert(&control.control_id),
            "TXRNGR10118: Duplicate {} 'control_id'! {ERROR_CODE_INFO}",
            control.control_id
        );
    }

    let alleles: TxHashSet<_> = controls
        .iter()
        .filter_map(|x| x.mhc_allele.as_deref())
        .collect();
    if alleles.is_empty() {
        ensure!(
            controls.len() < 2,
            "TXRNGR10119: More than one value for 'control_id' specified without 'mhc_allele' \
             information. For BCR Antigen Capture experiments only a single control is valid, \
             for TCR Antigen Capture both 'control_id' and 'mhc_allele' are required. \
             {ERROR_CODE_INFO}"
        );
    } else {
        ensure!(
            alleles.len() == controls.len(),
            "TXRNGR10120: For TCR Antigen Capture experiments values in both 'control_id' and \
             'mhc_allele' are required and only a single 'control_id' can be specified for an \
             'mhc_allele'. {ERROR_CODE_INFO}"
        );
    }
    Ok(())
}

pub fn check_feature_functional_map(func_map_rows: &[FunctionalMapRow]) -> Result<()> {
    let mut seen_functional_names = TxHashSet::default();
    let mut seen_feature_ids = TxHashSet::default();
    for row in func_map_rows {
        ensure!(
            seen_functional_names.insert(&row.functional_name),
            "TXRNGR10121: Duplicate {} 'functional_name' in [feature-functional-map] \
             section! {ERROR_CODE_INFO}",
            row.functional_name
        );
        for feature_id in &row.feature_ids {
            ensure!(
                seen_feature_ids.insert(feature_id),
                "TXRNGR10122: Duplicate {feature_id} 'feature_id' in \
                 [feature-functional-map] section! {ERROR_CODE_INFO}"
            );
        }
    }
    Ok(())
}

/// Check that a file exists and is readable, local or remote.
///
/// Opening the stream, not just checking metadata, catches a local file
/// without read permission and an object whose HEAD is allowed but GET is not.
/// The error is the specific cause, which names the path, for a caller to
/// include in its own message.
pub fn check_readable(path: &UniversalPath) -> Result<()> {
    ensure!(path.is_file()?, "{path:?} does not exist or is not a file");
    path.open_stream()?;
    Ok(())
}

fn check_tenx_cmos(feature_ref: &FeatureReference) -> bool {
    let tenx_cmos = load_default_cmo_set().unwrap();
    let tenx_cmos: TxHashSet<_> = tenx_cmos
        .iter()
        .map(|x| (x.read, &x.pattern, &x.sequence))
        .collect();
    for fdef in &feature_ref.feature_defs {
        if !fdef.feature_type.is_multiplexing() {
            continue;
        }
        if !tenx_cmos.contains(&(fdef.read, &fdef.pattern, &fdef.sequence)) {
            return false;
        }
    }
    true
}

#[derive(Debug, Clone)]
pub enum CmoSetAction {
    Builtin,
    MergeBuiltin(Arc<FeatureReference>),
    InCmoSet(Option<Arc<FeatureReference>>, Arc<FeatureReference>),
    InFeatureRef(Arc<FeatureReference>),
}

const MAX_MULTIPLEXING_TAGS: usize = 12;

impl CmoSetAction {
    /// Construct the feature reference given the policy and data in self.
    pub fn build_feature_reference(self, is_pd: bool) -> Result<(Arc<FeatureReference>, bool)> {
        use CmoSetAction::{Builtin, InCmoSet, InFeatureRef, MergeBuiltin};
        let tenx_cmos: bool;
        let (feature_ref, tenx_cmos) = match self {
            Builtin => {
                let mut fref = FeatureReference::default();
                let multi_defs: Vec<_> = load_default_cmo_set()?
                    .into_iter()
                    .map(|x| x.into_feature_def(fref.feature_defs.len()))
                    .collect();
                fref.append_feature_defs(&multi_defs);
                (Arc::new(fref), true)
            }
            MergeBuiltin(mut feature_ref) => {
                let fref = Arc::make_mut(&mut feature_ref);
                let multi_defs: Vec<_> = load_default_cmo_set()?
                    .into_iter()
                    .map(|x| x.into_feature_def(fref.feature_defs.len()))
                    .collect();
                fref.append_feature_defs(&multi_defs);
                (feature_ref, true)
            }
            InCmoSet(feature_ref, cmo_set) => {
                if let Some(mut feature_ref) = feature_ref {
                    let fref = Arc::make_mut(&mut feature_ref);
                    fref.append_feature_defs(&cmo_set.feature_defs);
                    tenx_cmos = check_tenx_cmos(fref);
                    (feature_ref, tenx_cmos)
                } else {
                    tenx_cmos = check_tenx_cmos(&cmo_set);
                    (cmo_set, tenx_cmos)
                }
            }
            InFeatureRef(feature_ref) => {
                tenx_cmos = check_tenx_cmos(&feature_ref);
                (feature_ref, tenx_cmos)
            }
        };
        let num_multiplexing_tags = feature_ref.feature_defs.iter().fold(0, |acc, fdef| {
            if fdef.feature_type.is_multiplexing() {
                acc + 1
            } else {
                acc
            }
        });

        if !is_pd {
            ensure!(
                num_multiplexing_tags <= MAX_MULTIPLEXING_TAGS,
                "TXRNGR10124: More than the maximum number of supported multiplexing tags \
                 ({num_multiplexing_tags} > {MAX_MULTIPLEXING_TAGS}) have been provided. \
                 {ERROR_CODE_INFO}",
            );
        }

        for fdef in &feature_ref.feature_defs {
            if !fdef.feature_type.is_multiplexing() {
                continue;
            }
            if fdef.id.is_empty() {
                bail!(
                    "TXRNGR10125: Multiplexing Capture feature id field cannot be empty. \
                     {ERROR_CODE_INFO}"
                );
            } else if let Some(pos) = fdef.id.find('*') {
                bail!(
                    "TXRNGR10126: Multiplexing Capture feature id field contains illegal \
                     character at position {}: '{}'\nMultiplexing Capture feature ids may only \
                     ASCII characters, and must not use whitespace, asterisk, slash, quote or \
                     comma characters. {ERROR_CODE_INFO}",
                    pos + 1,
                    fdef.id,
                );
            } else if fdef.name.is_empty() {
                bail!(
                    "TXRNGR10127: Multiplexing Capture feature name field cannot be empty. \
                     {ERROR_CODE_INFO}"
                );
            }
        }
        Ok((feature_ref, tenx_cmos))
    }
}

/// This function returns the behavior required to prepare the feature_ref for possible
/// multiplexing libraries. If the configuration is somehow invalid, it returns an Error,
/// otherwise if None there is no need to do anything, otherwise it needs to call
/// CmoSetAction::build_feature_reference in order to construct a unified FeatureReference for
/// processing by the pipeline, which requires a unified representation of all feature barcode
/// constructs. You may only call this function after feature reference validation has already
/// taken place.
pub fn validate_cmo_set(
    feature_ref: Option<Arc<FeatureReference>>,
    cmo_set: Option<Arc<FeatureReference>>,
) -> Result<CmoSetAction> {
    // there _are_ multiplexing libraries, figure out how to proceed
    let fref_has_cmos = feature_ref.as_ref().is_some_and(|fref| {
        fref.feature_defs
            .iter()
            .any(|fdef| fdef.feature_type.is_multiplexing())
    });
    if fref_has_cmos && let Some(cmo_set) = cmo_set {
        // determine if there are any that are CMOs represented in one and not the other
        fn get_cmos(x: &FeatureReference) -> TxHashSet<(WhichRead, &str, &str)> {
            x.feature_defs
                .iter()
                .filter(|x| x.feature_type.is_multiplexing())
                .map(|x| (x.read, x.pattern.as_str(), x.sequence.as_str()))
                .collect()
        }
        let fref = get_cmos(feature_ref.as_ref().unwrap());
        let cmos = get_cmos(cmo_set.as_ref());
        ensure!(
            fref.symmetric_difference(&cmos).count() == 0,
            "TXRNGR10128: Multiplexing Capture feature definitions provided in both the \
             [feature] reference-path and [gene-expression] cmo-set. You must put your \
             complete list of Multiplexing Capture feature definitions in only one of these \
             feature references. {ERROR_CODE_INFO}"
        );
        Ok(CmoSetAction::InFeatureRef(feature_ref.unwrap()))
    } else if let Some(cmo_set) = cmo_set {
        Ok(CmoSetAction::InCmoSet(feature_ref, cmo_set))
    } else if fref_has_cmos {
        Ok(CmoSetAction::InFeatureRef(feature_ref.unwrap()))
    } else if let Some(feature_ref) = feature_ref {
        Ok(CmoSetAction::MergeBuiltin(feature_ref))
    } else {
        Ok(CmoSetAction::Builtin)
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::config::scsv::XtraData;
    use crate::config::tests::assert_contains;
    use cr_types::IndexScheme;
    use std::io::Write;
    use std::path::Path;
    use tempfile::{NamedTempFile, TempDir};

    /// A `UniversalPath` naming `path` as a `file://` URL, which `UniversalPath`
    /// classifies as remote -- the same code path an `s3://` input takes,
    /// without needing a real bucket.
    fn file_url(path: &Path) -> UniversalPath {
        format!("file://{}", path.display()).into()
    }

    #[test]
    fn check_gex_reference_reads_a_remote_reference_in_place() {
        let reference =
            std::fs::canonicalize("../dui_tests/test_resources/reference/GRCh38-2020-A-chrM")
                .unwrap();
        let local = check_gex_reference(&"ref", &reference.as_path().into(), "host").unwrap();
        let remote = check_gex_reference(&"ref", &file_url(&reference), "host").unwrap();
        assert!(!remote.genes.is_empty());
        assert_eq!(remote.genes.len(), local.genes.len());
        assert_eq!(remote.transcripts.len(), local.transcripts.len());

        let missing = TempDir::new().unwrap();
        assert!(check_gex_reference(&"ref", &file_url(missing.path()), "host").is_err());
    }

    #[test]
    fn check_read_path_accepts_a_non_empty_local_directory() {
        let dir = TempDir::new().unwrap();
        std::fs::write(dir.path().join("r1.fastq"), b"x").unwrap();
        check_read_path(&UniversalPath::from(dir.path()), "host").unwrap();
    }

    #[test]
    fn check_read_path_rejects_a_relative_local_path() {
        let err = check_read_path(&"relative/fastqs".into(), "host")
            .unwrap_err()
            .to_string();
        assert!(err.contains("must be an absolute path"), "{err}");
    }

    #[test]
    fn check_read_path_rejects_a_missing_local_directory() {
        let err = check_read_path(&"/no/such/fastqs".into(), "host")
            .unwrap_err()
            .to_string();
        assert!(err.contains("does not exist"), "{err}");
    }

    #[test]
    fn check_read_path_rejects_an_empty_local_directory() {
        let dir = TempDir::new().unwrap();
        let err = check_read_path(&UniversalPath::from(dir.path()), "host")
            .unwrap_err()
            .to_string();
        assert!(err.contains("is empty"), "{err}");
    }

    #[test]
    fn check_read_path_accepts_a_non_empty_remote_directory() {
        let dir = TempDir::new().unwrap();
        std::fs::write(dir.path().join("r1.fastq"), b"x").unwrap();
        check_read_path(&file_url(dir.path()), "host").unwrap();
    }

    #[test]
    fn check_read_path_rejects_an_absent_or_empty_remote_directory() {
        // Absent and empty are indistinguishable for a remote prefix, so
        // both a truly-missing path and an existing-but-empty one hit the
        // same, single remote error message.
        let dir = TempDir::new().unwrap();
        for path in [dir.path().to_path_buf(), dir.path().join("absent")] {
            let err = check_read_path(&file_url(&path), "host")
                .unwrap_err()
                .to_string();
            assert!(err.contains("does not exist or is empty"), "{err}");
        }
    }

    #[test]
    fn check_readable_rejects_an_unreadable_local_file() {
        use std::os::unix::fs::PermissionsExt;
        let dir = TempDir::new().unwrap();
        let path = dir.path().join("f.csv");
        std::fs::write(&path, b"x").unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o000)).unwrap();
        // Root can read anything, so the check is only meaningful otherwise.
        if std::fs::File::open(&path).is_err() {
            assert!(check_readable(&path.clone().into()).is_err());
        }
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o644)).unwrap();
        check_readable(&path.into()).unwrap();
    }

    #[test]
    fn check_readable_accepts_a_remote_file() {
        let dir = TempDir::new().unwrap();
        let path = dir.path().join("f.csv");
        std::fs::write(&path, b"x").unwrap();
        check_readable(&format!("file://{}", path.display()).into()).unwrap();
    }

    #[test]
    fn check_readable_rejects_a_missing_remote_file() {
        let dir = TempDir::new().unwrap();
        let path = dir.path().join("absent.csv");
        let err = check_readable(&format!("file://{}", path.display()).into())
            .unwrap_err()
            .to_string();
        assert!(err.contains("does not exist or is not a file"), "{err}");
    }

    #[test]
    fn test_check_probe_barcode_id_grouping() {
        let should_be_ok = vec![
            (vec!["BC001"], (true, false, false, false)),
            (vec!["AB001"], (false, true, false, false)),
            (vec!["BC025"], (false, true, false, false)), // pre-AB way of specifying
            (vec!["BC001"], (true, true, false, false)),
            (vec!["BC001", "AB001"], (true, true, false, false)),
            (vec!["BC001", "CR001"], (true, false, true, false)),
            (vec!["BC001", "AB001", "CR001"], (true, true, true, false)),
            (vec!["BC001"], (true, false, false, true)),
            (vec!["BC001", "AB001"], (true, false, false, true)),
            (vec!["BC001", "CR001"], (true, false, false, true)),
            (vec!["BC001", "AB001", "CR001"], (true, false, true, true)),
            (vec!["AB001"], (false, true, true, false)),
            (vec!["AB001", "CR001"], (false, true, true, false)),
            (vec!["AB001"], (false, true, false, true)),
            (vec!["AB001", "CR001"], (false, true, false, true)),
            // Flex v2
            (vec!["A-A01"], (true, false, false, false)),
            (vec!["A-A01", "A-A02"], (true, false, false, false)),
            (vec!["A-A01", "CR001"], (true, false, true, false)),
        ];
        for (bcs, (has_gex, has_ab, has_cr, has_custom)) in should_be_ok {
            check_probe_barcode_id_grouping(&bcs, has_gex, has_ab, has_cr, has_custom).unwrap();
        }

        let should_fail = vec![
            (vec![], (false, true, false, false)),
            (vec![], (true, false, false, false)),
            (vec![], (true, true, false, false)),
            (vec!["BC001"], (false, true, false, false)),
            (vec!["AB001"], (true, false, false, false)),
            (vec!["BC025"], (true, false, false, false)), // pre-AB way of specifying
            (vec!["AB001"], (true, true, false, false)),  // only provided a AB barcode
            (vec!["CR001"], (true, false, true, false)),  // only provided a CR barcode
            (vec!["AB001"], (true, false, false, true)),  // only provided a AB barcode
            (vec!["CR001"], (true, false, false, true)),  // only provided a CR barcode
            (vec!["AB001"], (true, false, true, false)),  // wrong type
            (vec!["AB001", "BC001"], (true, true, false, false)), // wrong order
            (vec!["CR001", "BC001"], (true, false, true, false)), // wrong order
            (vec!["BC001", "CR001"], (true, true, false, false)), // wrong type
            (vec!["BC001", "AB001", "BC002"], (true, true, false, false)), // too many
            (vec!["BC001", "AB001", "BC002"], (true, false, true, false)), // too many
            (vec!["BC001", "CR001", "AB002"], (true, true, true, false)), // wrong order
            (vec!["BC001", "AB001", "BC002"], (true, true, true, false)), // wrong type
            (vec!["CR001", "AB001"], (false, true, true, false)), // wrong order
            (vec!["CR001"], (false, true, true, false)),  // only provided a CR barcode
            (vec!["BC001"], (false, true, true, false)),  // wrong type
            (vec!["CR001"], (false, true, false, true)),  // only provided a CR barcode
        ];
        for (bcs, (has_gex, has_ab, has_cr, has_custom)) in should_fail {
            assert!(
                check_probe_barcode_id_grouping(&bcs, has_gex, has_ab, has_cr, has_custom).is_err(),
                "grouping didn't fail: {bcs:?}"
            );
        }
    }

    #[test]
    fn test_build_feature_reference_with_cmos() {
        let feature_ref = r"id,name,read,pattern,sequence,feature_type
TotalSeqB_Hashtag_1,TotalB_HashTag_1,R2,^NNNNNNNNNN(BC)NNNNNNNNN,GTCAACTCTTTAGCG,FEATURETEST
TotalSeqB_Hashtag_2,TotalB_HashTag_2,R2,^NNNNNNNNNN(BC)NNNNNNNNN,TGATGGCCTATTGGG,FEATURETEST
TotalSeqB_Hashtag_3,TotalB_HashTag_3,R2,^NNNNNNNNNN(BC)NNNNNNNNN,TTCCGCCTCTCTTTG,FEATURETEST
TotalSeqB_Hashtag_4,TotalB_HashTag_4,R2,^NNNNNNNNNN(BC)NNNNNNNNN,AGTAAGTTCAGCGTA,FEATURETEST";
        let mut temp_file = NamedTempFile::with_suffix(".csv").unwrap();
        write!(temp_file, "{feature_ref}").unwrap();

        let contents = format!(
            r"
            [gene-expression]
            ref,/ref
            create-bam,false

            [feature]
            ref,{feature_ref_csv}

            [libraries]
            fastq_path,sample_indices,lanes,physical_library_id,feature_types
            /fastq_path,A,1,1,Gene Expression
            /fastq_path,C,1,2,Multiplexing Capture

            [samples]
            sample_id,cmo_ids,description
            Samp1,TotalB_HashTag_1,Samp1
            Samp2,TotalB_HashTag_2,Samp2
            Samp3,TotalB_HashTag_3,Samp3
            Samp4,TotalB_HashTag_4,Samp4",
            feature_ref_csv = temp_file.path().display()
        );

        let cfg = MultiConfigCsv::from_reader(contents.as_bytes(), XtraData::new("tests")).unwrap();
        let (feature_reference, _tenx_cmos) =
            build_feature_reference_with_cmos(&cfg, true, "HOSTNAME").unwrap();

        assert_contains(
            &check_samples(&cfg, feature_reference, &HashMap::new())
                .unwrap_err()
                .to_string(),
            "\
            Unknown cmo_ids ('TotalB_HashTag_1') provided for sample 'Samp1', \
            please ensure you are either using valid 10x CMO IDs or are \
            providing the correct [gene-expression] cmo-set.\n\
            Valid IDs are currently:\n\
            TotalSeqB_Hashtag_1\n\
            TotalSeqB_Hashtag_2\n\
            TotalSeqB_Hashtag_3\n\
            TotalSeqB_Hashtag_4\n\
            Did you perhaps mean any of the following? (Input -> Intended Value)?\n\
            TotalB_HashTag_1 -> TotalSeqB_Hashtag_1",
        );
    }

    #[test]
    fn a_remote_cmo_set_is_read_in_place() {
        let mut cmo_set = NamedTempFile::with_suffix(".csv").unwrap();
        write!(
            cmo_set,
            "id,name,read,pattern,sequence,feature_type\n\
             MyCmo1,MyCmo1,R2,^NNNNNNNNNN(BC)NNNNNNNNN,GTCAACTCTTTAGCG,Multiplexing Capture\n"
        )
        .unwrap();

        let contents = format!(
            r"
            [gene-expression]
            ref,/ref
            create-bam,false
            cmo-set,{cmo_set_url}

            [libraries]
            fastq_path,sample_indices,lanes,physical_library_id,feature_types
            /fastq_path,A,1,1,Gene Expression
            /fastq_path,C,1,2,Multiplexing Capture

            [samples]
            sample_id,cmo_ids,description
            Samp1,MyCmo1,Samp1",
            cmo_set_url = file_url(cmo_set.path())
        );

        let cfg = MultiConfigCsv::from_reader(contents.as_bytes(), XtraData::new("tests")).unwrap();
        let (feature_reference, _tenx_cmos) =
            build_feature_reference_with_cmos(&cfg, true, "HOSTNAME").unwrap();
        let feature_reference = feature_reference.unwrap();
        assert!(
            feature_reference
                .feature_defs
                .iter()
                .any(|def| def.id == "MyCmo1")
        );
    }

    #[test]
    fn test_check_samples_custom_chemistry_flex_v2_barcodes() {
        let contents = r"
            [gene-expression]
            probe-set,/probe-set.csv
            chemistry,custom
            create-bam,false

            [libraries]
            fastq_id,fastqs,feature_types
            gex,/path/to/fastqs,Gene Expression

            [samples]
            sample_id,sample_barcode_ids
            Sample1,A-A01
            Sample2,BC001
            ";
        let cfg = MultiConfigCsv::from_reader(contents.as_bytes(), XtraData::new("tests")).unwrap();
        let err = check_samples(
            &cfg,
            None,
            &[(
                LibraryType::GeneExpression,
                ChemistryDef::named(ChemistryName::Flex_v2_R1),
            )]
            .into_iter()
            .collect(),
        )
        .unwrap_err()
        .to_string();
        assert_contains(
            &err,
            "Unknown probe_barcode_ids ('BC001') provided for sample 'Sample2'",
        );
    }

    #[test]
    fn test_check_samples_custom_chemistry_ocm_barcodes() {
        let contents = r"
            [gene-expression]
            ref,/path/to/ref
            chemistry,custom
            create-bam,false

            [libraries]
            fastq_id,fastqs,feature_types
            gex,/path/to/fastqs,Gene Expression

            [samples]
            sample_id,ocm_barcode_ids
            Sample1,OB1
            Sample2,INVALID001
            ";
        let cfg = MultiConfigCsv::from_reader(contents.as_bytes(), XtraData::new("tests")).unwrap();
        let index_scheme: IndexScheme = serde_json::from_str(
            r#"{
            "name": "test",
            "barcode_extraction": null,
            "read_defs": {
                "strand": "-",
                "endedness": "five_prime",
                "rna_read_type": "R2",
                "rna_read_offset": 0,
                "rna_read_length": null,
                "rna_read_min_length": null,
                "rna_read2_type": null,
                "rna_read2_offset": null,
                "rna_read2_length": null,
                "rna_read2_min_length": null,
                "umi_read_type": "R1",
                "umi_read_offset": 16,
                "umi_read_length": 12,
                "umi_read_min_length": null,
                "barcode_read_type": "R1",
                "barcode_read_offset": 0,
                "barcode_read_length": 16,
                "right_probe_barcode_read_type": "R1",
                "right_probe_barcode_read_offset": 40,
                "right_probe_barcode_read_length": 2,
                "right_probe_barcode_whitelist": "overhang",
                "right_probe_barcode_strand": "+",
                "right_probe_barcode_kind": null
            }
        }"#,
        )
        .unwrap();
        let err = check_samples(
            &cfg,
            None,
            &[(
                LibraryType::GeneExpression,
                index_scheme.into_chemistry_def("dummy").unwrap(),
            )]
            .into_iter()
            .collect(),
        )
        .unwrap_err()
        .to_string();
        assert_contains(
            &err,
            "Unknown overhang_ids ('INVALID001') provided for sample 'Sample2'",
        );
    }

    #[test]
    fn test_check_samples_custom_chemistry_ocm_no_probe_spec() {
        let contents = r"
            [gene-expression]
            ref,/path/to/ref
            chemistry,custom
            create-bam,false

            [libraries]
            fastq_id,fastqs,feature_types
            gex,/path/to/fastqs,Gene Expression

            [samples]
            sample_id,ocm_barcode_ids
            Sample1,OB1
            ";
        let cfg = MultiConfigCsv::from_reader(contents.as_bytes(), XtraData::new("tests")).unwrap();
        let index_scheme: IndexScheme = serde_json::from_str(
            r#"{
            "name": "test",
            "barcode_extraction": null,
            "read_defs": {
                "strand": "-",
                "endedness": "five_prime",
                "rna_read_type": "R2",
                "rna_read_offset": 0,
                "rna_read_length": null,
                "rna_read_min_length": null,
                "rna_read2_type": null,
                "rna_read2_offset": null,
                "rna_read2_length": null,
                "rna_read2_min_length": null,
                "umi_read_type": "R1",
                "umi_read_offset": 16,
                "umi_read_length": 12,
                "umi_read_min_length": null,
                "barcode_read_type": "R1",
                "barcode_read_offset": 0,
                "barcode_read_length": 16,
                "right_probe_barcode_read_type": null,
                "right_probe_barcode_read_offset": null,
                "right_probe_barcode_read_length": null,
                "right_probe_barcode_whitelist": null,
                "right_probe_barcode_strand": null,
                "right_probe_barcode_kind": null
            }
        }"#,
        )
        .unwrap();
        let err = check_samples(
            &cfg,
            None,
            &[(
                LibraryType::GeneExpression,
                index_scheme.into_chemistry_def("dummy").unwrap(),
            )]
            .into_iter()
            .collect(),
        )
        .unwrap_err()
        .to_string();
        assert_contains(
            &err,
            "Custom chemistry definition does not contain a probe barcode whitelist, \
             which is required for OCM multiplexing.",
        );
    }

    /// Parse `csv` and run `check_platform_chemistries` on it.
    fn check_platform_chemistries_csv(csv: &str, is_pd: bool) -> Result<()> {
        let cfg = MultiConfigCsv::from_reader(csv.as_bytes(), XtraData::new("tests"))?;
        check_platform_chemistries(
            &cfg.libraries.libs,
            cfg.gene_expression.as_ref().and_then(|gex| gex.chemistry),
            is_pd,
        )
    }

    fn assert_platform_chemistries_fail(csv: &str, is_pd: bool, expected: &[&str]) {
        let err = check_platform_chemistries_csv(csv, is_pd)
            .unwrap_err()
            .to_string();
        for expected in expected {
            assert_contains(&err, expected);
        }
    }

    /// MFRP-Ab reads its sample probe barcode from R2, unlike MFRP-Ab-R1,
    /// so it is not supported on SBX.
    const SBX_MFRP_AB_PER_ROW: &str = r"
[gene-expression]
ref,/path/to/gex/ref
probe-set,/path/to/probe_set.csv
create-bam,true

[feature]
ref,/path/to/feature_ref.csv

[libraries]
platform,read_path,feature_types,fastq_id,chemistry
sbx,/path/to/gex,Gene Expression,,MFRP-RNA-R1
sbx,/path/to/ab,Antibody Capture,,MFRP-Ab

[samples]
sample_id,probe_barcode_ids
s1,BC001+AB001
";

    #[test]
    fn test_check_platform_chemistries_sbx_chemistry_per_row_unsupported() {
        assert_platform_chemistries_fail(
            SBX_MFRP_AB_PER_ROW,
            false,
            &["MFRP-Ab", "Antibody", "SBX"],
        );
    }

    /// The SBX chemistry error is reported before any read_path is inspected.
    #[test]
    fn test_check_libraries_sbx_chemistry_before_read_path() {
        let cfg =
            MultiConfigCsv::from_reader(SBX_MFRP_AB_PER_ROW.as_bytes(), XtraData::new("tests"))
                .unwrap();
        let err = check_libraries(&cfg, None, false, "localhost")
            .unwrap_err()
            .to_string();
        assert_contains(
            &err,
            "is not supported for Antibody Capture libraries on the SBX",
        );
    }

    #[test]
    fn test_check_platform_chemistries_sbx_chemistry_unrestricted_for_pd() {
        check_platform_chemistries_csv(SBX_MFRP_AB_PER_ROW, true).unwrap();
    }

    #[test]
    fn test_check_platform_chemistries_sbx_chemistry_gene_expression_fallback_supported() {
        check_platform_chemistries_csv(
            r"
[gene-expression]
ref,/path/to/gex/ref
probe-set,/path/to/probe_set.csv
chemistry,SFRP
create-bam,true

[libraries]
platform,read_path,feature_types,fastq_id
sbx,/path/to/gex,Gene Expression,
",
            false,
        )
        .unwrap();
    }

    #[test]
    fn test_check_platform_chemistries_sbx_chemistry_set_expansion_unsupported() {
        // The MFRP chemistry set expands to MFRP-Ab for Antibody Capture
        // (and to the equally unsupported MFRP-RNA for Gene Expression, so
        // that library is left out here),
        // which reads its sample probe barcode from R2 and so is not
        // supported on SBX.
        assert_platform_chemistries_fail(
            r"
[gene-expression]
ref,/path/to/gex/ref
probe-set,/path/to/probe_set.csv
chemistry,MFRP
create-bam,true

[feature]
ref,/path/to/feature_ref.csv

[libraries]
platform,read_path,feature_types,fastq_id
sbx,/path/to/ab,Antibody Capture,

[samples]
sample_id,probe_barcode_ids
s1,BC001+AB001
",
            false,
            &["MFRP-Ab", "Antibody", "SBX"],
        );
    }

    fn ocm_chemistry_config(chemistry: &str) -> MultiConfigCsv {
        let contents = format!(
            r"
            [gene-expression]
            ref,/ref
            create-bam,false
            {chemistry}

            [libraries]
            fastq_id,fastqs,feature_types
            gex,/path/to/fastqs,Gene Expression

            [samples]
            sample_id,ocm_barcode_ids
            Sample1,OB1
            Sample2,OB2
            "
        );
        MultiConfigCsv::from_reader(contents.as_bytes(), XtraData::new("tests")).unwrap()
    }

    #[test]
    fn test_check_samples_ocm_barcodes_require_ocm_chemistry() {
        for chemistry in ["SC3Pv4", "SC3Pv3", "SC3Pv3HT", "SC5P-R2-v3", "SC5P-PE-v3"] {
            let cfg = ocm_chemistry_config(&format!("chemistry,{chemistry}"));
            let err = check_samples(&cfg, None, &HashMap::new())
                .expect_err(chemistry)
                .to_string();
            assert_contains(&err, "is not an OCM chemistry");
        }
    }

    #[test]
    fn test_check_samples_ocm_barcodes_suggest_ocm_chemistry() {
        let cfg = ocm_chemistry_config("chemistry,SC3Pv4-polyA");
        let err = check_samples(&cfg, None, &HashMap::new())
            .unwrap_err()
            .to_string();
        assert_contains(&err, "(e.g. SC3Pv4-polyA-OCM)");
    }

    #[test]
    fn test_check_samples_ocm_barcodes_allow_ocm_and_auto_chemistry() {
        for chemistry in [
            "chemistry,auto",
            "chemistry,SC3Pv4OCM",
            "chemistry,SC3Pv4-polyA-OCM",
            "chemistry,SC5P-R2-OCM-v3",
            "",
        ] {
            let cfg = ocm_chemistry_config(chemistry);
            check_samples(&cfg, None, &HashMap::new()).expect(chemistry);
        }
    }

    #[test]
    fn check_vdj_reference_reads_a_remote_reference() {
        let local =
            Path::new("../dui_tests/test_resources/reference/vdj_GRCh38_alts_ensembl-4.0.0");
        let remote = file_url(&std::fs::canonicalize(local).unwrap());
        let scratch = TempDir::new().unwrap();
        let scratch_dir = scratch.path().join("vdj_reference");
        assert_eq!(
            check_vdj_reference(&"VDJ reference", &remote, &scratch_dir, "host").unwrap(),
            check_vdj_reference(&"VDJ reference", &local.into(), &scratch_dir, "host").unwrap()
        );
        assert!(!scratch_dir.exists(), "the scratch copy is removed");
        let missing = file_url(&std::fs::canonicalize(".").unwrap());
        let err =
            check_vdj_reference(&"VDJ reference", &missing, &scratch_dir, "host").unwrap_err();
        assert!(
            format!("{err:#}").contains("does not contain the expected file"),
            "{err:#}"
        );
    }

    #[test]
    fn check_vdj_reference_error_codes() {
        let scratch = TempDir::new().unwrap();
        let scratch_dir = scratch.path().join("vdj_reference");
        for (case, reference, invalid_contents) in [
            ("not a fasta", "vdj_invalid_1", true),
            ("bad sequence", "vdj_invalid_2", true),
            ("bad headers", "vdj_invalid_3", true),
            ("no regions.fa", "GRCh38-2020-A-chrM", false),
        ] {
            let local = Path::new("../dui_tests/test_resources/reference").join(reference);
            let err = check_vdj_reference(&"VDJ reference", &local.into(), &scratch_dir, "host")
                .expect_err(case)
                .to_string();
            assert_eq!(
                err.starts_with(&format!("{VDJ_REFERENCE_ERROR_CODE}: ")),
                invalid_contents,
                "{case}: {err}"
            );
            assert_eq!(
                err.contains("does not contain the expected file"),
                !invalid_contents,
                "{case}: {err}"
            );
        }
    }

    /// Check the library types of a Universal or Flex config with one library of each of the
    /// given feature types.
    fn check_cell_calling_feature_types(feature_types: &[&str], flex: bool) -> Result<()> {
        let flex_params = if flex {
            "probe-set,/path/to/probe_set.csv\nchemistry,SFRP\n"
        } else {
            ""
        };
        let libraries: String = feature_types
            .iter()
            .enumerate()
            .map(|(i, feature_type)| format!("/path/to/lib{i},{feature_type},lib{i}\n"))
            .collect();
        let csv = format!(
            "[gene-expression]\nref,/path/to/ref\ncreate-bam,true\n{flex_params}\n\
             [feature]\nref,/path/to/features.csv\n\n\
             [vdj]\nref,/path/to/vdj_ref\n\n\
             [libraries]\nfastqs,feature_types,fastq_id\n{libraries}"
        );
        let cfg = MultiConfigCsv::from_reader(csv.as_bytes(), XtraData::new("tests"))?;
        assert_eq!(cfg.is_rtl(), flex);
        if cfg.is_rtl() {
            check_libraries_rtl(&cfg)?;
        }
        check_cell_calling_libraries(&cfg)
    }

    #[test]
    fn test_check_cell_calling_libraries() {
        for flex in [false, true] {
            for rejected in [
                &["CRISPR Guide Capture"][..],
                &["Custom"],
                &["CRISPR Guide Capture", "Custom"],
                &["CRISPR Guide Capture", "VDJ-T"],
            ] {
                let err = check_cell_calling_feature_types(rejected, flex)
                    .unwrap_err()
                    .to_string();
                assert_contains(
                    &err,
                    "You must specify at least one input library with either library_type == \
                     'Gene Expression' or library_type == 'Antibody Capture'",
                );
            }
            for accepted in [
                &["Gene Expression"][..],
                &["Antibody Capture"],
                &["Gene Expression", "CRISPR Guide Capture"],
                &["Antibody Capture", "CRISPR Guide Capture"],
                &["Antibody Capture", "Custom"],
                &["VDJ-T"],
                &["VDJ-B", "VDJ-T"],
                &["VDJ-T", "Antibody Capture"],
            ] {
                check_cell_calling_feature_types(accepted, flex)
                    .unwrap_or_else(|err| panic!("{accepted:?} flex={flex}: {err:#}"));
            }
        }
    }
}
