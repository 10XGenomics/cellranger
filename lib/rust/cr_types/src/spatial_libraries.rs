//! Space Ranger `--libraries` CSV parsing.

use crate::csv_parser::CsvParser;
use crate::libraries::{
    FASTQ_ID, FEATURE_TYPES, LANES, LIBS_ANY_REQ_HDRS, LIBS_SPATIAL_OPT_HDRS, Lanes, Library,
    PHYSICAL_LIBRARY_ID, PLATFORM, ParseFeatureType, READ_PATH, data_type_for_row,
    default_physical_library_id,
};
use crate::types::{LibraryType, SequencingPlatform};
use crate::{
    LIBS_LEGACY_OPT_HDRS, LIBS_LEGACY_REQ_HDRS, LegacyLibrariesEntry, parse_legacy_libraries_csv,
};
use anyhow::{Context, Result, bail, ensure};
use itertools::Itertools;
use metric::TxHashMap;
use regex::Regex;
use std::collections::HashSet;
use std::path::Path;
use std::sync::LazyLock;
use universal_io::UniversalPath;

/// The spatial libraries.csv supports two schemas: the Universal format
/// shared with multi's `[libraries]` section, and the legacy spatial
/// format.
#[derive(Debug)]
pub enum SpatialLibrariesParsed {
    /// Universal-format rows (supports non-Illumina).
    Universal(Vec<Library>),
    /// Legacy spatial-format rows.
    Legacy(Vec<LegacyLibrariesEntry>),
}

/// Parse a spatial libraries CSV, auto-detecting Universal vs legacy format.
pub fn parse_spatial_libraries_csv(file: &Path) -> Result<SpatialLibrariesParsed> {
    let headers = read_csv_headers(file)?;
    let headers_set: HashSet<&str> = headers
        .iter()
        .map(String::as_str)
        .filter(|h| !h.is_empty())
        .collect();

    // Check Universal format first
    if LIBS_ANY_REQ_HDRS.iter().all(|h| headers_set.contains(h)) {
        check_no_extra_columns(
            &headers_set,
            LIBS_ANY_REQ_HDRS,
            LIBS_SPATIAL_OPT_HDRS,
            "Universal",
        )?;

        return parse_universal_libraries_csv(file).map(SpatialLibrariesParsed::Universal);
    }

    // Fall back to Legacy format
    if LIBS_LEGACY_REQ_HDRS.iter().all(|h| headers_set.contains(h)) {
        check_no_extra_columns(
            &headers_set,
            LIBS_LEGACY_REQ_HDRS,
            LIBS_LEGACY_OPT_HDRS,
            "Legacy",
        )?;

        return parse_legacy_libraries_csv(file).map(SpatialLibrariesParsed::Legacy);
    }

    bail!(
        "Libraries CSV has unrecognized headers [{}]. Expected one of:\n  \
         Universal format (required columns): [{}]\n  \
         Legacy format (required columns): [{}]",
        headers.join(", "),
        LIBS_ANY_REQ_HDRS.join(", "),
        LIBS_LEGACY_REQ_HDRS.join(", "),
    );
}

/// Read just the header row from a CSV file using the same csv-crate
fn read_csv_headers(file: &Path) -> Result<Vec<String>> {
    let mut reader = csv::ReaderBuilder::new()
        .trim(csv::Trim::All)
        .from_path(file)
        .with_context(|| format!("Error opening libraries file: {}", file.display()))?;
    Ok(reader.headers()?.iter().map(String::from).collect())
}

/// Reject any column that isn't in `required` or `optional`.
fn check_no_extra_columns(
    headers: &HashSet<&str>,
    required: &[&str],
    optional: &[&str],
    format_name: &str,
) -> Result<()> {
    // Check directly against the slices to avoid allocating a new HashSet
    let extras: Vec<&str> = headers
        .iter()
        .copied()
        .filter(|&h| !required.contains(&h) && !optional.contains(&h))
        .sorted()
        .collect();

    ensure!(
        extras.is_empty(),
        "Libraries CSV ({format_name} format) has unexpected columns: [{}]. \
         Allowed columns: required=[{}], optional=[{}]",
        extras.join(", "),
        required.join(", "),
        optional.join(", "),
    );

    Ok(())
}

/// Same rule as `multi::config::parse::parse_range`: a positive integer or
/// an inclusive range of positive integers (1-based, no leading zeros).
static LANE_PART_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^([1-9][0-9]*)(?:-([1-9][0-9]*))?$").unwrap());

/// Parse the `lanes` column of a Universal libraries CSV row.
///
/// Accepts: `any`, comma-separated lanes (`1,2,3`), inclusive ranges
/// (`1-3`), and mixed forms (`1,3-5,7`). Empty / missing → `Lanes::Any`.
fn parse_lanes_str(s: &str) -> Result<Lanes> {
    let s = s.trim();
    if s.is_empty() || s.eq_ignore_ascii_case("any") {
        return Ok(Lanes::Any);
    }
    let mut nums: Vec<usize> = Vec::new();
    for part in s.split(',') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        let cap = LANE_PART_RE.captures(part).with_context(|| {
            format!(
                "invalid lane '{part}' in '{s}': lanes must be positive integers \
                 (1-based, e.g. '1', '1,2,3', '1-3', '1,3-5')"
            )
        })?;
        let start: usize = cap[1].parse().expect("regex guarantees positive int");
        let end: usize = cap.get(2).map_or(start, |m| {
            m.as_str().parse().expect("regex guarantees positive int")
        });
        ensure!(start <= end, "invalid lane range '{part}': start > end");
        nums.extend(start..=end);
    }
    Ok(Lanes::Lanes(nums.into_iter().sorted().dedup().collect()))
}

fn opt_col(parser: &CsvParser, col: &str) -> Option<String> {
    if parser.headers().iter().any(|h| h == col) {
        parser.try_get_string(col)
    } else {
        None
    }
}

/// Parse a standalone Universal-format libraries CSV file.
fn parse_universal_libraries_csv(file: &Path) -> Result<Vec<Library>> {
    let mut parser = CsvParser::new(file, LIBS_ANY_REQ_HDRS.iter().copied(), "Libraries CSV")
        .with_context(|| format!("Error opening libraries file: {}", file.display()))?;

    let mut libraries: Vec<Library> = Vec::new();
    let mut fastq_id_counts: TxHashMap<String, usize> = TxHashMap::default();
    let mut auto_vdj_physical_id_count = 0usize;

    for i in 0..parser.len() {
        parser.set_line(i);
        let platform_str = parser.require_string(PLATFORM)?;
        let platform: SequencingPlatform = platform_str
            .parse()
            .with_context(|| format!("invalid {PLATFORM} '{platform_str}' on row {}", i + 1))?;
        let read_path = UniversalPath::from(parser.require_string(READ_PATH)?);
        let feature_type_str = parser.require_string(FEATURE_TYPES)?;
        let feature_type = feature_type_str
            .parse::<ParseFeatureType>()
            .with_context(|| {
                format!(
                    "invalid {FEATURE_TYPES} '{feature_type_str}' on row {}",
                    i + 1
                )
            })?
            .0;

        let fastq_id_raw = opt_col(&parser, FASTQ_ID);
        let lanes = match opt_col(&parser, LANES) {
            Some(s) => parse_lanes_str(&s)
                .with_context(|| format!("invalid {LANES} '{s}' on row {}", i + 1))?,
            None => Lanes::Any,
        };

        let physical_library_id = match opt_col(&parser, PHYSICAL_LIBRARY_ID) {
            Some(s) => s,
            None => {
                if feature_type == LibraryType::VdjAuto {
                    auto_vdj_physical_id_count += 1;
                    ensure!(
                        auto_vdj_physical_id_count == 1,
                        "libraries CSV: no more than 1 VDJ library may rely upon an \
                         auto-generated {PHYSICAL_LIBRARY_ID}. Please either provide \
                         {PHYSICAL_LIBRARY_ID}s for all VDJ libraries or use more \
                         specific {FEATURE_TYPES} like VDJ-T and VDJ-B."
                    );
                }
                default_physical_library_id(feature_type)
            }
        };

        let data_type = data_type_for_row(platform, fastq_id_raw, lanes, &mut fastq_id_counts)
            .with_context(|| format!("on row {}", i + 1))?;

        // Spatial uses CLI-level --chemistry and --subsample-rate
        libraries.push(Library {
            physical_library_id,
            feature_type,
            subsample_rate: None,
            chemistry: None,
            read_path,
            platform,
            data_type,
        });
    }

    Ok(libraries)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::libraries::{DataType, SequencingDataFormat};
    use crate::sample_def::FastqMode;
    use std::assert_matches;
    use std::io::Write;

    fn write_tmp_csv(contents: &str) -> tempfile::NamedTempFile {
        let mut f = tempfile::Builder::new()
            .prefix("libs_csv_test_")
            .suffix(".csv")
            .tempfile()
            .unwrap();
        f.write_all(contents.as_bytes()).unwrap();
        f.flush().unwrap();
        f
    }

    #[test]
    fn parse_lanes_str_variants() {
        assert_eq!(parse_lanes_str("").unwrap(), Lanes::Any);
        assert_eq!(parse_lanes_str("any").unwrap(), Lanes::Any);
        assert_eq!(parse_lanes_str("ANY").unwrap(), Lanes::Any);
        let Lanes::Lanes(v) = parse_lanes_str("3,1,2").unwrap() else {
            panic!()
        };
        assert_eq!(v, vec![1, 2, 3]);
        let Lanes::Lanes(v) = parse_lanes_str("1-4").unwrap() else {
            panic!()
        };
        assert_eq!(v, vec![1, 2, 3, 4]);
        let Lanes::Lanes(v) = parse_lanes_str("1,3-5,2,5,7").unwrap() else {
            panic!()
        };
        assert_eq!(v, vec![1, 2, 3, 4, 5, 7]);
        assert!(parse_lanes_str("xyz").is_err());
        assert!(parse_lanes_str("3-1").is_err());
        // Lanes are 1-based positive ints (parity with multi `[libraries]`).
        assert!(parse_lanes_str("0").is_err());
        assert!(parse_lanes_str("0-2").is_err());
        assert!(parse_lanes_str("1-0").is_err());
        assert!(parse_lanes_str("1,0,2").is_err());
        assert!(parse_lanes_str("01").is_err());
        assert!(parse_lanes_str("-1").is_err());
    }

    #[test]
    fn rejects_csv_with_both_header_sets() {
        // A degenerate file that satisfies both required-header sets. The
        // dispatcher picks Universal first and the extras check trips on the
        // legacy required columns.
        let f = write_tmp_csv(
            "platform,read_path,feature_types,fastqs,library_type,sample\n\
             sbx,/data/run1,Gene Expression,/old,Gene Expression,sampleA\n",
        );
        let err = parse_spatial_libraries_csv(f.path()).unwrap_err();
        assert_eq!(
            format!("{err:#}"),
            "Libraries CSV (Universal format) has unexpected columns: [fastqs, library_type, sample]. Allowed columns: required=[platform, read_path, feature_types], optional=[fastq_id, physical_library_id, lanes]"
        );
    }

    #[test]
    fn rejects_unrecognized_headers() {
        let f = write_tmp_csv("foo,bar,baz\n1,2,3\n");
        let err = parse_spatial_libraries_csv(f.path()).unwrap_err();
        assert_eq!(
            format!("{err:#}"),
            "Libraries CSV has unrecognized headers [foo, bar, baz]. Expected one of:\n  Universal format (required columns): [platform, read_path, feature_types]\n  Legacy format (required columns): [fastqs, library_type, sample]"
        );
    }

    #[test]
    fn rejects_extra_column() {
        let f = write_tmp_csv(
            "platform,read_path,feature_types,fastqs\n\
             sbx,/data/run1,Gene Expression,/old\n",
        );
        let err = parse_spatial_libraries_csv(f.path()).unwrap_err();
        assert_eq!(
            format!("{err:#}"),
            "Libraries CSV (Universal format) has unexpected columns: [fastqs]. Allowed columns: required=[platform, read_path, feature_types], optional=[fastq_id, physical_library_id, lanes]"
        );
    }

    #[test]
    fn universal_csv_minimal_illumina_gex() {
        let f = write_tmp_csv(
            "platform,read_path,feature_types,fastq_id\n\
             ilmn,/data/run1,Gene Expression,sample1\n",
        );
        let libs = parse_universal_libraries_csv(f.path()).unwrap();
        assert_eq!(libs.len(), 1);
        let l = &libs[0];
        assert_eq!(l.platform, SequencingPlatform::Illumina);
        assert_eq!(l.feature_type, LibraryType::Gex);
        assert_eq!(l.read_path.to_string(), "/data/run1");
        assert_matches!(
            &l.data_type,
            DataType::Bcl2Fastq { fastq_id, .. } if fastq_id == "sample1"
        );
    }

    #[test]
    fn universal_csv_illumina_requires_fastq_id() {
        let f = write_tmp_csv(
            "platform,read_path,feature_types\n\
             ilmn,/data/run1,Gene Expression\n",
        );
        let err = parse_universal_libraries_csv(f.path()).unwrap_err();
        assert_eq!(
            format!("{err:#}"),
            "on row 1: missing required field 'fastq_id' for platform=ilmn"
        );
    }

    #[test]
    fn universal_accepts_declared_optionals() {
        let f = write_tmp_csv(
            "platform,read_path,feature_types,fastq_id,lanes,physical_library_id\n\
             ilmn,/data/run1,Gene Expression,lib1,1-2,GEX_1\n",
        );
        let parsed = parse_spatial_libraries_csv(f.path()).unwrap();
        match parsed {
            SpatialLibrariesParsed::Universal(libs) => {
                assert_eq!(libs.len(), 1);
                assert_eq!(libs[0].physical_library_id, "GEX_1");
            }
            SpatialLibrariesParsed::Legacy(_) => panic!("expected Universal"),
        }
    }

    #[test]
    fn universal_csv_rejects_unknown_platform() {
        let f = write_tmp_csv(
            "platform,read_path,feature_types\n\
             unknown,/data,Gene Expression\n",
        );
        let err = parse_universal_libraries_csv(f.path()).unwrap_err();
        assert_eq!(
            format!("{err:#}"),
            "invalid platform 'unknown' on row 1: Matching variant not found"
        );
    }

    #[test]
    fn universal_csv_duplicate_fastq_id_renamed() {
        let f = write_tmp_csv(
            "platform,read_path,feature_types,fastq_id\n\
             ilmn,/data/run1,Gene Expression,dup\n\
             ilmn,/data/run2,Antibody Capture,dup\n",
        );
        let libs = parse_universal_libraries_csv(f.path()).unwrap();
        let DataType::Bcl2Fastq {
            fastq_id,
            ilmn_fastq_id,
            ..
        } = &libs[0].data_type
        else {
            panic!()
        };
        assert_eq!(fastq_id, "dup");
        assert!(ilmn_fastq_id.is_none());
        let DataType::Bcl2Fastq {
            fastq_id,
            ilmn_fastq_id,
            ..
        } = &libs[1].data_type
        else {
            panic!()
        };
        assert_eq!(fastq_id, "dup (2)");
        assert_eq!(ilmn_fastq_id.as_deref(), Some("dup"));
    }

    #[test]
    fn universal_csv_sbx_longread() {
        let f = write_tmp_csv(
            "platform,read_path,feature_types\n\
             sbx,/data/sbx_run,Gene Expression\n",
        );
        let libs = parse_universal_libraries_csv(f.path()).unwrap();
        assert_eq!(libs[0].platform, SequencingPlatform::Sbx);
        assert_matches!(
            libs[0].data_type,
            DataType::LongRead {
                format: SequencingDataFormat::Fastq
            }
        );
        assert_eq!(libs[0].to_sample_def().fastq_mode, FastqMode::SBX);
    }

    #[test]
    fn test_declared_sample_def_records_platform() {
        let f = write_tmp_csv(
            "platform,read_path,feature_types\n\
             sbx,/data/sbx_run,Gene Expression\n",
        );
        let libs = parse_universal_libraries_csv(f.path()).unwrap();
        assert_eq!(libs[0].to_sample_def().declared_platform, None);
        assert_eq!(
            libs[0]
                .to_sample_def_with_declared_platform()
                .declared_platform,
            Some(SequencingPlatform::Sbx)
        );
    }
}
