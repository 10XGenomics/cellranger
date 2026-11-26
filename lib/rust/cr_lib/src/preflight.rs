use anyhow::{Result, anyhow, bail, ensure};
use bio::alphabets::dna::revcomp;
use cr_h5::PROBE_DATA_LEN;
use cr_types::{
    ERROR_CODE_INFO, FeatureBarcodeType, FeatureReference, FeatureType, MULTI_GENOME_SEPARATOR,
    Probe, ProbeSetReferenceMetadata, ProbeType, ReferenceGenomes, TargetSetPath,
};
use itertools::Itertools;
use martian::MartianRover;
use metric::{TxHashMap, TxHashSet};
use multi::check_readable;
use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use transcriptome::Transcriptome;
use universal_io::UniversalPath;
use vdj_reference::VdjReference;
use vdj_types::VdjRegion;

const MIN_NOFILE: u64 = 1024;

pub fn hostname() -> String {
    if let Ok(n) = ::hostname::get() {
        return n.to_string_lossy().into_owned();
    }
    "<unknown hostname>".to_string()
}

/// Check the global open file handle limit on Linux. Do nothing on macOS.
#[cfg(not(target_os = "linux"))]
#[expect(clippy::unnecessary_wraps)]
fn check_global_file_handle_limit() -> Result<()> {
    Ok(())
}

#[cfg(target_os = "linux")]
fn check_global_file_handle_limit() -> Result<()> {
    use std::path::Path;
    const GLOBAL_NOFILE_PATH: &str = "/proc/sys/fs/file-max";
    const MIN_GLOBAL_NOFILE: i64 = 32_768;

    ensure!(
        Path::new(GLOBAL_NOFILE_PATH).is_file(),
        "TXRNGR10026: On machine: {}, {GLOBAL_NOFILE_PATH} does not exist. {ERROR_CODE_INFO}",
        hostname()
    );

    let files_str = std::fs::read_to_string(GLOBAL_NOFILE_PATH)?;
    let files: i64 = files_str
        .split_ascii_whitespace()
        .next()
        .unwrap_or_default()
        .parse()
        .map_err(|_| {
            anyhow::anyhow!(
                "TXRNGR10027: On machine: {}, {GLOBAL_NOFILE_PATH} contains a non-integer global \
                 open file handle limit: {files_str}. {ERROR_CODE_INFO}",
                hostname(),
            )
        })?;
    ensure!(
        files >= MIN_GLOBAL_NOFILE,
        "TXRNGR10028: On machine: {}, global open file handle limit ({files}) is less than \
         {MIN_GLOBAL_NOFILE}. Please set the global file handle limit to {MIN_GLOBAL_NOFILE} \
         before restarting the pipeline. {ERROR_CODE_INFO}",
        hostname(),
    );
    Ok(())
}

pub fn check_resource_limits() -> Result<()> {
    if let Some(nofile) = rustix::process::getrlimit(rustix::process::Resource::Nofile).maximum {
        ensure!(
            nofile >= MIN_NOFILE,
            "TXRNGR10029: On machine: {}, process open file handle hard limit ({nofile}) is less \
             than {MIN_NOFILE}. Please run `ulimit -n {MIN_NOFILE}` before restarting the \
             pipeline. {ERROR_CODE_INFO}",
            hostname(),
        );
    }

    check_global_file_handle_limit()
}

/// Required probe set CSV metadata.
const REQUIRED_METADATA: [&str; 4] = [
    "panel_name",
    "panel_type",
    "reference_genome",
    "reference_version",
];

/// Probe set CSV headers.
const HEADERS: [&str; 6] = [
    "gene_id",
    "probe_seq",
    "probe_id",
    "included",
    "region",
    "gene_name",
];

/// Probe set CSV required headers
const REQUIRED_HEADERS: [&str; 3] = ["gene_id", "probe_seq", "probe_id"];

/// Minimum number of records in a target set.
const MIN_TARGET_PANEL_LENGTH: usize = 10;

/// Validate the length and content of the gene_id and probe_id columns of the probe set reference CSV.
fn validate_probe_field(field_name: &str, field_value: &str) -> Result<()> {
    ensure!(
        field_value.len() <= PROBE_DATA_LEN,
        "TXRNGR10030: {field_name} must not be longer than {PROBE_DATA_LEN} characters: \
         \"{field_value}\". {ERROR_CODE_INFO}"
    );
    ensure!(
        field_value.chars().all(|c| c.is_ascii_graphic()),
        "TXRNGR10031: {field_name} must contain only ASCII characters: \"{field_value}\". \
         {ERROR_CODE_INFO}"
    );
    Ok(())
}

/// Format a histogram of sequence lengths as "N probes of length L, ...".
fn format_length_counts(length_counts: &HashMap<usize, usize>) -> String {
    length_counts
        .iter()
        .sorted()
        .map(|(len, count)| format!("{count} probes of length {len}"))
        .join(", ")
}

/// Validate that a target set is valid.
///
/// If enforce_min_panel_size is true, check that the user has supplied enough
/// probes for a valid analysis.
///
/// Return a set of target gene IDs that are present in the probe set CSV file.
pub fn validate_target_panel(
    rover: &MartianRover,
    transcriptome: Option<&Transcriptome>,
    ref_genomes: Option<&ReferenceGenomes>,
    probe_set: &TargetSetPath,
    enforce_min_panel_size: bool,
) -> Result<TxHashSet<String>> {
    check_readable(probe_set).map_err(|err| {
        anyhow!(
            "TXRNGR10032: The probe set CSV file is either missing or not readable from {}: \
             {err:#}. {ERROR_CODE_INFO}",
            hostname(),
        )
    })?;

    let metadata = ProbeSetReferenceMetadata::load_from(probe_set)?;
    let mut missing_metadata_fields = REQUIRED_METADATA
        .iter()
        .filter(|&&x| !metadata.contains_key(x))
        .peekable();
    ensure!(
        missing_metadata_fields.peek().is_none(),
        "TXRNGR10033: The following metadata fields are required in the probe set CSV header: \
         \"{}\", but were not found. Please include these fields in #field=value format at the \
         top of the file. {ERROR_CODE_INFO}",
        missing_metadata_fields.format("\", \""),
    );

    let panel_name = metadata.panel_name();
    ensure!(
        !panel_name.contains('/'),
        "TXRNGR10034: The character \"/\" cannot appear in the probe set CSV panel name: \
         {panel_name}. {ERROR_CODE_INFO}"
    );

    let Some(file_format_version) = metadata.get("probe_set_file_format") else {
        bail!(
            "TXRNGR10035: The probe_set_file_format metadata field is required in the probe set \
             CSV file header. {ERROR_CODE_INFO}"
        );
    };
    match (
        file_format_version.parse::<f64>(),
        file_format_version.contains('.'),
    ) {
        (Ok(v), true) if v > 3.0 => bail!(
            "TXRNGR10039: The probe set CSV file contains unknown \
             #probe_set_file_format={file_format_version}. Must be 3.0 or less. {ERROR_CODE_INFO}"
        ),
        (Err(_), true) | (Ok(_), false) => bail!(
            "TXRNGR10040: The probe set CSV file contains an invalid value for the \
             #probe_set_file_format={file_format_version}. It must conform to the format X.Y, \
             such as 1.0. {ERROR_CODE_INFO}"
        ),
        _ => (),
    }

    if let Some(ref_info) = ref_genomes {
        for probe_set_genome in metadata.reference_genome().split(MULTI_GENOME_SEPARATOR) {
            ensure!(
                ref_info
                    .genomes
                    .iter()
                    .any(|g| g.as_str() == probe_set_genome),
                "TXRNGR10041: Probe set CSV reference genome \"{probe_set_genome}\" (split from \
                 \"{}\") does not match reference genome(s) in the reference: {:?}. \
                 {ERROR_CODE_INFO}",
                metadata.reference_genome(),
                ref_info.genomes,
            );
        }

        if let Some(reference_version) = &ref_info.version {
            let probe_set_version = metadata.reference_version();
            if probe_set_version != reference_version {
                let msg = format!(
                    "Reference version \"{reference_version}\" does not match \
                     probe set CSV reference version \"{probe_set_version}\""
                );
                if ref_info.genomes.len() >= 2 {
                    rover.alarm(&msg).unwrap();
                } else {
                    bail!("TXRNGR10042: {msg}. {ERROR_CODE_INFO}");
                }
            }
        }
    }

    // Read the probe set CSV file.
    let mut reader = csv::ReaderBuilder::new()
        .comment(Some(b'#'))
        .from_reader(probe_set.open_maybe_compressed()?);
    let headers: Vec<&str> = reader.headers()?.into_iter().collect();
    let mut duplicate_headers = headers.iter().duplicates().unique().peekable();
    ensure!(
        duplicate_headers.peek().is_none(),
        "TXRNGR10043: The probe set CSV file header contains a duplicate field: \"{}\". \
         Please ensure that the file has no duplicated fields. {ERROR_CODE_INFO}",
        duplicate_headers.format(", ")
    );

    let (required_headers_present, missing_headers): (Vec<_>, Vec<_>) = REQUIRED_HEADERS
        .iter()
        .copied()
        .partition(|x| headers.contains(x));
    ensure!(
        missing_headers.is_empty(),
        "TXRNGR10044: The probe set CSV file header does not contain one or more required \
         comma-separated fields: \"{}\". The following required fields were found: \"{}\". \
         Please check that the file is in CSV format and has the required field names. \
         {ERROR_CODE_INFO}",
        missing_headers.into_iter().format("\", \""),
        required_headers_present.into_iter().format("\", \""),
    );

    let extra_headers: Vec<_> = headers.iter().filter(|x| !HEADERS.contains(x)).collect();
    ensure!(
        extra_headers.is_empty(),
        "TXRNGR10045: The probe set CSV file header contains invalid columns: \"{}\". Only the \
         following comma-delimited fields may be used in the file header: \"{}\". \
         {ERROR_CODE_INFO}",
        extra_headers.into_iter().format("\", \""),
        HEADERS.iter().format("\", \""),
    );

    let hdr_to_idx: TxHashMap<_, _> = headers
        .into_iter()
        .enumerate()
        .map(|(i, h)| (h.to_string(), i))
        .collect();

    let gene_id_idx = hdr_to_idx["gene_id"];
    for (i, record) in reader.records().enumerate() {
        let row = 2 + metadata.len() + i; // 1 for 0-indexing, 1 for header
        if let Err(ref error) = record {
            match error.kind() {
                &csv::ErrorKind::UnequalLengths {
                    pos: _,
                    expected_len: _,
                    len,
                } => {
                    ensure!(
                        len as usize <= hdr_to_idx.len(),
                        "TXRNGR10047: The probe set CSV file contains more columns than the \
                         header on row {row}. Please use a CSV file with a header for each \
                         column and a value for each column in each row. You may have a \
                         comma character in a field. Commas are permitted in some fields, \
                         but fields containing commas must be enclosed in quotes. \
                         {ERROR_CODE_INFO}",
                    );
                    bail!(
                        "TXRNGR10048: The probe set CSV file contains an empty column or fewer \
                         columns than the header on row {row}. You might have a missing comma. \
                         Please use a CSV file with a header for each column and a value for \
                         each column in each row. {ERROR_CODE_INFO}",
                    );
                }
                _ => {
                    bail!(
                        "TXRNGR10049: The probe set CSV file failed to parse on row {row}. \
                         {ERROR_CODE_INFO}"
                    )
                }
            }
        }

        let record = record?;
        if let Some(gene_id) = record.get(gene_id_idx) {
            validate_probe_field("gene_id", gene_id)?;
        }

        if let Some(&idx) = hdr_to_idx.get("probe_seq")
            && let Some(probe_seq) = record.get(idx)
        {
            // The length bound applies to RTL probes. The length of a gap-align probe depends
            // on the length of its gap. A sequence with invalid hyphens is reported when the
            // probe set is read below.
            const PROBE_SEQ_MIN_LEN: usize = 30;
            const PROBE_SEQ_MAX_LEN: usize = 50;
            let is_rtl = matches!(ProbeType::from_probe_seq("", probe_seq), Ok(ProbeType::RTL));
            let num_nucleotides = probe_seq.bytes().filter(|&b| b != b'-').count();
            ensure!(
                !is_rtl || (PROBE_SEQ_MIN_LEN..=PROBE_SEQ_MAX_LEN).contains(&num_nucleotides),
                "TXRNGR10130: The probe sequence \"{probe_seq}\" on row {row} must be between \
                 {PROBE_SEQ_MIN_LEN} and {PROBE_SEQ_MAX_LEN} nucleotides. {ERROR_CODE_INFO}",
            );
        }

        if let Some(&idx) = hdr_to_idx.get("probe_id")
            && let Some(probe_id) = record.get(idx)
        {
            validate_probe_field("probe_id", probe_id)?;
        }

        if let Some(&idx) = hdr_to_idx.get("included")
            && let Some(included) = record.get(idx)
        {
            ensure!(
                matches!(included.to_lowercase().as_str(), "true" | "false"),
                "TXRNGR10055: The column \"included\" must be \"true\" or \"false\" but saw \
                 \"{included}\". {ERROR_CODE_INFO}"
            );
        }

        if let Some(&gene_name_index) = hdr_to_idx.get("gene_name") {
            let gene_id = &record[gene_id_idx];
            let Some(gene_name) = record.get(gene_name_index) else {
                bail!(
                    "TXRNGR10056: gene_name must not be empty for {gene_id} on row {row}. \
                     {ERROR_CODE_INFO}"
                );
            };
            ensure!(
                !gene_name.is_empty(),
                "TXRNGR10057: gene_name must not be empty for {gene_id} on row {row}. \
                 {ERROR_CODE_INFO}",
            );
            validate_probe_field("gene_name", gene_name)?;
            if let Some(transcriptome) = transcriptome
                && let Some(gene_index) = transcriptome.gene_id_to_idx.get(gene_id)
            {
                let transcriptome_gene_name =
                    transcriptome.genes[gene_index.0 as usize].name.as_str();
                ensure!(
                    gene_name == transcriptome_gene_name,
                    "TXRNGR10058: The gene_name {gene_name} of gene_id {gene_id} on row {row} \
                     does not match the gene name {transcriptome_gene_name} in the \
                     transcriptome. {ERROR_CODE_INFO}",
                );
            }
        }
    }

    let probes = probe_set.read(None)?;

    let mut duplicate_probe_ids = probes
        .iter()
        .map(|x| &x.probe_id)
        .duplicates()
        .sorted()
        .peekable();
    ensure!(
        duplicate_probe_ids.peek().is_none(),
        "TXRNGR10053: The probe set CSV file contains duplicate probe IDs: \"{}\". \
         All entries in the probe_id column must be unique. {ERROR_CODE_INFO}",
        duplicate_probe_ids.format("\", \""),
    );

    if enforce_min_panel_size {
        let total_records = probes.len();
        let excluded_records = probes.iter().filter(|r| !r.included).count();

        ensure!(
            total_records >= MIN_TARGET_PANEL_LENGTH,
            "TXRNGR10059: {MIN_TARGET_PANEL_LENGTH} or more records must be specified in the \
             probe set CSV file for compatibility with downstream analysis. Number of records \
             found: {total_records}. {ERROR_CODE_INFO}"
        );

        ensure!(
            (total_records - excluded_records) >= MIN_TARGET_PANEL_LENGTH,
            "TXRNGR10060: {MIN_TARGET_PANEL_LENGTH} or more records must be specified in the \
             probe set CSV file for compatibility with downstream analysis. Number of records \
             found: {total_records}. Number of records set to false for the `included` field: \
             {excluded_records}. {ERROR_CODE_INFO}",
        );
    }

    let probe_seq_lengths = probes
        .iter()
        .filter(|x| x.probe_type == ProbeType::RTL)
        .map(Probe::nucleotides_len)
        .counts();
    ensure!(
        probe_seq_lengths.len() <= 1,
        "TXRNGR10129: All probe sequences without a gap must be the same length. The probe \
         set CSV file contains probe sequences of different lengths: {}. {ERROR_CODE_INFO}",
        format_length_counts(&probe_seq_lengths),
    );

    let (lhs_lengths, rhs_lengths): (Vec<_>, Vec<_>) = probes
        .iter()
        .map(Probe::half_lengths)
        .process_results(|iter| iter.unzip())?;
    let lhs_lengths = lhs_lengths.into_iter().filter(|&x| x > 0).counts();
    let rhs_lengths = rhs_lengths.into_iter().filter(|&x| x > 0).counts();
    ensure!(
        lhs_lengths.len() <= 1 && rhs_lengths.len() <= 1,
        "TXRNGR10137: All left probe halves must be the same length, and all right probe \
         halves must be the same length, excluding any gap. The probe set CSV file contains \
         left halves of lengths: {} and right halves of lengths: {}. {ERROR_CODE_INFO}",
        format_length_counts(&lhs_lengths),
        format_length_counts(&rhs_lengths),
    );

    Ok(probes.into_iter().map(|x| x.gene.id).collect())
}

pub fn check_crispr_target_genes(
    transcriptome: &Transcriptome,
    feature_ref: &FeatureReference,
    target_gene_ids: Option<&TxHashSet<String>>,
) -> Result<()> {
    const SPECIAL_IDS: [&str; 3] = ["none", "non-targeting", "ignore"];

    let gene_id_to_name: TxHashMap<_, _> = transcriptome
        .genes
        .iter()
        .map(|x| (x.id.as_str(), x.name.as_str()))
        .collect();
    let mut error_msgs: Vec<String> = Vec::new();
    for feat in &feature_ref.feature_defs {
        if feat.feature_type != FeatureType::Barcode(FeatureBarcodeType::Crispr) {
            continue;
        }
        if let Some(target_id) = feat.tags.get("target_gene_id").map(String::as_str) {
            if SPECIAL_IDS.contains(&target_id.to_ascii_lowercase().as_str()) {
                continue;
            }
            if let Some(gene_name) = gene_id_to_name.get(target_id) {
                if let Some(ids) = target_gene_ids
                    && !ids.contains(target_id)
                {
                    error_msgs.push(format!(
                        "TXRNGR10061: CRISPR: Feature id \"{feat_id}\": You specified \
                         target_gene_id = \"{target_id}\" as a guide RNA in the feature \
                         reference, but this gene is not specified in the gene_id column of \
                         the probe set CSV file. {ERROR_CODE_INFO}",
                        feat_id = feat.id
                    ));
                    continue;
                }
                match feat.tags.get("target_gene_name") {
                    Some(target_name) if !target_name.is_empty() => {
                        if target_name != gene_name {
                            error_msgs.push(format!(
                                "TXRNGR10062: CRISPR: Feature id \"{feat_id}\": You specified \
                                 target_gene_id = \"{target_id}\" and target_gene_name = \
                                 \"{target_name}\" in the feature reference, but the \
                                 transcriptome has gene_id = \"{target_id}\" with name = \
                                 \"{gene_name}\". Please ensure the target_gene_name field has \
                                 the correct gene name that matches the transcriptome. \
                                 {ERROR_CODE_INFO}",
                                feat_id = feat.id
                            ));
                        }
                    }
                    _ => error_msgs.push(format!(
                        "TXRNGR10063: CRISPR: Feature id \"{feat_id}\": No target_gene_name \
                         specified for target_gene_id = \"{target_id}\" in the feature \
                         reference. {ERROR_CODE_INFO}",
                        feat_id = feat.id
                    )),
                }
            } else {
                error_msgs.push(format!(
                    "TXRNGR10064: CRISPR: Feature id \"{feat_id}\": A target_gene_id \
                     (\"{target_id}\") does not exist in the transcriptome. Please specify a \
                     target_gene_id that exists in the reference, or use the string \
                     \"Non-Targeting\" to indicate a control guide. {ERROR_CODE_INFO}",
                    feat_id = feat.id
                ));
            }
        }
    }

    let n = error_msgs.len();
    let trailing = if n > 20 {
        format!("\n\n(showing first 20 of {n} errors)")
    } else {
        String::new()
    };
    ensure!(
        error_msgs.is_empty(),
        "{n} CRISPR guide feature definition errors were found in the feature reference \
         file. Please fix the following issues and try again:\n\n{messages}{trailing}",
        messages = error_msgs[..n.min(20)].iter().format("\n\n")
    );
    Ok(())
}

pub fn check_vdj_inner_enrichment_primers(
    vdj_ref_path: Option<&UniversalPath>,
    vdj_ref: Option<&VdjReference>,
    inner_enrichment_primers: &UniversalPath,
) -> Result<Vec<String>> {
    check_readable(inner_enrichment_primers).map_err(|err| {
        anyhow!(
            "TXRNGR10065: The file specifying inner enrichment primers does not exist or is not \
             readable ({err:#}). Please check the path on machine {}. {ERROR_CODE_INFO}",
            hostname(),
        )
    })?;
    let mut rdr = BufReader::new(inner_enrichment_primers.open_stream()?);
    let mut buf = String::new();

    let mut primers = vec![];
    let mut lineno = 1;
    while rdr.read_line(&mut buf)? > 0 {
        let primer = buf.trim_end().to_string();
        ensure!(
            !primer.is_empty(),
            "TXRNGR10066: Line number {lineno} in the inner enrichment primers file \
             ({inner_enrichment_primers}) is empty. \
             Please specify a newline separated list of primers. {ERROR_CODE_INFO}",
        );
        for (col, base) in primer.chars().enumerate() {
            ensure!(
                matches!(base, 'A' | 'C' | 'G' | 'T'),
                "TXRNGR10067: Inner enrichment primers file ({}) contains non-ACGT \
                 characters, which are not supported (Found {base} on line {lineno}, character {}). \
                 Please specify a newline separated list of primers. {ERROR_CODE_INFO}",
                inner_enrichment_primers,
                col + 1,
            );
        }
        primers.push(primer);
        buf.clear();
        lineno += 1;
    }

    if let Some(vdj_ref) = vdj_ref {
        let mut invalid_primers = primers
            .iter()
            .filter(|&primer| {
                let primer_rc = revcomp(primer.as_bytes());
                !vdj_ref.iter_region_filtered(VdjRegion::C).any(|entry| {
                    entry
                        .sequence
                        .windows(primer_rc.len())
                        .any(|x| x == primer_rc)
                })
            })
            .peekable();
        ensure!(
            invalid_primers.peek().is_none(),
            "TXRNGR10068: None of the C-REGIONs in the reference ({}) is targeted by the \
             following inner enrichment primer(s): {}. {ERROR_CODE_INFO}",
            vdj_ref_path.unwrap(),
            invalid_primers.format(", "),
        );
    }
    Ok(primers)
}

const KNOWN_PRIMERS: [&str; 23] = [
    // Human TCR primers
    "AGTCTCTCAGCTGGTACACG",
    "TCTGATGGCTCAAACACAGC",
    // Human IG primers
    "GGGAAGTTTCTGGCGGTCA",
    "GGTGGTACCCAGTTATCAAGCAT",
    "GTGTCCCAGGTCACCATCAC",
    "TCCTGAGGACTGTAGGACAGC",
    "CACGCTGCTCGTATCCGA",
    "TAGCTGCTGGCCGC",
    "GCGTTATCCACCTTCCACTGT",
    // Mouse TCR primers
    "AGTCAAAGTCGGTGAACAGGCA",
    "GGCCAAGCACACGAGGGTA",
    // Mouse IG primers
    "TACACACCAGTGTGGCCTT",
    "CAGGCCACTGTCACACCACT",
    "CAGGTCACATTCATCGTGCCG",
    "GAGGCCAGCACAGTGACCT",
    "GCAGGGAAGTTCACAGTGCT",
    "CTGTTTGAGATCAGTTTGCCATCCT",
    "TGCGAGGTGGCTAGGTACTTG",
    "CCCTTGACCAGGCATCC",
    "AGGTCACGGAGGAACCAGTTG",
    "GGCATCCCAGTGTCACCGA",
    "AGAAGATCCACTTCACCTTGAAC",
    "GAAGCACACGACTGAGGCAC",
];

pub fn check_vdj_known_enrichment_primers(
    vdj_ref_path: &UniversalPath,
    vdj_ref: &VdjReference,
) -> Result<()> {
    for &primer in &KNOWN_PRIMERS {
        let primer_rc = revcomp(primer.as_bytes());
        for entry in vdj_ref.iter_region_filtered(VdjRegion::C) {
            // the following is O(n^2), but fast for short things (which we expect here)
            // the rust standard library provides no good way to do this, so we do it ourselves
            if entry
                .sequence
                .windows(primer_rc.len())
                .any(|s| s == primer_rc)
            {
                return Ok(());
            }
        }
    }
    bail!(
        "TXRNGR10069: Inner enrichment primers are required for species other than human or \
         mouse for which primers are not provided by 10x Genomics. None of the constant regions \
         in the reference ({vdj_ref_path}) is targeted by the known primers. {ERROR_CODE_INFO}",
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use glob::glob;
    use insta::assert_debug_snapshot;
    use martian::Resource;
    use std::path::{Path, PathBuf};
    use tempfile::tempdir;

    fn rover() -> MartianRover {
        let tmpdir = tempdir().unwrap();
        MartianRover::new(
            tmpdir.path(),
            Resource::new().mem_gb(1).vmem_gb(1).threads(1),
        )
    }

    #[test]
    fn test_invalid_target_panels() -> Result<()> {
        let target_panels: Vec<_> = glob("test/target_panels/invalid_csvs/*.csv")?.try_collect()?;
        let outs: Vec<_> = target_panels
            .iter()
            .sorted()
            .map(|target_panel| {
                (
                    target_panel,
                    format!(
                        "{:#}",
                        validate_target_panel(
                            &rover(),
                            None,
                            None,
                            &TargetSetPath::from(target_panel.as_path()),
                            true,
                        )
                        .unwrap_err()
                    ),
                )
            })
            .collect();
        assert_debug_snapshot!(outs);
        Ok(())
    }

    #[test]
    fn test_valid_gap_align_target_panel() -> Result<()> {
        // RTL probes with and without a hyphen, and paired gap-align probes with gaps of
        // various lengths, and unpaired gap-align probes.
        let target_genes = validate_target_panel(
            &rover(),
            None,
            None,
            &TargetSetPath::from(Path::new(
                "test/target_panels/valid_gap_align_probe_set.csv",
            )),
            true,
        )?;
        assert_eq!(
            target_genes,
            TxHashSet::from_iter(["ENSG00000234703".to_string()])
        );
        Ok(())
    }

    #[test]
    fn test_valid_target_panels_two_genomes() -> Result<()> {
        let target_panels = [
            "test/probe_sets/GRCh38-fmt3-refv24.csv",
            "test/probe_sets/mm10-fmt3-refv20.csv",
        ]
        .map(PathBuf::from);
        let ref_genomes = ReferenceGenomes::from_reference_path(
            &"test/reference/GRCh38-and-mm10_ref_tiny".into(),
        )?;
        let outs: Vec<_> = target_panels
            .iter()
            .sorted()
            .map(|target_panel| {
                (
                    target_panel,
                    validate_target_panel(
                        &rover(),
                        None,
                        Some(&ref_genomes),
                        &TargetSetPath::from(target_panel.as_path()),
                        true,
                    ),
                )
            })
            .collect();
        assert_debug_snapshot!(outs);
        Ok(())
    }

    #[test]
    fn test_vdj_enrichment_primers() {
        let vdj_ref_path =
            Path::new("../dui_tests/test_resources/reference/vdj_GRCh38_alts_ensembl-4.0.0");
        let vdj_ref = &VdjReference::from_reference_folder(vdj_ref_path).unwrap();
        let vdj_ref_remote = vdj_ref_path.into();
        assert!(
            check_vdj_inner_enrichment_primers(
                Some(&vdj_ref_remote),
                Some(vdj_ref),
                &"test/preflight/vdj_human_t_inner_primers.txt".into()
            )
            .is_ok()
        );
        assert!(
            check_vdj_inner_enrichment_primers(
                Some(&vdj_ref_remote),
                Some(vdj_ref),
                &"test/preflight/vdj_invalid_primers.txt".into()
            )
            .is_err()
        );
        let primers =
            std::fs::canonicalize("test/preflight/vdj_human_t_inner_primers.txt").unwrap();
        assert!(
            check_vdj_inner_enrichment_primers(
                Some(&vdj_ref_remote),
                Some(vdj_ref),
                &format!("file://{}", primers.display()).into()
            )
            .is_ok()
        );
    }
}
