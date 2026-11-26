//! Probe set reference CSV

use crate::probe_set::{Probe, ProbeRegion, ProbeType};
use crate::reference::feature_reference::get_genome_from_feature_id;
use crate::reference::reference_info::ReferenceInfo;
use crate::{FeatureID, FeatureName, GenomeName, martian_universal_path_type};
use anyhow::{Context, Result, ensure};
use itertools::Itertools;
use metric::TxHashMap;
use std::path::Path;
use transcriptome::{Gene, Transcriptome};

martian_universal_path_type! {
    /// Path to a probe set CSV file.
    pub TargetSetPath, "csv"
}

/// The probe set reference CSV file format version.
pub const PROBE_SET_FILE_FORMAT: &str = "3.0";

/// The probe set reference CSV header.
pub const PROBE_SET_HEADER: [&str; 6] = [
    "gene_id",
    "probe_seq",
    "probe_id",
    "included",
    "region",
    "gene_name",
];

/// Valid probe seq characters (ACGT, hyphens for gaps).
pub const VALID_PROBE_SEQ_CHARS: [char; 5] = ['A', 'C', 'G', 'T', '-'];

#[derive(thiserror::Error, Debug, PartialEq)]
pub(crate) enum ProbeSetError {
    #[error(
        "TXRNGR10051: Invalid character '{c}' in probe sequence of probe {probe_id}: {probe_seq}"
    )]
    InvalidSeqChar {
        c: char,
        probe_id: String,
        probe_seq: String,
    },
    #[error("TXRNGR10131: Too many hyphens in sequence of probe {probe_id}: {probe_seq}")]
    TooManyHyphens { probe_id: String, probe_seq: String },
    #[error(
        "TXRNGR10132: An unpaired probe must have exactly one hyphen for probe {probe_id}: {probe_seq}"
    )]
    UnpairedProbeWrongHyphens { probe_id: String, probe_seq: String },
    #[error(
        "TXRNGR10046: Incorrect header in probe set CSV. Column {column} must be '{expected}' but saw '{actual}'"
    )]
    IncorrectHeaderColumn {
        column: usize,
        expected: String,
        actual: String,
    },
}

impl TargetSetPath {
    /// Return the number of probes in the probe set CSV without parsing or validating them.
    pub fn count_probes(&self) -> Result<usize> {
        csv::ReaderBuilder::new()
            .comment(Some(b'#'))
            .from_reader(self.open_maybe_compressed()?)
            .into_records()
            .process_results(|records| records.count())
            .with_context(|| self.to_string())
    }

    /// Return true when the probe set CSV contains any gap-align probes.
    ///
    /// A gap-align probe is one whose sequence has a hyphen pattern denoting
    /// a paired or unpaired gap, as opposed to an RTL probe.
    pub fn has_gap_align_probes(&self) -> Result<bool> {
        self.probes(None)?
            .process_results(|mut probes| {
                probes.any(|probe| {
                    matches!(
                        probe.probe_type,
                        ProbeType::PairedGapAlign | ProbeType::UnpairedGapAlign
                    )
                })
            })
            .with_context(|| self.to_string())
    }

    /// Return an iterator over the probes in the probe set CSV.
    ///
    /// Gene names are taken from the transcriptome GTF at
    /// `transcriptome_reference_path`, falling back to the CSV's `gene_name` column
    /// and then the gene ID.
    pub fn probes(
        &self,
        transcriptome_reference_path: Option<&Path>,
    ) -> Result<impl Iterator<Item = Result<Probe>>> {
        let gene_id_to_name: TxHashMap<_, _> =
            if let Some(reference_path) = transcriptome_reference_path {
                Transcriptome::from_reference_path(reference_path)?
                    .genes
                    .into_iter()
                    .map(|x| (x.id, x.name))
                    .collect()
            } else {
                TxHashMap::default()
            };
        let genomes = if let Some(transcriptome_reference_path) = transcriptome_reference_path {
            ReferenceInfo::from_reference_path(transcriptome_reference_path)?.genomes
        } else {
            ReferenceInfo::from_probe_set_csv(self)?.genomes
        };
        self.probes_with_gene_names(genomes, gene_id_to_name)
    }

    /// Read a probe set reference CSV.
    ///
    /// Gene names are taken from the transcriptome GTF at
    /// `transcriptome_reference_path`, falling back to the CSV's `gene_name` column
    /// and then the gene ID.
    pub fn read(&self, transcriptome_reference_path: Option<&Path>) -> Result<Vec<Probe>> {
        self.probes(transcriptome_reference_path)?.try_collect()
    }

    /// Return an iterator over the probes, resolving gene names against a caller-supplied map.
    ///
    /// Equivalent to `probes` but skips parsing the transcriptome GTF, which is
    /// the dominant cost of building a probe set reference. The map must
    /// resolve every gene ID in the CSV to the same name the GTF would yield,
    /// or the resulting probes will not compare equal to those built elsewhere
    /// (the gene hashes over both ID and name). A gene absent from the map
    /// falls back to the CSV's `gene_name` column and then the gene ID, as in
    /// `probes`. Taking the arguments by value lets the returned iterator
    /// outlive its locals.
    pub fn probes_with_gene_names(
        &self,
        genomes: Vec<GenomeName>,
        gene_id_to_name: TxHashMap<String, String>,
    ) -> Result<impl Iterator<Item = Result<Probe>>> {
        let mut reader = csv::ReaderBuilder::new()
            .comment(Some(b'#'))
            .from_reader(self.open_maybe_compressed()?);

        // Collect headers as owned strings so the header borrows do not keep
        // the reader alive once into_records() consumes it below.
        let header: Vec<String> = reader
            .headers()
            .unwrap()
            .iter()
            .map(str::to_string)
            .collect();
        ensure!(
            header[0] == "gene_id",
            ProbeSetError::IncorrectHeaderColumn {
                column: 0,
                expected: "gene_id".to_string(),
                actual: header[0].clone(),
            }
        );
        ensure!(
            header[1] == "probe_seq",
            ProbeSetError::IncorrectHeaderColumn {
                column: 1,
                expected: "probe_seq".to_string(),
                actual: header[1].clone(),
            }
        );
        ensure!(
            header[2] == "probe_id",
            ProbeSetError::IncorrectHeaderColumn {
                column: 2,
                expected: "probe_id".to_string(),
                actual: header[2].clone(),
            }
        );
        if let Some(included_header) = header.get(3) {
            ensure!(
                included_header == "included",
                ProbeSetError::IncorrectHeaderColumn {
                    column: 3,
                    expected: "included".to_string(),
                    actual: included_header.clone(),
                }
            );
        }
        if let Some(region_header) = header.get(4) {
            ensure!(
                region_header == "region",
                ProbeSetError::IncorrectHeaderColumn {
                    column: 4,
                    expected: "region".to_string(),
                    actual: region_header.clone(),
                }
            );
        }
        if let Some(gene_name_header) = header.get(5) {
            ensure!(
                gene_name_header == "gene_name",
                ProbeSetError::IncorrectHeaderColumn {
                    column: 5,
                    expected: "gene_name".to_string(),
                    actual: gene_name_header.clone(),
                }
            );
        }
        if let Some(ref_name_header) = header.get(6) {
            ensure!(
                ref_name_header == "ref_name",
                ProbeSetError::IncorrectHeaderColumn {
                    column: 6,
                    expected: "ref_name".to_string(),
                    actual: ref_name_header.clone(),
                }
            );
        }
        if let Some(ref_pos_header) = header.get(7) {
            ensure!(
                ref_pos_header == "ref_pos",
                ProbeSetError::IncorrectHeaderColumn {
                    column: 7,
                    expected: "ref_pos".to_string(),
                    actual: ref_pos_header.clone(),
                }
            );
        }
        if let Some(cigar_header) = header.get(8) {
            ensure!(
                cigar_header == "cigar",
                ProbeSetError::IncorrectHeaderColumn {
                    column: 8,
                    expected: "cigar".to_string(),
                    actual: cigar_header.clone(),
                }
            );
        }

        Ok(reader.into_records().map(move |record| {
            let record = record?;
            let gene_id = record[0].to_string();
            let genome = get_genome_from_feature_id(&gene_id, &genomes);
            let probe_seq = record[1].to_string();
            let probe_id = record[2].to_string();
            let included = record.get(3).map_or(Ok(true), |x| {
                x.to_lowercase().parse().with_context(|| {
                    format!(r#"The column "included" must be "true" or "false" but saw "{x}""#)
                })
            })?;
            let region = record.get(4).and_then(|r| {
                if r.is_empty() {
                    None
                } else {
                    Some(ProbeRegion::new(r))
                }
            });

            // Validate the probe sequence characters.
            for c in probe_seq.chars() {
                ensure!(
                    VALID_PROBE_SEQ_CHARS.contains(&c),
                    ProbeSetError::InvalidSeqChar {
                        c,
                        probe_id: probe_id.clone(),
                        probe_seq: probe_seq.clone(),
                    }
                );
            }
            // The transcriptome gene name, or the probe set gene name, or the gene ID.
            let gene_name = gene_id_to_name
                .get(&gene_id)
                .map(String::as_str)
                .or_else(|| record.get(5))
                .unwrap_or(&gene_id)
                .to_string();

            let ref_sequence_name = record.get(6).unwrap_or("").to_string();
            let ref_sequence_pos: Option<usize> = record
                .get(7)
                .map(|pos| {
                    pos.parse().with_context(|| {
                        format!(r#"The column "ref_pos" must be an integer but saw "{pos}""#)
                    })
                })
                .transpose()?;
            let cigar_string = record.get(8).unwrap_or("").to_string();

            let probe_type = ProbeType::from_probe_seq(&probe_id, &probe_seq)?;

            Ok(Probe {
                probe_id,
                gene: Gene {
                    id: gene_id,
                    name: gene_name,
                },
                probe_seq,
                included,
                region,
                probe_type,
                ref_sequence_name,
                ref_sequence_pos,
                cigar_string,
                genome: genome.clone(),
            })
        }))
    }

    /// Read a probe set reference CSV, resolving gene names against a caller-supplied map.
    ///
    /// Equivalent to `read` but skips parsing the transcriptome GTF, which is
    /// the dominant cost of building a probe set reference. See
    /// `probes_with_gene_names` for the requirements the map must satisfy.
    pub fn read_with_gene_names(
        &self,
        genomes: &[GenomeName],
        gene_id_to_name: &TxHashMap<String, String>,
    ) -> Result<Vec<Probe>> {
        self.probes_with_gene_names(genomes.to_vec(), gene_id_to_name.clone())?
            .try_collect()
    }

    /// Return the gene ID, gene name, and their `included` status.
    pub fn read_genes_and_included(
        &self,
        transcriptome_reference_path: Option<&Path>,
    ) -> Result<Vec<(FeatureID, FeatureName, bool)>> {
        let probes = self.read(transcriptome_reference_path)?;
        let gene_id_to_included: TxHashMap<_, _> = probes
            .iter()
            .map(|probe| (&probe.gene.id, probe.included))
            .into_group_map()
            .into_iter()
            .map(|(gene_id, included)| (gene_id.clone(), included.into_iter().all(|x| x)))
            .collect();
        Ok(probes
            .into_iter()
            .map(|x| (x.gene.id, x.gene.name))
            .unique()
            .map(|(gene_id, gene_name)| {
                let included = gene_id_to_included[&gene_id];
                (gene_id, gene_name, included)
            })
            .collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::probe_set::merge_probe_set_csvs;
    use crate::reference::reference_info::ReferenceGenomes;
    use insta::assert_json_snapshot;
    use std::io::Write;
    use tempfile::NamedTempFile;

    const HUMAN_PANEL_A: &str = "test/probe_set_merge/GRCh38-fmt3-refv24_a.csv";
    const MOUSE_PANEL_A: &str = "test/probe_set_merge/mm10-fmt3-refv20_a.csv";
    const HUMAN_PANEL_LOWERCASE: &str = "test/probe_set_merge/GRCh38-fmt3-refv24_lowercase.csv";
    const HUMAN_PANEL_TOO_MANY_HYPHENS: &str =
        "test/probe_set_merge/GRCh38-fmt3-refv24_too-many-hyphens.csv";
    const HUMAN_PANEL_UNPAIRED_WRONG_HYPHENS: &str =
        "test/probe_set_merge/GRCh38-fmt3-refv24_unpaired_wrong_hyphens.csv";
    const HUMAN_PANEL_INCORRECT_HEADER_COLUMN: &str =
        "test/probe_set_merge/GRCh38-fmt3-refv24_incorrect_header_col.csv";
    const HUMAN_MOUSE_REF: &str = "test/reference/GRCh38-and-mm10_ref_tiny";
    const HUMAN_REF: &str = "test/reference/GRCh38_ref_tiny";

    #[test]
    fn test_count_probes() -> Result<()> {
        let contents = "#probe_set_file_format=3.0\n#panel_name=test\n\
            gene_id,probe_seq,probe_id,included,region\n\
            G1,ACGT,G1|p1,TRUE,\n\
            G2,ACGT,G2|p2,TRUE,\n\
            G3,ACGT,G3|p3,FALSE,\n";
        let dir = tempfile::tempdir()?;

        let plain_path = dir.path().join("probes.csv");
        std::fs::write(&plain_path, contents)?;
        let plain = TargetSetPath::from(plain_path);
        assert_eq!(plain.count_probes()?, 3);

        let gz_path = dir.path().join("probes.csv.gz");
        let gz = TargetSetPath::from(gz_path.clone());
        let mut encoder = flate2::write::GzEncoder::new(
            std::fs::File::create(&gz_path)?,
            flate2::Compression::default(),
        );
        encoder.write_all(contents.as_bytes())?;
        encoder.finish()?;
        assert_eq!(gz.count_probes()?, 3);
        Ok(())
    }

    #[test]
    fn test_has_gap_align_probes_rtl_only() -> Result<()> {
        let contents = "#probe_set_file_format=3.0\n#panel_name=test\n\
            #reference_genome=GRCh38\n#reference_version=2024-A\n\
            gene_id,probe_seq,probe_id,included,region\n\
            G1,ACGTACGT,G1|p1,TRUE,\n\
            G2,ACGT-ACGT,G2|p2,TRUE,\n";
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("probes.csv");
        std::fs::write(&path, contents)?;
        assert!(!TargetSetPath::from(path).has_gap_align_probes()?);
        Ok(())
    }

    #[test]
    fn test_has_gap_align_probes_paired_gapfill() -> Result<()> {
        let contents = "#probe_set_file_format=3.0\n#panel_name=test\n\
            #reference_genome=GRCh38\n#reference_version=2024-A\n\
            gene_id,probe_seq,probe_id,included,region\n\
            G1,ACGTACGT,G1|p1,TRUE,\n\
            G2,ACGT-ACGT-ACGT,G2|p2,TRUE,\n";
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("probes.csv");
        std::fs::write(&path, contents)?;
        assert!(TargetSetPath::from(path).has_gap_align_probes()?);
        Ok(())
    }

    #[test]
    fn test_has_gap_align_probes_unpaired_gapfill() -> Result<()> {
        let contents = "#probe_set_file_format=3.0\n#panel_name=test\n\
            #reference_genome=GRCh38\n#reference_version=2024-A\n\
            gene_id,probe_seq,probe_id,included,region\n\
            G1,ACGTACGT,G1|p1,TRUE,\n\
            G2,ACGT-,G2|p2,TRUE,\n";
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("probes.csv");
        std::fs::write(&path, contents)?;
        assert!(TargetSetPath::from(path).has_gap_align_probes()?);
        Ok(())
    }

    #[test]
    fn test_has_gap_align_probes_fixture_rtl_only() -> Result<()> {
        assert!(!TargetSetPath::from(HUMAN_PANEL_A).has_gap_align_probes()?);
        Ok(())
    }

    #[test]
    fn test_has_gap_align_probes_fixture_with_gapfill() -> Result<()> {
        assert!(
            TargetSetPath::from("../cr_lib/test/target_panels/mock_probe_set_file_format_3.csv")
                .has_gap_align_probes()?
        );
        Ok(())
    }

    #[test]
    fn test_read_one_panel_with_ref() -> Result<()> {
        let human_panel_a = TargetSetPath::from(HUMAN_PANEL_A);
        let human_ref = Path::new(HUMAN_REF);

        assert_json_snapshot!(human_panel_a.read(Some(human_ref))?);
        Ok(())
    }

    #[test]
    fn test_read_one_panel_no_ref() -> Result<()> {
        let human_panel_a = TargetSetPath::from(HUMAN_PANEL_A);

        assert_json_snapshot!(human_panel_a.read(None)?);
        Ok(())
    }

    #[test]
    fn test_read_two_panels_with_ref() -> Result<()> {
        let human_panel_a = TargetSetPath::from(HUMAN_PANEL_A);
        let mouse_panel_a = TargetSetPath::from(MOUSE_PANEL_A);
        let human_mouse_ref = Path::new(HUMAN_MOUSE_REF);

        let mut merged_panel_file = NamedTempFile::with_suffix(".csv")?;
        merge_probe_set_csvs(
            &[human_panel_a, mouse_panel_a],
            &mut merged_panel_file,
            Some((
                &Transcriptome::from_reference_path(human_mouse_ref)?,
                &ReferenceGenomes::from_reference_path(&human_mouse_ref.into())?,
            )),
        )?;
        let merged_panel = TargetSetPath::from(merged_panel_file.path());

        assert_json_snapshot!(merged_panel.read(Some(human_mouse_ref))?);
        Ok(())
    }

    #[test]
    fn test_read_two_panels_no_ref() -> Result<()> {
        let human_panel_a = TargetSetPath::from(HUMAN_PANEL_A);
        let mouse_panel_a = TargetSetPath::from(MOUSE_PANEL_A);

        let mut merged_panel_file = NamedTempFile::with_suffix(".csv")?;
        merge_probe_set_csvs(
            &[human_panel_a, mouse_panel_a],
            &mut merged_panel_file,
            None,
        )?;
        let merged_panel = TargetSetPath::from(merged_panel_file.path());

        assert_json_snapshot!(merged_panel.read(None)?);
        Ok(())
    }

    #[test]
    fn test_read_two_panels_with_ref_at_read() -> Result<()> {
        let human_panel_a = TargetSetPath::from(HUMAN_PANEL_A);
        let mouse_panel_a = TargetSetPath::from(MOUSE_PANEL_A);
        let human_mouse_ref = Path::new(HUMAN_MOUSE_REF);

        let mut merged_panel_file = NamedTempFile::with_suffix(".csv")?;
        merge_probe_set_csvs(
            &[human_panel_a, mouse_panel_a],
            &mut merged_panel_file,
            None,
        )?;
        let merged_panel = TargetSetPath::from(merged_panel_file.path());

        assert_json_snapshot!(merged_panel.read(Some(human_mouse_ref))?);
        Ok(())
    }

    #[test]
    #[should_panic]
    fn test_read_one_panel_wrong_ref_at_read_error() {
        let human_panel_a = TargetSetPath::from(HUMAN_PANEL_A);
        let human_mouse_ref = Path::new(HUMAN_MOUSE_REF);

        let _ = human_panel_a.read(Some(human_mouse_ref));
    }

    #[test]
    fn test_read_lowercase() {
        let human_panel_lowercase = TargetSetPath::from(HUMAN_PANEL_LOWERCASE);

        let act_err = human_panel_lowercase
            .read(None)
            .unwrap_err()
            .downcast::<ProbeSetError>()
            .unwrap();
        let exp_err = ProbeSetError::InvalidSeqChar {
            c: 'c',
            probe_id: "ENSG00000164465|DCBLD1|dd934e9".to_string(),
            probe_seq: "CCCGTCAGGTTCAAAACTCAAGGATCTGCTGCAACCATTGGAGGTAAAca".to_string(),
        };
        assert_eq!(act_err, exp_err);
    }

    #[test]
    fn test_read_too_many_hyphens() {
        let human_panel_too_many_hyphens = TargetSetPath::from(HUMAN_PANEL_TOO_MANY_HYPHENS);
        let act_err = human_panel_too_many_hyphens
            .read(None)
            .unwrap_err()
            .downcast::<ProbeSetError>()
            .unwrap();
        let exp_err = ProbeSetError::TooManyHyphens {
            probe_id: "ENSG00000141977|CIB3|add57d3".to_string(),
            probe_seq: "CATCAGCCTCAT-CCAGCACCTTCT-CACATACCAGGCT-CACCTCCTCGGCA".to_string(),
        };
        assert_eq!(act_err, exp_err);
    }

    #[test]
    fn test_read_unpaired_wrong_hyphens() {
        let human_panel_unpaired_wrong_hyphens =
            TargetSetPath::from(HUMAN_PANEL_UNPAIRED_WRONG_HYPHENS);
        let act_err = human_panel_unpaired_wrong_hyphens
            .read(None)
            .unwrap_err()
            .downcast::<ProbeSetError>()
            .unwrap();
        let exp_err = ProbeSetError::UnpairedProbeWrongHyphens {
            probe_id: "ENSG00000141977|CIB3|add57d3".to_string(),
            probe_seq: "CATCAGCCTCATCCAGCACCTTC-TCACATACCAGGCTCACCTCCTCGGCA-".to_string(),
        };
        assert_eq!(act_err, exp_err);
    }

    #[test]
    fn test_read_gzipped_probe_set() -> Result<()> {
        let plain = TargetSetPath::from(HUMAN_PANEL_A);
        let bytes = std::fs::read(HUMAN_PANEL_A)?;
        let mut f = NamedTempFile::with_suffix(".csv.gz")?;
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(&bytes)?;
        f.write_all(&enc.finish()?)?;
        let gzipped = TargetSetPath::from(f.path());
        assert_eq!(gzipped.read(None)?, plain.read(None)?);
        Ok(())
    }

    #[test]
    fn test_read_zstd_probe_set() -> Result<()> {
        let plain = TargetSetPath::from(HUMAN_PANEL_A);
        let bytes = std::fs::read(HUMAN_PANEL_A)?;
        let mut f = NamedTempFile::with_suffix(".csv.zst")?;
        f.write_all(&zstd::encode_all(bytes.as_slice(), 3)?)?;
        let zstded = TargetSetPath::from(f.path());
        assert_eq!(zstded.read(None)?, plain.read(None)?);
        Ok(())
    }

    /// A `file://` URL is classified as remote by `UniversalPath` and read
    /// through `object_store`'s local-filesystem backend rather than
    /// `std::fs` directly, exercising the same code path an `s3://` probe set
    /// would take.
    #[test]
    fn test_read_probe_set_over_object_store() -> Result<()> {
        let plain = TargetSetPath::from(HUMAN_PANEL_A);
        let remote = TargetSetPath::from(format!(
            "file://{}",
            std::fs::canonicalize(HUMAN_PANEL_A)?.display()
        ));
        assert_eq!(remote.read(None)?, plain.read(None)?);
        Ok(())
    }

    #[test]
    fn test_read_incorrect_header_column() {
        let human_panel_incorrect_header_column =
            TargetSetPath::from(HUMAN_PANEL_INCORRECT_HEADER_COLUMN);
        let act_err = human_panel_incorrect_header_column
            .read(None)
            .unwrap_err()
            .downcast::<ProbeSetError>()
            .unwrap();
        let exp_err = ProbeSetError::IncorrectHeaderColumn {
            column: 1,
            expected: "probe_seq".to_string(),
            actual: "probe_sequence".to_string(),
        };
        assert_eq!(act_err, exp_err);
    }
}
