//! Internal-only tests for the indel-aware probe alignment paths in
//! [`crate::probe_set`].

use crate::probe_set::{ProbeSetReference, probe_alignment_scoring};
use crate::reference::probe_set_reference::TargetSetPath;
use bio::alignment::Alignment;
use test_refdata::{refdata_available, refdata_path};

/// Captures the outcome of one probe-alignment path for side-by-side comparison.
#[derive(Debug, Default, PartialEq)]
struct AlignmentDiagnosis {
    mapq: u8,
    lhs_probe_id: Option<String>,
    rhs_probe_id: Option<String>,
    lhs_score: i32,
    rhs_score: i32,
}

impl AlignmentDiagnosis {
    fn _print_stderr(&self, label: &str) {
        eprintln!(
            "--- {} ---\n  mapq={}  lhs={} (score={})  rhs={} (score={})",
            label,
            self.mapq,
            self.lhs_probe_id.as_deref().unwrap_or("none"),
            self.lhs_score,
            self.rhs_probe_id.as_deref().unwrap_or("none"),
            self.rhs_score,
        );
    }
}

/// Build a banded Smith-Waterman alignment against a provided probe sequence.
fn sw_alignment_for_probe_seq(seq: &[u8], probe_seq: Vec<u8>) -> (Alignment, Vec<u8>) {
    let scoring = probe_alignment_scoring(seq.len(), probe_seq.len());
    let mut sw = bio::alignment::pairwise::banded::Aligner::with_capacity_and_scoring(
        seq.len(),
        probe_seq.len(),
        scoring,
        crate::probe_set::PROBE_ALIGNMENT_BAND_K,
        crate::probe_set::PROBE_ALIGNMENT_BAND_W,
    );
    let alignment = sw.custom(seq, &probe_seq);
    // println!("{}", alignment.pretty(seq, &probe_seq, 100));
    (alignment, probe_seq)
}

/// Runs `align_probe_read`. Returns the diagnosis and — when the fallback recovered
/// a paired alignment — the bio `Alignment` against the winning probe together with
/// the probe sequence, for pretty-printing.
fn diagnose_sw_fallback(
    panel_ref: &ProbeSetReference,
    seq: &[u8],
    input_probe_id: Option<String>,
) -> (AlignmentDiagnosis, Option<(Alignment, Vec<u8>)>) {
    let mapped = panel_ref.align_probe_read(seq);

    let diag = AlignmentDiagnosis {
        mapq: mapped.mapq(),
        lhs_probe_id: mapped.lhs_probe().map(|p| p.probe_id.clone()),
        rhs_probe_id: mapped.rhs_probe().map(|p| p.probe_id.clone()),
        lhs_score: mapped.lhs_score(),
        rhs_score: mapped.rhs_score(),
    };

    let winning_probe_id = input_probe_id.or_else(|| {
        mapped
            .is_fallback_rescue()
            .then(|| mapped.lhs_probe().unwrap().probe_id.clone())
    });

    // Re-run SW on the winning probe or input probe so the caller can pretty-print the alignment.
    let aln = winning_probe_id.map(|probe_id| {
        let index = panel_ref.probe_id_to_index(&probe_id);
        let probe_seq: Vec<u8> = panel_ref.probe_by_index(index).nucleotides().collect();
        sw_alignment_for_probe_seq(seq, probe_seq)
    });

    (diag, aln)
}

/// Runs the Smith-Waterman fallback against an explicit `candidates` list and returns the
/// outcome diagnosis together with a freshly computed `Alignment` against the winning probe (if
/// any) for pretty-printing.
fn diagnose_fallback(
    panel_ref: &ProbeSetReference,
    seq: &[u8],
    candidates: impl Iterator<Item = usize>,
) -> (AlignmentDiagnosis, Option<(Alignment, Vec<u8>)>) {
    let mapped = panel_ref.align_probe_read_fallback(seq, candidates);

    let diag = mapped
        .as_ref()
        .map(|m| AlignmentDiagnosis {
            mapq: m.mapq(),
            lhs_probe_id: m.lhs_probe().map(|p| p.probe_id.clone()),
            rhs_probe_id: m.rhs_probe().map(|p| p.probe_id.clone()),
            lhs_score: m.lhs_score(),
            rhs_score: m.rhs_score(),
        })
        .unwrap_or_default();

    // Re-run SW on the winning probe so the caller can pretty-print the alignment.
    // Use the same banded aligner as the production fallback so the alignment display is comparable.
    let aln = mapped.as_ref().and_then(|m| m.lhs_probe()).map(|probe| {
        let probe_seq: Vec<u8> = probe.nucleotides().collect();
        sw_alignment_for_probe_seq(seq, probe_seq)
    });

    (diag, aln)
}

// -----------------------------------------------------------------------
// Worked examples from unmapped SBX reads rescued by the SW fallback.
// -----------------------------------------------------------------------

/// `shift only` — read is offset by 1 bp against the probe end-to-end.
///
/// Read:   GCAGGTGTTAGGGGTAATATTCATTTAGCCTTCTGAGCTTTCTGGGCAGC
///         |||||||||||||||||||||||||||||||||||||||||||||||||
/// Probe: GGCAGGTGTTAGGGGTAATATTCATTTAGCCTTCTGAGCTTTCTGGGCAG
#[test]
fn test_unmapped_one_bp_shift() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0-PD1_GRCm39-2024-A.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"GCAGGTGTTAGGGGTAATATTCATTTAGCCTTCTGAGCTTTCTGGGCAGC".to_vec();

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, None);

    let expected_probe_id = Some("ENSMUSG00000037742|Eef1a1|2bb74f0".to_string());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: expected_probe_id.clone(),
            rhs_probe_id: expected_probe_id,
            lhs_score: 22,
            rhs_score: 23,
        }
    );
}

/// `shift only` with a noisy 5' prefix.
///
/// Read:  TCCCCCCAGGCAGGTGTTAGGGGTAATATTCATTTTAGCCTTCTGAGCTT
///        ++++++++||||||||||||||||||||||||+|||||||||||||||||
/// Probe: --------GGCAGGTGTTAGGGGTAATATTCA-TTTAGCCTTCTGAGCTT...
#[test]
fn test_unmapped_noisy_5p_prefix() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0-PD1_GRCm39-2024-A.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"TCCCCCCAGGCAGGTGTTAGGGGTAATATTCATTTTAGCCTTCTGAGCTT".to_vec();

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, None);

    assert_eq!(sw_diag, AlignmentDiagnosis::default());
}

/// `shift + Del` 1-bp deletion at read position 4.
///
/// Read:  TGTT-GTTGGGACAGCAGCATCCACAGCACCTCGAATGTCCATCTTGGTCC
///        ||||x|||||||||||||||||||||||||||||||||||||||||||||
/// Probe: TGTTAGTTGGGACAGCAGCATCCACAGCACCTCGAATGTCCATCTTGGTC
#[test]
fn test_unmapped_shift_plus_lhs_deletion() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0-PD1_GRCm39-2024-A.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"TGTTGTTGGGACAGCAGCATCCACAGCACCTCGAATGTCCATCTTGGTCC".to_vec();

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, None);

    let expected_probe_id = Some("ENSMUSG00000033793|Atp6v1h|7f8e08a".to_string());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: expected_probe_id.clone(),
            rhs_probe_id: expected_probe_id,
            lhs_score: 22,
            rhs_score: 23,
        }
    );
}

/// `shift + sub` — read shifted 1 bp against the probe plus one body substitution.
///
/// Read:   CGCATTTAAGACAGACTGTCAGGTGAACAACAAAGACCAACCCATGAGAC
///         \||||||||||||||||||||||||||||||||||||||||||||||||
/// Probe: AGGCATTTAAGACAGACTGTCAGGTGAACAACAAAGACCAACCCATGAGA
#[test]
fn test_unmapped_shift_plus_substitution() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0-PD1_GRCm39-2024-A.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"CGCATTTAAGACAGACTGTCAGGTGAACAACAAAGACCAACCCATGAGAC".to_vec();

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, None);

    let expected_probe_id = Some("ENSMUSG00000033813|Tcea1|d9979d5".to_string());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: expected_probe_id.clone(),
            rhs_probe_id: expected_probe_id,
            lhs_score: 20,
            rhs_score: 23,
        }
    );
}

/// `shift + sub + del` 1 del at read position 6, 2 mid-body substitutions
///
/// Read:  CCCCTG-AGACAAGACTGCCAGTTCACTTTGTCGGCACGAACTTCAGCAGT
///        ||||||x|||\|||||||||||||||||||||\|||||||||||||||||
/// Probe: CCCCTGAAGATAAGACTGCCAGTTCACTTTGTTGGCACGAACTTCAGCAG
#[test]
fn test_unmapped_shift_plus_substitution_and_deletion() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0-PD1_GRCm39-2024-A.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"CCCCTGAGACAAGACTGCCAGTTCACTTTGTCGGCACGAACTTCAGCAGT".to_vec();

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, None);

    let expected_probe_id = Some("ENSMUSG00000033793|Atp6v1h|605f121".to_string());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: expected_probe_id.clone(),
            rhs_probe_id: expected_probe_id,
            lhs_score: 20,
            rhs_score: 21,
        }
    );
}

/// `pure sub` — 2 substitutions scattered in LHS. 2 terminal mismatches in the RHS (ignored by SW since they are soft-clipped).
///
/// Read:  GGCAGGTGTTAGGGGTATTATTCCTTTAGCCTTCTGAGCTTTCTGGGCGC
///        |||||||||||||||||\|||||\||||||||||||||||||||||||
/// Probe: GGCAGGTGTTAGGGGTAATATTCATTTAGCCTTCTGAGCTTTCTGGGCAG
#[test]
fn test_unmapped_multiple_substitutions_no_shift() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0-PD1_GRCm39-2024-A.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"GGCAGGTGTTAGGGGTATTATTCCTTTAGCCTTCTGAGCTTTCTGGGCGC".to_vec();

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, None);

    let expected_probe_id = Some("ENSMUSG00000037742|Eef1a1|2bb74f0".to_string());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: expected_probe_id.clone(),
            rhs_probe_id: expected_probe_id,
            lhs_score: 21,
            rhs_score: 21,
        }
    );
}

/// Read:  GGCACGGCCTGCCTCATGCTCATCCTCAC------ACTCCTCCAGCAGGCCCCATA
///        |||||||||||||||||||||||||||||xxxxxx|||||||||||||||
/// Probe: GGCACGGCCTGCCTCATGCTCATCCTCACCATCAGACTCCTCCAGCAGGC
#[test]
fn test_half_mapped_junction_deletion() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0-PD1_GRCm39-2024-A.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"GGCACGGCCTGCCTCATGCTCATCCTCACACTCCTCCAGCAGGCCCCATA".to_vec();

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, None);

    let expected_probe_id = Some("ENSMUSG00000041560|Nop53|86d75d1".to_string());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: expected_probe_id.clone(),
            rhs_probe_id: expected_probe_id,
            lhs_score: 25,
            rhs_score: 5,
        }
    );
}

/// Read:   GTATGGCAAATGTGGCCGTTTTCCCAGTCCCAGATTGGGCTTGAGCAATCACATCATAAGCTACCGACGGTCCTAGCAAGCACATGATAA
///         \||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
/// Probe: GATATGGCAAATGTGGCCGTTTTCCCAGTCCCAGATTGGGCTTGAGCAATCACATCATAA
#[test]
fn test_3p_read_overhang() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Flex_Gapfill_GPD12_panel_10nt.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq =
        b"GTATGGCAAATGTGGCCGTTTTCCCAGTCCCAGATTGGGCTTGAGCAATCACATCATAAGCTACCGACGGTCCTAGCAAGCACATGATAA"
            .to_vec();
    let probe_id = Some("ENSG00000161960|EIF4A1|7be8d94".to_string());

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, probe_id.clone());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: probe_id.clone(),
            rhs_probe_id: probe_id,
            lhs_score: 22,
            rhs_score: 25,
        }
    );
}

/// Read:  TTGCAGTGAGCTGAGATCACACCACTATACTCCAGCCAGGG-GACGAGACTGAGAATCTGTTTGCAGTGAGCTGAGATCACACCACTATAC
///        ||||||||||||||||||||||||||\\||||\|\\|\|||x|||+|||\\\|\|\||\||
/// Probe: TTGCAGTGAGCTGAGATCACACCACTGCACTCTAATCTGGGTGAC-AGAGCAATACTCAGT
#[test]
fn test_mapq5_to_1() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Flex_Gapfill_GPD12_panel_10nt.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq =
        b"TTGCAGTGAGCTGAGATCACACCACTATACTCCAGCCAGGGGACGAGACTGAGAATCTGTCTCAAAAAAAAAAAAAGAATAACGTGACAA"
            .to_vec();
    let probe_id = Some("ENSG00000134539|KLRD1|7199ca7".to_string());

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, probe_id.clone());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 1,
            lhs_probe_id: probe_id,
            rhs_probe_id: None,
            lhs_score: 25,
            rhs_score: 0,
        }
    );
}

/// Read:  CCGCGATCATGGTATCTCCCCTGCCAGGTAAGTAT--TCAGGTT
///        ||||||||||||||||||||||||||||\||||||xx\||||||
/// Probe: CCGCGATCATGGTATCTCCCCTGCCAGGGAAGTATAAGCAGGTTCCGCGATCATGGTATC
#[test]
fn test_mapq255_to_1() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Flex_Gapfill_GPD12_panel_10nt.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq =
        b"CCGCGATCATGGTATCTCCCCTGCCAGGTAAGTATTCAGGTTGGTTCACTCAATCCAGATCGGAAGAGCGTCGTGTAGGGAAAAAGTGTC"
            .to_vec();
    let probe_id = Some("ENSG00000008517|IL32|0dba96c".to_string());

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, probe_id.clone());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 1,
            lhs_probe_id: probe_id.clone(),
            rhs_probe_id: None,
            lhs_score: 25,
            rhs_score: 0,
        }
    );
}

/// Read:  TGAGTCCAGGAGCTCGAGGCTGCAATAGGC----TATTGTGGCGCCACTGTACTCCAGCCTGGGCAGCTGAGCAACTGAGCCAAGGCCCTGTCT
///        ||||||||||||||||||||||||||\\||xxxx||||\|\\\|||||||\|||||||||
/// Probe: TGAGTCCAGGAGCTCGAGGCTGCAATGAGCTATGTATTATCATGCCACTGCACTCCAGCC
#[test]
fn test_mapq255_to_5() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Flex_Gapfill_GPD12_panel_10nt.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq =
        b"TGAGTCCAGGAGCTCGAGGCTGCAATAGGCTATTGTGGCGCCACTGTACTCCAGCCTGGGCAGCTGAGCAACTGAGCCAAGGCCCTGTCT"
            .to_vec();
    let probe_id = Some("ENSG00000167553|TUBA1C|5ae2dd4".to_string());

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, probe_id.clone());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 5,
            lhs_probe_id: probe_id.clone(),
            rhs_probe_id: probe_id,
            lhs_score: 25,
            rhs_score: 15,
        }
    );
}

/// Read:  TGCCACCATCACCTGGAAGCTTTGTGATGG----TGGCAT-AGTAGTCTCTGCCA
///        |||||||||||||||||||||||||\\\||xxxx||||||x|\\||||||
/// Probe: TGCCACCATCACCTGGAAGCTTTGTCCAGGCACCTGGCATCATAAGTCTC
#[test]
fn test_half_mapped_rhs_indels() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/human_wta_RTL.Fletcher_v7.0.all_manufacturing.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"TGCCACCATCACCTGGAAGCTTTGTGATGGTGGCATAGTAGTCTCGGGAA".to_vec();
    let probe_id = Some("ENSG00000225940|C5orf67|72c9519".to_string());

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, probe_id.clone());

    // The SW fallback score gets a total of 28 (LHS=25, RHS=3) which is below min_score=30.
    // SW therefore does not rescue and falls through to the kmer result.
    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 1,
            lhs_probe_id: probe_id,
            rhs_probe_id: None,
            lhs_score: 25,
            rhs_score: 0,
        }
    );
}

// Read:  GTCCTTCACTGAACCAAGAAGAGCCTTG-GCACCCGAGAATTCCG-GTCCTA
//        ||||||||||||||||||||||||||||x\||||\\|||\\\|\|x||+\|+
// Probe: GTCCTTCACTGAACCAAGAAGAGCCTTGTCCACCTCAGAGGGCAGAGT-AT-
#[test]
fn test_same_length_read_probe_noclipping() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/human_wta_RTL.Fletcher_v7.0.all_manufacturing.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"GTCCTTCACTGAACCAAGAAGAGCCTTGGCACCCGAGAATTCCGGTCCTA".to_vec();
    let probe_id = Some("ENSG00000108883|EFTUD2|31f808f".to_string());

    let (sw_diag, _sw_aln) = diagnose_sw_fallback(&panel, &seq, probe_id.clone());

    assert_eq!(
        sw_diag,
        AlignmentDiagnosis {
            mapq: 1,
            lhs_probe_id: probe_id,
            rhs_probe_id: None,
            lhs_score: 25,
            rhs_score: 0,
        }
    );
}

/// Documents a real-data tradeoff of the `MAX_KMER_COUNT_DIFFERENCE` k-mer-hit-count gap cutoff
/// in `probes_by_kmers`: this read is ambiguous between two near-identical paralog probes, `Xlr4b`
/// and `Xlr4c`, whose sequences overlap enough that both accumulate many shared k-mer hits.
#[test]
fn test_kmer_gap_cutoff_xlr4_paralog_tradeoff() {
    if !refdata_available() {
        return;
    }
    let panel = ProbeSetReference::from_path(
        &TargetSetPath::from(refdata_path(
            "targeted_panels/Chromium_Mouse_Transcriptome_Probe_Set_v2.0.0-PD1_GRCm39-2024-A.csv",
        )),
        None,
        30,
    )
    .unwrap();

    let seq = b"ACCCCCCGTGAACAGTTTCTTCAGTAACTCTCTTTTCCAAGTAGTCCATT".to_vec();
    let xlr4c_probe_id = Some("ENSMUSG00000031362|Xlr4c|78b1178".to_string());
    let xlr4b_probe_id = Some("ENSMUSG00000067768|Xlr4b|b789459".to_string());

    let uncut_candidates = panel.probes_by_kmers(&seq, false);
    let (diag_uncut, _) = diagnose_fallback(&panel, &seq, uncut_candidates);
    let filtered_candidates = panel.probes_by_kmers(&seq, true);
    let (diag_cut, _) = diagnose_fallback(&panel, &seq, filtered_candidates);

    // Without filtering `MAX_CANDIDATES` the fallback picks `Xlr4c`, the paralog excluded by `MAX_KMER_COUNT_DIFFERENCE`.

    //  Read:   ACCCCCCGTGAACAGTTTCTTCAGTAACTCTCTTTTCCAAGTAGTCCATT-
    //          +\\\\\|||||||||||||||||||\||||||||||||||||||||||||x
    // Probe:   -GTTTACGTGAACAGTTTCTTCAGTGACTCTCTTTTCCAAGTAGTCCATTA
    assert_eq!(
        diag_uncut,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: xlr4c_probe_id.clone(),
            rhs_probe_id: xlr4c_probe_id,
            lhs_score: 11,
            rhs_score: 22,
        }
    );

    // Filtering of candidates by `MAX_KMER_COUNT_DIFFERENCE` the fallback maps it to `Xlr4b` instead.

    // Read:    ACCCCCCGTGAACAGTTTCTTCAGTAACTCTCTTTTCCAAGTAGTCCA-----TT
    //          |+++++||||||||||||||||||||||||||||||||||||||||||xxxxx||
    // Probe:   A-----CGTGAACAGTTTCTTCAGTAACTCTCTTTTCCAAGTAGTCCATTAGCTT
    assert_eq!(
        diag_cut,
        AlignmentDiagnosis {
            mapq: 255,
            lhs_probe_id: xlr4b_probe_id.clone(),
            rhs_probe_id: xlr4b_probe_id,
            lhs_score: 19,
            rhs_score: 14,
        }
    );
}
