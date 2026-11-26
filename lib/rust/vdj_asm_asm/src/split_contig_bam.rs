//! Martian stage SPLIT_CONTIG_BAM

use crate::assembly_types::{BamBaiFile, BamFile};
use anyhow::{Context, Result, bail, ensure};
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeRead;
use martian_filetypes::json_file::JsonFile;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::process::Command;

/// The contigs removed from the main contig BAM and the new names of the contigs that remain.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContigRenameMap {
    /// Contigs filtered out of the main outputs, sorted.
    pub chimeric_names: Vec<String>,
    /// Output name of every contig that is kept, keyed by its assembly name.
    pub rename_map: BTreeMap<String, String>,
}

impl ContigRenameMap {
    /// Build from the library-wide filtered contig names and rename map.
    pub fn new(chimeric_names: &HashSet<String>, rename_map: &HashMap<String, String>) -> Self {
        Self {
            chimeric_names: chimeric_names.iter().sorted().cloned().collect(),
            rename_map: rename_map
                .iter()
                .map(|(old, new)| (old.clone(), new.clone()))
                .collect(),
        }
    }

    fn into_sets(self) -> (HashSet<String>, HashMap<String, String>) {
        (
            self.chimeric_names.into_iter().collect(),
            self.rename_map.into_iter().collect(),
        )
    }
}

/// Martian stage SPLIT_CONTIG_BAM
///
/// Splits the merged contig BAM into the main contig BAM, from which filtered chimeric contigs
/// are removed and whose surviving contigs are renamed, and a diagnostic BAM holding the reads of
/// the chimeric contigs. No reads are dropped: every read ends up in exactly one of the two BAMs.
pub struct SplitContigBam;

/// Inputs of `SPLIT_CONTIG_BAM`.
#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct SplitContigBamStageInputs {
    /// Coordinate-sorted BAM of all contigs, with their assembly names. Empty when there are no
    /// reads.
    pub merged_contig_bam: BamFile,
    /// Which contigs to remove and how to rename the rest.
    pub contig_rename_map: JsonFile<ContigRenameMap>,
}

/// Outputs of `SPLIT_CONTIG_BAM`.
#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct SplitContigBamStageOutputs {
    /// Reads on the contigs that remain, with the renamed references.
    pub contig_bam: BamFile,
    /// Index of `contig_bam`.
    pub contig_bam_bai: BamBaiFile,
    /// Diagnostic BAM containing reads that mapped to chimeric contigs removed by the
    /// insert-priming filter. Retains the original (pre-renumber) contig names.
    #[mro_retain]
    pub chimeric_contig_bam: BamFile,
    /// Index of `chimeric_contig_bam`.
    #[mro_retain]
    pub chimeric_contig_bam_bai: BamBaiFile,
}

#[make_mro(mem_gb = 4, threads = 4, volatile = strict)]
impl MartianMain for SplitContigBam {
    type StageInputs = SplitContigBamStageInputs;
    type StageOutputs = SplitContigBamStageOutputs;

    fn main(&self, args: Self::StageInputs, rover: MartianRover) -> Result<Self::StageOutputs> {
        let contig_bam: BamFile = rover.make_path("contig_bam.bam");
        let contig_bam_bai: BamBaiFile = rover.make_path("contig_bam.bam.bai");
        let chimeric_contig_bam: BamFile = rover.make_path("chimeric_contig_bam.bam");
        let chimeric_contig_bam_bai: BamBaiFile = rover.make_path("chimeric_contig_bam.bam.bai");

        if std::fs::metadata(&args.merged_contig_bam)?.len() == 0 {
            // With no reads there is nothing to split: both BAMs are empty placeholder files and
            // no index is written.
            contig_bam.buf_writer()?;
            chimeric_contig_bam.buf_writer()?;
        } else {
            let (chimeric_names, rename_map) = args.contig_rename_map.read()?.into_sets();
            if split_is_noop(&chimeric_names, &rename_map) {
                // Nothing to remove or rename: the merged BAM is the main BAM as is, and the
                // chimeric BAM is an empty placeholder file that is not indexed.
                ::io::hard_link_file(args.merged_contig_bam.as_ref(), contig_bam.as_ref())?;
                chimeric_contig_bam.buf_writer()?;
                index_bam(contig_bam.as_ref())?;
            } else {
                split_chimeric_bam(
                    args.merged_contig_bam.as_ref(),
                    contig_bam.as_ref(),
                    chimeric_contig_bam.as_ref(),
                    &chimeric_names,
                    &rename_map,
                )?;
                index_bam(contig_bam.as_ref())?;
                index_bam(chimeric_contig_bam.as_ref())?;
            }
        }

        Ok(SplitContigBamStageOutputs {
            contig_bam,
            contig_bam_bai,
            chimeric_contig_bam,
            chimeric_contig_bam_bai,
        })
    }
}

/// The path as UTF-8, as required to pass it as a command-line argument.
fn path_str(path: &Path) -> Result<&str> {
    path.to_str()
        .with_context(|| format!("path is not valid UTF-8: {}", path.display()))
}

/// Index a coordinate-sorted BAM with `samtools index`. Fails if samtools cannot be run or
/// exits unsuccessfully.
fn index_bam(bam: &Path) -> Result<()> {
    let output = Command::new("samtools")
        .args(["index", "-@", "3", path_str(bam)?])
        .output()
        .with_context(|| format!("failed to run samtools index on {}", bam.display()))?;
    ensure!(
        output.status.success(),
        "samtools index failed on {} ({}): {}",
        bam.display(),
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

/// Route SAM lines from `input` into `main_out` (non-chimeric, renamed) and `chimeric_out`.
///
/// All non-@SQ header lines go to both outputs. @SQ lines are routed by SN: field —
/// chimeric contigs to `chimeric_out`, survivors to `main_out` with SN: renamed. Read lines are
/// routed by RNAME (field 3). RNEXT (field 7) is renamed for survivors or set to `*` if the
/// mate maps to a contig in the other output.
fn split_sam<R: BufRead, W1: Write, W2: Write>(
    input: R,
    main_out: &mut W1,
    chimeric_out: &mut W2,
    chimeric_names: &HashSet<String>,
    rename_map: &HashMap<String, String>,
) -> Result<()> {
    for line in input.lines() {
        let line = line?;
        if line.starts_with('@') {
            if line.starts_with("@SQ") {
                let sn = line
                    .split('\t')
                    .find(|f| f.starts_with("SN:"))
                    .map_or("", |f| &f[3..]);
                if chimeric_names.contains(sn) {
                    writeln!(chimeric_out, "{line}")?;
                } else {
                    let new_name = rename_map.get(sn).map_or(sn, String::as_str);
                    writeln!(
                        main_out,
                        "{}",
                        line.replacen(&format!("SN:{sn}"), &format!("SN:{new_name}"), 1)
                    )?;
                }
            } else {
                writeln!(main_out, "{line}")?;
                writeln!(chimeric_out, "{line}")?;
            }
        } else {
            // Read line: route by RNAME, fix up RNEXT if mate crosses the split.
            let fields: Vec<&str> = line.splitn(12, '\t').collect();
            if fields.len() < 11 {
                bail!(
                    "malformed SAM alignment line ({} fields, expected at least 11): {line}",
                    fields.len()
                );
            }
            let rname = fields[2];
            let rnext = fields[6];

            // Determine the new RNEXT value for the current read and whether the mate
            // crossed into the opposite output file.
            //
            // `is_chimeric_read` is true when the current read is being routed to
            // `chimeric_out`, false when it goes to `main_out`. Returns
            // `(new_rnext, mate_crossed)` where `mate_crossed` is true iff the mate
            // maps to a contig in the other output, requiring additional SAM field
            // fixups (FLAG, PNEXT, TLEN) at the call site.
            let remap_rnext = |is_chimeric_read: bool| -> (String, bool) {
                if rnext == "*" || rnext == "=" {
                    // Already unmapped or same-contig shorthand — nothing to reroute.
                    return (rnext.to_string(), false);
                }
                let rnext_is_chimeric = chimeric_names.contains(rnext);
                if rnext_is_chimeric == is_chimeric_read {
                    // Mate is in the same output — keep (and rename if non-chimeric).
                    let new = if is_chimeric_read {
                        rnext.to_string()
                    } else {
                        rename_map
                            .get(rnext)
                            .cloned()
                            .unwrap_or_else(|| rnext.to_string())
                    };
                    (new, false)
                } else {
                    // Mate crosses the split — mark as unavailable.
                    ("*".to_string(), true)
                }
            };

            // Reconstruct the SAM read line from `fields`, replacing RNAME (field 2) with
            // `new_rname` and RNEXT (field 6) with `new_rnext`. All other fields pass through
            // unchanged, except when `mate_crossed` is true (mate routed to the other output),
            // in which case FLAG/PNEXT/TLEN are also updated for a consistent "mate unavailable"
            // state per SAM spec:
            //   - FLAG bit 0x8 (mate unmapped): set
            //   - FLAG bit 0x2 (read mapped in proper pair): clear
            //   - FLAG bit 0x20 (mate reverse strand): clear
            //   - PNEXT (field 7): 0
            //   - TLEN  (field 8): 0
            //   - mate tags MC, MQ and ms: dropped
            let rebuilt = |new_rname: &str, new_rnext: &str, mate_crossed: bool| -> String {
                let new_flag_storage = if mate_crossed {
                    fields[1]
                        .parse::<u16>()
                        .ok()
                        .map(|f| ((f | 0x8) & !0x2_u16 & !0x20_u16).to_string())
                } else {
                    None
                };
                let new_flag = new_flag_storage.as_deref().unwrap_or(fields[1]);
                // `fields[11]`, when present, holds all optional tags (the line is split into at
                // most 12 fields).
                let new_tags = fields.get(11).map(|tags| {
                    if mate_crossed {
                        tags.split('\t')
                            .filter(|t| !["MC:", "MQ:", "ms:"].iter().any(|p| t.starts_with(p)))
                            .collect::<Vec<_>>()
                            .join("\t")
                    } else {
                        (*tags).to_string()
                    }
                });
                fields
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &f)| match i {
                        1 => Some(new_flag),
                        2 => Some(new_rname),
                        6 => Some(new_rnext),
                        7 if mate_crossed => Some("0"),
                        8 if mate_crossed => Some("0"),
                        11 => new_tags.as_deref().filter(|t| !t.is_empty()),
                        _ => Some(f),
                    })
                    .collect::<Vec<_>>()
                    .join("\t")
            };

            if chimeric_names.contains(rname) {
                let (new_rnext, mate_crossed) = remap_rnext(true);
                writeln!(chimeric_out, "{}", rebuilt(rname, &new_rnext, mate_crossed))?;
            } else {
                let new_rname = rename_map.get(rname).map_or(rname, String::as_str);
                let (new_rnext, mate_crossed) = remap_rnext(false);
                writeln!(main_out, "{}", rebuilt(new_rname, &new_rnext, mate_crossed))?;
            }
        }
    }
    Ok(())
}

/// Extra `samtools` threads for decoding the merged BAM in `split_chimeric_bam`.
const VIEW_DECODE_THREADS: &str = "2";
/// Extra `samtools` threads for compressing the main BAM in `split_chimeric_bam`, which receives
/// nearly all reads and is the throughput bottleneck of the split.
const VIEW_MAIN_ENCODE_THREADS: &str = "3";

/// True when splitting a merged BAM would leave every read and reference unchanged: no contig is
/// removed and every surviving contig keeps its name.
fn split_is_noop(chimeric_names: &HashSet<String>, rename_map: &HashMap<String, String>) -> bool {
    chimeric_names.is_empty() && rename_map.iter().all(|(old, new)| old == new)
}

/// Split a merged BAM into a filtered main BAM and a chimeric diagnostic BAM via SAM text.
///
/// Converts the merged BAM to SAM text (where RNAME/RNEXT are plain strings), routes lines
/// through `split_sam`, then re-encodes each stream back to BAM. This avoids any binary tid
/// remapping — samtools assigns fresh tids when encoding each output.
///
/// The samtools passes do not add @PG records, so the outputs carry the same @PG chain as the
/// merged BAM.
fn split_chimeric_bam(
    merged_bam: &Path,
    out_bam: &Path,
    chimeric_bam: &Path,
    chimeric_names: &HashSet<String>,
    rename_map: &HashMap<String, String>,
) -> Result<()> {
    use std::process::Stdio;

    let mut view_proc = Command::new("samtools")
        .args([
            "view",
            "--no-PG",
            "-@",
            VIEW_DECODE_THREADS,
            "-h",
            path_str(merged_bam)?,
        ])
        .stdout(Stdio::piped())
        .spawn()?;

    let mut main_proc = Command::new("samtools")
        .args([
            "view",
            "--no-PG",
            "-@",
            VIEW_MAIN_ENCODE_THREADS,
            "-b",
            "-o",
            path_str(out_bam)?,
        ])
        .stdin(Stdio::piped())
        .spawn()?;

    // The chimeric BAM holds only the reads on filtered contigs, a small fraction of the input, so
    // its encoder needs no extra threads.
    let mut chimeric_proc = Command::new("samtools")
        .args(["view", "--no-PG", "-b", "-o", path_str(chimeric_bam)?])
        .stdin(Stdio::piped())
        .spawn()?;

    // The writers are dropped at the end of this block, which closes the stdin pipes of the two
    // `samtools view -b` processes.
    let split_result = {
        let reader = BufReader::new(view_proc.stdout.take().unwrap());
        let mut main_writer = BufWriter::new(main_proc.stdin.take().unwrap());
        let mut chimeric_writer = BufWriter::new(chimeric_proc.stdin.take().unwrap());
        split_sam(
            reader,
            &mut main_writer,
            &mut chimeric_writer,
            chimeric_names,
            rename_map,
        )
        .and_then(|()| Ok(main_writer.flush()?))
        .and_then(|()| Ok(chimeric_writer.flush()?))
    };

    // A broken pipe means a samtools process exited early. Its siblings then wind down on their
    // own, so they are left alone to keep their exit statuses meaningful for the error report.
    let broken_pipe = split_result.as_ref().is_err_and(|e| {
        e.downcast_ref::<io::Error>()
            .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe)
    });
    // Always reap all three children, even when the split failed, so none are left behind.
    if split_result.is_err() && !broken_pipe {
        for child in [&mut view_proc, &mut main_proc, &mut chimeric_proc] {
            let _ = child.kill();
        }
    }
    let statuses = [
        ("view -h", view_proc.wait()?),
        ("view -b (main)", main_proc.wait()?),
        ("view -b (chimeric)", chimeric_proc.wait()?),
    ];
    let failed = statuses
        .iter()
        .filter(|(_, status)| !status.success())
        .map(|(name, status)| format!("samtools {name}: {status}"))
        .join("; ");
    match split_result {
        Err(e) if broken_pipe && !failed.is_empty() => {
            Err(e.context(format!("samtools exited early ({failed})")))
        }
        Err(e) => Err(e),
        Ok(()) if !failed.is_empty() => bail!("samtools failed ({failed})"),
        Ok(()) => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a SAM alignment line with fixed POS, MAPQ, CIGAR, SEQ and QUAL.
    fn sam_read(name: &str, flag: u16, rname: &str, rnext: &str, pnext: u32, tlen: i32) -> String {
        format!("{name}\t{flag}\t{rname}\t10\t60\t4M\t{rnext}\t{pnext}\t{tlen}\tACGT\tIIII")
    }

    /// Run `split_sam` on `input` and return the `(main, chimeric)` outputs as text.
    fn run_split(
        input: &str,
        chimeric: &[&str],
        renames: &[(&str, &str)],
    ) -> Result<(String, String)> {
        let chimeric_names: HashSet<String> = chimeric.iter().map(ToString::to_string).collect();
        let rename_map: HashMap<String, String> = renames
            .iter()
            .map(|&(old, new)| (old.to_string(), new.to_string()))
            .collect();
        let mut main_out = Vec::new();
        let mut chimeric_out = Vec::new();
        split_sam(
            input.as_bytes(),
            &mut main_out,
            &mut chimeric_out,
            &chimeric_names,
            &rename_map,
        )?;
        Ok((
            String::from_utf8(main_out).unwrap(),
            String::from_utf8(chimeric_out).unwrap(),
        ))
    }

    /// Return the tab-separated fields of the first line in `text` that starts with `prefix`.
    fn fields_of<'a>(text: &'a str, prefix: &str) -> Vec<&'a str> {
        text.lines()
            .find(|l| l.starts_with(prefix))
            .unwrap_or_else(|| panic!("no line starting with {prefix:?} in:\n{text}"))
            .split('\t')
            .collect()
    }

    #[test]
    fn split_sam_routes_headers() {
        let input = "@HD\tVN:1.6\n\
                     @SQ\tSN:c_a\tLN:100\n\
                     @SQ\tSN:c_chim\tLN:100\n\
                     @PG\tID:samtools\n";
        let (main, chimeric) = run_split(input, &["c_chim"], &[("c_a", "new_1")]).unwrap();
        // Non-@SQ headers go to both outputs.
        for out in [&main, &chimeric] {
            assert!(out.contains("@HD\tVN:1.6\n"));
            assert!(out.contains("@PG\tID:samtools\n"));
        }
        // Survivors are renamed in the main output; chimeric contigs keep their name and go to
        // the chimeric output only.
        assert!(main.contains("@SQ\tSN:new_1\tLN:100\n"));
        assert!(!main.contains("c_a"));
        assert!(!main.contains("c_chim"));
        assert!(chimeric.contains("@SQ\tSN:c_chim\tLN:100\n"));
        assert!(!chimeric.contains("c_a"));
        assert!(!chimeric.contains("new_1"));
    }

    #[test]
    fn split_sam_routes_reads_by_rname() {
        let input = [
            sam_read("r_surv", 0, "c_a", "*", 0, 0),
            sam_read("r_chim", 0, "c_chim", "*", 0, 0),
            sam_read("r_unmapped", 4, "*", "*", 0, 0),
        ]
        .join("\n");
        let (main, chimeric) = run_split(&input, &["c_chim"], &[("c_a", "new_1")]).unwrap();
        assert_eq!(fields_of(&main, "r_surv")[2], "new_1");
        assert_eq!(fields_of(&chimeric, "r_chim")[2], "c_chim");
        // An unmapped read stays with the main output.
        assert_eq!(fields_of(&main, "r_unmapped")[2], "*");
        // Every read ends up in exactly one output.
        assert_eq!(main.lines().count() + chimeric.lines().count(), 3);
        assert!(!main.contains("r_chim"));
        assert!(!chimeric.contains("r_surv"));
        assert!(!chimeric.contains("r_unmapped"));
    }

    #[test]
    fn split_sam_mate_on_same_side_is_renamed() {
        let input = sam_read("pair", 99, "c_a", "c_b", 50, 140);
        let (main, chimeric) =
            run_split(&input, &["c_chim"], &[("c_a", "new_1"), ("c_b", "new_2")]).unwrap();
        let f = fields_of(&main, "pair");
        assert_eq!(f[1], "99", "FLAG is unchanged when the mate stays");
        assert_eq!(f[2], "new_1");
        assert_eq!(f[6], "new_2");
        assert_eq!(f[7], "50", "PNEXT is unchanged when the mate stays");
        assert_eq!(f[8], "140", "TLEN is unchanged when the mate stays");
        assert!(chimeric.is_empty());
    }

    #[test]
    fn split_sam_mate_across_split_is_marked_unavailable() {
        // 99 = paired + proper pair + mate reverse + first in pair.
        // 147 = paired + proper pair + reverse + second in pair.
        let input = [
            sam_read("pair", 99, "c_a", "c_chim", 50, 140),
            sam_read("pair", 147, "c_chim", "c_a", 10, -140),
        ]
        .join("\n");
        let (main, chimeric) = run_split(&input, &["c_chim"], &[("c_a", "new_1")]).unwrap();

        // Survivor read: mate unmapped (0x8) set, proper pair (0x2) cleared.
        let f = fields_of(&main, "pair");
        assert_eq!(f[1].parse::<u16>().unwrap(), (99 | 0x8) & !0x2 & !0x20);
        assert_eq!(f[2], "new_1");
        assert_eq!((f[6], f[7], f[8]), ("*", "0", "0"));

        // Chimeric read: same fix-up, and its own RNAME is not renamed.
        let f = fields_of(&chimeric, "pair");
        assert_eq!(f[1].parse::<u16>().unwrap(), (147 | 0x8) & !0x2 & !0x20);
        assert_eq!(f[2], "c_chim");
        assert_eq!((f[6], f[7], f[8]), ("*", "0", "0"));
    }

    #[test]
    fn split_sam_leaves_star_and_equals_rnext() {
        let input = [
            sam_read("r_star", 0, "c_a", "*", 0, 0),
            sam_read("r_eq", 99, "c_a", "=", 50, 140),
        ]
        .join("\n");
        let (main, _) = run_split(&input, &["c_chim"], &[("c_a", "new_1")]).unwrap();
        let f = fields_of(&main, "r_star");
        assert_eq!((f[1], f[6], f[7], f[8]), ("0", "*", "0", "0"));
        let f = fields_of(&main, "r_eq");
        assert_eq!((f[1], f[6], f[7], f[8]), ("99", "=", "50", "140"));
    }

    #[test]
    fn split_sam_fails_on_short_line() {
        // A read line with fewer than 11 fields must fail rather than be dropped.
        let input = "r1\t0\tc_a\t10\t60\t4M\t*\t0\t0\tACGT";
        let err = run_split(input, &["c_chim"], &[("c_a", "new_1")]).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("malformed SAM alignment line"), "{msg}");
        assert!(msg.contains("10 fields"), "{msg}");
    }

    fn names(
        filtered: &[&str],
        renames: &[(&str, &str)],
    ) -> (HashSet<String>, HashMap<String, String>) {
        (
            filtered.iter().map(ToString::to_string).collect(),
            renames
                .iter()
                .map(|&(old, new)| (old.to_string(), new.to_string()))
                .collect(),
        )
    }

    #[test]
    fn split_sam_mate_across_split_drops_mate_tags_only() {
        let tags = "\tNM:i:0\tMC:Z:4M\tMQ:i:60\tms:i:8\tAS:i:8";
        let input = format!("{}{tags}", sam_read("pair", 99, "c_a", "c_chim", 50, 140));
        let (main, _) = run_split(&input, &["c_chim"], &[("c_a", "new_1")]).unwrap();
        let f = fields_of(&main, "pair");
        assert_eq!(&f[11..], ["NM:i:0", "AS:i:8"]);
        assert_eq!(
            f[1].parse::<u16>().unwrap() & 0x20,
            0,
            "mate-reverse flag is cleared"
        );

        // When only mate tags are present the tag field is omitted entirely.
        let input = format!(
            "{}\tMC:Z:4M\tMQ:i:60",
            sam_read("pair", 99, "c_a", "c_chim", 50, 140)
        );
        let (main, _) = run_split(&input, &["c_chim"], &[("c_a", "new_1")]).unwrap();
        assert_eq!(fields_of(&main, "pair").len(), 11);
        assert!(!main.contains("\t\n") && !main.ends_with('\t'));
    }

    #[test]
    fn split_sam_mate_on_same_side_keeps_mate_tags() {
        let input = format!("{}\tMC:Z:4M", sam_read("pair", 99, "c_a", "c_b", 50, 140));
        let (main, _) =
            run_split(&input, &["c_chim"], &[("c_a", "new_1"), ("c_b", "new_2")]).unwrap();
        assert_eq!(&fields_of(&main, "pair")[11..], ["MC:Z:4M"]);
    }

    /// Put the directory holding the `samtools` built by bazel on `PATH`, once per process.
    fn setup_samtools_path() {
        use std::env::{join_paths, split_paths, var_os};
        static SETUP: std::sync::Once = std::sync::Once::new();
        SETUP.call_once(|| {
            let dir = ["../../../lib/bin", "../../../bazel-bin/lib/bin"]
                .into_iter()
                .find(|dir| Path::new(dir).join("samtools").exists());
            if let Some(dir) = dir {
                let mut paths: Vec<_> = split_paths(&var_os("PATH").unwrap_or_default()).collect();
                paths.insert(0, dir.into());
                // SAFETY: called once, before any test in this module spawns a process.
                unsafe { std::env::set_var("PATH", join_paths(paths).unwrap()) }
            }
        });
    }

    /// Encode SAM text as a BAM at `bam` with `samtools view -b`.
    fn sam_text_to_bam(sam: &str, bam: &Path) {
        setup_samtools_path();
        let mut child = Command::new("samtools")
            .args(["view", "--no-PG", "-b", "-o", bam.to_str().unwrap()])
            .stdin(std::process::Stdio::piped())
            .spawn()
            .unwrap();
        child
            .stdin
            .take()
            .unwrap()
            .write_all(sam.as_bytes())
            .unwrap();
        assert!(child.wait().unwrap().success());
    }

    /// Decode `bam` to SAM text, including the header, with `samtools view -h`.
    fn bam_to_sam_text(bam: &Path) -> String {
        let out = Command::new("samtools")
            .args(["view", "--no-PG", "-h", bam.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(out.status.success());
        String::from_utf8(out.stdout).unwrap()
    }

    fn split_text_bam(
        sam: &str,
        chimeric: &[&str],
        renames: &[(&str, &str)],
    ) -> (tempfile::TempDir, Result<()>) {
        let dir = tempfile::tempdir().unwrap();
        let merged = dir.path().join("merged.bam");
        sam_text_to_bam(sam, &merged);
        let (chimeric_names, rename_map) = names(chimeric, renames);
        let result = split_chimeric_bam(
            &merged,
            &dir.path().join("main.bam"),
            &dir.path().join("chimeric.bam"),
            &chimeric_names,
            &rename_map,
        );
        (dir, result)
    }

    #[test]
    fn split_chimeric_bam_without_chimeric_contigs_yields_indexable_empty_bam() {
        let sam = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c_a\tLN:100\n{}\n",
            sam_read("r1", 0, "c_a", "*", 0, 0)
        );
        let (dir, result) = split_text_bam(&sam, &[], &[("c_a", "new_1")]);
        result.unwrap();
        let main = dir.path().join("main.bam");
        let chimeric = dir.path().join("chimeric.bam");
        let main_sam = bam_to_sam_text(&main);
        assert!(main_sam.contains("@SQ\tSN:new_1"));
        assert!(!main_sam.contains("@PG"), "split must not add @PG records");
        assert!(fields_of(&main_sam, "r1")[2] == "new_1");
        // No reference and no reads, yet the BAM must still be indexable.
        let chimeric_sam = bam_to_sam_text(&chimeric);
        assert!(!chimeric_sam.contains("@SQ"));
        assert!(chimeric_sam.lines().all(|l| l.starts_with('@')));
        index_bam(&main).unwrap();
        index_bam(&chimeric).unwrap();
        assert!(dir.path().join("chimeric.bam.bai").exists());
    }

    #[test]
    fn split_is_noop_requires_no_chimeric_and_identity_renames() {
        let (none, identity) = names(&[], &[("c_a", "c_a"), ("c_b", "c_b")]);
        assert!(split_is_noop(&none, &identity));
        assert!(split_is_noop(&none, &HashMap::new()));
        let (none, renamed) = names(&[], &[("c_a", "c_a"), ("c_c", "c_b")]);
        assert!(!split_is_noop(&none, &renamed));
        let (chimeric, identity) = names(&["c_chim"], &[("c_a", "c_a")]);
        assert!(!split_is_noop(&chimeric, &identity));
    }

    #[test]
    fn split_chimeric_bam_routes_reads_between_bams() {
        let sam = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c_a\tLN:100\n@SQ\tSN:c_chim\tLN:100\n{}\n{}\n",
            sam_read("r_surv", 0, "c_a", "*", 0, 0),
            sam_read("r_chim", 0, "c_chim", "*", 0, 0),
        );
        let (dir, result) = split_text_bam(&sam, &["c_chim"], &[("c_a", "new_1")]);
        result.unwrap();
        let main = bam_to_sam_text(&dir.path().join("main.bam"));
        let chimeric = bam_to_sam_text(&dir.path().join("chimeric.bam"));
        assert_eq!(fields_of(&main, "r_surv")[2], "new_1");
        assert!(!main.contains("r_chim") && !main.contains("c_chim"));
        assert_eq!(fields_of(&chimeric, "r_chim")[2], "c_chim");
        assert!(!chimeric.contains("r_surv") && !chimeric.contains("new_1"));
    }

    #[test]
    fn split_sam_keeps_extra_tags() {
        // Optional fields (tags) after QUAL pass through unchanged.
        let input = format!("{}\tNM:i:0\tAS:i:8", sam_read("r1", 0, "c_a", "*", 0, 0));
        let (main, _) = run_split(&input, &["c_chim"], &[("c_a", "new_1")]).unwrap();
        let f = fields_of(&main, "r1");
        assert_eq!(f[2], "new_1");
        assert_eq!(&f[11..], ["NM:i:0", "AS:i:8"]);
    }
}
