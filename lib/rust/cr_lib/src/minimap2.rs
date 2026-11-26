use anyhow::{Result, anyhow, bail};
use barcode::ReqStrand;
use rammap::align::extend::rev_comp;
use rammap::align::map::AlignFlags;
pub use rammap::api::Preset;
use rammap::api::{Aligner as ApiAligner, MapOpts, Mapping, Strand};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::{Aux, Cigar, CigarString};
use rust_htslib::bam::{Header, Record};
use std::path::Path;
use std::sync::Arc;

pub struct MinimapReference {
    pub aligner: MinimapAligner,
    pub header: Header,
}

impl MinimapReference {
    pub fn load(preset: Preset, strandedness: ReqStrand, index: &Path, tx_bed: &Path) -> Self {
        let mut api_aligner = ApiAligner::from_index(index.to_str().unwrap(), preset)
            .expect("failed to load rammap index");

        // Enable MD tag output.
        api_aligner.output_config_mut().do_md = true;

        match strandedness {
            ReqStrand::Forward => {
                api_aligner
                    .options_mut()
                    .flags
                    .remove(AlignFlags::SPLICE_REV);
            }
            ReqStrand::Reverse => {
                api_aligner
                    .options_mut()
                    .flags
                    .remove(AlignFlags::SPLICE_FOR);
            }
        }

        match preset {
            // `--junc-bed`: annotated junctions bias splice scoring while chaining.
            Preset::Splice | Preset::SpliceHq => {
                api_aligner
                    .load_junctions_bed(tx_bed.to_str().unwrap())
                    .expect("failed to load junction BED");
            }
            // `-j`: annotated junctions extend clipped alignment ends after alignment.
            Preset::SpliceSr => {
                api_aligner
                    .load_jump_bed(tx_bed.to_str().unwrap())
                    .expect("failed to load jump BED");
            }
            _ => unimplemented!("{preset:?}"),
        }

        // Build a BAM header whose @SQ lines come from the index sequence list so
        // that `target_id` values returned by rammap map to the same tids.
        let mut header = Header::new();
        for seq in &api_aligner.index().seqs {
            let mut rec = HeaderRecord::new(b"SQ");
            rec.push_tag(b"SN", &seq.name);
            rec.push_tag(b"LN", seq.len);
            header.push_record(&rec);
        }

        Self {
            aligner: MinimapAligner {
                inner: Arc::new(api_aligner),
            },
            header,
        }
    }

    pub fn get_aligner(&self) -> MinimapAligner {
        self.aligner.clone()
    }
}

#[derive(Clone)]
pub struct MinimapAligner {
    inner: Arc<ApiAligner>,
}

impl MinimapAligner {
    pub fn align_read(&mut self, name: &[u8], read: &[u8], qual: &[u8]) -> Vec<Record> {
        if read.is_empty() {
            let qual_phred = ascii_to_phred(qual);
            return vec![new_record(name, read, &qual_phred)];
        }

        let name_str = std::str::from_utf8(name).unwrap_or("<EMPTY>");
        let result = self.inner.map_seq_with(
            name_str,
            read,
            MapOpts {
                md: Some(true),
                cs: None,
            },
        );

        if result.mappings.is_empty() {
            let qual_phred = ascii_to_phred(qual);
            return vec![new_record(name, read, &qual_phred)];
        }

        result
            .mappings
            .iter()
            .map(|m| mapping_to_record(name, read, qual, m))
            .collect()
    }
}

pub fn new_record(name: &[u8], seq: &[u8], qual: &[u8]) -> Record {
    let mut record = Record::new();
    record.set(name, None, seq, qual);
    record.set_tid(-1);
    record.set_pos(-1);
    record.set_unmapped();
    record.set_mtid(-1);
    record.set_mpos(-1);
    record
}

/// Build a rammap index from a 10x Genomics reference directory.
///
/// The output is written in rammap's native RMMI format, not minimap2's `.mmi` — the file
/// extension is kept as `.mmi` for drop-in path compatibility, but the binary content differs.
pub fn build_minimap_index(reference_path: &Path, preset: Preset, out_index: &Path) -> Result<()> {
    let fasta_path = reference_path.join("fasta/genome.fa");
    if !fasta_path.exists() {
        bail!("FASTA file doesn't exist: {}", fasta_path.display());
    }
    let aligner = ApiAligner::from_fasta(fasta_path.to_str().unwrap(), preset)
        .map_err(|e| anyhow!("Unable to build rammap index: {e}"))?;
    aligner.save_index(out_index.to_str().unwrap())?;
    Ok(())
}

/// Convert a `Mapping` to a `rust_htslib::bam::Record`.
///
/// Known gap: `AlignFlags::LONG_CIGAR` is not handled; CIGARs >65,535 ops silently produce
/// out-of-spec records.
fn mapping_to_record(name: &[u8], seq: &[u8], qual_ascii: &[u8], mapping: &Mapping) -> Record {
    let is_reverse = mapping.strand == Strand::Reverse;

    let full_cigar = mapping
        .full_cigar
        .as_ref()
        .expect("full_cigar is present whenever CIGAR output is enabled");
    let cigar_ops: Vec<Cigar> = full_cigar
        .ops
        .iter()
        .filter_map(|op| {
            Some(match op.op {
                0 => Cigar::Match(op.len),
                1 => Cigar::Ins(op.len),
                2 => Cigar::Del(op.len),
                3 => Cigar::RefSkip(op.len), // N — intron skip
                4 => Cigar::SoftClip(op.len),
                5 => Cigar::HardClip(op.len),
                7 => Cigar::Equal(op.len),
                8 => Cigar::Diff(op.len),
                _ => return None,
            })
        })
        .collect();

    // Sequence and quality: the part of the read this record carries (`None` means `*`), reverse
    // complemented / reversed for "-" strand alignments.
    let (seq, qual_ascii) = match &full_cigar.seq_range {
        Some(range) => (&seq[range.clone()], &qual_ascii[range.clone()]),
        None => (&seq[..0], &qual_ascii[..0]),
    };
    let qual_phred = ascii_to_phred(qual_ascii);
    let (final_seq, final_qual): (Vec<u8>, Vec<u8>) = if is_reverse {
        (rev_comp(seq), qual_phred.into_iter().rev().collect())
    } else {
        (seq.to_vec(), qual_phred)
    };

    let mut record = Record::new();
    // Record::new() calls set_unmapped() to init the record as unmapped.
    // Zero the flags before applying our own so BAM_FUNMAP (0x04) doesn't leak
    // into mapped records.
    record.unset_flags();
    record.set(name, Some(&CigarString(cigar_ops)), &final_seq, &final_qual);
    record.set_tid(mapping.target_id as i32);
    record.set_pos(mapping.target_start as i64);
    record.set_mapq(mapping.mapq.clamp(0, 255) as u8);

    if is_reverse {
        record.set_reverse();
    }
    if !mapping.is_primary {
        record.set_secondary();
    } else if mapping.is_supplementary {
        record.set_supplementary();
    }

    // Aux tags: NM, AS, MD, ts, de, SA.
    record
        .push_aux_unchecked(b"NM", Aux::I32(mapping.edit_distance as i32))
        .ok();
    record
        .push_aux_unchecked(b"AS", Aux::I32(mapping.score))
        .ok();
    if let Some(md) = &mapping.md {
        record.push_aux_unchecked(b"MD", Aux::String(md)).ok();
    }
    // ts: transcript strand — only present on spliced alignments.
    if let Some(ts) = &mapping.trans_strand {
        let ts_char = match ts {
            Strand::Forward => b'+',
            Strand::Reverse => b'-',
        };
        record.push_aux_unchecked(b"ts", Aux::Char(ts_char)).ok();
    }
    // de: gap-compressed sequence divergence. minimap2 formats this with %.4f,
    // so round to 4 decimal places to match the SAM text the executable emits.
    let de = ((mapping.divergence * 1e4).round() / 1e4) as f32;
    record.push_aux_unchecked(b"de", Aux::Float(de)).ok();
    // SA: present only on non-secondary records with at least one non-secondary sibling.
    if let Some(sa) = &mapping.sa_tag {
        record.push_aux_unchecked(b"SA", Aux::String(sa)).ok();
    }

    record
}

/// Convert ASCII-encoded quality bytes (phred+33) to phred values.
fn ascii_to_phred(qual_ascii: &[u8]) -> Vec<u8> {
    qual_ascii.iter().map(|&q| q.saturating_sub(33)).collect()
}
