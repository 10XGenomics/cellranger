//! Detect accidental duplication of FASTQ files.

use super::chemistry_filter::DetectChemistryUnit;
use anyhow::{Result, bail};
use fastq_set::{FastqSet, ReadPair, ReadPart, WhichRead};
use metric::{TxHashMap, TxHasher};
use std::collections::hash_map::Entry;
use std::hash::Hasher;

pub(crate) fn check_read_identity(
    unit: &DetectChemistryUnit,
    read_pairs: &[ReadPair],
) -> Result<(u64, u64)> {
    use ReadPart::{Qual, Seq};
    use WhichRead::{R1, R2};
    let mut r1_hasher = TxHasher::hasher();
    let mut r2_hasher = TxHasher::hasher();
    for read_pair in read_pairs {
        r1_hasher.write(read_pair.id().unwrap_or(b""));
        let _ = read_pair.get(R1, Seq).map(|x| r1_hasher.write(x));
        let _ = read_pair.get(R1, Qual).map(|x| r1_hasher.write(x));
        r2_hasher.write(read_pair.id().unwrap_or(b""));
        let _ = read_pair.get(R2, Seq).map(|x| r2_hasher.write(x));
        let _ = read_pair.get(R2, Qual).map(|x| r2_hasher.write(x));
    }
    let r1_hash = r1_hasher.finish();
    let r2_hash = r2_hasher.finish();
    if r1_hash == r2_hash {
        match unit.group.as_ref() {
            Some(sample_name) => bail!(
                "R1 and R2 reads identical in sample \"{}\" at \"{}\"",
                sample_name,
                unit.read_path
            ),
            None => bail!("R1 and R2 reads identical at \"{}\"", unit.read_path),
        };
    }
    Ok((r1_hash, r2_hash))
}

pub(crate) fn check_fastq_identity<'a>(
    units: impl Iterator<Item = &'a DetectChemistryUnit>,
) -> Result<()> {
    fn format_unit_fastq(unit: &DetectChemistryUnit, fastq: &FastqSet) -> String {
        // A `UniversalPath` has no `parent()` — it deliberately does not decay into
        // a `Path` — so the containing directory is taken off its string form,
        // which works for a local path and an object-store URI alike. This is
        // for an error message only.
        let r1 = fastq.r1.to_string();
        let dir = r1.rsplit_once('/').map_or("", |(dir, _)| dir);
        format!(
            "{}\"{dir}\"",
            match unit.group {
                Some(ref g) => format!("{g} in "),
                None => String::new(),
            },
        )
    }
    let mut hashes = TxHashMap::default();
    for unit in units {
        for (fastq, pair_hash) in unit.check_read_identity()? {
            match hashes.entry(pair_hash) {
                Entry::Vacant(v) => {
                    v.insert((unit, fastq));
                }
                Entry::Occupied(o) => {
                    let (o_unit, o_fastq) = o.get();
                    bail!(
                        "duplicate FASTQs found between {} and {}",
                        format_unit_fastq(unit, fastq),
                        format_unit_fastq(o_unit, o_fastq),
                    );
                }
            }
        }
    }
    Ok(())
}
