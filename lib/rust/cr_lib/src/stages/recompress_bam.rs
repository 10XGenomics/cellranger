//! Martian stage RECOMPRESS_BAM
//! Concatenates the chunk BAMs of each sample, rewriting them in batches
//! grouped by `fx` tag to improve compression, and indexes the result.

use super::write_pos_bam::SampleBamFile;
use crate::BamFile;
use crate::bam::BaiIndexFile;
use anyhow::{Context, Result};
use cr_bam::BamReaderExt;
use cr_bam::bam_tags::FEATURE_IDS_TAG;
use cr_types::SampleAssignment;
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use memory_stats::{MemoryStats, memory_stats};
use metric::TxHashMap;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{Format, Read, Reader, Record, Writer};
use rust_htslib::errors::Error::BamAuxTagNotFound;
use rust_htslib::tpool::ThreadPool;
use serde::{Deserialize, Serialize};

/// Threads per chunk.
const CHUNK_THREADS: usize = 8;

/// Memory per chunk.
const CHUNK_MEM_GIB: usize = 16;

/// Number of records of one `fx` value buffered before they are written.
/// Roughly 1,000 uncompressed 600-byte records fit in one 64 kiB BGZF block.
const MAX_RECORDS_PER_FEATURE: usize = 1400;

/// Maximum number of records in memory at a time.
const MAX_RECORDS_IN_MEMORY: usize = 28_000_000;

const _: () = {
    /// An estimate of the number of uncompressed bytes per record.
    const BYTES_PER_RECORD: usize = 600;

    /// An estimate of the number of features.
    const NUM_FEATURES: usize = 20000;

    assert!(MAX_RECORDS_IN_MEMORY * BYTES_PER_RECORD <= CHUNK_MEM_GIB * 1024 * 1024 * 1024);
    assert!(
        NUM_FEATURES * MAX_RECORDS_PER_FEATURE * BYTES_PER_RECORD
            <= CHUNK_MEM_GIB * 1024 * 1024 * 1024
    );
};

/// Martian stage RECOMPRESS_BAM
pub struct RecompressBam;

#[derive(Deserialize, Clone, MartianStruct)]
pub struct StageInputs {
    /// The chunk BAMs of each sample. The first BAM of each sample provides
    /// the header of the resulting BAM.
    sample_bams: TxHashMap<SampleAssignment, Vec<BamFile>>,
}

#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct ChunkInputs {
    sample: SampleAssignment,
    bams: Vec<BamFile>,
}

#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct ChunkOutputs {
    sample_bam: SampleBamFile,
}

#[derive(Serialize, Clone, MartianStruct)]
pub struct StageOutputs {
    /// One BAM per sample, sorted by sample. The records are regrouped by
    /// `fx` tag. The BAI only records the number of unmapped reads.
    sample_bams: Vec<SampleBamFile>,
}

/// Return the `fx` tag of the record, or the empty string if it has none.
fn get_fx(record: &Record) -> &str {
    match record.aux(FEATURE_IDS_TAG) {
        Ok(Aux::String(fx)) => fx,
        Err(BamAuxTagNotFound) => "",
        err => unreachable!("{err:?}"),
    }
}

/// Write and remove the records of every bucket that is at least as large as
/// the N50 of the bucket sizes, which is at least half of the records.
/// Buckets are written in sorted key order to ensure a deterministic order.
/// Return the number of records flushed.
fn flush_large_buckets(
    buckets: &mut TxHashMap<String, Vec<Record>>,
    writer: &mut Writer,
) -> Result<usize> {
    let sizes: Vec<usize> = buckets
        .values()
        .map(Vec::len)
        .filter(|&len| len > 0)
        .collect();
    let n50 = stats::n50(&sizes).unwrap();
    let num_flushed: usize = buckets
        .iter_mut()
        .filter(|(_, bucket)| bucket.len() >= n50)
        .sorted_by(|(a, _), (b, _)| a.cmp(b))
        .map(|(_, bucket)| -> Result<usize> {
            let len = bucket.len();
            for record in bucket.drain(..) {
                writer.write(&record)?;
            }
            Ok(len)
        })
        .sum::<Result<_>>()?;

    let MemoryStats {
        physical_mem,
        virtual_mem,
    } = memory_stats().unwrap();
    println!(
        "threshold={n50},num_flushed={num_flushed},num_left={num_left},rss={physical_mem},vmem={virtual_mem}",
        num_left = sizes.iter().sum::<usize>() - num_flushed,
    );
    Ok(num_flushed)
}

/// Copy the records of `reader` to `writer`, buffering them by `fx` tag.
/// A buffer is written whenever it reaches `MAX_RECORDS_PER_FEATURE` records.
/// When at least `max_records_in_memory` records are buffered in total, the
/// largest buffers, holding at least half of the records, are written.
/// Returns the number of records copied.
fn recompress_records(
    records: impl Iterator<Item = Record>,
    writer: &mut Writer,
    max_records_in_memory: usize,
) -> Result<usize> {
    let mut num_records = 0usize;
    let mut num_in_memory = 0usize;
    let mut buckets: TxHashMap<String, Vec<Record>> = TxHashMap::default();
    for record in records {
        num_records += 1;
        num_in_memory += 1;
        let fx_tag = get_fx(&record);
        if let Some(bucket) = buckets.get_mut(fx_tag) {
            bucket.push(record);
            if bucket.len() >= MAX_RECORDS_PER_FEATURE {
                num_in_memory = num_in_memory.checked_sub(bucket.len()).unwrap();
                for record in bucket.drain(..) {
                    writer.write(&record)?;
                }
            }
        } else {
            buckets.insert(fx_tag.to_string(), vec![record]);
        }
        if num_in_memory >= max_records_in_memory {
            let num_flushed = flush_large_buckets(&mut buckets, writer)?;
            num_in_memory = num_in_memory.checked_sub(num_flushed).unwrap();
        }
    }

    // Sort to ensure that the remaining records are written in a deterministic order.
    for (_key, bucket) in buckets.into_iter().sorted_by(|(a, _), (b, _)| a.cmp(b)) {
        for record in bucket {
            writer.write(&record)?;
        }
    }

    Ok(num_records)
}

#[make_mro(volatile = strict)]
impl MartianStage for RecompressBam {
    type StageInputs = StageInputs;
    type StageOutputs = StageOutputs;
    type ChunkInputs = ChunkInputs;
    type ChunkOutputs = ChunkOutputs;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        Ok(args
            .sample_bams
            .into_iter()
            .sorted_by(|(a, _), (b, _)| a.cmp(b))
            .map(|(sample, bams)| {
                (
                    ChunkInputs { sample, bams },
                    Resource::with_mem_gb(CHUNK_MEM_GIB as isize).threads(CHUNK_THREADS as isize),
                )
            })
            .collect())
    }

    fn main(
        &self,
        _args: Self::StageInputs,
        chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        let ChunkInputs { sample, bams } = chunk_args;

        let bam_file: BamFile = rover.make_path(sample.as_str());
        let mut writer = Writer::from_path(
            &bam_file,
            &bams[0]
                .header()
                .with_context(|| bams[0].display().to_string())?,
            Format::Bam,
        )?;
        let threadpool = ThreadPool::new(rover.get_threads() as u32)?;
        writer.set_thread_pool(&threadpool)?;

        let num_records = bams
            .iter()
            .map(|bam| {
                let reader = Reader::from_path(bam).with_context(|| bam.display().to_string())?;
                assert_eq!(reader.header().target_count(), 0);
                anyhow::Ok(reader.into_records())
            })
            .flatten_ok()
            .map(|x| x?.map_err(Error::from))
            .process_results(|iter| {
                recompress_records(iter, &mut writer, MAX_RECORDS_IN_MEMORY)
            })??;

        // Close the writer before indexing the BAM file.
        drop(writer);

        let bai_index_file: BaiIndexFile = rover.make_path(sample.as_str());
        bai_index_file.build_index(&bam_file, rover.get_threads(), num_records)?;

        Ok(ChunkOutputs {
            sample_bam: SampleBamFile {
                sample,
                bam_file,
                bai_index_file: Some(bai_index_file),
                csi_index_file: None,
            },
        })
    }

    fn join(
        &self,
        _args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        _rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        Ok(StageOutputs {
            sample_bams: chunk_outs.into_iter().map(|x| x.sample_bam).collect(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cr_types::SampleAssignment::Unassigned;
    use itertools::assert_equal;
    use rust_htslib::bam::Header;
    use std::path::Path;

    fn record(name: &str, fx: Option<&str>) -> Record {
        let mut record = Record::new();
        record.set(name.as_bytes(), None, b"ACGT", b"IIII");
        record.set_unmapped();
        if let Some(fx) = fx {
            record.push_aux(FEATURE_IDS_TAG, Aux::String(fx)).unwrap();
        }
        record
    }

    fn read_records(bam: &Path) -> Vec<(String, String)> {
        Reader::from_path(bam)
            .unwrap()
            .records()
            .map(|r| {
                let r = r.unwrap();
                (
                    str::from_utf8(r.qname()).unwrap().to_string(),
                    get_fx(&r).to_string(),
                )
            })
            .collect()
    }

    fn write_bam(path: &Path, records: impl IntoIterator<Item = Record>) {
        let mut writer = Writer::from_path(path, &Header::new(), Format::Bam).unwrap();
        for record in records {
            writer.write(&record).unwrap();
        }
    }

    #[test]
    fn test_recompress_groups_by_fx() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let in_bams = [0, 1].map(|i| BamFile::from(tmp_dir.path().join(format!("in{i}.bam"))));
        let empty_bam = BamFile::from(tmp_dir.path().join("empty.bam"));

        // Alternate between fx values "a", "b" and no fx. "a" gets more than
        // max records so that it is flushed before the end.
        // The records are split between two BAM files.
        let num_a = MAX_RECORDS_PER_FEATURE + 10;
        let num_records = 3 * num_a;
        let mut inputs = (0..num_a).flat_map(|i| {
            [
                record(&format!("a{i}"), Some("a")),
                record(&format!("b{i}"), Some("b")),
                record(&format!("n{i}"), None),
            ]
        });
        write_bam(&in_bams[0], inputs.by_ref().take(num_records / 2));
        write_bam(&in_bams[1], inputs);
        write_bam(&empty_bam, []);

        let empty = SampleAssignment::Assigned("empty".to_string());
        let args = StageInputs {
            sample_bams: [
                (Unassigned, in_bams.to_vec()),
                (empty.clone(), vec![empty_bam]),
            ]
            .into_iter()
            .collect(),
        };
        let outs = RecompressBam.test_run(&tmp_dir, args).unwrap();
        assert_eq!(outs.sample_bams.len(), 2);
        let bai =
            |count: usize| [b"BAI\x01\0\0\0\0".as_slice(), &(count as u64).to_le_bytes()].concat();
        for sample_bam in &outs.sample_bams {
            let expected_count = if sample_bam.sample == Unassigned {
                num_records
            } else {
                0
            };
            assert_eq!(
                std::fs::read(sample_bam.bai_index_file.as_ref().unwrap()).unwrap(),
                bai(expected_count)
            );
            assert!(sample_bam.csi_index_file.is_none());
        }
        let out = outs
            .sample_bams
            .iter()
            .find(|x| x.sample == Unassigned)
            .unwrap();
        assert_eq!(
            read_records(
                &outs
                    .sample_bams
                    .iter()
                    .find(|x| x.sample == empty)
                    .unwrap()
                    .bam_file
            ),
            []
        );

        let actual = read_records(&out.bam_file);
        let expected = in_bams
            .iter()
            .flat_map(|bam| read_records(bam))
            .collect_vec();
        assert_eq!(actual.len(), expected.len());
        assert_ne!(actual, expected);
        assert_equal(actual.iter().sorted(), expected.iter().sorted());

        // Full buffers are written as they fill, in the order "a", "b", "";
        // the remainders are then written in sorted key order.
        assert_equal(
            actual
                .iter()
                .chunk_by(|(_, fx)| fx.as_str())
                .into_iter()
                .map(|(fx, run)| (fx.to_string(), run.count())),
            [
                ("a", MAX_RECORDS_PER_FEATURE),
                ("b", MAX_RECORDS_PER_FEATURE),
                ("", MAX_RECORDS_PER_FEATURE + 10),
                ("a", 10),
                ("b", 10),
            ]
            .map(|(fx, n)| (fx.to_string(), n)),
        );
    }

    /// Reaching the in-memory limit writes the buckets at least as large as
    /// the N50, which are written before the remaining buckets.
    #[test]
    fn test_flush_large_buckets() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let bam = tmp_dir.path().join("out.bam");

        let inputs = [("z", 10), ("y", 6), ("a", 4), ("b", 1)]
            .into_iter()
            .flat_map(|(fx, n)| (0..n).map(move |i| record(&format!("{fx}{i}"), Some(fx))));
        {
            let mut writer = Writer::from_path(&bam, &Header::new(), Format::Bam).unwrap();
            // The 21st and last record reaches the limit of 21 records in memory.
            recompress_records(inputs, &mut writer, 21).unwrap();
        }

        assert_equal(
            read_records(&bam)
                .into_iter()
                .chunk_by(|(_, fx)| fx.clone())
                .into_iter()
                .map(|(fx, run)| (fx, run.count())),
            [("y", 6), ("z", 10), ("a", 4), ("b", 1)].map(|(fx, n)| (fx.to_string(), n)),
        );
    }
}
