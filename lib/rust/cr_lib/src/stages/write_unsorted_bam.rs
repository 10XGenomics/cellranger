//! Martian stage WRITE_UNSORTED_BAM

use super::write_pos_bam::{create_sample_writers, make_bam_header, write_records_by_sample};
use crate::BamFile;
use anyhow::{Context, Result};
use cr_types::{BarcodeToSample, RnaChunk, SampleAssignment, SampleBarcodes, SampleBarcodesFile};
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeRead;
use martian_filetypes::json_file::JsonFile;
use metric::{TxHashMap, TxHasher};
use rust_htslib::bam::{Read, Reader};
use rust_htslib::tpool::ThreadPool;
use serde::de::IgnoredAny;
use serde::{Deserialize, Serialize};

/// Demultiplex the unsorted BAMs into BAMs per sample and chunk.
pub struct WriteUnsortedBam;

#[derive(Deserialize, Clone, MartianStruct)]
pub struct StageInputs {
    alignments: Vec<BamFile>,
    read_chunks: JsonFile<Vec<RnaChunk>>,
    target_set_name: Option<String>,
    sample_barcodes: SampleBarcodesFile,
    slide_serial_capture_area: Option<String>,
}

#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct ChunkInputs {
    /// Index of the first input BAM in this chunk.
    start: usize,
    /// Index of the last input BAM in this chunk (exclusive).
    end: usize,
    /// Only the first chunk's header is used by `RECOMPRESS_BAM`.
    write_header: bool,
}

#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct ChunkOutputs {
    chunk_bams: TxHashMap<SampleAssignment, BamFile>,
}

#[derive(Serialize, Clone, MartianStruct)]
pub struct StageOutputs {
    /// The chunked BAMs of each sample.
    sample_bams: TxHashMap<SampleAssignment, Vec<BamFile>>,
}

#[make_mro(volatile = strict)]
impl MartianStage for WriteUnsortedBam {
    type StageInputs = StageInputs;
    type StageOutputs = StageOutputs;
    type ChunkInputs = ChunkInputs;
    type ChunkOutputs = ChunkOutputs;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        const MAX_CHUNKS: usize = 100;
        const MAIN_THREADS: usize = 4;
        /// Memory used by a chunk, excluding the sample barcodes.
        const MAIN_BASE_MEM_GIB: usize = 1;
        /// Memory used by each sample barcode in `SampleBarcodes` and `BarcodeToSample`.
        const MEM_BYTES_PER_BARCODE: usize = 96;
        /// Virtual memory used by a chunk in addition to its memory and its BAM writers.
        const MAIN_EXTRA_VMEM_GIB: usize = 4;
        /// Virtual memory used by each BAM writer. Each writer has its own htslib thread, and
        /// glibc reserves a 64 MiB malloc arena of virtual memory for each thread.
        const VMEM_MIB_PER_WRITER: usize = 64;

        // Count the barcodes of each sample without storing them.
        let barcodes_per_sample: TxHashMap<SampleAssignment, Vec<IgnoredAny>> =
            JsonFile::from_path(&args.sample_barcodes).read()?;
        let num_barcodes: usize = barcodes_per_sample.values().map(Vec::len).sum();
        // One writer per sample and one for unassigned barcodes.
        let num_writers = barcodes_per_sample.len() + 1;
        let mem_gib = MAIN_BASE_MEM_GIB + (num_barcodes * MEM_BYTES_PER_BARCODE).div_ceil(1 << 30);
        let vmem_gib =
            mem_gib + MAIN_EXTRA_VMEM_GIB + (num_writers * VMEM_MIB_PER_WRITER).div_ceil(1024);

        let chunk_size = args.alignments.len().div_ceil(MAX_CHUNKS).max(1);
        Ok((0..args.alignments.len())
            .step_by(chunk_size)
            .enumerate()
            .map(|(chunk_id, start)| {
                (
                    ChunkInputs {
                        start,
                        end: (start + chunk_size).min(args.alignments.len()),
                        write_header: chunk_id == 0,
                    },
                    Resource::with_mem_gb(mem_gib as isize)
                        .vmem_gb(vmem_gib as isize)
                        .threads(MAIN_THREADS as isize),
                )
            })
            .collect())
    }

    fn main(
        &self,
        args: Self::StageInputs,
        chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        let sample_barcodes = &SampleBarcodes::read_from_json(Some(&args.sample_barcodes))?;
        let barcode_to_sample = &BarcodeToSample::construct(sample_barcodes);

        let header = make_bam_header(
            None,
            &args.read_chunks.read()?,
            args.target_set_name.as_deref(),
            chunk_args.write_header,
            args.slide_serial_capture_area,
            &rover.pipelines_version(),
        )?;

        let threadpool = ThreadPool::new(rover.get_threads() as u32)?;
        let (mut writers, chunk_bams) =
            create_sample_writers(sample_barcodes, &header, &threadpool, &rover)?;

        let mut readers: Vec<Reader> = args.alignments[chunk_args.start..chunk_args.end]
            .iter()
            .map(|bam_path| {
                let mut reader =
                    Reader::from_path(bam_path).with_context(|| bam_path.display().to_string())?;
                reader.set_thread_pool(&threadpool)?;
                anyhow::Ok(reader)
            })
            .try_collect()?;
        write_records_by_sample(
            readers
                .iter_mut()
                .flat_map(|reader| reader.records().map(|x| x.map_err(Error::from))),
            sample_barcodes,
            barcode_to_sample,
            &mut writers,
        )?;

        Ok(ChunkOutputs { chunk_bams })
    }

    fn join(
        &self,
        _args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        _rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        let sample_bams = chunk_outs
            .into_iter()
            .flat_map(|x| x.chunk_bams)
            .into_group_map_with_hasher(TxHasher);
        Ok(StageOutputs { sample_bams })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cr_types::SampleAssignment::{Assigned, Unassigned};
    use martian_filetypes::FileTypeWrite;
    use rust_htslib::bam::record::Aux;
    use rust_htslib::bam::{Format, Header, Record, Writer};
    use std::path::Path;

    fn unmapped_record(name: &[u8], barcode: Option<&str>) -> Record {
        let mut record = Record::new();
        record.set(name, None, b"ACGT", b"IIII");
        record.set_unmapped();
        if let Some(barcode) = barcode {
            record.push_aux(b"CB", Aux::String(barcode)).unwrap();
        }
        record
    }

    fn write_bam(path: &Path, records: Vec<Record>) {
        let mut writer = Writer::from_path(path, &Header::new(), Format::Bam).unwrap();
        for record in records {
            writer.write(&record).unwrap();
        }
    }

    fn read_names(bam: &Path) -> Vec<String> {
        Reader::from_path(bam)
            .unwrap()
            .records()
            .map(|r| String::from_utf8(r.unwrap().qname().to_vec()).unwrap())
            .collect()
    }

    /// Two input BAMs yield two chunks, and so two BAMs for each sample.
    #[test]
    fn test_demultiplex_multiple_chunks() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let dir = tmp_dir.path();
        let bam0 = BamFile::from(dir.join("in0.bam"));
        let bam1 = BamFile::from(dir.join("in1.bam"));
        write_bam(
            &bam0,
            vec![
                unmapped_record(b"r0", Some("CGGCTAGGTTTGGCGC-1")),
                unmapped_record(b"r1", Some("CGGCTAGGTTTGGCGC-1")),
            ],
        );
        write_bam(
            &bam1,
            vec![
                unmapped_record(b"r2", Some("GAACCTAAGAGTCGGT-1")),
                unmapped_record(b"r3", None),
                unmapped_record(b"r4", None),
            ],
        );
        let read_chunks = JsonFile::<Vec<RnaChunk>>::from(dir.join("read_chunks.json"));
        read_chunks.write(&Vec::new()).unwrap();

        let args = StageInputs {
            alignments: vec![bam0, bam1],
            read_chunks,
            target_set_name: None,
            sample_barcodes: "test/multi/write_bam_multi/test1/sample_barcodes.json".into(),
            slide_serial_capture_area: None,
        };
        let outs = WriteUnsortedBam.test_run(&tmp_dir, args).unwrap();
        assert_eq!(outs.sample_bams.len(), 3);
        for (sample, expected) in [
            (Assigned("test_sample1".to_string()), vec!["r0", "r1", "r2"]),
            (Assigned("test_sample2".to_string()), vec![]),
            (Unassigned, vec!["r3", "r4"]),
        ] {
            let bams = &outs.sample_bams[&sample];
            assert_eq!(bams.len(), 2);
            assert_eq!(
                bams.iter().flat_map(|bam| read_names(bam)).collect_vec(),
                expected
            );
        }
    }
}
