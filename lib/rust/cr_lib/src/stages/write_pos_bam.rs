//! Martian stage WRITE_POS_BAM

use crate::bam::{BaiIndexFile, CsiIndexFile, choose_bam_index_type, concat_bams};
use crate::{BamFile, env};
use anyhow::Result;
use barcode::Barcode;
use cr_bam::{BamPosSort, estimate_memory_for_range_gib};
use cr_types::{
    AlignShardFile, BarcodeToSample, RnaChunk, SamHeaderFile, SampleAssignment, SampleBarcodes,
    SampleBarcodesFile, make_library_info,
};
use io::hard_link_martianfile;
use itertools::Itertools;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::FileTypeRead;
use martian_filetypes::json_file::JsonFile;
use metric::{TxHashMap, TxHasher};
use rayon::ThreadPoolBuilder;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::index::Type;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{Format, Header, HeaderView, Record, Writer};
use rust_htslib::errors::Error::BamAuxTagNotFound;
use rust_htslib::tpool::ThreadPool;
use serde::{Deserialize, Serialize};
use shardio::ShardReader;
use std::fs::File;
use std::io::{Read, Write};
use std::path::Path;

/// Divide `total_threads` between the samples that are processed concurrently
/// and the threads used to index each sample's BAM file.
/// Returns the number of samples to process concurrently and the number of
/// threads per BAM indexing operation. Their product is at most `total_threads`.
fn determine_sample_and_index_threads(num_samples: usize, total_threads: usize) -> (usize, usize) {
    let index_threads = (total_threads / num_samples).max(1);
    let sample_threads = (total_threads / index_threads).max(1);
    assert!(sample_threads * index_threads <= total_threads);
    (sample_threads, index_threads)
}

/// Output the sorted and indexed BAM file `possorted_genome_bam.bam`.
pub struct WritePosBam;

#[derive(Clone, Deserialize, MartianStruct)]
pub struct StageInputs {
    bam_header: Option<SamHeaderFile>,
    alignments: Vec<AlignShardFile>,
    read_chunks: JsonFile<Vec<RnaChunk>>,
    target_set_name: Option<String>,
    sample_barcodes: Option<SampleBarcodesFile>,
    slide_serial_capture_area: Option<String>,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct ChunkInputs {
    #[mro_type = "map"]
    range: shardio::Range<<BamPosSort as shardio::SortKey<Record>>::Key>,
    write_header: bool,
}

#[derive(Clone, Serialize, Deserialize, MartianStruct)]
pub struct ChunkOutputs {
    // if there is only one BamFile, that implies single-sample mode
    // if there are two or more BamFiles, that implies multiplexed
    sample_bams: TxHashMap<SampleAssignment, BamFile>,
    num_records_per_sample: TxHashMap<SampleAssignment, usize>,
}

#[derive(Clone, Debug, Serialize, Deserialize, MartianStruct)]
pub struct SampleBamFile {
    pub(super) sample: SampleAssignment,
    pub(super) bam_file: BamFile,
    pub(super) bai_index_file: Option<BaiIndexFile>,
    pub(super) csi_index_file: Option<CsiIndexFile>,
}

impl SampleBamFile {
    /// Hard link the BAM file and its index files.
    pub(super) fn hard_link(self, rover: &MartianRover) -> Result<SampleBamFile> {
        let bam_file = hard_link_martianfile(self.bam_file, rover)?;
        let bai_index_file = self
            .bai_index_file
            .map(|x| hard_link_martianfile(x, rover))
            .transpose()?;
        let csi_index_file = self
            .csi_index_file
            .map(|x| hard_link_martianfile(x, rover))
            .transpose()?;
        Ok(SampleBamFile {
            sample: self.sample.clone(),
            bam_file,
            bai_index_file,
            csi_index_file,
        })
    }
}

#[derive(Serialize, Clone, MartianStruct)]
pub struct StageOutputs {
    pos_sorted_bam: Option<SampleBamFile>,
    multi_pos_sorted_bam: Option<Vec<SampleBamFile>>,
}

fn attach_read_group_tags<'a>(
    header: &mut Header,
    read_chunks: impl IntoIterator<Item = &'a RnaChunk>,
) {
    for read_group in read_chunks.into_iter().map(|x| &x.read_group).unique() {
        // sample_id, library_id, gem_group, flowcell, lane
        let parts: Vec<_> = read_group.split(':').collect();
        let mut record = HeaderRecord::new(b"RG");
        // ID: {read_group}, SM: {sample_id}, LB: {library_id}.{gem_group}, PU: {read_group}
        record.push_tag(b"ID", read_group);
        record.push_tag(b"SM", parts[0]);
        record.push_tag(b"LB", format!("{}.{}", parts[1], parts[2]));
        record.push_tag(b"PU", read_group);
        record.push_tag(b"PL", "ILLUMINA");
        header.push_record(&record);
    }
}

/// Add BAM header comments that are used by bamtofastq.
fn attach_bamtofastq_comments(header: &mut Header, read_chunks: &[RnaChunk]) {
    let Some(bamtofastq_header_comments) = read_chunks
        .iter()
        .filter_map(RnaChunk::bamtofastq_headers)
        .unique()
        .at_most_one()
        .unwrap()
    else {
        return;
    };
    for comment in bamtofastq_header_comments {
        header.push_comment(comment.as_bytes());
    }
}

fn attach_library_info_comments(
    header: &mut Header,
    read_chunks: &[RnaChunk],
    target_set_name: Option<&str>,
) {
    let library_infos = make_library_info(read_chunks, target_set_name);
    for info in library_infos {
        let comment = format!(r"library_info:{}", serde_json::to_string(&info).unwrap());
        header.push_comment(comment.as_bytes());
    }
}

fn attach_slide_serial_capture_area(
    header: &mut Header,
    slide_serial_capture_area: Option<String>,
) {
    if let Some(capture_area) = slide_serial_capture_area {
        let comment = format!(r"slide_serial_capture_area:{capture_area}");
        header.push_comment(comment.as_bytes());
    }
}

/// Make a BAM header.
pub fn make_bam_header(
    bam_header: Option<&Path>,
    read_chunks: &[RnaChunk],
    target_set_name: Option<&str>,
    write_header: bool,
    slide_serial_capture_area: Option<String>,
    software_version: &str,
) -> Result<Header> {
    let mut header = Vec::new();
    if let Some(bam_header) = bam_header {
        writeln!(&mut header, "@HD\tVN:1.4\tSO:coordinate")?;
        File::open(bam_header)?.read_to_end(&mut header)?;
    } else {
        writeln!(&mut header, "@HD\tVN:1.4\tSO:unsorted")?;
    }
    let product_name = env::get_tenx_product_name();
    let product_id = env::get_tenx_product_id();
    writeln!(
        &mut header,
        "@PG\tID:{product_id}\tPN:{product_name}\tVN:{software_version}"
    )?;

    let mut header = Header::from_template(&HeaderView::from_bytes(&header));
    // only the first of these is used in the `samtools cat` later
    if write_header {
        attach_read_group_tags(&mut header, read_chunks);
        attach_bamtofastq_comments(&mut header, read_chunks);
        attach_library_info_comments(&mut header, read_chunks, target_set_name);
        attach_slide_serial_capture_area(&mut header, slide_serial_capture_area);
    }
    Ok(header)
}

/// Return the sample a record belongs to, according to its `CB:Z` tag.
fn get_sample_for_record<'a>(
    rec: &Record,
    is_multiplexed: bool,
    barcode_to_sample: &'a BarcodeToSample<'_>,
) -> &'a SampleAssignment {
    if !is_multiplexed {
        return &SampleAssignment::NonMultiplexed;
    }
    match rec.aux(b"CB:Z") {
        Ok(Aux::String(aux_bc)) => {
            barcode_to_sample.get_sample(&Barcode::from_bytes(aux_bc.as_bytes()).expect(aux_bc))
        }
        Err(BamAuxTagNotFound) => &SampleAssignment::Unassigned,
        err => unreachable!("{err:?}"),
    }
}

/// Create a BAM file writer for each sample, including the unassigned bucket.
/// Returns the writers and the paths of their BAM files.
pub(super) fn create_sample_writers(
    sample_barcodes: &SampleBarcodes,
    header: &Header,
    threadpool: &ThreadPool,
    rover: &MartianRover,
) -> Result<(
    TxHashMap<SampleAssignment, Writer>,
    TxHashMap<SampleAssignment, BamFile>,
)> {
    sample_barcodes
        .get_samples_with_unassigned()
        .into_iter()
        .map(|sample| {
            let bam_path: BamFile = rover.make_path(sample.as_str());
            let mut writer = Writer::from_path(&bam_path, header, Format::Bam)?;
            writer.set_thread_pool(threadpool)?;
            Ok(((sample.clone(), writer), (sample.clone(), bam_path)))
        })
        .process_results(|iter| iter.unzip())
}

/// Write each record to the BAM file of its sample.
/// Returns the number of records for each sample.
/// Samples with no records are not included in the resulting count.
pub(super) fn write_records_by_sample(
    records: impl IntoIterator<Item = Result<Record>>,
    sample_barcodes: &SampleBarcodes,
    barcode_to_sample: &BarcodeToSample<'_>,
    writers: &mut TxHashMap<SampleAssignment, Writer>,
) -> Result<TxHashMap<SampleAssignment, usize>> {
    let is_multiplexed = sample_barcodes.is_multiplexed();
    Ok(records
        .into_iter()
        .map(|record| {
            let record = record?;
            let sample = get_sample_for_record(&record, is_multiplexed, barcode_to_sample);
            writers.get_mut(sample).unwrap().write(&record)?;
            anyhow::Ok(sample)
        })
        .process_results(|iter| iter.counts_with_hasher(TxHasher))?
        .into_iter()
        .map(|(sample, count)| (sample.clone(), count))
        .collect())
}

/// Sum the number of records per sample over the chunks.
fn sum_num_records_per_sample<'a>(
    chunks: impl IntoIterator<Item = &'a TxHashMap<SampleAssignment, usize>>,
) -> TxHashMap<SampleAssignment, usize> {
    chunks
        .into_iter()
        .flatten()
        .map(|(sample, &count)| (sample, count))
        .into_grouping_map_with_hasher(TxHasher)
        .reduce(|a, _sample, b| a + b)
        .into_iter()
        .map(|(sample, count)| (sample.clone(), count))
        .collect()
}

/// Concatenate each sample's per-chunk BAMs and index the result.
/// Returns one entry per sample, including the unassigned bucket when the run is multiplexed.
/// Multithreaded using the number of threads specified by `rover`.
fn concat_and_index_sample_bams(
    chunk_outs: &[&TxHashMap<SampleAssignment, BamFile>],
    num_records_per_sample: &TxHashMap<SampleAssignment, usize>,
    sample_barcodes: Option<&SampleBarcodesFile>,
    index_type: Type,
    rover: &MartianRover,
) -> Result<Vec<SampleBamFile>> {
    let samples = SampleBarcodes::read_samples_with_unassigned(sample_barcodes)?;
    let (sample_threads, index_threads) =
        determine_sample_and_index_threads(samples.len(), rover.get_threads());
    ThreadPoolBuilder::new()
        .num_threads(sample_threads)
        .build()?
        .install(|| {
            samples
                .into_par_iter()
                .map(|sample| {
                    let bam_file: BamFile = rover.make_path(sample.as_str());
                    let bams: Vec<&BamFile> = chunk_outs.iter().map(|x| &x[&sample]).collect();
                    concat_bams(&bams, &bam_file)?;
                    let (bai_index_file, csi_index_file) = match index_type {
                        Type::Bai => {
                            let num_records = *num_records_per_sample.get(&sample).unwrap_or(&0);
                            let index_file: BaiIndexFile = rover.make_path(sample.as_str());
                            index_file.build_index(&bam_file, index_threads, num_records)?;
                            (Some(index_file), None)
                        }
                        Type::Csi(_) => {
                            let index_file: CsiIndexFile = rover.make_path(sample.as_str());
                            index_file.build_index(&bam_file, index_threads)?;
                            (None, Some(index_file))
                        }
                    };
                    Ok(SampleBamFile {
                        sample,
                        bam_file,
                        bai_index_file,
                        csi_index_file,
                    })
                })
                .collect()
        })
}

#[make_mro(volatile = strict)]
impl MartianStage for WritePosBam {
    type StageInputs = StageInputs;
    type StageOutputs = StageOutputs;
    type ChunkInputs = ChunkInputs;
    type ChunkOutputs = ChunkOutputs;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        const MAIN_THREADS: usize = 2;
        const JOIN_THREADS: usize = 16;
        // The join's address space includes the Martian job monitor (about 3 GiB) and,
        // per join thread, a glibc malloc arena and a stack for BAM indexing.
        const JOIN_VMEM_GIB: isize = 8;

        let num_samples =
            SampleBarcodes::read_samples_with_unassigned(args.sample_barcodes.as_ref())?.len();
        let (sample_threads, index_threads) =
            determine_sample_and_index_threads(num_samples, JOIN_THREADS);
        let join_threads = sample_threads * index_threads;

        let reader = ShardReader::<Record, BamPosSort>::open_set(&args.alignments)?;
        // TODO: no particular reason I use this heuristic
        let nchunks = args.alignments.len().min(150);
        Ok(reader
            .make_chunks(nchunks, &shardio::Range::all())
            .into_iter()
            .enumerate()
            .map(|(chunk_id, range)| {
                let base_gib = if args.sample_barcodes.is_some() {
                    // For MULTI_WRITE_PER_SAMPLE_BAM
                    12
                } else {
                    // For WRITE_POS_BAM
                    4
                };
                let shardio_gib = estimate_memory_for_range_gib(&range, &reader);
                let mem_gib = base_gib + shardio_gib.ceil() as isize;
                println!("base_gib={base_gib},shardio_gib={shardio_gib},mem_gib={mem_gib}");
                let write_header = chunk_id == 0;
                (
                    ChunkInputs {
                        write_header,
                        range,
                    },
                    Resource::with_mem_gb(mem_gib)
                        .vmem_gb(32 + 2 * mem_gib)
                        .threads(MAIN_THREADS as isize),
                )
            })
            .collect::<StageDef<_>>()
            .join_resource(
                Resource::with_mem_gb(1)
                    .vmem_gb(JOIN_VMEM_GIB)
                    .threads(join_threads as isize),
            ))
    }

    fn main(
        &self,
        args: Self::StageInputs,
        chunk_args: Self::ChunkInputs,
        rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        let sample_barcodes = SampleBarcodes::read_from_json(args.sample_barcodes.as_ref())?;
        let barcode_to_sample = BarcodeToSample::construct(&sample_barcodes);
        let read_chunks = args.read_chunks.read()?;

        // Read in the header text & initialize the BAM file with it.
        let header = make_bam_header(
            args.bam_header.as_deref(),
            &read_chunks,
            args.target_set_name.as_deref(),
            chunk_args.write_header,
            args.slide_serial_capture_area,
            &rover.pipelines_version(),
        )?;

        let threadpool = ThreadPool::new(rover.get_threads() as u32)?;
        let (mut writers, sample_bams) =
            create_sample_writers(&sample_barcodes, &header, &threadpool, &rover)?;

        let reader = ShardReader::<Record, BamPosSort>::open_set(&args.alignments)?;
        let num_records_per_sample = write_records_by_sample(
            reader.iter_range(&chunk_args.range)?,
            &sample_barcodes,
            &barcode_to_sample,
            &mut writers,
        )?;

        Ok(ChunkOutputs {
            sample_bams,
            num_records_per_sample,
        })
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        // Use a BAI file when there are no reference sequences.
        let bam_index_type = args
            .bam_header
            .map(|bam_header| anyhow::Ok(choose_bam_index_type(&bam_header.read_header()?)))
            .transpose()?
            .unwrap_or(Type::Bai);

        let multi_bam_paths = concat_and_index_sample_bams(
            &chunk_outs
                .iter()
                .map(|x| &x.sample_bams)
                .collect::<Vec<_>>(),
            &sum_num_records_per_sample(chunk_outs.iter().map(|x| &x.num_records_per_sample)),
            args.sample_barcodes.as_ref(),
            bam_index_type,
            &rover,
        )?;

        Ok(if args.sample_barcodes.is_some() {
            // multiplexed output (has at least 1 sample BAM, and unassigned BAM)
            StageOutputs {
                pos_sorted_bam: None,
                multi_pos_sorted_bam: Some(multi_bam_paths),
            }
        } else {
            // single-sample non-multiplexed output (single BAM for all reads) StageOutputs {
            StageOutputs {
                pos_sorted_bam: Some(multi_bam_paths.into_iter().next().unwrap()),
                multi_pos_sorted_bam: None,
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::correctness::check_bam_file_correctness;
    use cr_types::SampleAssignment::{Assigned, Unassigned};
    use cr_types::{ChemistryDef, ChemistryName, FastqMode, LibraryType};
    use fastq_set::FastqSet;

    fn get_test_chunks_data() -> Vec<RnaChunk> {
        use cr_types::SampleDefBuilder;
        use universal_io::UniversalPath;
        let mut chunk0 = RnaChunk::new(
            &ChemistryDef::named(ChemistryName::FivePrimePE),
            &SampleDefBuilder::new(FastqMode::BCL_PROCESSOR, UniversalPath::default()).build(),
            None,
            LibraryType::Gex,
            FastqSet {
                r1: UniversalPath::default(),
                r2: None,
                i1: None,
                i2: None,
                r1_interleaved: false,
            },
            "",
            0,
            0,
        )
        .expect("test setup failed");
        let mut chunk1 = chunk0.clone();
        chunk0.read_group = "dev_pbmc1k_5p_micro_42172:0:1:H2NV3DMXX:1".to_string();
        chunk1.read_group = "dev_pbmc1k_5p_micro_42172:0:1:H2NV3DMXX:2".to_string();
        vec![chunk0, chunk1]
    }

    fn get_test_chunks_file(dir: &Path) -> JsonFile<Vec<RnaChunk>> {
        use martian_filetypes::FileTypeWrite;
        let file = JsonFile::<Vec<RnaChunk>>::from(dir.join("read_chunks.json"));
        file.write(&get_test_chunks_data()).unwrap();
        file
    }

    #[test]
    #[should_panic]
    fn test_fail_bam_comparison() {
        let chunks_dir = tempfile::tempdir().unwrap();
        let args = StageInputs {
            bam_header: Some(SamHeaderFile::from(
                "test/multi/write_bam_multi/test1/bam_header.sam",
            )),
            alignments: vec![AlignShardFile::from(
                "test/multi/write_bam_multi/test1/pos_sorted.asf",
            )],
            read_chunks: get_test_chunks_file(chunks_dir.path()),
            target_set_name: None,
            sample_barcodes: None,
            slide_serial_capture_area: None,
        };

        let outs = WritePosBam.test_run_tmpdir(args).unwrap();
        check_bam_file_correctness(
            &outs.pos_sorted_bam.unwrap().bam_file,
            Path::new("test/multi/write_bam_multi/test1/wrong_bam.bam"),
        )
        .unwrap();
    }

    #[test]
    fn test_single_sample() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let args = StageInputs {
            bam_header: Some(SamHeaderFile::from(
                "test/multi/write_bam_multi/test1/bam_header.sam",
            )),
            alignments: vec![AlignShardFile::from(
                "test/multi/write_bam_multi/test1/pos_sorted.asf",
            )],
            read_chunks: get_test_chunks_file(tmp_dir.path()),
            target_set_name: None,
            sample_barcodes: None,
            slide_serial_capture_area: None,
        };

        let outs = WritePosBam.test_run(&tmp_dir, args).unwrap();
        check_bam_file_correctness(
            &outs.pos_sorted_bam.unwrap().bam_file,
            Path::new("test/multi/write_bam_multi/test1/expected_bam.bam"),
        )
        .unwrap();
    }

    #[test]
    fn test_multiple_sample() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let args = StageInputs {
            bam_header: Some(SamHeaderFile::from(
                "test/multi/write_bam_multi/test1/bam_header.sam",
            )),
            alignments: vec![AlignShardFile::from(
                "test/multi/write_bam_multi/test1/pos_sorted.asf",
            )],
            read_chunks: get_test_chunks_file(tmp_dir.path()),
            target_set_name: None,
            sample_barcodes: Some("test/multi/write_bam_multi/test1/sample_barcodes.json".into()),
            slide_serial_capture_area: None,
        };

        let outs = WritePosBam.test_run(&tmp_dir, args).unwrap();
        check_bam_file_correctness(
            &outs
                .multi_pos_sorted_bam
                .as_ref()
                .unwrap()
                .iter()
                .find(|x| x.sample == Assigned("test_sample1".to_string()))
                .unwrap()
                .bam_file,
            Path::new("test/multi/write_bam_multi/test1/expected_sample1.bam"),
        )
        .unwrap();

        check_bam_file_correctness(
            &outs
                .multi_pos_sorted_bam
                .as_ref()
                .unwrap()
                .iter()
                .find(|x| x.sample == Assigned("test_sample2".to_string()))
                .unwrap()
                .bam_file,
            Path::new("test/multi/write_bam_multi/test1/expected_sample2.bam"),
        )
        .unwrap();

        check_bam_file_correctness(
            &outs
                .multi_pos_sorted_bam
                .unwrap()
                .iter()
                .find(|x| x.sample == Unassigned)
                .unwrap()
                .bam_file,
            Path::new("test/multi/write_bam_multi/test1/expected_unassigned.bam"),
        )
        .unwrap();
    }
}
