//! Martian stage WRITE_MINIMAP_INDEX

use crate::minimap2::{Preset, build_minimap_index};
use anyhow::{Context, Result, anyhow, ensure};
use cr_types::{AlignerParam, AlignerSettings, MinimapPreset};
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro, martian_filetype};
use martian_filetypes::{LazyFileTypeIO, LazyWrite};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
use transcriptome::{Bed12Format, Transcriptome};

martian_filetype!(MinimapIndex, "mmi");

/// Threads used to build the index.
const INDEX_THREADS: isize = 6;

/// Return the reference genome FASTA path.
fn fasta_path(reference_path: &Path) -> PathBuf {
    reference_path.join("fasta/genome.fa")
}

/// Return the (mem_gb, vmem_gb) reservation in GiB to build the index of a genome FASTA of
/// `fasta_bytes` bytes using `INDEX_THREADS` threads.
///
/// The whole index is held in memory while it is built, so both reservations grow linearly with
/// the genome. Every splice preset indexes with k=15, w=5, which needs up to 6.5 GiB resident per
/// GiB of FASTA. The address space reserved during the build is larger than what becomes
/// resident, and the gap widens with genome size, so virtual memory is scaled separately at
/// 12 GiB per GiB of FASTA rather than as a fixed margin over the resident reservation. The base
/// allowances cover fixed process overhead and converting the annotation to BED12.
fn index_mem_gib(fasta_bytes: u64) -> (isize, isize) {
    const GIB: u64 = 1 << 30;
    let mem_gb = (13 * fasta_bytes).div_ceil(2 * GIB) as isize + 3;
    let vmem_gb = (12 * fasta_bytes).div_ceil(GIB) as isize + 6;
    (mem_gb, vmem_gb)
}

/// Write minimap2 genome index.
pub struct WriteMinimapIndex;

/// The Martian stage inputs.
#[derive(Deserialize, Clone, MartianStruct)]
pub struct StageInputs {
    pub reference_path: PathBuf,
    pub aligner_settings: AlignerSettings,
}

/// The Martian stage outputs.
#[derive(Serialize, Deserialize, Clone, MartianStruct)]
pub struct StageOutputs {
    pub minimap_index: MinimapIndex,
    pub tx_bed: Bed12Format,
}

#[make_mro(volatile = strict)]
impl MartianStage for WriteMinimapIndex {
    type StageInputs = StageInputs;
    type StageOutputs = StageOutputs;
    type ChunkInputs = MartianVoid;
    type ChunkOutputs = MartianVoid;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        let fasta_path = fasta_path(&args.reference_path);
        let fasta_bytes = std::fs::metadata(&fasta_path)
            .with_context(|| format!("Failed to read FASTA metadata: {}", fasta_path.display()))?
            .len();
        ensure!(
            fasta_bytes > 0,
            "FASTA file is empty: {}",
            fasta_path.display()
        );
        let (mem_gb, vmem_gb) = index_mem_gib(fasta_bytes);
        println!("fasta_bytes={fasta_bytes},mem_gb={mem_gb},vmem_gb={vmem_gb}");
        Ok(StageDef::with_join_resource(
            Resource::with_mem_gb(mem_gb)
                .vmem_gb(vmem_gb)
                .threads(INDEX_THREADS),
        ))
    }

    fn main(
        &self,
        _args: Self::StageInputs,
        _chunk_args: Self::ChunkInputs,
        _rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        unreachable!()
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        _chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        assert!(args.aligner_settings.aligner == AlignerParam::Minimap2);
        let preset = match args
            .aligner_settings
            .minimap_preset
            .ok_or_else(|| anyhow!("minimap_preset is expected if using Minimap2 aligner"))?
        {
            MinimapPreset::Splice => Preset::Splice,
            MinimapPreset::SpliceSr => Preset::SpliceSr,
            MinimapPreset::SpliceHq => Preset::SpliceHq,
        };

        rayon::ThreadPoolBuilder::new()
            .num_threads(rover.get_threads())
            .build_global()
            .ok();
        let minimap_index: MinimapIndex = rover.make_path("genome");
        build_minimap_index(&args.reference_path, preset, minimap_index.as_ref())
            .expect("Unable to build minimap2 index");
        // Generate BED12 file
        let bed_file: Bed12Format = rover.make_path("tx_bed");
        let mut bed_writer = bed_file.lazy_writer()?;
        for tx in Transcriptome::from_reference_path(&args.reference_path)
            .unwrap()
            .convert_to_bed12()
        {
            bed_writer.write_item(&tx)?;
        }
        bed_writer.finish()?;
        Ok(StageOutputs {
            minimap_index,
            tx_bed: bed_file,
        })
    }
}
