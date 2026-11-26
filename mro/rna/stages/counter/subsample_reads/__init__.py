# Copyright (c) 2019 10X Genomics, Inc. All rights reserved.
#
"""Subsample reads for sequencing saturation analysis."""

from __future__ import annotations

import gzip
import pickle
from typing import TYPE_CHECKING

import martian

import cellranger.constants as cr_constants
import cellranger.molecule_counter as cr_mc
import cellranger.subsample as cr_ss
import tenkit.safe_json as tk_safe_json
from cellranger.rna.library import GENE_EXPRESSION_LIBRARY_TYPE

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes
    from cellranger.mro_types.structs import SubsamplingDef

# The number of subsampling tasks that a chunk runs at once.
NUM_CHUNK_THREADS = 4

__MRO__ = """
stage SUBSAMPLE_READS(
    in  h5        molecule_info,
    in  csv       filtered_barcodes,
    in  bool      is_pd,
    in  string    target_mode,
    in  string    gex_subsampling,
    out json      summary,
    src py        "stages/counter/subsample_reads",
) split (
    in  int       chunk_start,
    in  int       chunk_len,
    in  map[]     subsample_info,
    out pickle.gz metrics,
) using (
    mem_gb   = 4,
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """SUBSAMPLE_READS stage inputs."""

    molecule_info: mro_filetypes.h5
    filtered_barcodes: mro_filetypes.csv
    is_pd: bool
    target_mode: str | None
    gex_subsampling: str


class StageOutputs(martian.Record):
    """SUBSAMPLE_READS stage outputs."""

    summary: mro_filetypes.json


class ChunkInputs(StageInputs):
    """SUBSAMPLE_READS chunk inputs."""

    chunk_start: int
    chunk_len: int
    subsample_info: list[SubsamplingDef]


class ChunkOutputs(StageOutputs):
    """SUBSAMPLE_READS chunk outputs."""

    metrics: mro_filetypes.pickle_gz


def split(args: StageInputs) -> dict:
    # construct a range of subsampling depths and write out metadata
    if args.target_mode not in cr_ss.SUBSAMPLE_TARGET_MODES:
        martian.exit(f"target mode must be one of {cr_ss.SUBSAMPLE_TARGET_MODES}")
    is_targeted = args.target_mode is not None
    subsamplings = cr_ss.construct_all_subsamplings(
        args.molecule_info,
        args.filtered_barcodes,
        is_targeted=is_targeted,
        include_bulk=True,
        is_pd=args.is_pd,
        gex_subsampling=args.gex_subsampling,
    )

    if len(subsamplings) == 0:
        return {"chunks": []}

    with cr_mc.MoleculeCounter.open(args.molecule_info, "r", load_feature_ref=False) as mc:
        num_filtered_barcodes = mc.get_num_filtered_barcodes()
        num_features = mc.get_num_features()
        num_subsamplings = len(subsamplings)
        mem_gib_chunk = 7 + round(100 * num_filtered_barcodes * num_subsamplings / 1024**3, 1)
        barcode_gib_join = round(112 * num_filtered_barcodes * num_subsamplings / 1024**3, 1)
        feature_gib_join = round(num_features * num_subsamplings / 1024**3, 1)
        mem_gib_join = 2 + barcode_gib_join + feature_gib_join
        print(
            f"{num_filtered_barcodes=},{num_features=},{num_subsamplings=},{mem_gib_chunk=},"
            f"{barcode_gib_join=},{feature_gib_join=},{mem_gib_join=}"
        )
        chunks = [
            {
                "chunk_start": chunk_start,
                "chunk_len": chunk_len,
                "subsample_info": subsamplings,
                "__mem_gb": mem_gib_chunk,
                "__threads": NUM_CHUNK_THREADS,
                # cr_ss.run_subsampling requires additional VMEM
                "__vmem_gb": 3 + 3 * mem_gib_chunk,
            }
            for chunk_start, chunk_len in mc.get_chunks(
                cr_constants.NUM_MOLECULE_INFO_ENTRIES_PER_CHUNK, preserve_boundaries=True
            )
        ]

    return {
        "chunks": chunks,
        "join": {"__mem_gb": mem_gib_join},
    }


def main(args: ChunkInputs, outs: ChunkOutputs) -> None:
    if args.target_mode is None:
        feature_indices = None
    else:
        with cr_mc.MoleculeCounter.open(args.molecule_info, "r") as mc:
            assert mc.feature_reference is not None
            feature_indices = mc.feature_reference.get_target_feature_indices()
            assert feature_indices is not None
            if args.target_mode == cr_constants.OFF_TARGET_SUBSAMPLE:
                # subsampling to off-target genes -- invert selection
                all_gene_indices = [
                    fd.index
                    for fd in mc.feature_reference.feature_defs
                    if fd.feature_type == GENE_EXPRESSION_LIBRARY_TYPE
                ]
                feature_indices = sorted(set(all_gene_indices) - set(feature_indices))

    data = cr_ss.run_subsampling(
        args.molecule_info,
        args.subsample_info,
        args.filtered_barcodes,
        feature_indices,
        args.chunk_start,
        args.chunk_len,
        num_threads=martian.get_threads_allocation(),
    )
    with gzip.open(
        outs.metrics,
        "wb",
        compresslevel=1,  # Data is very sparse, so fast but inefficient compression is fine
    ) as outfile:
        pickle.dump(data, outfile, protocol=pickle.HIGHEST_PROTOCOL)


def join(
    args: StageInputs,
    outs: StageOutputs,
    chunk_defs: list[ChunkInputs],
    chunk_outs: list[ChunkOutputs],
) -> None:
    # Merge tallies
    metrics = [chunk.metrics for chunk in chunk_outs]
    data = cr_ss.join_metrics(metrics)

    subsample_info = chunk_defs[0].subsample_info if len(chunk_defs) > 0 else []
    summary = cr_ss.calculate_subsampling_metrics(
        data, args.molecule_info, args.filtered_barcodes, subsample_info, args.target_mode
    )

    with open(outs.summary, "w") as f:
        tk_safe_json.dump_numpy(summary, f, indent=4, sort_keys=True)
