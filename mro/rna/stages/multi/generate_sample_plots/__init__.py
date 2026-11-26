# Copyright (c) 2022 10X Genomics, Inc. All rights reserved.
#
"""For a single sample, generate the gene expression clustering/umap plots, antibody clustering/umap plots,.

and sample-level rank plots as plotly JSON, so that they can be passed forward to the
WRITE_MULTI_WEB_SUMMARY stage and inserted into the sample web summary
"""

from __future__ import annotations

import json
from typing import TYPE_CHECKING, Any

import h5py
import martian

import cellranger.rna.library as rna_library
from cellranger.analysis.singlegenome import UMAP_NAME
from cellranger.hdf5 import estimate_mem_gib_for_dataset
from cellranger.matrix import CountMatrix
from cellranger.multi.barcode_rank_plots import write_library_to_barcode_rank_json
from cellranger.webshim.data import barcode_summary_row_mask
from cellranger.websummary.analysis_tab_core import (
    projection_diffexp_plots_from_path,
    umi_on_projection_from_path,
)
from cellranger.websummary.react_components import ReactComponentEncoder
from cellranger.websummary.treemaps import MIN_ANTIBODY_UMI, make_antibody_treemap_plot

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes

__MRO__ = """
stage GENERATE_SAMPLE_PLOTS(
    in  h5   matrices_h5,
    in  h5   raw_matrices_h5,
    in  path analysis,
    in  h5   barcode_summary,
    out json sample_projection_plots,
    out json sample_library_to_barcode_rank,
    out json barcode_rank_metrics,
    out json sample_treemap_plots,
    src py   "stages/multi/generate_sample_plots",
) split (
) using (
    mem_gb   = 2,
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """GENERATE_SAMPLE_PLOTS stage inputs."""

    matrices_h5: mro_filetypes.h5
    raw_matrices_h5: mro_filetypes.h5 | None
    analysis: mro_filetypes.path | None
    barcode_summary: mro_filetypes.h5


class StageOutputs(martian.Record):
    """GENERATE_SAMPLE_PLOTS stage outputs."""

    sample_projection_plots: mro_filetypes.json | None
    sample_library_to_barcode_rank: mro_filetypes.json
    barcode_rank_metrics: mro_filetypes.json
    sample_treemap_plots: mro_filetypes.json


class ChunkInputs(StageInputs):
    """GENERATE_SAMPLE_PLOTS chunk inputs."""


class ChunkOutputs(StageOutputs):
    """GENERATE_SAMPLE_PLOTS chunk outputs."""


# Differential expression clustering plot names and library types.
DIFFEXP_CLUSTERING_PLOT_NAMES = [
    ("gex_diffexp_clustering_plots", rna_library.GENE_EXPRESSION_LIBRARY_TYPE),
    ("antibody_diffexp_clustering_plots", rna_library.ANTIBODY_LIBRARY_TYPE),
]

# pairs colored-by-UMI UMAP plot names with library types
# names should be kept in sync with SampleUmapPlots field names in write_websummary_json.rs
UMI_ON_UMAP_PLOT_NAMES = [
    ("antibody_umi_on_umap", rna_library.ANTIBODY_LIBRARY_TYPE),
    ("crispr_umi_on_umap", rna_library.CRISPR_LIBRARY_TYPE),
    ("custom_umi_on_umap", rna_library.CUSTOM_LIBRARY_TYPE),
]


def split(args: StageInputs):  # noqa: ANN201
    # The matrix counts are loaded when creating the feature treemap plots.
    _num_features, num_barcodes, nnz = CountMatrix.load_dims_from_h5(args.matrices_h5)
    library_types = CountMatrix.load_library_types_from_h5_file(args.matrices_h5)
    matrix_gib = (
        CountMatrix.get_mem_gb_from_matrix_dim(num_barcodes, nnz, scale=0.8)
        if library_types & {rna_library.ANTIBODY_LIBRARY_TYPE, rna_library.ANTIGEN_LIBRARY_TYPE}
        else 0
    )

    if args.raw_matrices_h5 is None:
        raw_barcodes_gib = 0
    else:
        with h5py.File(args.raw_matrices_h5) as f:
            raw_barcodes_gib = estimate_mem_gib_for_dataset(f["matrix/barcodes"])

    with h5py.File(args.barcode_summary) as f:
        barcode_summary_gib = estimate_mem_gib_for_dataset(f["bc_sequence"])

    # The barcode rank plots hold the raw barcodes plus up to two arrays the size of the
    # barcode summary sequences: the widened and sorted raw barcodes while building the
    # restriction mask, then the summary sequences and their restricted, sorted copy.
    barcode_rank_gib = raw_barcodes_gib + 2 * barcode_summary_gib
    mem_gib = round(4 + matrix_gib + barcode_rank_gib, 1)
    print(
        f"{num_barcodes=},{nnz=},{matrix_gib=},{raw_barcodes_gib=},{barcode_summary_gib=},{mem_gib=}"
    )
    return {"chunks": [], "join": {"__mem_gb": mem_gib}}


def write_umap_plots(args: StageInputs, outs: StageOutputs):  # noqa: ANN201
    """Write UMAP plots."""
    if args.analysis is None:
        outs.sample_projection_plots = None
        return

    # build umap/clustering, differential expression plots for gene expression
    library_types = CountMatrix.load_library_types_from_h5_file(args.matrices_h5)
    umap_plots: dict[str, Any] = {
        plot_name: (
            projection_diffexp_plots_from_path(
                args.analysis, projection=UMAP_NAME, library_type=library_type
            )
            if library_type in library_types
            else None
        )
        for plot_name, library_type in DIFFEXP_CLUSTERING_PLOT_NAMES
    }

    for plot_name, library_type in UMI_ON_UMAP_PLOT_NAMES:
        umap_plots[plot_name] = umi_on_projection_from_path(
            args.analysis, projection=UMAP_NAME, library_type=library_type
        )

    with open(outs.sample_projection_plots, "w") as out:
        json.dump(umap_plots, out, sort_keys=True, cls=ReactComponentEncoder)


def write_barcode_rank_plots(args: StageInputs, outs: StageOutputs):  # noqa: ANN201
    """Write per-sample barcode-rank plots."""
    genomes = CountMatrix.get_genomes_from_h5(args.matrices_h5)
    cell_barcodes = set(CountMatrix.load_bcs_from_h5(args.matrices_h5))
    barcode_summary = h5py.File(args.barcode_summary, "r")

    # If raw matrix for this specific sample is available, restrict to those barcodes in rank plot
    restrict_barcode_mask = None
    if args.raw_matrices_h5 is not None:
        raw_barcodes = CountMatrix.load_bcs_array_from_h5(args.raw_matrices_h5)
        if len(raw_barcodes) > 0:
            restrict_barcode_mask = barcode_summary_row_mask(barcode_summary, raw_barcodes)
        del raw_barcodes

    write_library_to_barcode_rank_json(
        cell_barcodes,
        barcode_summary,
        genomes,
        outs.sample_library_to_barcode_rank,
        outs.barcode_rank_metrics,
        restrict_barcode_mask=restrict_barcode_mask,
    )


def call_make_treemap(filtered_matrix: mro_filetypes.h5, lib_type: str):  # noqa: ANN201
    """Generates inputs for make_antibody_treemap_plot function."""
    filtered_counts_matrix = CountMatrix.load_data_for_library_type_from_h5(
        filtered_matrix, lib_type
    )
    return make_antibody_treemap_plot(
        filtered_counts_matrix,
        lib_type,
        MIN_ANTIBODY_UMI,
        is_spatial=False,
    )


def write_treemap_plots(args: StageInputs, outs: StageOutputs):  # noqa: ANN201
    """Write per-sample treemap feature UMI distribution plots."""
    # build UMAP/clustering, differential expression plots for antigen and antibody
    sample_library_types = CountMatrix.load_library_types_from_h5_file(args.matrices_h5)
    treemap_plots = {
        library_type: call_make_treemap(args.matrices_h5, library_type)
        for library_type in sample_library_types
        if library_type in [rna_library.ANTIBODY_LIBRARY_TYPE, rna_library.ANTIGEN_LIBRARY_TYPE]
    }
    with open(outs.sample_treemap_plots, "w") as out:
        json.dump(treemap_plots, out, sort_keys=True, cls=ReactComponentEncoder)


def join(  # noqa: ANN201
    args: StageInputs,
    outs: StageOutputs,
    _chunk_defs: list[ChunkInputs],
    _chunk_outs: list[ChunkOutputs],
):
    write_umap_plots(args, outs)
    write_barcode_rank_plots(args, outs)
    write_treemap_plots(args, outs)
