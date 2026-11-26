# Copyright (c) 2021 10X Genomics, Inc. All rights reserved.
#
"""Functions to barcode rank plots for multi websummary."""

from __future__ import annotations

import json
from typing import TYPE_CHECKING

import cellranger.rna.library as rna_library
import tenkit.safe_json as tk_safe_json
from cellranger.multi.barcode_rank_metrics import barcode_rank_knee_metrics
from cellranger.webshim.common import (
    get_basic_barcode_rank_data,
    plot_segmented_barcode_rank,
    simplified_barcode_rank_segments,
)
from cellranger.websummary.react_components import ReactComponentEncoder
from cellranger.websummary.summary_tab import get_empty_rank_plot

if TYPE_CHECKING:
    import h5py
    import numpy as np

LIBRARY_TYPES = [
    rna_library.GENE_EXPRESSION_LIBRARY_TYPE,
    rna_library.ANTIBODY_LIBRARY_TYPE,
    rna_library.ANTIGEN_LIBRARY_TYPE,
    rna_library.CRISPR_LIBRARY_TYPE,
    rna_library.CUSTOM_LIBRARY_TYPE,
    rna_library.MULTIPLEXING_LIBRARY_TYPE,
]


def _get_barcode_rank_json_and_metrics(
    lib_type: str,
    cell_barcodes: set[bytes],
    barcode_summary: h5py.File,
    genomes: list[str],
    restrict_barcode_mask: np.ndarray | None,
) -> tuple[dict | None, dict[str, float]]:
    """Creates the barcode rank plot and the knee metrics for a library type.

    Returns:
        The plot (None if the library type is absent) and the derived metrics.
        A present library with no nonzero barcode counts has an empty chart and no metrics.
    """
    prefix = rna_library.get_library_type_metric_prefix(lib_type)
    rank_data = get_basic_barcode_rank_data(
        cell_barcodes, barcode_summary, genomes, prefix, restrict_barcode_mask=restrict_barcode_mask
    )
    if rank_data is None:
        return None, {}
    counts_per_bc, plot_segments = rank_data
    chart = get_empty_rank_plot()
    del chart["layout"]["title"]  # remove duplicate title
    segment_points = simplified_barcode_rank_segments(counts_per_bc, plot_segments)
    plot_segmented_barcode_rank(chart, counts_per_bc, plot_segments, segment_points=segment_points)
    metrics = barcode_rank_knee_metrics(lib_type, segment_points)
    return tk_safe_json.json_sanitize(chart), metrics


def _make_all_lib_type_rank_plots(
    cell_barcodes: set[bytes],
    barcode_summary: h5py.File,
    genomes: list[str],
    restrict_barcode_mask: np.ndarray | None,
) -> tuple[dict[str, dict], dict[str, float]]:
    """Returns each library type's rank plot, and the knee metrics of all library types.

    Charts for present libraries are retained, including empty charts.
    """
    library_to_barcode_rank = {}
    metrics: dict[str, float] = {}
    for lib_type in LIBRARY_TYPES:
        plot, lib_metrics = _get_barcode_rank_json_and_metrics(
            lib_type,
            cell_barcodes,
            barcode_summary,
            genomes,
            restrict_barcode_mask=restrict_barcode_mask,
        )
        if plot:
            library_to_barcode_rank[lib_type] = plot
        metrics.update(lib_metrics)
    return library_to_barcode_rank, metrics


def write_library_to_barcode_rank_json(
    cell_barcodes: set[bytes],
    barcode_summary: h5py.File,
    genomes: list[str],
    output_file: str,
    metrics_file: str,
    restrict_barcode_mask: np.ndarray | None,
) -> None:
    """Writes the barcode rank plots of every library type and their derived metrics as JSON.

    Args:
        cell_barcodes: Cell-associated barcodes.
        barcode_summary: The barcode_summary.h5.
        genomes: Genomes of the reference.
        output_file: Path of the JSON mapping each library type to its rank plot.
        metrics_file: Path of the JSON of knee slope and intercept metrics.
        restrict_barcode_mask: Boolean mask over the barcode summary rows to restrict the curve to;
            if None, all barcodes are used.
    """
    library_to_barcode_rank, metrics = _make_all_lib_type_rank_plots(
        cell_barcodes, barcode_summary, genomes, restrict_barcode_mask=restrict_barcode_mask
    )

    with open(output_file, "w") as output:
        json.dump(
            library_to_barcode_rank,
            output,
            sort_keys=True,
            cls=ReactComponentEncoder,
        )
    with open(metrics_file, "w") as output:
        json.dump(metrics, output, sort_keys=True, indent=4)
