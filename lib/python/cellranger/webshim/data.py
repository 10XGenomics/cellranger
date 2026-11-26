# Copyright (c) 2016 10X Genomics, Inc. All rights reserved.
#
"""Manage data used by the webshim."""

from __future__ import annotations

import json
import os
from collections.abc import Sequence
from itertools import pairwise
from typing import TYPE_CHECKING, NamedTuple

import h5py
import numpy as np
import pandas as pd
from six import ensure_binary, ensure_str

import cellranger.analysis.multigenome as cr_mg_analysis
import cellranger.analysis.singlegenome as cr_sg_analysis
import cellranger.matrix as cr_matrix
import cellranger.utils as cr_utils
import cellranger.vdj.utils as vdj_utils
import cellranger.webshim.constants.gex as gex_constants
from cellranger.websummary.sample_properties import (
    AggrCountSampleProperties,
    CountSampleProperties,
    ExtendedCountSampleProperties,
    SampleProperties,
)

if TYPE_CHECKING:
    from cellranger.analysis.singlegenome import Projection

FILTERED_BCS_TRANSCRIPTOME_UNION = "filtered_bcs_transcriptome_union"


class BarcodeRankPlotSegment(NamedTuple):  # pylint: disable=missing-class-docstring
    start: int
    end: int
    cell_density: float
    legend: bool


def get_plot_segment(  # noqa: ANN201
    start_index,  # noqa: ANN001
    end_index,  # noqa: ANN001
    sorted_bc,  # noqa: ANN001
    cell_barcodes: set[bytes],
    legend=False,  # noqa: ANN001
):
    """Helper function to build a plot segment."""
    assert end_index > start_index
    num_cells = sum(1 for i in range(start_index, end_index) if sorted_bc[i] in cell_barcodes)
    density = float(num_cells) / float(end_index - start_index)
    return BarcodeRankPlotSegment(
        start=start_index, end=end_index, cell_density=density, legend=legend
    )


BARCODE_SUMMARY_MASK_CHUNK_ROWS = 1 << 20


def barcode_summary_row_mask(barcode_summary: h5py.File, barcodes: np.ndarray) -> np.ndarray:
    """Return a boolean mask over the barcode summary rows whose barcode is in `barcodes`.

    The barcode summary sequences are streamed in chunks. Besides `barcodes` and
    the mask, this holds `barcodes` widened to the summary's dtype, plus a sorted
    copy of it if `barcodes` is not already sorted, and one chunk of the summary.

    Args:
        barcode_summary: The barcode_summary.h5.
        barcodes: Barcodes as a fixed-width bytes array, in any order.

    Returns:
        A boolean array with one element per row of `bc_sequence`.
    """
    bc_sequence = barcode_summary["bc_sequence"]
    mask = np.zeros(len(bc_sequence), dtype=bool)
    if len(barcodes) == 0:
        return mask
    # Widen rather than narrow, so that no barcode is truncated into a false match.
    haystack = barcodes.astype(np.promote_types(barcodes.dtype, bc_sequence.dtype), copy=False)
    if not np.all(haystack[1:] >= haystack[:-1]):
        haystack = np.sort(haystack)
    for start in range(0, len(bc_sequence), BARCODE_SUMMARY_MASK_CHUNK_ROWS):
        chunk = bc_sequence[start : start + BARCODE_SUMMARY_MASK_CHUNK_ROWS]
        index = np.searchsorted(haystack, chunk)
        np.minimum(index, len(haystack) - 1, out=index)
        mask[start : start + len(chunk)] = haystack[index] == chunk
    return mask


def generate_counter_barcode_rank_plot_data(  # noqa: ANN201
    cell_barcodes: set[bytes],
    barcode_summary,  # noqa: ANN001
    key,  # noqa: ANN001
    restrict_barcode_mask: np.ndarray | None,
):
    """A helper function to generate the data required to generate the barcode rank.

    plot for RNA counter. The barcode rank plot consists of
    multiple plot segments

    If the barcodes are ordered by UMI counts
        - All the barcodes until the first non cell barcodes go into
        the `Cell` segment.
        - All the barcodes beyond the last cell barcode goes into the
        `Background` segment.
        - The remaining barcodes are further divided into multiple plot
        segments
    Input:
        - cell_barcodes: A set of bytes with the cell barcodes
        - barcode_summary: The barcode summary from the h5.
        - key: Specifies the entry to look up in barcode summary
            for getting the UMI counts
        - restrict_barcode_mask: Optional boolean mask over the barcode summary rows
            to restrict to (see `barcode_summary_row_mask`); if None, include
            all barcodes.
    Output:
        - sorted_counts: UMI counts sorted in descending order
        - plot_segments: List of BarcodeRankPlotSegment
    """
    counts_per_bc = barcode_summary[key][:]
    barcode_sequences = barcode_summary["bc_sequence"][:]
    if restrict_barcode_mask is not None:
        counts_per_bc = counts_per_bc[restrict_barcode_mask]
        barcode_sequences = barcode_sequences[restrict_barcode_mask]

    srt_order = compute_sort_order(counts_per_bc, barcode_sequences, cell_barcodes)

    barcode_sequences = barcode_sequences[srt_order]
    counts_per_bc = counts_per_bc[srt_order]
    del srt_order

    # remove barcodes with 0 UMIs
    nonzero_filter = counts_per_bc > 0
    barcode_sequences = barcode_sequences[nonzero_filter]
    counts_per_bc = counts_per_bc[nonzero_filter]

    plot_segments = _compute_plot_segments(barcode_sequences, counts_per_bc, cell_barcodes)

    return counts_per_bc, plot_segments


class SampleData:  # pylint: disable=too-many-instance-attributes
    """Loads and holds per-sample analysis results and metrics used by the webshim."""

    def __init__(  # noqa: ANN204
        self,
        sample_properties,  # noqa: ANN001
        sample_data_paths,  # noqa: ANN001
        plot_preprocess_func,  # noqa: ANN001
        projections: Sequence[Projection],
    ):
        if sample_properties:  # Can be None
            assert isinstance(sample_properties, SampleProperties)
        self.summary = load_metrics_summary(sample_data_paths.summary_path)
        # Not guaranteed to exist for all pipelines
        self.num_cells = self.summary.get("filtered_bcs_transcriptome_union")

        self.analyses, self.original_cluster_sizes = load_analyses(
            sample_data_paths.analysis_path, plot_preprocess_func, sample_properties, projections
        )

        self.barcode_summary = load_barcode_summary(sample_data_paths.barcode_summary_path)

        self.has_target_set = (
            hasattr(sample_properties, "target_set") and sample_properties.target_set is not None
        )

        self.targeting_method = self.summary.get("targeting_method")

        self.is_visium_hd = (
            sample_properties.is_visium_hd
            if isinstance(sample_properties, ExtendedCountSampleProperties)
            else False
        )

        self.filter_probes = (
            sample_properties.filter_probes
            if isinstance(sample_properties, ExtendedCountSampleProperties)
            else None
        )

        self.vdj_clonotype_summary = (
            pd.read_csv(ensure_str(sample_data_paths.vdj_clonotype_summary_path))
            if sample_data_paths.vdj_clonotype_summary_path
            else None
        )

        self.vdj_all_contig_annotations = (
            pd.read_csv(
                ensure_str(sample_data_paths.vdj_all_contig_annotations_csv_path),
                converters={"barcode": ensure_binary},
            )[["barcode", "umis"]]
            .groupby("barcode", as_index=False)
            .sum()
            if sample_data_paths.vdj_all_contig_annotations_csv_path
            and os.path.getsize(sample_data_paths.vdj_all_contig_annotations_csv_path) != 0
            else None
        )

        self.cell_barcodes = (
            cr_utils.get_cell_associated_barcode_set(sample_data_paths.filtered_barcodes_path)
            if sample_data_paths.filtered_barcodes_path
            else None
        )

        if self.cell_barcodes is None and getattr(
            sample_data_paths, "filtered_matrix_h5_path", None
        ):
            self.cell_barcodes = set(
                cr_matrix.CountMatrix.load_bcs_from_h5(sample_data_paths.filtered_matrix_h5_path)
            )

        if sample_data_paths.vdj_cell_barcodes_path:
            assert self.cell_barcodes is None
            self.cell_barcodes = {
                ensure_binary(bc)
                for bc in vdj_utils.load_cell_barcodes_json(
                    sample_data_paths.vdj_cell_barcodes_path
                )
            }

        self.feature_metrics = load_feature_counts(sample_data_paths.feature_metrics_path)
        self.antibody_histograms = load_antibody_data(sample_data_paths.antibody_histograms_path)
        self.antibody_treemap = load_treemap_data(sample_data_paths.antibody_treemap_path)
        self.antigen_histograms = load_antibody_data(sample_data_paths.antigen_histograms_path)
        self.raw_normalized_heatmap = load_antibody_data(
            sample_data_paths.raw_normalized_heatmap_path
        )
        self.isotype_scatter = load_antibody_data(sample_data_paths.isotype_scatter_path)
        self.gex_fbc_correlation_heatmap = load_antibody_data(
            sample_data_paths.gex_fbc_correlation_heatmap_path
        )
        self.segmentation_metrics = (
            sample_properties.segmentation_properties
            if isinstance(sample_properties, ExtendedCountSampleProperties)
            else None
        )
        self.cytassist_run_metrics = (
            sample_properties.cytassist_run_properties
            if isinstance(sample_properties, ExtendedCountSampleProperties)
            else None
        )

    def get_analysis(self, analysis_type):  # noqa: ANN001, ANN201
        """Return the loaded analysis object of the given type, or None if not present."""
        if self.analyses is None:
            return None
        r = [a for a in self.analyses if isinstance(a, analysis_type)]
        assert len(r) == 0 or len(r) == 1
        if len(r) == 0:
            return None
        else:
            return r[0]

    def counter_barcode_rank_plot_data(self, key):  # noqa: ANN001, ANN201
        """Generate the data required to generate the barcode rank.

        plot for RNA counter. The barcode rank plot consists of
        multiple plot segments

        If the barcodes are ordered by UMI counts
            - All the barcodes until the first non cell barcodes go into
              the `Cell` segment.
            - All the barcodes beyond the last cell barcode goes into the
              `Background` segment.
            - The remaining barcodes are further divided into multiple plot
              segments
        Input:
            - key: Specifies the entry to look up in barcode summary
                   for getting the UMI counts
        Output:
            - sorted_counts: UMI counts sorted in descending order
            - plot_segments: List of BarcodeRankPlotSegment
        """
        assert self.cell_barcodes is not None
        return generate_counter_barcode_rank_plot_data(
            self.cell_barcodes,
            self.barcode_summary,
            key,
            restrict_barcode_mask=None,
        )

    def vdj_barcode_rank_plot_data(self):  # noqa: ANN201
        """Generate the data required to generate the barcode rank plot for VDJ."""
        assert self.cell_barcodes is not None
        counts_per_bc = self.vdj_all_contig_annotations["umis"].to_numpy()
        srt_order = compute_sort_order(
            counts_per_bc, self.vdj_all_contig_annotations["barcode"], self.cell_barcodes
        )
        sorted_bc = self.vdj_all_contig_annotations["barcode"].to_numpy()[srt_order]
        sorted_counts = counts_per_bc[srt_order]
        del srt_order

        # remove barcodes with 0 UMIs
        nonzero_filter = sorted_counts > 0
        sorted_bc = sorted_bc[nonzero_filter]
        sorted_counts = sorted_counts[nonzero_filter]

        plot_segments = _compute_plot_segments(sorted_bc, sorted_counts, self.cell_barcodes)
        return sorted_counts, plot_segments

    def is_targeted(self):  # noqa: ANN201
        return self.has_target_set

    def is_antibody_only(self):  # noqa: ANN201
        """Returns true if data is antibody only, currently determined by the presence of a metric.

        Returns:
            bool: Whether or not the data is antibody-only.
        """
        return self.summary is not None and FILTERED_BCS_TRANSCRIPTOME_UNION not in self.summary


def compute_sort_order(  # noqa: ANN201
    counts_per_bc,  # noqa: ANN001
    bc_sequences,  # noqa: ANN001
    cell_barcodes: set[bytes],
):
    """Return indices sorting barcodes by count descending, with cell barcodes ranked above ties."""
    assert len(counts_per_bc) == len(bc_sequences)
    is_cell = np.full(len(counts_per_bc), False)
    for i, bc in enumerate(bc_sequences):
        is_cell[i] = bc in cell_barcodes
    srt_order = np.lexsort((is_cell, counts_per_bc))
    # want largest counts first, so reverse the sort order
    return srt_order[::-1]


def _compute_plot_segments(  # noqa: ANN202
    sorted_bc,  # noqa: ANN001
    sorted_counts,  # noqa: ANN001
    cell_barcodes: set[bytes],
):
    """Break up the barcode space into segments.

    The first segment is a chunk of the top contiguous barcodes that are all called as cells.
    The last segment is a chunk of all of the contiguous barcodes that are in the background.
    The remaining middle segments are the ranked barcode region that contains a mix
    of barcodes, some of which were called as cells, but some of which were not.

    The primary purpose of these segments is to compute a cell density for the
    segment which is represented by the color of the trace.
    """
    # find the first barcode which is not a cell
    first_non_cell = len(sorted_bc)
    for i, bc in enumerate(sorted_bc):
        if bc not in cell_barcodes:
            first_non_cell = i
            break

    # find the last barcode which is a cell
    last_cell = 0
    for i in reversed(range(len(sorted_bc))):
        if sorted_bc[i] in cell_barcodes:
            last_cell = i
            break

    plot_segments: list[BarcodeRankPlotSegment] = []
    plot_segments.append(
        BarcodeRankPlotSegment(start=0, end=first_non_cell, cell_density=1.0, legend=True)
    )

    # Subdivide the mixed section
    mixed_segments = _segment_log_plot_by_length(sorted_counts, first_non_cell, last_cell + 1)
    if mixed_segments:
        # We should always have returned at least a start and an end coordinate.
        assert len(mixed_segments) > 1
    for start, end in pairwise(mixed_segments):
        plot_segments.append(get_plot_segment(start, end, sorted_bc, cell_barcodes, legend=False))

    plot_segments.append(
        BarcodeRankPlotSegment(
            start=last_cell + 1, end=len(sorted_bc), cell_density=0.0, legend=True
        )
    )

    return plot_segments


def _segment_log_plot_by_length(  # noqa: ANN202
    y_data,  # noqa: ANN001
    x_start,  # noqa: ANN001
    x_end,  # noqa: ANN001
    min_x_span: int = 20,
    segment_normalized_max_len: float = 0.02,
):
    """Given the extent of the mixed region [x_start, x_end), compute.

    the x-indices that would divide the plot into segments of a
    prescribed length (in pixel coordinates) with at least min_x_span
    barcodes in each segment.
    """
    if x_end <= x_start or len(y_data) == 0:
        return []

    log_max_x = np.log(len(y_data))
    log_max_y = np.log(max(y_data))

    this_segment_len = 0.0
    segment_idx = [x_start]

    for i in range(x_start, x_end):
        if i == 0:
            continue
        last_i = max(x_start, i - 1)
        dx = (np.log(i) - np.log(last_i)) / log_max_x
        dy = (np.log(y_data[i]) - np.log(y_data[last_i])) / log_max_y
        this_segment_len += np.linalg.norm([dx, dy])
        if this_segment_len >= segment_normalized_max_len and i > (segment_idx[-1] + min_x_span):
            segment_idx.append(i + 1)
            this_segment_len = 0.0

    if segment_idx[-1] != x_end:
        segment_idx.append(x_end)

    return segment_idx


def load_metrics_summary(summary_path):  # noqa: ANN001, ANN201
    """Load the metrics summary JSON file, or return None if no path is given."""
    if summary_path is None:
        return None
    with open(summary_path) as f:
        return json.load(f)


def load_feature_counts(feature_metrics_path):  # noqa: ANN001, ANN201
    if feature_metrics_path is None:
        return None
    return SummaryFeatureCounts.from_file(feature_metrics_path)


def load_antibody_data(antibody_histograms_path):  # noqa: ANN001, ANN201
    """Load an antibody histograms JSON file, or return None if no path is given."""
    if antibody_histograms_path is None:
        return None
    with open(antibody_histograms_path) as f:
        return json.load(f)


def load_treemap_data(antibody_treemap_path):  # noqa: ANN001, ANN201
    """Load an antibody treemap JSON file, or return None if no path is given."""
    if antibody_treemap_path is None:
        return None
    with open(antibody_treemap_path) as f:
        return json.load(f)


def load_analyses(  # noqa: ANN201
    base_dir,  # noqa: ANN001
    plot_preprocess_func,  # noqa: ANN001
    sample_properties,  # noqa: ANN001
    projections: Sequence[Projection],
):
    """Returns (analysis_object, original_cluster_sizes)."""
    if base_dir is None:
        return None, None

    if isinstance(sample_properties, CountSampleProperties):
        if len(sample_properties.genomes) == 1:
            analyses = [
                cr_sg_analysis.SingleGenomeAnalysis.load_default_format(
                    base_dir, method="pca", projections=projections
                )
            ]
        else:
            analyses = [
                cr_sg_analysis.SingleGenomeAnalysis.load_default_format(
                    base_dir, method="pca", projections=projections
                ),
                cr_mg_analysis.MultiGenomeAnalysis.load_default_format(base_dir),
            ]

    if analyses[0] is None:
        return None, None

    # Subsample barcodes for plotting purposes
    original_cluster_sizes = None
    analysis = analyses[0]
    if analysis is not None and isinstance(analysis, cr_sg_analysis.SingleGenomeAnalysis):
        original_cluster_sizes = analysis.get_cluster_sizes()
        is_single_cell = (
            isinstance(sample_properties, CountSampleProperties)
            and not sample_properties.is_spatial
        )
        if analysis.matrix.bcs_dim > gex_constants.MAX_WEBSHIM_BCS_DIM and (
            is_single_cell or isinstance(sample_properties, AggrCountSampleProperties)
        ):
            # Downsample the barcodes to 10k if the sample is count single-cell or aggr even if spatial.
            # Don't want to do this in spatial because if affects the spatial plots in XL slides.
            analysis.subsample_bcs(gex_constants.MAX_WEBSHIM_BCS_DIM)

    return plot_preprocess_func(analyses), original_cluster_sizes


def load_barcode_summary(h5_path):  # noqa: ANN001, ANN201
    if h5_path is None:
        return None
    return h5py.File(h5_path, "r")


class SummaryFeatureCounts:
    """Stores and queries a dataframe that summarizes relevant features per gene."""

    def __init__(self, df: pd.DataFrame, filepath=None):  # noqa: ANN001, ANN204
        """Stores and queries a dataframe that summarizes relevant features per gene.

        There should be one row per gene and any number of columns.

        Args:
            df (pandas dataframe): Dataframe with n_genes rows and columns with features per genes.
        """
        self.df = df
        # for easy querying
        self.feature_dict = df.set_index("feature_id").to_dict(orient="index")
        self.filepath = filepath

    @classmethod
    def from_file(cls, path) -> SummaryFeatureCounts:  # noqa: ANN001
        """Loads the features from a csv file."""
        path = ensure_str(path)
        assert os.path.isfile(path)
        return cls(pd.read_csv(ensure_str(path)), path)

    def to_csv(self, path):  # noqa: ANN001, ANN201
        path = ensure_str(path)
        self.df.to_csv(path, index=False)

    def get_df(self) -> pd.DataFrame:
        return self.df

    def get_value_for_feature(self, feature_id, key):  # noqa: ANN001, ANN201
        """Get the given key for the given feature."""
        if feature_id not in self.feature_dict:
            return None
        if key not in self.feature_dict[feature_id]:
            return None
        return self.feature_dict[feature_id][key]
