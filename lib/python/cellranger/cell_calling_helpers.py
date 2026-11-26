# Copyright (c) 2021 10X Genomics, Inc. All rights reserved.
"""Helper functions for calling cells from a barcode count matrix."""

from __future__ import annotations

import enum
import itertools
from collections import Counter
from collections.abc import Collection, Container, Iterable, Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, NamedTuple

import martian
import numpy as np
import pandas as pd
import scipy.stats as sp_stats
from scipy import interpolate

import cellranger.sparse as cr_sparse
import cellranger.utils as cr_utils
from cellranger.cell_barcodes import CellBarcodes, InvalidCellBarcode
from cellranger.cell_calling import (
    MAX_MITO_PCT,
    MIN_GLOBAL_UMIS,
    MIN_UMIS,
    NUM_SIMS,
    TARGETED_CC_MIN_UMIS_ADDITIONAL_CELLS,
    TARGETED_CC_MIN_UMIS_FROM_TARGET_GENES,
    find_nonambient_barcodes,
    get_empty_drops_range,
    phase_timer,
)
from cellranger.constants import DEFAULT_RECOVERED_CELLS_PER_GEM_GROUP
from cellranger.feature.antibody.analysis import (
    FRACTION_TOTAL_READS,
    detect_aggregate_barcodes,
    detect_highly_corrected_bcs,
    detect_outlier_umis_bcs,
    filter_correction_table,
    subselect_augmented_table,
)
from cellranger.metrics import BarcodeFilterResults
from cellranger.pandas_utils import sanitize_dataframe
from cellranger.rna.library import (
    ANTIBODY_LIBRARY_TYPE,
    ANTIGEN_LIBRARY_TYPE,
    GENE_EXPRESSION_LIBRARY_TYPE,
    get_library_type_metric_prefix,
)
from cellranger.rna.report_matrix import load_per_barcode_metrics
from tenkit.stats import robust_divide

if TYPE_CHECKING:
    import cellranger.mro_types.structs as mro_structs
    from cellranger.matrix import CountMatrix, CountMatrixView

## Cell calling constants
ORDMAG_NUM_BOOTSTRAP_SAMPLES = 100
ORDMAG_RECOVERED_CELLS_QUANTILE = 0.99
NP_SORT_KIND = "stable"
N_CANDIDATE_BARCODES_GRADIENT = 20000
MIN_RECOVERED_CELLS_PER_GEM_GROUP = 50
MAX_RECOVERED_CELLS_PER_GEM_GROUP = 1 << 18


## High occupancy GEM filtering constants (multiplex FRP only)
RECOVERY_FACTOR = 1 / 1.65  # suggested by assaydev
TOTAL_INSTRUMENT_PARTITIONS = 115000  # assumes typical standard kit run
CUMULATIVE_CELLS_CUT_OFF = (
    0.999  # Pick a HOGs filter threshold such that on simulated data, this many cells are kept
)


# Ensembl IDs of the human and mouse mitochondrial genes.
_MT_ENSEMBL_IDS = frozenset(
    [
        # human
        "ENSG00000198888",
        "ENSG00000198763",
        "ENSG00000198804",
        "ENSG00000198712",
        "ENSG00000228253",
        "ENSG00000198899",
        "ENSG00000198938",
        "ENSG00000198840",
        "ENSG00000212907",
        "ENSG00000198886",
        "ENSG00000198786",
        "ENSG00000198695",
        "ENSG00000198727",
        # mouse
        "ENSMUSG00000064341",
        "ENSMUSG00000064345",
        "ENSMUSG00000064351",
        "ENSMUSG00000064354",
        "ENSMUSG00000064356",
        "ENSMUSG00000064357",
        "ENSMUSG00000064358",
        "ENSMUSG00000064360",
        "ENSMUSG00000065947",
        "ENSMUSG00000064363",
        "ENSMUSG00000064367",
        "ENSMUSG00000064368",
        "ENSMUSG00000064370",
    ]
)


def is_mito_feature_id(feature_id: bytes) -> bool:
    """Return whether a feature ID names a mitochondrial gene.

    The ID is split on the last underscore to accommodate barnyard references, whose
    feature IDs carry a genome prefix.
    """
    return feature_id.decode("UTF-8").split("_")[-1] in _MT_ENSEMBL_IDS


@dataclass
class HighOccupancyGemSummary:
    """Summary metrics for high-occupancy GEM filtering (multiplex FRP only)."""

    rtl_multiplexing_cells_per_gem_histogram: dict[str, int] | None = None
    rtl_multiplexing_estimated_lambda: float | None = 0.0
    rtl_multiplexing_total_probe_barcodes: int | None = 0
    rtl_multiplexing_high_occupancy_probe_barcode_count_threshold: int | None = 0
    rtl_multiplexing_fraction_cell_gems_high_occupancy: float | None = 0.0
    rtl_multiplexing_total_cells_in_high_occupancy_gems: int | None = 0
    rtl_multiplexing_fraction_cells_in_high_occupancy_gems: float | None = 0.0
    rtl_multiplexing_fraction_cell_reads_high_occupancy_gems: float | None = 0.0
    rtl_multiplexing_fraction_reads_high_occupancy_gems: float | None = 0.0
    rtl_multiplexing_fraction_cell_reads_in_cell_gems: float | None = 0.0


class FilterMethod(enum.Enum):
    """Method used to determine which barcodes are called as cells."""

    # Caller-provided list of barcodes
    MANUAL = 0
    # Take the top N barcodes by count
    TOP_N_BARCODES = 1
    # Take barcodes within an order of magnitude of the max by count
    ORDMAG = 2
    # The above (ORDMAG), then find barcodes that differ from the ambient profile
    ORDMAG_NONAMBIENT = 3
    # The above (ORDMAG), then find barcodes above the steepest gradient in the log-log rank plot
    GRADIENT = 4
    # Apply (GRADIENT) to total counts, then keep barcodes with target gene counts above minimum
    TARGETED = 5


def get_filter_method_name(fm: FilterMethod) -> str:
    """Return the string name for a `FilterMethod` value."""
    if fm == FilterMethod.MANUAL:
        return "manual"
    elif fm == FilterMethod.TOP_N_BARCODES:
        return "topn"
    elif fm == FilterMethod.ORDMAG:
        return "ordmag"
    elif fm == FilterMethod.ORDMAG_NONAMBIENT:
        return "ordmag_nonambient"
    elif fm == FilterMethod.GRADIENT:
        return "gradient"
    elif fm == FilterMethod.TARGETED:
        return "targeted"
    else:
        raise ValueError(f"Unsupported filter method value {fm}")  # noqa: TRY003


def get_filter_method_from_string(name: str) -> FilterMethod:
    """Return the `FilterMethod` value for its string name."""
    if name == "manual":
        return FilterMethod.MANUAL
    elif name == "topn":
        return FilterMethod.TOP_N_BARCODES
    elif name == "ordmag":
        return FilterMethod.ORDMAG
    elif name == "ordmag_nonambient":
        return FilterMethod.ORDMAG_NONAMBIENT
    elif name == "gradient":
        return FilterMethod.GRADIENT
    elif name == "targeted":
        return FilterMethod.TARGETED
    else:
        raise ValueError(f"Unknown filter method value {name}")  # noqa: TRY003


###############################################################################
def detect_antibody_antigen_aggreagtes(  # noqa: ANN201
    correction_data: pd.DataFrame,
    matrix: CountMatrix,
    lib_type: str,
    metrics: dict[str, int | float],
    *,
    num_probe_barcodes: int | None,
):
    """Detect and report antibody or antigen aggregate barcodes to remove."""
    augmented_table = filter_correction_table(correction_data, lib_type)
    if lib_type == ANTIBODY_LIBRARY_TYPE:
        # First, detect highly corrected barcodes
        highly_corrected_bcs = detect_highly_corrected_bcs(augmented_table)
        # Next, detect barcodes with high antibody UMI counts
        aggregate_bcs = detect_aggregate_barcodes(matrix, num_probe_barcodes=num_probe_barcodes)
        # Combine both sets and report a df of aggregate barcodes
        bcs_to_remove = list(set.union(highly_corrected_bcs, aggregate_bcs))
        assert len(bcs_to_remove) == len(set(bcs_to_remove))
    else:
        bcs_to_remove = detect_outlier_umis_bcs(matrix)
    removed_bcs_df = subselect_augmented_table(bcs_to_remove, augmented_table)

    ### report how many aggregates were found, and the fraction of reads those accounted for
    report_prefix = get_library_type_metric_prefix(lib_type)
    metrics[report_prefix + "number_aggregate_GEMs"] = len(bcs_to_remove)
    frac_reads_removed = removed_bcs_df[FRACTION_TOTAL_READS].sum()
    metrics[report_prefix + "reads_lost_to_aggregate_GEMs"] = frac_reads_removed
    return bcs_to_remove, removed_bcs_df


def remove_antibody_antigen_aggregates(
    correction_data: pd.DataFrame,
    matrix: CountMatrix,
    lib_types: Collection[str],
    disable_aggreagtion: bool,
    *,
    num_probe_barcodes: int | None,
) -> tuple[CountMatrix, dict[Any, Any], pd.DataFrame]:
    """Given a CountMatrix and and csv file containing information about umi corrected reads, detect.

    antibody protein aggreagtes:
        1) all barcodes with unusually high fraction of corrected reads, and
        2) all barcodes with unusually high antibody UMI counts
    antigen protein aggregates:
        1) all barcodes with unusually high antigen UMI counts
    remove both from the CoutMatrix
    """
    metrics_to_report: dict[str, int | float] = {}
    bcs_to_remove = set()
    removed_bcs_df = pd.DataFrame()

    if ANTIBODY_LIBRARY_TYPE in lib_types:
        ab_to_remove, removed_ab_df = detect_antibody_antigen_aggreagtes(
            correction_data,
            matrix,
            ANTIBODY_LIBRARY_TYPE,
            metrics_to_report,
            num_probe_barcodes=num_probe_barcodes,
        )
        bcs_to_remove = set.union(bcs_to_remove, ab_to_remove)
        removed_bcs_df = pd.concat([removed_bcs_df, removed_ab_df])
    if ANTIGEN_LIBRARY_TYPE in lib_types:
        ag_to_remove, removed_ag_df = detect_antibody_antigen_aggreagtes(
            correction_data,
            matrix,
            ANTIGEN_LIBRARY_TYPE,
            metrics_to_report,
            num_probe_barcodes=num_probe_barcodes,
        )
        bcs_to_remove = set.union(bcs_to_remove, ag_to_remove)
        removed_bcs_df = pd.concat([removed_bcs_df, removed_ag_df])
    removed_bcs_df.drop_duplicates(inplace=True)

    bcs_to_remove = {matrix.bc_to_int(bc) for bc in bcs_to_remove}
    # make sure filtered_bcs is in deterministic order or any later bootstrap sampling will not be deterministic
    filtered_bcs = [i for i in range(matrix.bcs_dim) if i not in bcs_to_remove]
    cleaned_matrix = matrix.select_barcodes(filtered_bcs)

    # Sort and sanitize
    removed_bcs_df.sort_index(inplace=True)
    sanitize_dataframe(removed_bcs_df, inplace=True)

    if disable_aggreagtion:
        # Run all the code above and generate metrics,
        # but do not actually remove detected aggregate barcodes
        return matrix, metrics_to_report, removed_bcs_df
    return cleaned_matrix, metrics_to_report, removed_bcs_df


def _find_cells_per_gem_cutoff(
    simulated_barcode_counts: Collection[int],
    cumulative_cells_cut_off: float,
) -> int:
    """Find the cutoff for high occupancy GEMs based on simulated barcode counts.

    The cutoff should keep cumulative_cells_cut_off fraction of cells in the simulated data.
    """
    gem_cell_count_to_gem_freq = Counter(simulated_barcode_counts)
    gem_cell_count_to_gem_freq = [
        cell_count * gem_cell_count_to_gem_freq[cell_count]
        for cell_count in range(max(gem_cell_count_to_gem_freq.keys()) + 1)
    ]
    cum_freq = np.cumsum(gem_cell_count_to_gem_freq) / sum(gem_cell_count_to_gem_freq)

    for i, freq in enumerate(cum_freq):
        if freq >= cumulative_cells_cut_off:
            return i
    raise ValueError(  # noqa: TRY003
        f"Could not find a cutoff for {cumulative_cells_cut_off=} in simulated data: {cum_freq=}"
    )


def _get_high_occupancy_gem_threshold(
    mean_cells_per_gem: float,
    probe_barcodes_observed: list[str],
    total_simulated_gems: int = 1000000,
) -> int:
    """Determine threshold for classifying GEMs as having more probe barcodes than expected.

    Args:
        mean_cells_per_gem (float): observed average cells per GEM, including empty GEMs (i.e. estimated lambda)
        probe_barcodes_observed (Iterable[str]): full list of probe barocodes from each filtered cell barcode (one entry per filtered barcode).
            Used to get the total number of probe barcodes and account for the frequency of each probe barcode within filtered barcodes.
        total_simulated_gems (int): total number of simulated GEMs to generate at specified lambda
            note that can be arbitrary value, does not have to match GEMs/run.

    Returns:
        int: the number of probe barcodes per GEM over which a GEMs will be considered high occupancy
    """
    if mean_cells_per_gem == 0:
        return 0

    np.random.seed(0)
    random_gems = np.random.negative_binomial(
        n=mean_cells_per_gem,  # With p=0.5, this will generate a distribution of GEMs with mean equal to mean_cells_per_gem
        p=0.5,  # Setting p=0.5 will generate a distribution of GEMs with variance equal to 2 * mean_cells_per_gem
        size=total_simulated_gems,
    )
    random_gems = list(random_gems[random_gems > 0])
    max_cells_in_gem = np.max(random_gems)

    barcode_probabilities = np.array(list(Counter(probe_barcodes_observed).values())) / len(
        probe_barcodes_observed
    )
    barcodes = list(range(len(barcode_probabilities)))

    # Much faster to sim random max number of cells for all and then subset
    simulated_barcodes = np.random.choice(
        barcodes, size=(len(random_gems), max_cells_in_gem), p=barcode_probabilities
    )
    simulated_barcode_counts = [
        len(set(simulated_barcodes[i, :barcode_count]))
        for i, barcode_count in enumerate(random_gems)
    ]

    return _find_cells_per_gem_cutoff(simulated_barcode_counts, CUMULATIVE_CELLS_CUT_OFF)


def remove_bcs_from_high_occupancy_gems(  # pylint: disable=too-many-locals
    filtered_bcs: Collection[bytes],
    genome_filtered_bcs: dict[str, list[bytes]],
    per_barcode_metrics: str,
    probe_bc_offset: int,
    total_instrument_partitions: int = TOTAL_INSTRUMENT_PARTITIONS,
    recovery_factor: float = RECOVERY_FACTOR,
) -> tuple[list[bytes], dict[str, list[bytes]], HighOccupancyGemSummary]:
    """Remove barcodes in GEMs that have more probe barcodes observed than would expect given loading.

    Args:
        filtered_bcs (Collection[bytes]): cell calls prior to filtering
        genome_filtered_bcs (Dict[str, Iterable[bytes]]): genome_filtered_barcodes prior to filtering
        per_barcode_metrics (str): path to per_barcode_metrics file
        probe_bc_offset (int): starting position of probe barcode in cell barcode
        total_instrument_partitions (int, optional): Approximate number of partitions genrated by instrument. Defaults to total_instrument_partitions.
        recovery_factor (float, optional): Approximate recovery factor of generated partitions. Defaults to RECOVERY_FACTOR.

    Returns:
        Tuple[Iterable[str], Dict[str, Iterable[str]], HighOccupancyGemSummary]: tuple with
            input filtered_bcs with high occupancy GEMs removed),
            input genome_filtered_bcs with high occupancy GEMs removed),
            HighOccupancyGemSummary with filtering summary metrics
    """
    probe_bcs = [bc[probe_bc_offset:] for bc in filtered_bcs]
    total_probe_barcodes = len(set(probe_bcs))

    # Histogram of total filtered barcodes per GEM
    gem_bcs = [bc[:probe_bc_offset] for bc in filtered_bcs]
    gems_with_filtered_barcodes = len(set(gem_bcs))
    barcodes_per_gem = Counter(gem_bcs)
    gem_bc_count_distribution = Counter(barcodes_per_gem.values())

    # Assumed total number of GEMs
    total_gems = max(
        int(total_instrument_partitions * recovery_factor),
        gems_with_filtered_barcodes,
    )
    gem_bc_count_distribution[0] = total_gems - gems_with_filtered_barcodes

    # Estimate lambda to be the average number of cells per GEM, including those with no cells
    estimated_lambda = len(filtered_bcs) / total_gems

    # Compute high occupancy GEM threshold
    high_occupancy_gem_threshold = _get_high_occupancy_gem_threshold(estimated_lambda, probe_bcs)

    # Stats re: high occupancy gems
    barcodes_in_high_occupancy_gem = [
        barcode
        for barcode in filtered_bcs
        if barcodes_per_gem[barcode[0:probe_bc_offset]] > high_occupancy_gem_threshold
    ]
    total_high_occupancy_gems = sum(
        count > high_occupancy_gem_threshold for _, count in barcodes_per_gem.items()
    )
    total_barcodes_in_high_occupancy_gems = len(barcodes_in_high_occupancy_gem)

    barcodes_in_high_occupancy_gem_set = set(barcodes_in_high_occupancy_gem)

    # Final summary
    summary = HighOccupancyGemSummary()
    summary.rtl_multiplexing_cells_per_gem_histogram = dict(gem_bc_count_distribution)
    summary.rtl_multiplexing_estimated_lambda = estimated_lambda
    summary.rtl_multiplexing_total_probe_barcodes = total_probe_barcodes
    summary.rtl_multiplexing_high_occupancy_probe_barcode_count_threshold = (
        high_occupancy_gem_threshold
    )
    summary.rtl_multiplexing_fraction_cell_gems_high_occupancy = robust_divide(
        total_high_occupancy_gems, gems_with_filtered_barcodes
    )
    summary.rtl_multiplexing_total_cells_in_high_occupancy_gems = (
        total_barcodes_in_high_occupancy_gems
    )
    summary.rtl_multiplexing_fraction_cells_in_high_occupancy_gems = robust_divide(
        total_barcodes_in_high_occupancy_gems, len(filtered_bcs)
    )

    # Read metrics (use of original cell calls vs. version with high occupancy GEMs removed is intentional)
    bc_to_reads = load_per_barcode_metrics(per_barcode_metrics)
    if bc_to_reads:
        # Only compute read-wise metrics if we have GEX data.
        # These are only PD-facing; we can figure out how to add them if someone
        # actually requests them.
        total_reads = sum(bc_to_reads.values())  # includes NO_BARCODE entry already
        # A called barcode may be absent from the per-barcode read metrics when it
        # has no recorded reads/UMIs but is still present in the barcode index
        # (align-first can emit such zero-count barcodes). Such a barcode
        # contributes 0 reads, so default to 0 rather than KeyError.
        total_cell_reads = sum(bc_to_reads.get(bc, 0) for bc in filtered_bcs)
        total_reads_cell_gems = sum(
            bc_to_reads[bc] for bc in bc_to_reads if bc[0:probe_bc_offset] in barcodes_per_gem
        )
        total_cell_reads_high_occupancy_gems = sum(
            bc_to_reads.get(bc, 0)
            for bc in filtered_bcs
            if bc in barcodes_in_high_occupancy_gem_set
        )
        summary.rtl_multiplexing_fraction_cell_reads_high_occupancy_gems = robust_divide(
            total_cell_reads_high_occupancy_gems, total_cell_reads
        )
        summary.rtl_multiplexing_fraction_reads_high_occupancy_gems = robust_divide(
            total_cell_reads_high_occupancy_gems, total_reads
        )
        summary.rtl_multiplexing_fraction_cell_reads_in_cell_gems = robust_divide(
            total_cell_reads, total_reads_cell_gems
        )

    # Revised filtered barcodes
    filtered_bcs = [bc for bc in filtered_bcs if bc not in barcodes_in_high_occupancy_gem_set]
    for k, v in genome_filtered_bcs.items():
        genome_filtered_bcs[k] = [bc for bc in v if bc not in barcodes_in_high_occupancy_gem_set]

    return filtered_bcs, genome_filtered_bcs, summary


################################################################################
class MetricGroups(NamedTuple):
    """Key identifying a group of cell-calling metrics by gem group, genome, sample, and method."""

    gem_group: int
    genome: str
    sample: str
    method: str


def call_initial_cells(  # noqa: PLR0913, PLR0917 # pylint: disable=too-many-locals, missing-param-doc
    matrix: CountMatrix | CountMatrixView,
    genomes: Iterable[str],
    sample: str,
    unique_gem_groups: Collection[int],
    method: FilterMethod,
    recovered_cells: int | None,
    cell_barcodes: str | bytes,
    force_cells: int | None,
    feature_types: Container,
    chemistry_description: str | None,
    target_features: Iterable[int] | None = None,
    has_cmo_data: bool | None = False,
    *,
    num_probe_barcodes: int | None = None,
) -> tuple[dict[MetricGroups, BarcodeFilterResults], dict[tuple[int, str], list[bytes]]]:
    """Call initial cells using the ordmag algorithm.

    Args:
        chemistry_description:
        num_probe_barcodes: Used to update ambient RNA estimation for RTL-multiplexing
    """
    # make sure we have a CountMatrixView
    matrix = matrix.view()

    # (gem_group, genome) => dict
    filtered_metrics_groups: dict[MetricGroups, BarcodeFilterResults] = {}
    # (gem_group, genome) => list of barcode strings
    filtered_bcs_groups: dict[tuple[int, str], list[bytes]] = {}

    gg_recovered_cells = recovered_cells // len(unique_gem_groups) if recovered_cells else None

    gg_force_cells = force_cells // len(unique_gem_groups) if force_cells else None
    for genome in genomes:
        # All sub-selection of the matrix should happen here & be driven by genome & feature_types
        genome_matrix = matrix.select_features_by_genome_and_types(genome, feature_types)

        # Make initial cell calls for each gem group individually
        for gem_group in unique_gem_groups:
            gg_matrix = genome_matrix.select_barcodes_by_gem_group(gem_group)

            gg_filtered_metrics, gg_filtered_bcs = _call_cells_by_gem_group(
                gg_matrix,
                method,
                gg_recovered_cells,
                gg_force_cells,
                cell_barcodes,
                chemistry_description,
                target_features,
                has_cmo_data,
                num_probe_barcodes,
            )
            filtered_metrics_groups[
                MetricGroups(gem_group, genome, sample, get_filter_method_name(method))
            ] = gg_filtered_metrics
            filtered_bcs_groups[(gem_group, genome)] = gg_filtered_bcs

    return filtered_metrics_groups, filtered_bcs_groups


def _call_cells_by_gem_group(  # noqa: PLR0913, PLR0917
    gg_matrix: CountMatrixView,
    method: FilterMethod,
    gg_recovered_cells: int | None,
    gg_force_cells: int | None,
    cell_barcodes_str: str | bytes,
    chemistry_description,  # noqa: ANN001
    target_features: Iterable[int] | None,
    has_cmo_data: bool | None = False,
    num_probe_barcodes: int | None = None,
) -> tuple[BarcodeFilterResults, list[bytes]]:
    # counts per barcode
    timer = phase_timer("counts per barcode")
    gg_bc_counts = gg_matrix.get_counts_per_bc()
    timer.log()

    if method in (FilterMethod.ORDMAG, FilterMethod.ORDMAG_NONAMBIENT):
        timer = phase_timer("ordmag cell calling")
        gg_filtered_indices, gg_filtered_metrics, msg = filter_cellular_barcodes_ordmag(
            gg_bc_counts,
            gg_recovered_cells,
            chemistry_description,
            num_probe_barcodes,
        )
        timer.log()
        gg_filtered_bcs = gg_matrix.ints_to_bcs(gg_filtered_indices)

    elif method == FilterMethod.MANUAL:
        bcs_in_matrix: set[bytes] = set(gg_matrix.matrix.bcs)
        cell_barcodes = CellBarcodes(cell_barcodes_str)
        if has_cmo_data:
            cell_barcodes.verify_bcs_match_whitelist(chemistry_description)
        gg_filtered_bcs: list[bytes] = []
        for bc in cell_barcodes:
            if bc in bcs_in_matrix:
                gg_filtered_bcs.append(bc)
            elif has_cmo_data:
                # If a Barcode Assignment CSV is used, all barcodes should appear in the
                # raw matrix or we consider this an error, as it will mess up downstream plotting.
                # I believe we only allow this to be possible for other data types to enable spatial
                # tissue detection to expect a barcode but not get data for it.
                raise InvalidCellBarcode(  # noqa: TRY003
                    f"Barcode: {bc.decode()} had no observed reads."
                )
        gg_filtered_metrics = BarcodeFilterResults.init_with_constant_call(len(gg_filtered_bcs))
        msg = None

    elif method == FilterMethod.TOP_N_BARCODES:
        assert gg_force_cells is not None
        gg_filtered_indices, gg_filtered_metrics, msg = filter_cellular_barcodes_fixed_cutoff(
            gg_bc_counts, gg_force_cells
        )
        gg_filtered_bcs = gg_matrix.ints_to_bcs(gg_filtered_indices)

    elif method == FilterMethod.GRADIENT:
        gg_filtered_indices, gg_filtered_metrics, msg = filter_cellular_barcodes_gradient(
            gg_bc_counts, gg_recovered_cells
        )
        gg_filtered_bcs = gg_matrix.ints_to_bcs(gg_filtered_indices)

    elif method == FilterMethod.TARGETED:
        gg_bc_counts_targeted = gg_matrix.select_features(target_features).get_counts_per_bc()
        max_num_additional_cells = N_CANDIDATE_BARCODES_GRADIENT
        gg_filtered_indices, gg_filtered_metrics, msg = filter_cellular_barcodes_targeted(
            gg_bc_counts, gg_recovered_cells, gg_bc_counts_targeted, max_num_additional_cells
        )
        gg_filtered_bcs = gg_matrix.ints_to_bcs(gg_filtered_indices)

    else:
        martian.exit(f"Unsupported BC filtering method: {method}")
        raise SystemExit()

    if msg is not None:
        martian.log_info(msg)

    return gg_filtered_metrics, gg_filtered_bcs


def call_additional_cells(  # noqa: PLR0913 # pylint: disable=too-many-locals, missing-param-doc
    matrix: CountMatrix | CountMatrixView,
    unique_gem_groups: list[int],
    genomes: list[str],
    filtered_bcs_groups: dict[tuple[int, str], list[bytes]],
    feature_types: Container[str],
    chemistry_description: str,
    probe_barcode_sample_id: str,
    *,
    num_probe_barcodes: int | None,
    emptydrops_minimum_umis: dict[tuple[str, int], int] | int,
    num_sims: int = NUM_SIMS,
) -> tuple[dict[tuple[int, str], list[bytes]], pd.DataFrame, dict[tuple[str, int], int]]:
    """Call additional cells using the emptydrops algorithm.

    Args:
        chemistry_description: Used to update ambient RNA estimation GEX/GEX+Ab
        num_sims: How many multinomial log likelihoods to generate
        num_probe_barcodes: Used to update ambient RNA estimation for RTL-multiplexing
    """
    # Track these for recordkeeping
    eval_bcs_arrays = []
    umis_per_bc_arrays = []
    loglk_arrays = []
    pvalue_arrays = []
    pvalue_adj_arrays = []
    nonambient_arrays = []
    genome_call_arrays = []
    sample_id_arrays = []

    emptydrops_threshold: dict[tuple[str, int], int] = {}
    timer = phase_timer("emptydrops select feature types")
    matrix = matrix.view()
    matrix = matrix.select_features_by_types(feature_types)
    timer.log()

    for gg in unique_gem_groups:
        # Do it by gem group and genome
        timer = phase_timer("emptydrops select gem group")
        gg_matrix = matrix.select_barcodes_by_gem_group(gg)
        timer.log()
        # Get all initial cell calls for this gem group.
        gg_bcs = set()
        for group, bcs in filtered_bcs_groups.items():
            if group[0] == gg:
                gg_bcs.update(bcs)
        gg_bcs = sorted(gg_bcs)

        # All sub-selection of the matrix should happen here & be driven by genome & feature_types
        for genome in genomes:
            timer = phase_timer("emptydrops select genome")
            genome_matrix = gg_matrix.select_features_by_genome(genome)
            timer.log()

            if isinstance(emptydrops_minimum_umis, int):
                ed_minimum_umis = emptydrops_minimum_umis
            else:
                ed_minimum_umis = emptydrops_minimum_umis[(genome, gg)]

            result = find_nonambient_barcodes(
                genome_matrix,
                gg_bcs,
                chemistry_description,
                num_probe_barcodes,
                emptydrops_minimum_umis=ed_minimum_umis,
                num_sims=num_sims,
            )
            if result is None:
                print(f"Failed at attempt to call non-ambient barcodes in GEM well {gg}")
                continue

            timer = phase_timer("emptydrops nonambient summary inputs")
            umis_per_bc = gg_matrix.get_counts_per_bc()

            gg_matrix_bcs = gg_matrix.get_barcodes()
            timer.log()
            emptydrops_threshold[(genome, gg)] = result.emptydrops_minimum_umis
            eval_bcs = np.array([x.decode() for x in gg_matrix_bcs[result.eval_bcs]])
            eval_bcs_arrays.append(eval_bcs)
            umis_per_bc_arrays.append(umis_per_bc[result.eval_bcs])
            loglk_arrays.append(result.log_likelihood)
            pvalue_arrays.append(result.pvalues)
            pvalue_adj_arrays.append(result.pvalues_adj)
            nonambient_arrays.append(result.is_nonambient)
            genome_call_arrays.append([genome] * len(result.eval_bcs))  # allow doublet calling
            sample_id_arrays.append([probe_barcode_sample_id] * len(result.eval_bcs))

            # Update the lists of cell-associated barcodes
            eval_bc_strs = np.array(gg_matrix_bcs)[result.eval_bcs]
            filtered_bcs_groups[(gg, genome)].extend(eval_bc_strs[result.is_nonambient])

    if len(eval_bcs_arrays) > 0:
        nonambient_summary = pd.DataFrame(
            {
                "barcode": np.concatenate(eval_bcs_arrays),
                "umis": np.concatenate(umis_per_bc_arrays),
                "ambient_loglk": np.concatenate(loglk_arrays),
                "pvalue": np.concatenate(pvalue_arrays),
                "pvalue_adj": np.concatenate(pvalue_adj_arrays),
                "nonambient": np.concatenate(nonambient_arrays),
                "genome": np.concatenate(genome_call_arrays),
                "sample": np.concatenate(sample_id_arrays),
            }
        )
    else:
        nonambient_summary = pd.DataFrame()

    return filtered_bcs_groups, nonambient_summary, emptydrops_threshold


def apply_mitochondrial_threshold(  # pylint: disable=too-many-locals
    matrix: CountMatrix,
    genomes: list[str],
    unique_gem_groups: list[int],
    filtered_bcs_groups: dict,
    max_mito_percent: float,
) -> tuple[dict, pd.DataFrame]:
    """Subsets to barcodes that do not exceed set threshold of mitochondrial read percentage.

    Args:
        matrix (CountMatrix): feature barcode matrix
        genomes (list[str]): list of genomes
        unique_gem_groups (list[int]): list of gem groups
        filtered_bcs_groups (dict): list of filtered barcodes
        max_mito_percent (float): mitochondrial read percentage threshold

    Returns:
        tuple[dict, pd.DataFrame]: updated list of filtered barcodes, summary information dataframe
    """
    bcs_removed = []
    total_umis = []
    mt_pct = []
    genome_list = []
    gem_group_list = []

    # Counts are summed through boolean masks on matrix.m, so the matrix is never copied.
    feature_defs = matrix.feature_ref.feature_defs
    is_mito = np.fromiter(
        (is_mito_feature_id(feature.id) for feature in feature_defs),
        count=len(feature_defs),
        dtype=bool,
    )
    all_bcs = np.ones(matrix.bcs_dim, dtype=bool)

    # Do it by gem group and genome
    for genome in genomes:
        genome_mask = np.fromiter(
            (
                feature.feature_type == GENE_EXPRESSION_LIBRARY_TYPE
                and feature.tags["genome"] == genome
                for feature in feature_defs
            ),
            count=len(feature_defs),
            dtype=bool,
        )
        total_umi_per_bc = cr_sparse.sum_masked(matrix.m, genome_mask, all_bcs, axis=0)
        mt_umi_per_bc = cr_sparse.sum_masked(matrix.m, genome_mask & is_mito, all_bcs, axis=0)
        for gem_group in unique_gem_groups:
            cell_bcs = filtered_bcs_groups[(gem_group, genome)]
            assert all(cr_utils.get_gem_group_from_barcode(bc) == gem_group for bc in cell_bcs)
            # The called cells, in the order given.
            cell_idx = np.asarray(matrix.bcs_to_ints(cell_bcs, False), dtype=np.intp)
            cell_bcs_arr = matrix.bcs[cell_idx]
            cell_total_umi = total_umi_per_bc[cell_idx]
            cell_mt_pct = 100.0 * mt_umi_per_bc[cell_idx] / cell_total_umi
            filtered_barcode_index = [
                idx for idx, mt in enumerate(cell_mt_pct) if (mt > max_mito_percent)
            ]

            n_filtered_barcodes = len(filtered_barcode_index)

            if n_filtered_barcodes > 0:
                # Update the lists of cell-associated barcodes
                filtered_bcs_groups[(gem_group, genome)] = np.delete(
                    arr=cell_bcs_arr, obj=np.array(filtered_barcode_index)
                )
                bcs_removed.append(cell_bcs_arr[np.array(filtered_barcode_index)])
                total_umis.append(cell_total_umi[np.array(filtered_barcode_index)])
                mt_pct.append(cell_mt_pct[np.array(filtered_barcode_index)])
                genome_list.append(np.repeat(genome, n_filtered_barcodes))
                gem_group_list.append(np.repeat(gem_group, n_filtered_barcodes))

    all_bcs_removed = list(itertools.chain.from_iterable(bcs_removed))
    if len(all_bcs_removed) > 0:
        mitochondrial_summary = pd.DataFrame(
            {
                "Barcodes removed": all_bcs_removed,
                "Total UMIs": list(itertools.chain.from_iterable(total_umis)),
                "MT percent": list(itertools.chain.from_iterable(mt_pct)),
                "threshold": max_mito_percent,
                "genome": list(itertools.chain.from_iterable(genome_list)),
                "gem_group": list(itertools.chain.from_iterable(gem_group_list)),
            }
        )
    else:
        mitochondrial_summary = pd.DataFrame(
            {
                "Barcodes removed": [-1],
                "Total UMIs": [-1],
                "MT percent": [-1],
                "threshold": max_mito_percent,
            }
        )
    return filtered_bcs_groups, mitochondrial_summary


def apply_global_minimum_umis_threshold(
    matrix: CountMatrix,
    unique_gem_groups: list[int],
    genomes: list[str],
    filtered_bcs_groups: dict[tuple[int, str], list[bytes]],
    feature_types: Container[str],
    global_minimum_umis: dict[tuple[str, int], int] | int,
) -> dict[tuple[int, str], list[bytes]]:
    """Apply a global minimum UMI threshold on cell calls.

    For each genome and GEM group, a called cell is kept when its UMI count over the
    gene-expression features of that genome, restricted to ``feature_types``, is at least the
    threshold. The kept cells are returned in matrix column order. Counts are summed through
    boolean masks on ``matrix.m``, so the matrix is never copied; they accumulate in the
    matrix dtype, because a wider accumulator would make scipy copy ``matrix.m.data``.
    """
    feature_defs = matrix.feature_ref.feature_defs
    bcs = np.asarray(matrix.bcs)
    for genome in genomes:
        feature_mask = np.fromiter(
            (
                feature.feature_type == GENE_EXPRESSION_LIBRARY_TYPE
                and feature.feature_type in feature_types
                and feature.tags["genome"] == genome
                for feature in feature_defs
            ),
            count=len(feature_defs),
            dtype=bool,
        )
        for gg in unique_gem_groups:
            gg_mask = np.fromiter(
                (cr_utils.get_gem_group_from_barcode(bc) == gg for bc in bcs),
                count=len(bcs),
                dtype=bool,
            )
            gg_bcs = bcs[gg_mask]
            orig_cell_bcs = set(filtered_bcs_groups[(gg, genome)])
            orig_cell_idx = np.flatnonzero(
                np.fromiter(
                    (bc in orig_cell_bcs for bc in gg_bcs),
                    count=len(gg_bcs),
                    dtype=bool,
                )
            )

            if isinstance(global_minimum_umis, int):
                minimum_umis = global_minimum_umis
            else:
                minimum_umis = global_minimum_umis[(genome, gg)]

            umis_per_bc = cr_sparse.sum_masked(matrix.m, feature_mask, gg_mask, axis=0)
            final_cell_idx = orig_cell_idx[umis_per_bc[orig_cell_idx] >= minimum_umis]

            # Update the lists of cell-associated barcodes
            filtered_bcs_groups[(gg, genome)] = gg_bcs[final_cell_idx]

    return filtered_bcs_groups


################################################################################
def merge_filtered_metrics(
    filtered_metrics: Mapping[MetricGroups, BarcodeFilterResults],
) -> dict[str, float | int]:
    """Merge all the barcode filter results and return them as a dictionary."""
    total_filtered_bcs = 0
    total_filtered_bcs_var = 0
    dresult: dict[str, float | int] = {}
    for key_tuple, fm in filtered_metrics.items():
        dresult.update(
            fm.to_dict_with_prefix(key_tuple.gem_group, key_tuple.sample, key_tuple.method)
        )
        # Compute metrics over all gem groups
        total_filtered_bcs += fm.filtered_bcs
        total_filtered_bcs_var += fm.filtered_bcs_var

    # Estimate CV based on sum of variances and means
    # This metric only applies to the initial cell calls
    filtered_bcs_cv = robust_divide(np.sqrt(total_filtered_bcs_var), total_filtered_bcs)

    dresult.update({"filtered_bcs_cv": filtered_bcs_cv})
    return dresult


def combine_initial_metrics(
    filtered_metrics_groups: Mapping[MetricGroups, BarcodeFilterResults],
    genome_filtered_bcs: dict[str, list[bytes]],
    summary: dict[str, Any],
) -> dict[str, Any]:
    """Flatten filtered_metrics_groups by concatenating the genome prefix with each metric."""
    # Combine initial-cell-calling metrics
    for genome, barcodes in genome_filtered_bcs.items():
        # Merge metrics over all gem groups and samples for this genome
        txome_metrics = {k: v for k, v in filtered_metrics_groups.items() if k.genome == genome}
        txome_summary = merge_filtered_metrics(txome_metrics)
        prefix = genome + "_" if genome else ""
        summary.update({(f"{prefix}{key}"): summary for key, summary in txome_summary.items()})
        summary[f"{prefix}filtered_bcs"] = len(barcodes)
    return summary


def summarize_bootstrapped_top_n(
    top_n_boot,  # noqa: ANN001
    nonzero_counts,  # noqa: ANN001
) -> BarcodeFilterResults:
    """Summarize bootstrapped top-N barcode counts into filtered barcode count and bounds."""
    top_n_bcs_mean = np.mean(top_n_boot)
    top_n_bcs_var = np.var(top_n_boot)
    top_n_bcs_sd = np.sqrt(top_n_bcs_var)
    result = BarcodeFilterResults()
    result.filtered_bcs_var = top_n_bcs_var
    result.filtered_bcs_cv = robust_divide(top_n_bcs_sd, top_n_bcs_mean)
    result.filtered_bcs_lb = np.round(sp_stats.norm.ppf(0.025, top_n_bcs_mean, top_n_bcs_sd), 0)
    result.filtered_bcs_ub = np.round(sp_stats.norm.ppf(0.975, top_n_bcs_mean, top_n_bcs_sd), 0)

    nbcs = int(np.round(top_n_bcs_mean))
    result.filtered_bcs = nbcs

    # make sure that if a barcode with count x is selected, we select all barcodes with count >= x
    # this is true for each bootstrap sample, but is not true when we take the mean

    if nbcs > 0:
        order = np.argsort(nonzero_counts, kind=NP_SORT_KIND)[::-1]
        sorted_counts = nonzero_counts[order]

        cutoff = sorted_counts[nbcs - 1]
        index = nbcs - 1
        while (index + 1) < len(sorted_counts) and sorted_counts[index] == cutoff:
            index += 1
            # if we end up grabbing too many barcodes, revert to initial estimate
            if (index + 1 - nbcs) > 0.20 * nbcs:
                return result
            result.filtered_bcs = index + 1
            result.filtered_bcs_cutoff = cutoff
    return result


def find_within_ordmag(
    x: np.ndarray[tuple[int], np.dtype[np.int_]],
    baseline_idx: np.ndarray[tuple[int], np.dtype[np.int_]],
) -> np.int_:
    """Find the number of barcodes within an order of magnitude of the baseline count."""
    x_ascending = np.sort(x)
    # Add +1 as we're getting from the other side
    baseline = x_ascending[-(baseline_idx + 1)]
    cutoff = np.maximum(1, np.round(0.1 * baseline)).astype(int)
    # Return the index corresponding to the cutoff in descending order
    return len(x) - np.searchsorted(x_ascending, cutoff)


def estimate_recovered_cells_ordmag(
    nonzero_bc_counts: np.ndarray[tuple[int], np.dtype[np.int_]],
    max_expected_cells: int,
) -> tuple[np.int_, np.float32]:
    """Estimate the number of recovered cells by trying to find ordmag(recovered) =~ filtered."""
    # - Search for a result such that some loss(recovered_cells, filtered_cells) is minimized.
    # - Here I'm using (obs - exp)**2 / exp, which approximates a proportion for small differences
    #   but blows up for large differences.
    # - Test over a log2-spaced range of values from 1..262_144
    recovered_cells = np.linspace(1, np.log2(max_expected_cells), 2000)
    recovered_cells = np.unique(np.round(np.power(2, recovered_cells)).astype(int))
    baseline_bc_idx = np.round(recovered_cells * (1 - ORDMAG_RECOVERED_CELLS_QUANTILE))
    baseline_bc_idx = np.minimum(baseline_bc_idx.astype(int), len(nonzero_bc_counts) - 1)
    filtered_cells = find_within_ordmag(nonzero_bc_counts, baseline_bc_idx)
    loss = np.power(filtered_cells - recovered_cells, 2) / recovered_cells
    idx = np.argmin(loss)
    return recovered_cells[idx], loss[idx]


def filter_cellular_barcodes_ordmag(
    bc_counts: np.ndarray[tuple[int], np.dtype[np.int_]],
    recovered_cells: int | None,
    chemistry_description: str | None = None,
    num_probe_barcodes: int | None = None,
) -> tuple[np.ndarray[tuple[int], np.dtype[np.int_]], BarcodeFilterResults, str | None]:
    """All barcodes that are close to within an order of magnitude of a top barcode.

    Takes all barcodes that are close to within an order of magnitude of a
    top barcode that likely represents a cell.
    """
    rs = np.random.RandomState(0)

    metrics = BarcodeFilterResults(0)

    nonzero_bc_counts: np.ndarray[tuple[int], np.dtype[np.int_]] = bc_counts[bc_counts > 0]
    if len(nonzero_bc_counts) == 0:
        msg = "WARNING: All barcodes do not have enough reads for ordmag, allowing no bcs through"
        return np.array([], dtype=np.int_), metrics, msg

    if recovered_cells is None:
        # Set the most cells to examine based on the empty drops range for this chemistry
        max_expected_cells = (
            min(
                get_empty_drops_range(chemistry_description, num_probe_barcodes)[0],
                MAX_RECOVERED_CELLS_PER_GEM_GROUP,
            )
            if (chemistry_description is not None)
            else MAX_RECOVERED_CELLS_PER_GEM_GROUP
        )
        timer = phase_timer("ordmag recovered cells bootstrap")
        recovered_cells, loss = np.mean(
            np.array(
                [
                    estimate_recovered_cells_ordmag(
                        rs.choice(nonzero_bc_counts, len(nonzero_bc_counts)), max_expected_cells
                    )
                    for _ in range(ORDMAG_NUM_BOOTSTRAP_SAMPLES)
                ]
            ),
            axis=0,
        )
        timer.log()
        recovered_cells = max(int(np.round(recovered_cells)), MIN_RECOVERED_CELLS_PER_GEM_GROUP)
        print(f"Found recovered_cells = {recovered_cells} with loss = {loss}")
    else:
        recovered_cells = max(recovered_cells, MIN_RECOVERED_CELLS_PER_GEM_GROUP)
        print(f"Using provided recovered_cells = {recovered_cells}")

    baseline_bc_idx = int(np.round(float(recovered_cells) * (1 - ORDMAG_RECOVERED_CELLS_QUANTILE)))
    baseline_bc_idx = min(baseline_bc_idx, len(nonzero_bc_counts) - 1)

    # Bootstrap sampling; run algo with many random samples of the data
    timer = phase_timer("ordmag top-n bootstrap")
    top_n_boot = np.array(
        [
            find_within_ordmag(
                rs.choice(nonzero_bc_counts, len(nonzero_bc_counts)), baseline_bc_idx
            )
            for _ in range(ORDMAG_NUM_BOOTSTRAP_SAMPLES)
        ]
    )
    timer.log()

    metrics.update(summarize_bootstrapped_top_n(top_n_boot, nonzero_bc_counts))

    # Get the filtered barcodes
    top_n = metrics.filtered_bcs
    top_bc_idx: np.ndarray[tuple[int], np.dtype[np.int_]] = np.sort(
        np.argsort(bc_counts, kind=NP_SORT_KIND)[::-1][0:top_n]
    )
    assert top_n <= len(nonzero_bc_counts), "Invalid selection of 0-count barcodes!"
    return top_bc_idx, metrics, None


def filter_cellular_barcodes_fixed_cutoff(
    bc_counts: np.ndarray[tuple[int], np.dtype[np.int_]],
    cutoff: int,
) -> tuple[np.ndarray[tuple[int], np.dtype[np.int_]], BarcodeFilterResults, None]:
    """Select the top `cutoff` barcodes by count as cells."""
    nonzero_bcs = len(bc_counts[bc_counts > 0])
    top_n = min(cutoff, nonzero_bcs)
    top_bc_idx: np.ndarray[tuple[int], np.dtype[np.int_]] = np.sort(
        np.argsort(bc_counts, kind=NP_SORT_KIND)[::-1][0:top_n]
    )
    metrics = BarcodeFilterResults.init_with_constant_call(top_n)
    metrics.filtered_bcs_cutoff = np.sort(bc_counts)[::-1][top_n - 1]
    return top_bc_idx, metrics, None


def filter_cellular_barcodes_targeted(  # noqa: ANN201
    bc_counts: np.ndarray[tuple[int], np.dtype[np.int_]],
    recovered_cells: int | None,
    bc_counts_targeted,  # noqa: ANN001
    max_num_additional_cells: int = N_CANDIDATE_BARCODES_GRADIENT,
    min_umis_additional_cells: int = TARGETED_CC_MIN_UMIS_ADDITIONAL_CELLS,
    min_targeted_umis: int = TARGETED_CC_MIN_UMIS_FROM_TARGET_GENES,
):
    """First, call cells using the gradient method (filter_cellular_barcodes_gradient) on the total bc_counts from all genes.

    Then retain all cell-associated barcodes which pass the min_targeted_umis threshold of UMI counts from target genes.
    """
    grad_cells_idx, _, msg = filter_cellular_barcodes_gradient(
        bc_counts, recovered_cells, max_num_additional_cells, min_umis_additional_cells
    )
    if msg is not None:
        martian.log_info(msg)

    targ_cells_idx = [idx for idx in grad_cells_idx if bc_counts_targeted[idx] >= min_targeted_umis]
    num_targ_cells = len(targ_cells_idx)
    metrics = BarcodeFilterResults.init_with_constant_call(num_targ_cells)
    metrics.filtered_bcs_cutoff = min_targeted_umis
    return targ_cells_idx, metrics, None


def filter_cellular_barcodes_gradient(  # pylint: disable=too-many-locals
    bc_counts: np.ndarray[tuple[int], np.dtype[np.int_]],
    recovered_cells: int | None,
    max_num_additional_cells: int = N_CANDIDATE_BARCODES_GRADIENT,
    min_umis_additional_cells: int = TARGETED_CC_MIN_UMIS_ADDITIONAL_CELLS,
    infer_throughput: bool = False,
) -> tuple[np.ndarray[tuple[int], np.dtype[np.int_]], BarcodeFilterResults, str | None]:
    """Take all barcodes with counts above the value of the steepest gradient.

    From the log-transformed barcode rank plot [log(counts) vs log(rank) sorted by descending counts].
    This minimum gradient is computed over the allowed x-range based on ordmag cutoff and
    the allowable number of additional cells to consider. Prior to computing this value, the
    barcode rank plot is fit to a smoothing spline curve, and the interpolated first derivative of this
    curve is used to identify the point associated with maximum descent.
    """
    if recovered_cells is None:
        recovered_cells = DEFAULT_RECOVERED_CELLS_PER_GEM_GROUP
    else:
        recovered_cells = max(recovered_cells, MIN_RECOVERED_CELLS_PER_GEM_GROUP)

    metrics = BarcodeFilterResults(0)

    nonzero_bc_counts: np.ndarray[tuple[int], np.dtype[np.int_]]
    nonzero_bc_counts = bc_counts[bc_counts > 0]
    nonzero_bc_counts = np.array(sorted(nonzero_bc_counts)[::-1])  # sort in descending order
    if len(nonzero_bc_counts) == 0:
        msg = "WARNING: All barcodes do not have enough reads for gradient, allowing no bcs through"
        return np.array([]), metrics, msg

    baseline_bc_idx = int(np.round(float(recovered_cells) * (1 - ORDMAG_RECOVERED_CELLS_QUANTILE)))
    baseline_bc_idx = min(baseline_bc_idx, len(nonzero_bc_counts) - 1)
    baseline_count_threshold: np.int_ = nonzero_bc_counts[baseline_bc_idx]

    lower_bc_idx: int
    if infer_throughput:
        lower_bc_idx = 0
        max_num_additional_cells = 150000  # need to search bc idx 70-220k
        min_umis_additional_cells = 3
    else:
        lower_bc_idx = np.sum(nonzero_bc_counts >= baseline_count_threshold / 10.0) - 1
        lower_bc_idx = min(lower_bc_idx, len(nonzero_bc_counts) - 1)

    upper_bc_idx = min(
        lower_bc_idx + max_num_additional_cells,
        np.sum(nonzero_bc_counts >= min_umis_additional_cells),
    )
    upper_bc_idx = max(upper_bc_idx, lower_bc_idx)
    upper_bc_idx = min(upper_bc_idx, len(nonzero_bc_counts) - 1)

    uniq_counts = sorted(set(nonzero_bc_counts))[
        ::-1
    ]  # collapse unique values and sort in descending order
    log_y_values = [np.log10(a) for a in uniq_counts]
    x_values = [np.sum(nonzero_bc_counts >= a) for a in uniq_counts]
    log_x_values = [np.log10(x) for x in x_values]
    log_x_values.append(
        np.log10(1 + sum(nonzero_bc_counts))
    )  # append end-point values to handle small input arrays
    log_y_values.append(0.0)

    # Fit spline to barcode rank plot curve, then interpolate its first derivative over log_x_values
    spline_degree = min(3, len(log_y_values) - 1)  # adjust degree parameter for small input arrays
    fit_spline = interpolate.UnivariateSpline(
        x=log_x_values, y=log_y_values, k=spline_degree, s=0, check_finite=True
    )
    # For large input arrays, reduce the number of knots for progressive smoothing
    if len(log_x_values) > 50:
        num_spline_knots = get_spline_num_knots(len(log_x_values))
        orig_knots = fit_spline.get_knots()
        if num_spline_knots < len(orig_knots):
            knot_values = [
                orig_knots[i]
                for i in np.linspace(1, len(orig_knots) - 2, num_spline_knots - 2, dtype=int)
            ]
            fit_spline = interpolate.LSQUnivariateSpline(
                x=log_x_values, y=log_y_values, t=knot_values, k=spline_degree, check_finite=True
            )

    # Find minimum gradient value for barcodes within the allowed x-range
    gradients = fit_spline(log_x_values[0:-1], 1)
    gradients = np.where(
        [lower_bc_idx <= x <= upper_bc_idx for x in x_values],
        gradients,
        np.repeat(0, len(gradients)),
    )
    gradient_count_cutoff = np.round(10 ** log_y_values[np.argmin(gradients)], 0)
    gradient_num_cells = max(np.sum(nonzero_bc_counts > gradient_count_cutoff), lower_bc_idx + 1)

    # Get filtered barcodes corresponding to gradient-based cutoff
    top_n = min(gradient_num_cells, len(nonzero_bc_counts))
    top_bc_idx: np.ndarray[tuple[int], np.dtype[np.int_]] = np.sort(
        np.argsort(bc_counts, kind=NP_SORT_KIND)[::-1][0:top_n]
    )
    metrics = BarcodeFilterResults.init_with_constant_call(top_n)
    return top_bc_idx, metrics, None


def get_spline_num_knots(n: int) -> int:
    """Heuristic function to estimate the number of knots to be used for spline interpolation.

    as a function of the number of unique input data points n.
    """
    if n < 50:
        return int(n)
    a1 = np.log2(50)
    a2 = np.log2(100)
    a3 = np.log2(140)
    a4 = np.log2(200)
    if n < 200:
        return int(2 ** (a1 + (a2 - a1) * (n - 50) / 150))
    if n < 800:
        return int(2 ** (a2 + (a3 - a2) * (n - 200) / 600))
    if n < 3200:
        return int(2 ** (a3 + (a4 - a3) * (n - 800) / 2400))
    return int(200 + (n - 3200) ** (0.2))


################################################################################


class CellCallingParam:  # pylint: disable=too-few-public-methods
    """Python equivalent of CellCallingParam struct."""

    per_gem_well: float | None = None
    per_sample: dict[str, float] | None = None

    def __init__(self, data: mro_structs.CellCallingParam | None):  # noqa: ANN204
        """Initialize with data provided by martian."""
        if data is not None:
            self.per_gem_well = data["per_gem_well"]
            self.per_sample = data["per_sample"]

        # We check that only one of these is set
        gw_none = self.per_gem_well is None
        ps_none = self.per_sample is None or all(v is None for v in self.per_sample.values())
        assert gw_none or ps_none


class CellCalling:  # pylint: disable=too-few-public-methods
    """Python equivalent of cr_lib::parse_multi_config::CellCalling struct."""

    recovered_cells: CellCallingParam | None = CellCallingParam(None)
    force_cells: CellCallingParam | None = CellCallingParam(None)
    emptydrops_minimum_umis: CellCallingParam | None = CellCallingParam(None)
    global_minimum_umis: CellCallingParam | None = CellCallingParam(None)
    max_mito_percent: CellCallingParam | None = CellCallingParam(None)
    cell_barcodes: str | None = None  # A JSON file path
    override_mode: str | None = None
    override_library_types: list[str] | None = None
    disable_ab_aggregate_detection: bool = False
    disable_high_occupancy_gem_detection: bool = False

    def __init__(self, args: mro_structs.CellCalling | None):  # noqa: ANN204
        """Converts from an args dictionary.

        Takes the untyped arguments passed by martian into the stage code and
        convert them into a typed object.
        """
        if args is not None:
            self.cell_barcodes = args["cell_barcodes"]
            self.disable_ab_aggregate_detection = args["disable_ab_aggregate_detection"]
            self.disable_high_occupancy_gem_detection = args["disable_high_occupancy_gem_detection"]
            self.recovered_cells = CellCallingParam(args["recovered_cells"])
            self.force_cells = CellCallingParam(args["force_cells"])
            self.emptydrops_minimum_umis = CellCallingParam(args["emptydrops_minimum_umis"])
            self.max_mito_percent = CellCallingParam(args["max_mito_percent"])
            self.global_minimum_umis = CellCallingParam(args["global_minimum_umis"])
            self.override_mode = args["override_mode"]
            self.override_library_types = args["override_library_types"]


def get_recovered_cells(recovered_cells: CellCallingParam, sample: str | None = None) -> int | None:
    """Extracts a value for recovered_cells from the CellCallingParam struct.

    a. A single library-level value
    b. An aggregate library-level value for multiplex FRP samples
    c. The value for a specific multiplex FRP sample
    """
    if recovered_cells.per_gem_well is not None:
        return int(recovered_cells.per_gem_well)
    elif recovered_cells.per_sample is not None and sample is None:
        acc = 0
        for val in recovered_cells.per_sample.values():
            if val is None:
                return None
            acc += val
        return int(acc)
    elif recovered_cells.per_sample is not None and sample is not None:
        return (
            int(recovered_cells.per_sample.get(sample))
            if recovered_cells.per_sample.get(sample)
            else None
        )
    else:
        return None


def get_force_cells(force_cells: CellCallingParam, sample: str | None = None) -> int | None:
    """Extracts a value for force_cells from the CellCallingParam struct."""
    if force_cells.per_gem_well is not None:
        return int(force_cells.per_gem_well)
    elif force_cells.per_sample is not None and sample is not None:
        return (
            int(force_cells.per_sample.get(sample)) if force_cells.per_sample.get(sample) else None
        )
    else:
        return None


def get_global_minimum_umis(
    global_minimum_umis: CellCallingParam,
    sample: str | None = None,
) -> int:
    """Extracts a value for global_minimum_umis from the CellCallingParam struct."""
    if global_minimum_umis.per_gem_well is not None:
        return int(global_minimum_umis.per_gem_well)
    elif global_minimum_umis.per_sample is not None and sample is not None:
        return int(global_minimum_umis.per_sample.get(sample) or MIN_GLOBAL_UMIS)
    else:
        return MIN_GLOBAL_UMIS


def get_max_mito_percent(
    max_mito_percent: CellCallingParam | None,
    sample: str | None = None,
) -> float:
    """Extracts a value for maximum mitochondrial percentage from the CellCallingParam struct."""
    if max_mito_percent is not None:
        if max_mito_percent.per_gem_well is not None:
            return max_mito_percent.per_gem_well
        elif max_mito_percent.per_sample is not None and sample is not None:
            return max_mito_percent.per_sample.get(sample) or MAX_MITO_PCT
        else:
            return MAX_MITO_PCT
    else:
        return MAX_MITO_PCT


def get_emptydrops_minimum_umis(
    emptydrops_minimum_umis: CellCallingParam,
    sample: str | None = None,
) -> int:
    """Extracts a value for emptydrops_minimum_umis from the CellCallingParam struct."""
    if emptydrops_minimum_umis.per_gem_well is not None:
        return int(emptydrops_minimum_umis.per_gem_well)
    elif emptydrops_minimum_umis.per_sample is not None and sample is not None:
        return int(emptydrops_minimum_umis.per_sample.get(sample) or MIN_UMIS)
    else:
        return MIN_UMIS


def find_cells_with_zero_targeted_counts(
    matrix: CountMatrix,
    cell_bcs: Iterable[bytes],
) -> list[bytes]:
    """Return the cell barcodes that have zero UMIs among the targeted features."""
    target_features = matrix.feature_ref.get_target_feature_indices()
    assert target_features is not None
    # Sparse matvec with a binary indicator vector. m.T is a zero-copy CSR view of CSC;
    # spMV runs in O(nnz) time with O(n_barcodes) working memory. The indicator's dtype
    # must match m.dtype (int32) - otherwise scipy upcasts m.data to the common dtype as
    # a transient, costing ~2x nnz bytes (~50 GiB at 384-plex scale). Downstream only
    # tests `== 0`, so int32 wrap-to-zero would need a per-barcode targeted sum that is
    # an exact multiple of 2^32 - far above any realistic UMI count per barcode.
    m = matrix.m
    target_arr = np.fromiter(target_features, dtype=np.intp, count=len(target_features))
    indicator = np.zeros(m.shape[0], dtype=m.dtype)
    indicator[target_arr] = 1
    bc_counts_targeted = m.T.dot(indicator)
    bcs_zero_idx = np.argwhere(bc_counts_targeted == 0).flatten()
    bcs_zero = set(matrix.ints_to_bcs(bcs_zero_idx))
    return [bc for bc in cell_bcs if bc in bcs_zero]


def remove_cells_with_zero_targeted_counts(
    filtered_bcs: list[bytes],
    genome_filtered_bcs: dict[str, list[bytes]],
    zero_targeted_bcs: Iterable[bytes],
    summary: dict[str, Any],
) -> tuple[list[bytes], dict[str, list[bytes]]]:
    """Drop called cell barcodes with zero UMIs among targeted features.

    Args:
        filtered_bcs: The called cell barcodes.
        genome_filtered_bcs: The called cell barcodes of each genome.
        zero_targeted_bcs: Barcodes that have zero UMIs among the targeted features, which may
            include barcodes that are not called as cells.
        summary: The summary to which the number of removed cells is added.

    Returns:
        The filtered barcodes and the filtered barcodes of each genome without the removed cells.
    """
    bcs_zero = set(zero_targeted_bcs)

    # Revised filtered barcodes
    revised_filtered_bcs = [bc for bc in filtered_bcs if bc not in bcs_zero]
    for k, v in genome_filtered_bcs.items():
        genome_filtered_bcs[k] = [bc for bc in v if bc not in bcs_zero]

    summary.update(
        {"cell_bcs_removed_with_zero_targeted_umis": len(filtered_bcs) - len(revised_filtered_bcs)}
    )
    return revised_filtered_bcs, genome_filtered_bcs
