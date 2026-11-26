# Copyright (c) 2018 10X Genomics, Inc. All rights reserved.
#
"""Subsampling of reads/UMIs for saturation and depth-normalized metric computation."""

from __future__ import annotations

import pickle
from collections.abc import Collection
from concurrent.futures import ThreadPoolExecutor
from copy import copy
from dataclasses import dataclass
from typing import TYPE_CHECKING, Never, TypedDict

import numpy as np
import pandas as pd

import cellranger.molecule_counter as cr_mc
import cellranger.rna.feature_ref as rna_feature_ref
import cellranger.rna.library as rna_library
import tenkit.stats as tk_stats
from cellranger.constants import OFF_TARGET_SUBSAMPLE, ON_TARGET_SUBSAMPLE
from cellranger.cr_io import open_maybe_gzip
from cellranger.fast_utils import FilteredBarcodes, GroupedMolecules

if TYPE_CHECKING:
    from cellranger.mro_types.structs import SubsamplingDef

#####################################
# Subsampling types and target depths

# Fixed depths (reads per cell) for subsampling
#   - for targeted gene expression libraries
SUBSAMPLE_TARGETED_FIXED_DEPTHS = (
    100,
    250,
    500,
    1000,
    2500,
    3000,
    5000,
    10000,
    15000,
    20000,
    30000,
    40000,
    50000,
)

#  - for bulk comparisons
SUBSAMPLE_BULK_FIXED_DEPTHS = (
    10_000,
    50_000,
    100_000,
    250_000,
    500_000,
    1_000_000,
    2_500_000,
    5_000_000,
    7_500_000,
    10_000_000,
    50_000_000,
    100_000_000,
    1_000_000_000,
)


#  - for all other libraries
SUBSAMPLE_FIXED_DEPTHS = (1_000, 3_000, 5_000, 10_000, 20_000, 30_000, 50_000)

# Depths for PD CRISPR
SUBSAMPLE_FIXED_DEPTHS_CRISPR_PD = tuple(sorted((*SUBSAMPLE_FIXED_DEPTHS, 500, 2000)))

# Number of additional quantile-based depth targets
SUBSAMPLE_NUM_ADDITIONAL_DEPTHS = 10


RAW_SUBSAMPLE_TYPE = "raw_rpc"
MAPPED_SUBSAMPLE_TYPE = "conf_mapped_barcoded_filtered_bc_rpc"
RAW_CELLS_SUBSAMPLE_TYPE = "raw_barcoded_filtered_bc_rpc"
BULK_SUBSAMPLE_TYPE = "raw_reads"
LIBRARY_SUBSAMPLE_RATES = "library_subsample_rates"


ALL_SUBSAMPLE_TYPES = [RAW_SUBSAMPLE_TYPE, MAPPED_SUBSAMPLE_TYPE]

# Which subsampling to plan for the Gene Expression library type.
GEX_SUBSAMPLING_ALL = "all"
GEX_SUBSAMPLING_RAW_ONLY = "raw_rpc_only"
GEX_SUBSAMPLING_SKIP = "skip"

SUBSAMPLE_TARGET_MODES = [ON_TARGET_SUBSAMPLE, OFF_TARGET_SUBSAMPLE, None]


def get_num_cells_per_library(library_info, filtered_barcodes_csv):  # noqa: ANN001, ANN201
    """Get the number of cell-associated (i.e., filtered) barcodes per library.

    Note:
        We assume cell barcodes are assigned per GEM group, not per library.

    Args:
        library_info (dict): library_info metadata, probably from a MoleculeCounter
        filtered_barcodes_csv (str): path to filtered_barcodes.csv file

    Returns:
        np.array of int: number of cell-associated barcodes per library
    """
    # get number of cells per GEM group
    num_cells_per_gg = FilteredBarcodes(filtered_barcodes_csv).cells_per_gem_group()
    # each library maps to a single gem group
    num_cells_per_lib = np.array(
        [num_cells_per_gg.get(lib["gem_group"], 0) for lib in library_info]
    )
    return num_cells_per_lib


def compute_target_depths(
    max_target: float, num_targets: int
) -> np.ndarray[int, np.dtype[np.int_]]:
    """Construct a list of sorted, unique, integer-valued subsampling depths.

    Generally corresponding to target read pairs per cell.

    Args:
        max_target (float): the largest target depth
        num_targets (int): desired number of targets, including max_target. There
            will be fewer than this many targets in case num_targets > max_target.

    Returns:
        numpy array of int: target subsampling depths (sorted, distinct, nonzero)
    """
    distinct_targets = np.unique(
        np.linspace(start=0, stop=max_target, num=num_targets + 1, dtype=int)
    )
    return distinct_targets[distinct_targets > 0]


def _subsampling_for_depth(  # noqa: PLR0913, PLR0917
    target_depth: int,
    subsample_type: str,
    library_type: str,
    num_cells_per_lib: np.ndarray[int, np.dtype[np.float64]],
    usable_frac_per_lib: np.ndarray[int, np.dtype[np.float64]],
    max_computed_depth: int | None,
    lib_indices: np.ndarray[int, np.dtype[np.int32]],
    raw_reads_per_lib: np.ndarray[int, np.dtype[np.float64]],
    usable_reads_per_lib: np.ndarray[int, np.dtype[np.float64]],
    library_count: int,
) -> SubsamplingDef:
    if subsample_type == BULK_SUBSAMPLE_TYPE:
        target_usable_reads_per_lib = np.full(
            fill_value=target_depth, shape=num_cells_per_lib.shape, dtype=float
        )
    elif subsample_type == MAPPED_SUBSAMPLE_TYPE:
        target_usable_reads_per_lib = target_depth * num_cells_per_lib
    else:
        # convert target raw read depth to usable read depth
        target_usable_reads_per_lib = target_depth * num_cells_per_lib * usable_frac_per_lib

    # compute subsampling rates (frac. of usable reads)
    subsample_rates: np.ndarray[int, np.dtype[np.float64]] = np.zeros(library_count, dtype=float)
    if subsample_type == BULK_SUBSAMPLE_TYPE:
        denominator = raw_reads_per_lib
    else:
        denominator = usable_reads_per_lib

    for index in lib_indices:
        if denominator[index] != 0.0:
            subsample_rates[index] = target_usable_reads_per_lib[index] / denominator[index]

    # for the largest computed (non-default) subsampling depth,
    # make sure we're subsampling the smallest library to rate=1.0
    if target_depth == max_computed_depth:
        max_rate = np.max(subsample_rates)
        if max_rate != 0.0:
            subsample_rates = subsample_rates / max_rate
    # zero out rates that are > 1
    # NOT: On 10/2024 Nigel changed this to no longer run subsampling jobs with rate =0,
    # as it was not clear why we would want this as described in the comments below.
    # This can only apply to the the default subsampling targets,
    # for which we still want to run subsampling jobs with rate=0.
    subsample_rates[subsample_rates > 1.0] = 0.0

    return {
        "library_type": library_type,
        "subsample_type": subsample_type,
        "target_read_pairs_per_cell": int(target_depth),
        LIBRARY_SUBSAMPLE_RATES: list(subsample_rates),
    }


def make_subsamplings(
    subsample_type: str,
    library_info,  # noqa: ANN001
    library_type: str,
    num_cells_per_lib: np.ndarray,
    raw_reads_per_lib: np.ndarray,
    usable_reads_per_lib: np.ndarray,
    fixed_depths: tuple[int, ...],
    num_additional_depths: int,
) -> list[SubsamplingDef]:
    """Create metadata for subsampling jobs of a specified subsampling type.

    (raw or usable reads per cell) and for a specified library type.

    Args:
        subsample_type (str): subsample based on raw, usable, or bulk reads? (raw
            corresponds to raw rpc, usable to confidently mapped transcriptomic rpc,
            and bulk to bulk transcriptomic reads)
        library_info (dict): per-library metadata from MoleculeCounter
        library_type (str): library type to use for subsampling
        num_cells_per_lib (np.array of int): number of filtered barcodes per library
        raw_reads_per_lib (np.array of int): number of raw reads per library
        usable_reads_per_lib (np.array of int): number of usable reads per library
        fixed_depths (tuple of int): fixed subsampling depths (reads per cell)
            to include by default
        num_additional_depths (int): number of subsampling depths to use,
            in addition to the defaults
    Returns:
        list of dict: list of subsampling metadata, each of which is:
            {'library_type': <str>,
             'subsample_type': <str>,
             'target_read_pairs_per_cell': <int>,
             'library_subsample_rates': <np.array of floats>}
    """
    lib_indices = np.array(
        [i for i, lib in enumerate(library_info) if lib["library_type"] == library_type],
        dtype=np.int32,
    )

    # Do casts once up-front, as they're surprisingly expensive.
    num_cells_per_lib = num_cells_per_lib.astype(float)
    raw_reads_per_lib = raw_reads_per_lib.astype(float)
    raw_rppc_per_lib = raw_reads_per_lib / num_cells_per_lib
    usable_reads_per_lib = usable_reads_per_lib.astype(float)
    usable_rppc_per_lib = usable_reads_per_lib / num_cells_per_lib
    # fraction of usable reads per library
    usable_frac_per_lib = usable_reads_per_lib / raw_reads_per_lib

    # Pick a range of target depths that are feasible for all of the given libraries
    if subsample_type == BULK_SUBSAMPLE_TYPE:
        max_target_depth = np.min(raw_reads_per_lib[lib_indices])
    else:
        max_target_depth = np.min(
            (
                raw_rppc_per_lib
                if subsample_type in (RAW_SUBSAMPLE_TYPE, RAW_CELLS_SUBSAMPLE_TYPE)
                else usable_rppc_per_lib
            )[lib_indices]
        )
    computed_depths = compute_target_depths(max_target_depth, num_additional_depths)
    # make note of the maximum after rounding
    # N.B. computed_depths is empty if max_target_depth is less than 1 read pair per cell.
    # This might happen if there are very few usable reads for this library type.
    max_computed_depth = np.max(computed_depths) if len(computed_depths) > 0 else None
    target_depths: np.ndarray[int, np.dtype[np.int_]] = np.concatenate(
        [computed_depths, fixed_depths], dtype=int
    )
    target_depths.sort()
    target_depths = np.unique(target_depths)
    return [
        _subsampling_for_depth(
            target_depth,
            subsample_type,
            library_type,
            num_cells_per_lib,
            usable_frac_per_lib,
            max_computed_depth,
            lib_indices,
            raw_reads_per_lib,
            usable_reads_per_lib,
            len(library_info),
        )
        for target_depth in target_depths
    ]


def construct_all_subsamplings(
    molecule_info_h5: str,
    filtered_barcodes_csv: str,
    /,
    *,
    is_pd: bool = False,
    is_targeted: bool = False,
    include_bulk: bool = True,
    gex_subsampling: str = GEX_SUBSAMPLING_ALL,
) -> list[SubsamplingDef]:
    """Construct subsampling metadata for a range of target read depths,.

    both raw reads per cell and usable reads per cell.

    Args:
        molecule_info_h5: path to molecule_info.h5 file
        filtered_barcodes_csv: path to filtered_barcodes.csv file
        is_targeted: when subsampling to usable reads per cell,
            also restrict to on-target reads. Defaults to False.
        include_bulk: include subsampling based on bulk read counts,
            ignoring the number of cells. Does not apply to targeted GEX libraries.
            Defaults to True.
        is_pd: Is PD
        gex_subsampling: Which subsampling to plan for the Gene Expression library type:
            GEX_SUBSAMPLING_ALL plans every subsample type, GEX_SUBSAMPLING_RAW_ONLY plans only
            the raw reads per cell subsampling, and GEX_SUBSAMPLING_SKIP plans none.

    Returns:
        list of dict: metadata for subsampling job, produced by make_subsamplings
            and consumed by run_subsampling
    """
    subsamplings: list[SubsamplingDef] = []
    # Get required info from the mol info
    with cr_mc.MoleculeCounter.open(molecule_info_h5, "r", load_feature_ref=False) as mc:
        library_info = mc.library_info
        num_cells_per_lib = get_num_cells_per_library(library_info, filtered_barcodes_csv)

        if not is_targeted:
            usable_reads_per_lib = np.array(mc.get_usable_read_pairs_per_library())
        else:
            usable_reads_per_lib = np.array(mc.get_on_target_usable_read_pairs_per_library())

        transcriptomic_reads_per_lib = np.array(mc.get_transcriptomic_read_pairs_per_library())

        if num_cells_per_lib.sum() == 0:
            return subsamplings

        assert library_info is not None
        for library_type in rna_library.sorted_library_types(library_info):
            if (
                library_type == rna_library.GENE_EXPRESSION_LIBRARY_TYPE
                and gex_subsampling == GEX_SUBSAMPLING_SKIP
            ):
                continue
            libraries = [l for l in library_info if l["library_type"] == library_type]  # noqa: E741
            is_targeted_gex = library_type == rna_library.GENE_EXPRESSION_LIBRARY_TYPE and any(
                rna_library.has_target_set(lib) for lib in libraries
            )
            if is_targeted_gex:
                subsample_types = copy(ALL_SUBSAMPLE_TYPES)
            else:
                subsample_types = copy(ALL_SUBSAMPLE_TYPES)
                if include_bulk:
                    subsample_types += [BULK_SUBSAMPLE_TYPE]

            # Only add raw_cells subsampling if the relevant metrics are available
            try:
                _ = np.array(mc.get_read_pairs_in_filtered_barcodes_per_library())
                subsample_types += [RAW_CELLS_SUBSAMPLE_TYPE]
            except ValueError:
                pass

            if (
                library_type == rna_library.GENE_EXPRESSION_LIBRARY_TYPE
                and gex_subsampling == GEX_SUBSAMPLING_RAW_ONLY
            ):
                subsample_types = [RAW_SUBSAMPLE_TYPE]

            for subsample_type in subsample_types:
                if subsample_type == RAW_CELLS_SUBSAMPLE_TYPE:
                    raw_reads_per_lib = np.array(
                        mc.get_read_pairs_in_filtered_barcodes_per_library()
                    )
                else:
                    raw_reads_per_lib = np.array(mc.get_raw_read_pairs_per_library())

                if is_targeted_gex:
                    fixed_depths = SUBSAMPLE_TARGETED_FIXED_DEPTHS
                elif is_pd and library_type == rna_library.CRISPR_LIBRARY_TYPE:
                    fixed_depths = SUBSAMPLE_FIXED_DEPTHS_CRISPR_PD
                elif subsample_type == BULK_SUBSAMPLE_TYPE:
                    fixed_depths = SUBSAMPLE_BULK_FIXED_DEPTHS
                else:
                    fixed_depths = SUBSAMPLE_FIXED_DEPTHS

                subsampling_usable_reads_per_lib = (
                    transcriptomic_reads_per_lib
                    if subsample_type == BULK_SUBSAMPLE_TYPE
                    else usable_reads_per_lib
                )

                subsamplings.extend(
                    make_subsamplings(
                        subsample_type,
                        library_info,
                        library_type,
                        num_cells_per_lib,
                        raw_reads_per_lib,
                        subsampling_usable_reads_per_lib,
                        fixed_depths,
                        SUBSAMPLE_NUM_ADDITIONAL_DEPTHS,
                    )
                )

    return subsamplings


class SubsampleDataDict(TypedDict):
    """The tallies of the subsampling tasks over all the cells, joined from the chunks.

    The first axis of every array is the subsampling task, in the order of the `subsample_info`,
    and the second axis is the genome, where the genome "" is all the genomes.
    """

    umis_per_bc: np.ndarray[tuple[int, int, int], np.dtype[np.int64]]
    """The UMIs of each cell, indexed by `[task, genome, cell]`.

    A UMI is a molecule with a nonzero subsampled read count. A bulk task has no cells, and
    gives every cell the tally of all the molecules.
    """
    features_det_per_bc: np.ndarray[tuple[int, int, int], np.dtype[np.int64]]
    """The number of features detected in each cell, indexed by `[task, genome, cell]`."""
    read_pairs_per_bc: np.ndarray[tuple[int, int, int], np.dtype[np.int64]]
    """The subsampled read pairs of each cell, indexed by `[task, genome, cell]`."""
    read_pairs: np.ndarray[tuple[int, int], np.dtype[np.int64]]
    """The subsampled read pairs of all the barcodes, indexed by `[task, genome]`."""
    umis: np.ndarray[tuple[int, int], np.dtype[np.int64]]
    """The UMIs of all the barcodes, indexed by `[task, genome]`."""
    lib_type_genome_any_reads: np.ndarray[tuple[int, int], np.dtype[np.bool_]]
    """Whether any molecule has reads, indexed by `[library type, genome]`."""
    total_features_det: np.ndarray[tuple[int, int, int], np.dtype[np.bool_]]
    """Whether each feature is detected in any cell, indexed by `[task, genome, feature]`.

    For a bulk task, it is whether the feature is detected in any molecule.
    """


class InvalidSubsamplingRateError(ValueError):
    """A subsampling rate of a library with molecules is below zero or above one."""

    def __init__(self) -> None:
        super().__init__("subsampling probabilities cannot be < 0 or > 1")


@dataclass(frozen=True)
class SubsampleTaskTally:
    """The tallies of one subsampling task over the molecules of one chunk.

    The per-cell arrays have a column for each cell of `SubsampleChunk.cell_ids`, or only one
    column for a bulk task, which tallies all the molecules as one barcode.
    """

    is_bulk: bool
    """Whether the task tallies all the molecules as one barcode."""
    umis_per_cell: np.ndarray[tuple[int, int], np.dtype[np.int64]]
    """The UMIs of each cell, indexed by `[genome, column]`."""
    read_pairs_per_cell: np.ndarray[tuple[int, int], np.dtype[np.int64]]
    """The subsampled read pairs of each cell, indexed by `[genome, column]`."""
    features_per_cell: np.ndarray[tuple[int, int], np.dtype[np.int64]]
    """The number of features detected in each cell, indexed by `[genome, column]`."""
    features_detected: np.ndarray[tuple[int, int], np.dtype[np.bool_]]
    """Whether each feature is detected, indexed by `[genome, feature]`."""
    read_pairs: np.ndarray[tuple[int], np.dtype[np.int64]]
    """The subsampled read pairs of all the barcodes, indexed by `[genome]`."""
    umis: np.ndarray[tuple[int], np.dtype[np.int64]]
    """The UMIs of all the barcodes, indexed by `[genome]`."""

    @staticmethod
    def empty(
        is_bulk: bool, num_genomes: int, num_columns: int, num_features: int
    ) -> SubsampleTaskTally:
        """The tallies of a task that does not subsample any molecule."""
        per_cell = np.zeros((num_genomes, 1 if is_bulk else num_columns), np.int64)
        return SubsampleTaskTally(
            is_bulk=is_bulk,
            umis_per_cell=per_cell,
            read_pairs_per_cell=per_cell.copy(),
            features_per_cell=per_cell.copy(),
            features_detected=np.zeros((num_genomes, num_features), np.bool_),
            read_pairs=np.zeros(num_genomes, np.int64),
            umis=np.zeros(num_genomes, np.int64),
        )


@dataclass(frozen=True)
class SubsampleChunk:
    """The tallies of the subsampling tasks over the molecules of one chunk of a molecule info.

    A chunk only has columns for the cells that have molecules in it. `join_metrics` adds the
    chunks together, into the tallies over all the cells.
    """

    num_cells: int
    """The number of cell-associated barcodes of all the chunks."""
    cell_ids: np.ndarray[tuple[int], np.dtype[np.int64]]
    """The sorted indices among all the cells of the cells that have molecules in this chunk.

    Column `j` of the per-cell tallies of a task that is not bulk is the cell `cell_ids[j]`.
    """
    lib_type_genome_any_reads: np.ndarray[tuple[int, int], np.dtype[np.bool_]]
    """Whether any molecule has reads, indexed by `[library type, genome]`."""
    num_features: int
    """The number of features, which is the width of `features_detected` of every task."""
    tasks: list[SubsampleTaskTally]
    """The tallies of each task, in the order of the `subsample_info`."""

    def umis_per_cell(self, task_idx: int, genome_idx: int) -> np.ndarray[tuple[int], np.dtype]:
        """The UMIs of every cell of all the chunks, which is zero for cells not in this chunk."""
        task = self.tasks[task_idx]
        umis = np.zeros(self.num_cells, np.int64)
        self._add_per_cell(umis, task.is_bulk, task.umis_per_cell[genome_idx])
        return umis

    def new_totals(self) -> SubsampleDataDict:
        """Empty tallies over all the cells, of the shapes of the tasks of this chunk."""
        num_tasks = len(self.tasks)
        num_genomes = self.lib_type_genome_any_reads.shape[1]
        shape = (num_tasks, num_genomes, self.num_cells)
        return {
            "umis_per_bc": np.zeros(shape, np.int64),
            "features_det_per_bc": np.zeros(shape, np.int64),
            "read_pairs_per_bc": np.zeros(shape, np.int64),
            "read_pairs": np.zeros((num_tasks, num_genomes), np.int64),
            "umis": np.zeros((num_tasks, num_genomes), np.int64),
            "lib_type_genome_any_reads": np.zeros_like(self.lib_type_genome_any_reads),
            "total_features_det": np.zeros((num_tasks, num_genomes, self.num_features), np.bool_),
        }

    def add_to(self, totals: SubsampleDataDict) -> None:
        """Add the tallies of this chunk to the tallies over all the cells."""
        totals["lib_type_genome_any_reads"] |= self.lib_type_genome_any_reads
        for i, task in enumerate(self.tasks):
            for key, per_cell in (
                ("umis_per_bc", task.umis_per_cell),
                ("features_det_per_bc", task.features_per_cell),
                ("read_pairs_per_bc", task.read_pairs_per_cell),
            ):
                self._add_per_cell(totals[key][i], task.is_bulk, per_cell)
            totals["read_pairs"][i] += task.read_pairs
            totals["umis"][i] += task.umis
            totals["total_features_det"][i] |= task.features_detected

    def _add_per_cell(self, total: np.ndarray, is_bulk: bool, per_cell: np.ndarray) -> None:
        """Add the per-cell tally of a task to `total`, whose last axis is every cell."""
        if is_bulk:
            # Every barcode of a bulk task is the same one barcode.
            total += per_cell
        else:
            total[..., self.cell_ids] += per_cell


@dataclass(frozen=True)
class MoleculeColumns:
    """The columns of the molecules of a chunk of a molecule info, sorted by gem group and barcode."""

    library_idx: np.ndarray[tuple[int], np.dtype[np.integer]]
    feature_idx: np.ndarray[tuple[int], np.dtype[np.uint32]]
    genome_idx: np.ndarray[tuple[int], np.dtype[np.uint16]]
    """The index of the genome of the feature of each molecule."""
    read_pairs: np.ndarray[tuple[int], np.dtype[np.integer]]
    gem_group: np.ndarray[tuple[int], np.dtype[np.integer]]
    barcode_idx: np.ndarray[tuple[int], np.dtype[np.integer]]
    """The index of the barcode of each molecule among the barcodes of the molecule info."""

    def barcode_group_starts(self) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
        """Find the runs of molecules of the same gem group and barcode.

        Returns:
            The start of each run followed by the number of molecules, or `[0]` when there are
            none.
        """
        return _group_starts((self.gem_group, self.barcode_idx))


@dataclass(frozen=True)
class ChunkMolecules:
    """The molecules of a chunk of a molecule info, and what is needed to tally them."""

    columns: MoleculeColumns
    barcodes: np.ndarray[tuple[int], np.dtype[np.bytes_]]
    """The sequences of a range of the barcodes of the molecule info, from `barcode_offset`.

    The barcode of molecule `i` is `barcodes[columns.barcode_idx[i] - barcode_offset]`.
    """
    genomes: list[str]
    """The genomes of the molecule info, which includes "" for all the genomes."""
    num_features: int
    lib_type_genome_any_reads: np.ndarray[tuple[int, int], np.dtype[np.bool_]]
    """Whether any molecule of the chunk has reads, indexed by `[library type, genome]`."""
    barcode_offset: int = 0
    """The index in the molecule info of the first barcode of `barcodes`."""


def _group_starts(keys: tuple[np.ndarray, ...]) -> np.ndarray[tuple[int], np.dtype[np.int64]]:
    """Find the runs of molecules with equal keys.

    Returns:
        The start of each run followed by the number of molecules, or `[0]` when there are none.
    """
    num_molecules = len(keys[0])
    if num_molecules == 0:
        return np.zeros(1, dtype=np.int64)
    key_changes = np.logical_or.reduce(
        tuple(np.concatenate(([1], np.diff(key))) != 0 for key in keys)
    )
    return np.append(np.flatnonzero(key_changes), num_molecules).astype(np.int64)


def _subsample_mode(task: SubsamplingDef) -> str:
    return {BULK_SUBSAMPLE_TYPE: "bulk", RAW_CELLS_SUBSAMPLE_TYPE: "raw_cells"}.get(
        task["subsample_type"], "cells"
    )


class _TaskTallier:
    """Tallies subsampling tasks over the molecules of one chunk."""

    def __init__(self, molecules: ChunkMolecules, filtered_barcodes: FilteredBarcodes) -> None:
        self.molecules = molecules
        columns = molecules.columns
        group_starts = columns.barcode_group_starts()
        first_molecules = group_starts[:-1]
        # The cell-associated barcodes of each genome, numbered by the cells of this chunk.
        cells = filtered_barcodes.cell_indices(
            molecules.barcodes[
                columns.barcode_idx[first_molecules] - molecules.barcode_offset
            ].tolist(),
            columns.gem_group[first_molecules].astype(np.uint16),
            molecules.genomes,
        )
        self.cell_ids, chunk_cells = np.unique(cells[cells >= 0], return_inverse=True)
        cells[cells >= 0] = chunk_cells.reshape(-1)
        self.barcode_groups = GroupedMolecules(
            columns.feature_idx, columns.genome_idx, group_starts, cells, molecules.num_features
        )
        # A bulk task has one group of all the molecules, and one column.
        self.bulk_groups = GroupedMolecules(
            columns.feature_idx,
            columns.genome_idx,
            _group_starts((np.zeros(len(columns.read_pairs), dtype=np.uint8),)),
            np.zeros((1, len(molecules.genomes)), dtype=np.int64),
            molecules.num_features,
        )
        self.libraries_of_molecules = np.flatnonzero(np.bincount(columns.library_idx))

    def empty_tally(self, task: SubsamplingDef) -> SubsampleTaskTally:
        """The tallies of a task that does not subsample any molecule."""
        return SubsampleTaskTally.empty(
            task["subsample_type"] == BULK_SUBSAMPLE_TYPE,
            len(self.molecules.genomes),
            len(self.cell_ids),
            self.molecules.num_features,
        )

    def tally(self, task: SubsamplingDef) -> SubsampleTaskTally:
        """Subsample the molecules for a task, and tally them by barcode."""
        print(f"subsampling task: {task}")
        is_bulk = task["subsample_type"] == BULK_SUBSAMPLE_TYPE
        columns = self.molecules.columns
        rates_per_library = np.array(task[LIBRARY_SUBSAMPLE_RATES], dtype=np.float64)
        rates_of_molecules = rates_per_library[self.libraries_of_molecules]
        if np.count_nonzero(rates_per_library) == 0 or np.isnan(rates_of_molecules).any():
            # A NaN rate means that the library subsample rates contain Nones: subsampling cannot
            # be done.
            return self.empty_tally(task)
        if np.any(rates_of_molecules < 0) or np.any(rates_of_molecules > 1):
            raise InvalidSubsamplingRateError

        # Every task draws from the same seed.
        draws = np.random.RandomState(1).binomial(
            columns.read_pairs, rates_per_library[columns.library_idx]
        )
        groups = self.bulk_groups if is_bulk else self.barcode_groups
        umis_per_cell, read_pairs_per_cell, features_per_cell, detected, read_pairs, umis = (
            groups.tally(_subsample_mode(task), draws)
        )
        return SubsampleTaskTally(
            is_bulk=is_bulk,
            umis_per_cell=umis_per_cell,
            read_pairs_per_cell=read_pairs_per_cell,
            features_per_cell=features_per_cell,
            features_detected=detected,
            read_pairs=read_pairs,
            umis=umis,
        )


def subsample_chunk(
    subsample_info: Collection[SubsamplingDef],
    molecules: ChunkMolecules,
    filtered_barcodes: FilteredBarcodes,
    num_threads: int,
) -> SubsampleChunk:
    """Subsample the molecules of a chunk, and tally them by barcode.

    The tasks run on threads, and each draws its own subsampled read counts from numpy, so that
    the tallies equal those of the per-barcode loop of earlier versions. Only the draws of the tasks
    that are running exist at once.
    """
    tallier = _TaskTallier(molecules, filtered_barcodes)
    with ThreadPoolExecutor(max_workers=num_threads) as executor:
        tasks = list(executor.map(tallier.tally, subsample_info))
    return SubsampleChunk(
        num_cells=filtered_barcodes.num_cells(),
        cell_ids=tallier.cell_ids.astype(np.int64),
        lib_type_genome_any_reads=molecules.lib_type_genome_any_reads,
        num_features=molecules.num_features,
        tasks=tasks,
    )


def _genome_idx_of_features(
    mc: cr_mc.MoleculeCounter, genomes: list[str]
) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
    """Find the index of the genome of each feature of the molecule info."""
    genome_to_int = {g: i for i, g in enumerate(genomes)}
    assert mc.feature_reference is not None
    return np.fromiter(
        (
            genome_to_int[f.tags.get(rna_feature_ref.GENOME_FEATURE_TAG, "")]
            for f in mc.feature_reference.feature_defs
        ),
        dtype=int,
    )


def _lib_type_genome_any_reads(
    mc: cr_mc.MoleculeCounter, columns: MoleculeColumns, num_genomes: int
) -> np.ndarray[tuple[int, int], np.dtype[np.bool_]]:
    """Determine which (library type, genome) pairs have any associated reads."""
    assert mc.library_info is not None
    lib_types = rna_library.sorted_library_types(mc.library_info)
    lib_type_to_int = {lib_type: i for i, lib_type in enumerate(lib_types)}
    lib_idx_to_lib_type_idx: np.ndarray[int, np.dtype[np.int64]] = np.fromiter(
        (lib_type_to_int[lib["library_type"]] for lib in mc.library_info), dtype=np.int64
    )
    has_reads = columns.read_pairs > 0
    lib_genome_any_reads = (
        np.bincount(
            columns.library_idx[has_reads].astype(np.int64) * num_genomes
            + columns.genome_idx[has_reads],
            minlength=len(mc.library_info) * num_genomes,
        ).reshape(len(mc.library_info), num_genomes)
        > 0
    )
    lib_type_genome_any_reads = np.zeros((len(lib_types), num_genomes), dtype=bool)
    for lib_idx, genome_idx in np.argwhere(lib_genome_any_reads):
        lib_type_genome_any_reads[lib_idx_to_lib_type_idx[lib_idx], genome_idx] = True
    return lib_type_genome_any_reads


def load_chunk_molecules(
    mc: cr_mc.MoleculeCounter,
    feature_indices: Collection[int] | None,
    chunk_start: int,
    chunk_len: int,
) -> ChunkMolecules:
    """Load a chunk of the molecules of an open molecule info.

    Args:
        mc: An open MoleculeCounter.
        feature_indices: indices of filtered features, or None to keep every feature
        chunk_start: integer chunk start
        chunk_len: integer chunk len
    """
    chunk = slice(int(chunk_start), int(chunk_start) + int(chunk_len))
    columns = {
        name: mc.get_column_lazy(name)[chunk]
        for name in ("library_idx", "count", "gem_group", "barcode_idx", "feature_idx")
    }
    if feature_indices is not None:
        # subset molecules to targeted panel for each library
        mask = np.isin(columns["feature_idx"], np.array(feature_indices, dtype=np.int64))
        columns = {name: column[:][mask] for name, column in columns.items()}

    genomes = mc.get_genomes_with_empty_string()
    genome_idx_of_features = _genome_idx_of_features(mc, genomes)
    molecule_columns = MoleculeColumns(
        library_idx=columns["library_idx"],
        feature_idx=columns["feature_idx"].astype(np.uint32, copy=False),
        genome_idx=genome_idx_of_features[columns["feature_idx"]].astype(np.uint16),
        read_pairs=columns["count"],
        gem_group=columns["gem_group"],
        barcode_idx=columns["barcode_idx"],
    )
    # Read only the range of barcodes of these molecules, because a molecule info may have far
    # more barcodes than one chunk has molecules.
    barcode_idx = molecule_columns.barcode_idx
    first_barcode = int(barcode_idx.min()) if len(barcode_idx) > 0 else 0
    end_barcode = int(barcode_idx.max()) + 1 if len(barcode_idx) > 0 else 0
    return ChunkMolecules(
        columns=molecule_columns,
        barcodes=mc.get_ref_column_lazy("barcodes")[first_barcode:end_barcode],
        genomes=genomes,
        num_features=len(genome_idx_of_features),
        lib_type_genome_any_reads=_lib_type_genome_any_reads(mc, molecule_columns, len(genomes)),
        barcode_offset=first_barcode,
    )


def run_subsampling(
    molecule_info_h5: str,
    subsample_info: Collection[SubsamplingDef],
    filtered_barcodes_csv: str,
    feature_indices: Collection[int] | None,
    chunk_start: int,
    chunk_len: int,
    num_threads: int = 1,
) -> SubsampleChunk:
    """Runs a subsampling chunk, and tallies the molecules by barcode.

    Args:
        molecule_info_h5: Path to a MoleculeCounter file.
        subsample_info: A subsampling produced by make_subsamplings
        filtered_barcodes_csv: A CSV of filtered (cell) barcodes
        feature_indices: indices of filtered features
        chunk_start: integer chunk start
        chunk_len: integer chunk len
        num_threads: number of subsampling tasks to run at once

    Returns:
        The tallies of the chunk, whose per-cell arrays only have the cells of this chunk.
    """
    with cr_mc.MoleculeCounter.open(molecule_info_h5, "r") as mc:
        molecules = load_chunk_molecules(mc, feature_indices, chunk_start, chunk_len)
    return subsample_chunk(
        subsample_info, molecules, FilteredBarcodes(filtered_barcodes_csv), num_threads
    )


def make_metric_name(  # noqa: ANN201
    name,  # noqa: ANN001
    library_type,  # noqa: ANN001
    genome,  # noqa: ANN001
    ss_type,  # noqa: ANN001
    ss_depth,  # noqa: ANN001
    target_mode,  # noqa: ANN001
):
    """Build the composite metric name from its library type, genome, subsampling type/depth, and target mode."""
    lt_prefix = rna_library.get_library_type_metric_prefix(library_type)
    assert target_mode in SUBSAMPLE_TARGET_MODES
    target_suffix = "" if target_mode is None else ("_" + target_mode)
    return f"{lt_prefix}{genome}_{ss_type}_{ss_depth}_{name}{target_suffix}"


def compute_dup_frac(read_pairs, umis):  # noqa: ANN001, ANN201
    return tk_stats.robust_divide(read_pairs - umis, read_pairs) if read_pairs > 0 else 0.0


def join_metrics(metrics: list[str]) -> SubsampleDataDict | dict[str, Never]:
    """Join together the chunks of `run_subsampling` into the tallies over all the cells.

    :param metrics: list of pickle files of `SubsampleChunk`
    :return: joined dictionary, which is empty if there are no chunks
    """
    totals: SubsampleDataDict | None = None
    for m in metrics:
        with open_maybe_gzip(m, "rb") as f:
            chunk: SubsampleChunk = pickle.load(f)  # noqa: S301
        if totals is None:
            totals = chunk.new_totals()
        chunk.add_to(totals)
    return {} if totals is None else totals


def calculate_subsampling_metrics(  # noqa: ANN201  # pylint: disable=too-many-locals
    data,  # noqa: ANN001
    molecule_info_h5,  # noqa: ANN001
    filtered_barcodes_csv,  # noqa: ANN001
    subsample_info,  # noqa: ANN001
    target_mode,  # noqa: ANN001
):
    """Calculate subsampling metrics (summary) from a joined data structure from run_subsampling.

    :param data: A merged dictionary of data from run_subsampling
    :param molecule_info_h5: path to a MoleculeInfo file
    :param filtered_barcodes_csv: path to a list of cell barcodes
    :param subsample_info: subsampling info produced by construct_all_subsamplings
    :param target_mode: String of target mode for metrics suffix.
        Must be one of constants.SUBSAMPLE_TARGET_MODES
    :return: dict (JSON) metrics
    """
    # Compute metrics for each subsampling rate
    summary = {}

    with cr_mc.MoleculeCounter.open(molecule_info_h5, "r") as mc:
        genomes = mc.get_genomes_with_empty_string()
        assert mc.library_info is not None
        lib_types = rna_library.sorted_library_types(mc.library_info)
        lib_type_map = {lt: idx for (idx, lt) in enumerate(lib_types)}
        assert mc.feature_reference is not None
        num_target_features = mc.feature_reference.count_target_feature_indices()

    filtered_barcodes = FilteredBarcodes(filtered_barcodes_csv)

    for i, task in enumerate(subsample_info):
        lib_type = task["library_type"]
        lib_type_idx = lib_type_map[lib_type]
        ss_type = task["subsample_type"]
        ss_depth = task["target_read_pairs_per_cell"]

        if rna_library.has_genomes(lib_type):
            genome_ints = list(range(data["umis_per_bc"].shape[1]))
        else:
            genome_ints = [0]

        # Per-genome metrics
        for g in genome_ints:
            if not data["lib_type_genome_any_reads"][lib_type_idx, g]:
                continue
            genome = genomes[g]

            # Only compute on cell-associated barcodes for this genome.
            # This only matters when there are multiple genomes present.
            cell_inds = filtered_barcodes.sorted_barcode_indices(genome)

            mean_reads_per_cell = np.mean(data["read_pairs_per_bc"][i, g, cell_inds])
            summary[
                make_metric_name(
                    "subsampled_filtered_bcs_mean_read_counts",
                    lib_type,
                    genome,
                    ss_type,
                    ss_depth,
                    target_mode,
                )
            ] = mean_reads_per_cell

            median_reads_per_cell = np.median(data["read_pairs_per_bc"][i, g, cell_inds])
            summary[
                make_metric_name(
                    "subsampled_filtered_bcs_median_read_counts",
                    lib_type,
                    genome,
                    ss_type,
                    ss_depth,
                    target_mode,
                )
            ] = median_reads_per_cell

            median_umis_per_cell = np.median(data["umis_per_bc"][i, g, cell_inds])
            summary[
                make_metric_name(
                    "subsampled_filtered_bcs_median_counts",
                    lib_type,
                    genome,
                    ss_type,
                    ss_depth,
                    target_mode,
                )
            ] = median_umis_per_cell

            mean_umis_per_cell = np.mean(data["umis_per_bc"][i, g, cell_inds])
            summary[
                make_metric_name(
                    "subsampled_filtered_bcs_mean_counts",
                    lib_type,
                    genome,
                    ss_type,
                    ss_depth,
                    target_mode,
                )
            ] = mean_umis_per_cell

            if ss_type == BULK_SUBSAMPLE_TYPE:
                # if bulk, count total number of genes detected at that ss_rate
                median_features_per_cell = np.count_nonzero(data["total_features_det"][i, g])
                mean_features_per_cell = median_features_per_cell
            else:
                median_features_per_cell = np.median(data["features_det_per_bc"][i, g, cell_inds])
                mean_features_per_cell = np.mean(data["features_det_per_bc"][i, g, cell_inds])
            summary[
                make_metric_name(
                    "subsampled_filtered_bcs_median_unique_genes_detected",
                    lib_type,
                    genome,
                    ss_type,
                    ss_depth,
                    target_mode,
                )
            ] = median_features_per_cell
            summary[
                make_metric_name(
                    "subsampled_filtered_bcs_mean_unique_genes_detected",
                    lib_type,
                    genome,
                    ss_type,
                    ss_depth,
                    target_mode,
                )
            ] = mean_features_per_cell

            dup_frac = compute_dup_frac(data["read_pairs"][i, g], data["umis"][i, g])
            summary[
                make_metric_name(
                    "subsampled_duplication_frac",
                    lib_type,
                    genome,
                    ss_type,
                    ss_depth,
                    target_mode,
                )
            ] = dup_frac

            # fraction of targeted genes detected
            if target_mode is not None and target_mode == ON_TARGET_SUBSAMPLE:
                num_target_features_detected = np.count_nonzero(data["total_features_det"][i, g])
                summary[
                    make_metric_name(
                        "subsampled_frac_targeted_genes_detected",
                        lib_type,
                        genome,
                        ss_type,
                        ss_depth,
                        target_mode,
                    )
                ] = np.divide(num_target_features_detected, float(num_target_features))

        # Whole-dataset duplication frac
        all_read_pairs = np.sum(data["read_pairs"][i, :])
        all_umis = np.sum(data["umis"][i, :])
        dup_frac = compute_dup_frac(all_read_pairs, all_umis)
        summary[
            make_metric_name(
                "subsampled_duplication_frac",
                lib_type,
                rna_library.MULTI_REFS_PREFIX,
                ss_type,
                ss_depth,
                target_mode,
            )
        ] = dup_frac
    return summary


def parse_subsample_summary(
    summary,  # noqa: ANN001
    suffix=None,  # noqa: ANN001
    prefix=None,  # noqa: ANN001
    include_mean=True,  # noqa: ANN001
) -> pd.DataFrame:
    """Convenience function.

    Args:
        summary (dict): loaded JSON, as produced by calculate_subsampling_metrics
        suffix (str, optional): subsampling metric suffix
        prefix (sre, optional): subsampling metric prefix
        include_mean (bool, optional): Include mean UMIs and genes per barcode. Defaults to True.

    Returns:
        pd.DataFrame: subsampling metrics
    """
    munged_data = []
    names = [
        "Mean reads per cell",
        "Median reads per cell",
        "Median UMIs per cell",
        "Median genes per cell",
    ]
    if include_mean:
        names.extend(["Mean UMIs per cell", "Mean genes per cell"])
    metrics = [
        "subsampled_filtered_bcs_mean_read_counts",
        "subsampled_filtered_bcs_median_read_counts",
        "subsampled_filtered_bcs_median_counts",
        "subsampled_filtered_bcs_median_unique_genes_detected",
    ]
    if include_mean:
        metrics.extend(
            [
                "subsampled_filtered_bcs_mean_counts",
                "subsampled_filtered_bcs_mean_unique_genes_detected",
            ]
        )
    if suffix is not None:
        metrics = [f"{x}_{suffix}" for x in metrics]
    for name, metric in zip(names, metrics, strict=False):
        keys = [x for x in summary if metric in x and MAPPED_SUBSAMPLE_TYPE in x]
        if prefix is not None:
            keys = [x for x in keys if x.startswith(prefix)]
        ss_target = [int(x.split(metric)[0].rsplit("_", 2)[1]) for x in keys]
        data = [summary[x] for x in keys]
        for target, val in zip(ss_target, data, strict=False):
            munged_data.append([target, val, name])
    df = pd.DataFrame(munged_data, columns=["target", "val", "name"])
    df = df.pivot(index="target", columns="name", values="val").astype(int)  # noqa: PD010
    # remove rows that are all 0s
    df = df[(df != 0).any(axis=1)]
    # handle the case where all subsamplings were skipped due to super low coverage
    if df.shape == (0, 0):
        df = pd.DataFrame(columns=names)
    df.index.name = "Target mean reads per cell"
    if prefix is not None:
        df["genome"] = prefix
    return df


def get_selected_task_indices(
    ss_tasks,  # noqa: ANN001
    filter_library_type=None,  # noqa: ANN001
    filter_subsample_type=None,  # noqa: ANN001
    filter_target_read_pairs=None,  # noqa: ANN001
) -> list[int]:
    """Parse through subsample info to extract task indices of interest that match filters.

    Args:
        ss_tasks (list): list of subsamplings, as generated by construct_all_subsamplings
        filter_library_type (list): list of library types to filter by (or None)
        filter_subsample_type (list): list of subsample types to filter by (or None)
        filter_target_read_pairs (list): list of subsample depths to filter by (or None)

    Returns:
        task_indices (list): list of indices that correspond to the tasks of interest
    """
    task_indices = []
    for task_idx, task_ss_info in enumerate(ss_tasks):
        if (
            filter_library_type is not None
            and task_ss_info["library_type"] not in filter_library_type
        ):
            continue
        if (
            filter_subsample_type is not None
            and task_ss_info["subsample_type"] not in filter_subsample_type
        ):
            continue
        if (
            filter_target_read_pairs is not None
            and task_ss_info["target_read_pairs_per_cell"] not in filter_target_read_pairs
        ):
            continue
        task_indices.append(task_idx)
    return task_indices
