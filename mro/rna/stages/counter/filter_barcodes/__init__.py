# Copyright (c) 2021 10X Genomics, Inc. All rights reserved.
#
"""Identify partitions that contain cells."""

from __future__ import annotations

import dataclasses
import json
import os
from collections import defaultdict
from typing import TYPE_CHECKING, Any, NamedTuple

import martian
import numpy as np
import pandas as pd
from six import ensure_binary, ensure_str

from cellranger.cell_barcodes import InvalidCellBarcode
from cellranger.cell_calling import phase_timer
from cellranger.cell_calling_helpers import (
    CellCalling,
    FilterMethod,
    HighOccupancyGemSummary,
    MetricGroups,
    apply_global_minimum_umis_threshold,
    apply_mitochondrial_threshold,
    call_additional_cells,
    call_initial_cells,
    combine_initial_metrics,
    find_cells_with_zero_targeted_counts,
    get_emptydrops_minimum_umis,
    get_filter_method_from_string,
    get_filter_method_name,
    get_force_cells,
    get_global_minimum_umis,
    get_max_mito_percent,
    get_recovered_cells,
    remove_antibody_antigen_aggregates,
    remove_bcs_from_high_occupancy_gems,
    remove_cells_with_zero_targeted_counts,
)
from cellranger.chemistry import CHEMISTRY_DESCRIPTION_FIELD, get_primary_chemistry_def
from cellranger.constants import DEFAULT_RECOVERED_CELLS_PER_GEM_GROUP
from cellranger.csv_utils import (
    combine_csv,
    write_filtered_barcodes,
    write_isotype_normalization_csv,
)
from cellranger.fast_utils import MultiGraph, load_filtered_bcs_groups, save_filtered_bcs_groups
from cellranger.feature.antibody.analysis import (
    FRACTION_CORRECTED_READS,
    FRACTION_SAMPLE_READS,
    FRACTION_TOTAL_READS,
    augment_correction_table_with_read_fraction,
    load_correction_table,
    load_correction_table_for_probe_barcodes,
)
from cellranger.matrix import DEFAULT_DATA_DTYPE, CountMatrix, make_matrix_attrs_count
from cellranger.metrics import BarcodeFilterResults
from cellranger.read_level_multiplexing import get_overhang_bc_defn, get_sample_tag_barcodes
from cellranger.rna.library import (
    ANTIBODY_LIBRARY_TYPE,
    ANTIGEN_LIBRARY_TYPE,
    GENE_EXPRESSION_LIBRARY_TYPE,
    MULTIPLEXING_LIBRARY_TYPE,
)
from cellranger.rna.matrix import save_mex
from cellranger.targeted.rtl_multiplexing import get_probe_bc_defn
from tenkit.safe_json import dump_numpy

if TYPE_CHECKING:
    from collections.abc import Mapping

    import cellranger.mro_types.filetypes as mro_filetypes
    import cellranger.mro_types.structs as mro_structs

PROBE_BC_SAMPLE_ID = "id"
PROBE_BC_SEQS = "sequence"
PROBE_BC_OFFSET = "offset"
PROBE_BC_LEN = "length"

# FBc control tag name
FBC_CONTROL_TAG_NAME = "isotype_control"

# FBc Scale factors
FBC_SCALE_FACTOR = 10_000

# Number of FBc s needed in a count matrix to normalise
MINIMUM_FBCS_TO_NORMALIZE = 10

np.random.seed(0)


# TODO: We can get rid of all the gem-group logic here,
# because we run this only on data from a single gem-group

__MRO__ = """
struct ProbeBCDef(
    string   id,
    string[] sequence,
    int      offset,
    int      length,
)

struct CellCallingParam(
    float      per_gem_well,
    map<float> per_sample,
)


struct CellCalling(
    CellCallingParam recovered_cells,
    CellCallingParam force_cells,
    CellCallingParam emptydrops_minimum_umis,
    CellCallingParam global_minimum_umis,
    json             cell_barcodes,
    string           override_mode,
    string[]         override_library_types,
    bool             disable_ab_aggregate_detection,
    bool             disable_high_occupancy_gem_detection,
)

stage FILTER_BARCODES(
    in  map<ChemistryDef> chemistry_defs,
    in  string            sample_id,
    in  h5                matrices_h5,
    in  csv               barcode_correction_csv,
    in  bool              is_antibody_only,
    in  int[]             gem_groups,
    in  CellCalling       cell_calling_config,
    in  json              multi_graph,
    in  csv               per_barcode_metrics,
    in  bool              is_spatial,
    out json              summary,
    out csv               filtered_barcodes,
    out csv               aggregate_barcodes,
    out h5                filtered_matrices_h5,
    out path              filtered_matrices_mex,
    out csv               nonambient_calls,
    out csv               mitochondrial_summary,
    out csv               isotype_normalization_factors,
    src py                "stages/counter/filter_barcodes",
) split (
    in  ProbeBCDef        probe_bc_def,
    out json              filtered_metrics_groups,
    out bincode           filtered_bcs_groups,
    out csv               co_mitochondrial_summary,
    out json              zero_targeted_bcs,
) using (
    mem_gb   = 2,
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """FILTER_BARCODES stage inputs."""

    chemistry_defs: dict[str, mro_structs.ChemistryDef]
    sample_id: str
    matrices_h5: mro_filetypes.h5
    barcode_correction_csv: mro_filetypes.csv | None
    is_antibody_only: bool
    gem_groups: list[int]
    cell_calling_config: mro_structs.CellCalling
    multi_graph: mro_filetypes.json | None
    per_barcode_metrics: mro_filetypes.csv
    is_spatial: bool


class StageOutputs(martian.Record):
    """FILTER_BARCODES stage outputs."""

    summary: mro_filetypes.json | None
    filtered_barcodes: mro_filetypes.csv
    aggregate_barcodes: mro_filetypes.csv | None
    filtered_matrices_h5: mro_filetypes.h5 | None
    filtered_matrices_mex: mro_filetypes.path | None
    nonambient_calls: mro_filetypes.csv | None
    mitochondrial_summary: mro_filetypes.csv | None
    isotype_normalization_factors: mro_filetypes.csv | None


class ChunkInputs(StageInputs):
    """FILTER_BARCODES chunk inputs."""

    probe_bc_def: mro_structs.ProbeBCDef | None


class ChunkOutputs(StageOutputs):
    """FILTER_BARCODES chunk outputs."""

    filtered_metrics_groups: mro_filetypes.json | None
    filtered_bcs_groups: mro_filetypes.bincode | None
    co_mitochondrial_summary: mro_filetypes.csv | None
    zero_targeted_bcs: mro_filetypes.json | None


class CellCallingArgs(NamedTuple):
    """Arguments for cell calling initialization."""

    chemistry_description: str
    config: CellCalling
    feature_types: list[str]
    force_cells: int | None
    genomes: list[str]
    gg_recovered_cells: int | None
    has_cmo_data: bool
    matrix: CountMatrix
    method: FilterMethod
    num_probe_barcodes: int | None
    probe_barcode_sample_id: str | None
    summary: dict[Any, Any]
    target_features: list[int] | None
    unique_gem_groups: list[int]


def _heuristic_mem_gib(
    num_features: int,
    num_barcodes: int,
    nnz: int,
    *,
    num_ab_features: int,
    is_spatial: bool,
    n_samples: int,
) -> tuple[float, float]:
    """Return (main_chunk_gib, join_gib) for FB using cheap split-time inputs."""
    matrix_bytes = 12 * nnz + 208 * num_barcodes + 1500 * num_features
    scaled_matrix_gib = (4.6 if n_samples == 1 else 2) * matrix_bytes / 1024**3
    # Antibody aggregate detection densifies the sample's barcodes x antibody
    # features counts and holds two copies of that frame at once.
    ab_matrix_gib = (
        2 * num_ab_features * np.dtype(DEFAULT_DATA_DTYPE).itemsize * num_barcodes
    ) / 1024**3
    # Visium HD carries fixed overhead (spot grid, barcode-to-coordinate maps,
    # spatial state) that does not scale with the loaded matrix.
    main_gib = (5 if is_spatial else 2) + scaled_matrix_gib + ab_matrix_gib

    if is_spatial:
        # The join of a spatial assay loads the raw matrix to normalize the filtered matrix.
        join_gib = 2 + 3.25 * matrix_bytes / 1024**3
    else:
        # The high-occupancy GEM filter holds a dict of raw reads for every barcode
        # in the per-barcode metrics, about 150 bytes per barcode.
        join_gib = 2 + 192 * num_barcodes / 1024**3
    return (round(main_gib, 1), round(join_gib, 1))


def _is_multiplexed_probe_split(chunks_planned: list[dict[str, Any]]) -> bool:
    """True when each chunk is one probe or overhang sample.

    A single chunk keeps the global matrix reservation, including a
    multiplexed run that produced only one sample chunk.
    """
    if len(chunks_planned) <= 1:
        return False
    for chunk in chunks_planned:
        probe_bc_def = chunk.get("probe_bc_def")
        if not probe_bc_def or not probe_bc_def.get(PROBE_BC_SEQS):
            return False
    return True


def _multiplexed_chunk_mem_gib(
    matrices_h5: str,
    chunks_planned: list[dict[str, Any]],
    num_features: int,
    *,
    num_ab_features: int,
    is_spatial: bool,
) -> list[float]:
    """Reserve main-process memory from each sample's own nonzero count.

    Every chunk loads only the columns for its probe sequences. Barcodes and
    ``indptr`` are read once and bucketed by probe match; ``data`` and
    ``indices`` are not read. With antibodies, each chunk also reserves the
    dense barcodes x antibody-features frames of aggregate detection. Join
    memory is decided from the full matrix.
    """
    n_samples = len(chunks_planned)
    offset = int(chunks_planned[0]["probe_bc_def"]["offset"])
    length = int(chunks_planned[0]["probe_bc_def"]["length"])
    for chunk in chunks_planned[1:]:
        probe_bc_def = chunk["probe_bc_def"]
        if int(probe_bc_def["offset"]) != offset or int(probe_bc_def["length"]) != length:
            msg = "Multiplexed FILTER_BARCODES chunks must share a probe window."
            raise ValueError(msg)
    sample_stats = CountMatrix.nnz_by_probe_barcode_sets(
        matrices_h5,
        offset,
        length,
        [chunk["probe_bc_def"]["sequence"] for chunk in chunks_planned],
    )
    chunk_mem: list[float] = []
    for n_barcodes, sample_nnz in sample_stats:
        mem_gib, _join_gib = _heuristic_mem_gib(
            num_features,
            n_barcodes,
            sample_nnz,
            num_ab_features=num_ab_features,
            is_spatial=is_spatial,
            n_samples=n_samples,
        )
        chunk_mem.append(mem_gib)
    return chunk_mem


def split(args: StageInputs) -> dict:
    chemistry_def = get_primary_chemistry_def(args.chemistry_defs)
    chemistry_barcode = chemistry_def["barcode"]

    num_features, num_barcodes, nnz = CountMatrix.load_dims_from_h5(args.matrices_h5)
    num_ab_features = CountMatrix.load_feature_type_counts_from_h5_file(args.matrices_h5).get(
        ANTIBODY_LIBRARY_TYPE, 0
    )

    # Plan chunks first so n_samples is known for the heuristic.
    chunks_planned: list[dict] = []
    if args.multi_graph is None:
        chunks_planned.append({"probe_bc_def": None})
    else:
        multi_graph = MultiGraph.from_path(args.multi_graph)
        if multi_graph.is_rtl_multiplexed():
            offset, length = get_probe_bc_defn(chemistry_barcode)
        elif multi_graph.is_oh_multiplexed():
            offset, length = get_overhang_bc_defn(chemistry_barcode)
        else:
            offset, length = None, None

        if length is not None:
            probe_bcs = get_sample_tag_barcodes(multi_graph, chemistry_barcode)
            # Sort by sample_id so the chunk order (and therefore the row order of
            # the join-combined per-chunk CSVs: nonambient_calls, aggregate_barcodes,
            # mitochondrial_summary) is deterministic. `get_sample_tag_barcodes`
            # returns a dict whose key order derives from a Rust HashMap
            # (MultiGraph.sample_tag_ids), which iterates in a per-process-random
            # order; without this sort the combined CSVs differ run-to-run only in
            # row order. Cell calling is independent per chunk, so reordering chunks
            # cannot change any computed value (filtered barcodes are merged through
            # a sorted BTreeSet; metrics are content-keyed; summary is summed).
            for sample_id, probe_bc_seqs in sorted(probe_bcs.items()):
                chunks_planned.append(
                    {
                        "probe_bc_def": {
                            "id": sample_id,
                            "sequence": probe_bc_seqs,
                            "offset": offset,
                            "length": length,
                        },
                    }
                )
        else:
            chunks_planned.append({"probe_bc_def": None})

    n_samples = len(chunks_planned)
    chunk_mem_gib, join_mem_gib = _heuristic_mem_gib(
        num_features,
        num_barcodes,
        nnz,
        num_ab_features=num_ab_features,
        is_spatial=args.is_spatial,
        n_samples=n_samples,
    )
    # Join reservations use global dimensions. Multiplexed chunks load one sample,
    # so their reservations follow that sample's barcode count and nnz.
    shown_chunk_mem: float | list[float]
    if _is_multiplexed_probe_split(chunks_planned):
        chunk_mems = _multiplexed_chunk_mem_gib(
            args.matrices_h5,
            chunks_planned,
            num_features,
            num_ab_features=num_ab_features,
            is_spatial=args.is_spatial,
        )
        shown_chunk_mem = chunk_mems
    else:
        chunk_mems = [chunk_mem_gib] * n_samples
        shown_chunk_mem = chunk_mem_gib
    print(
        f"FILTER_BARCODES.split: num_features={num_features} num_barcodes={num_barcodes} "
        f"nnz={nnz} n_samples={n_samples} num_ab_features={num_ab_features} "
        f"is_spatial={args.is_spatial} chunk_mem_gib={shown_chunk_mem} join_mem_gib={join_mem_gib}"
    )

    chunks = [
        {**c, "__mem_gb": mem_gib} for c, mem_gib in zip(chunks_planned, chunk_mems, strict=True)
    ]
    return {"chunks": chunks, "join": {"__mem_gb": join_mem_gib}}


def main(args: ChunkInputs, outs: ChunkOutputs) -> None:
    filter_barcodes(args, outs)


def join(
    args: StageInputs,
    outs: StageOutputs,
    _chunk_defs: list[ChunkInputs],
    chunk_outs: list[ChunkOutputs],
) -> None:
    chemistry_def = get_primary_chemistry_def(args.chemistry_defs)

    filtered_metrics_groups = parse_chunked_metrics(chunk_outs)
    filtered_bcs, genome_filtered_bcs = parse_chunked_filtered_bcs(chunk_outs)
    summary = parse_chunked_summary(chunk_outs)

    # high occupancy GEM filtering to mitigate any GEMs that appear overloaded
    # in initial cell calls. Only applies if input has probe bcs and not disabled.
    config = CellCalling(args.cell_calling_config)
    chemistry_barcode = chemistry_def["barcode"]
    probe_bc_offset, _ = get_probe_bc_defn(chemistry_barcode)
    if probe_bc_offset and not config.disable_high_occupancy_gem_detection:
        (
            filtered_bcs,
            genome_filtered_bcs,
            high_occupancy_gem_metrics,
        ) = remove_bcs_from_high_occupancy_gems(
            filtered_bcs,
            genome_filtered_bcs,
            args.per_barcode_metrics,
            probe_bc_offset,
        )
        high_occupancy_gem_metrics = dataclasses.asdict(high_occupancy_gem_metrics)
    else:
        high_occupancy_gem_metrics = dataclasses.asdict(HighOccupancyGemSummary())

    # Ensure all filtered barcodes of a non-spatial targeted assay have nonzero targeted UMI counts.
    # The chunks find the barcodes, and only a targeted assay has them.
    zero_targeted_bcs = parse_chunked_zero_targeted_bcs(chunk_outs)
    if not args.is_spatial and zero_targeted_bcs is not None:
        filtered_bcs, genome_filtered_bcs = remove_cells_with_zero_targeted_counts(
            filtered_bcs, genome_filtered_bcs, zero_targeted_bcs, summary
        )

    # Write the filtered barcodes file
    write_filtered_barcodes(outs.filtered_barcodes, genome_filtered_bcs)

    if args.is_spatial:
        normalisation_metrics = write_spatial_filtered_matrix(
            args, outs, chemistry_def, filtered_bcs
        )
    else:
        # WRITE_FILTERED_MATRIX writes the filtered matrix from the raw matrix and the filtered
        # barcodes.
        normalisation_metrics = {"number_of_overflows_in_normalization": 0}
        outs.filtered_matrices_h5 = None
        outs.filtered_matrices_mex = None
        outs.isotype_normalization_factors = None

    parse_filtered_bcs_method(filtered_metrics_groups, summary)

    summary = combine_initial_metrics(filtered_metrics_groups, genome_filtered_bcs, summary)

    # Add keys in from high occupancy GEM filtering in if it was performed
    summary.update(high_occupancy_gem_metrics)

    # Add normalisation metrics
    summary.update(normalisation_metrics)

    # Write metrics json
    assert outs.summary is not None
    with open(ensure_binary(outs.summary), "w") as f:
        dump_numpy(summary, f, indent=4, sort_keys=True)

    chunk_aggregate_barcodes = [
        chunk.aggregate_barcodes
        for chunk in chunk_outs
        if chunk.aggregate_barcodes is not None and os.path.exists(chunk.aggregate_barcodes)
    ]
    if chunk_aggregate_barcodes:
        combine_csv(chunk_aggregate_barcodes, outs.aggregate_barcodes)
    else:
        outs.aggregate_barcodes = None

    chunk_nonambient_calls = [
        chunk.nonambient_calls
        for chunk in chunk_outs
        if chunk.nonambient_calls is not None and os.path.exists(chunk.nonambient_calls)
    ]
    combine_csv(chunk_nonambient_calls, outs.nonambient_calls)

    chunk_mitochondrial_summary = [
        x.co_mitochondrial_summary for x in chunk_outs if x.co_mitochondrial_summary is not None
    ]
    if chunk_mitochondrial_summary:
        combine_csv(chunk_mitochondrial_summary, outs.mitochondrial_summary)
    else:
        outs.mitochondrial_summary = None


def write_spatial_filtered_matrix(
    args: StageInputs,
    outs: StageOutputs,
    chemistry_def: mro_structs.ChemistryDef,
    filtered_bcs: list[bytes],
) -> dict[str, int | str]:
    """Write the filtered matrix of a spatial assay, normalized by the control features.

    Returns:
        The metrics of the normalization.
    """
    raw_matrix = CountMatrix.load_h5_file(args.matrices_h5)

    # Build the filtered matrix from raw_matrix.
    if raw_matrix.feature_ref.has_target_features():
        target_features = raw_matrix.feature_ref.get_target_feature_indices()
        assert target_features is not None
        bc_indices = raw_matrix.bcs_to_ints(filtered_bcs, return_sorted=False)
        filtered_matrix = raw_matrix.select_barcodes_and_genes_targeted(bc_indices, target_features)
    else:
        filtered_matrix = raw_matrix.select_barcodes_by_seq(filtered_bcs)

    # Normalise matrix on ABs
    libraries_in_h5 = filtered_matrix.get_library_types()
    # Check if there is a spatial FBc run in the matrix and if so normalise by the
    # control FBc counts
    normalisation_metrics: dict[str, int | str] = {"number_of_overflows_in_normalization": 0}
    outs.isotype_normalization_factors = None
    # This accounts for when the --no-libraries flag is passed in but a feature ref is defined.
    # An empty Antibody matrix will be passed in and we don't want to go through the waste of normalizing
    # when it's not needed.
    antibody_counts = sum(
        raw_matrix.view().select_features_by_type(ANTIBODY_LIBRARY_TYPE).get_counts_per_bc()
    )
    if ANTIBODY_LIBRARY_TYPE in libraries_in_h5 and antibody_counts != 0:
        # Get names of negative controls
        fbc_control_names = [
            x.id
            for x in filtered_matrix.view().feature_ref.feature_defs
            if x.tags.get(FBC_CONTROL_TAG_NAME, "FALSE").upper() == "TRUE"
        ]
        number_of_fbcs_in_matrix = filtered_matrix.get_count_of_feature_type(ANTIBODY_LIBRARY_TYPE)

        if fbc_control_names or number_of_fbcs_in_matrix > MINIMUM_FBCS_TO_NORMALIZE:
            # Normalise the filtered matrix
            normalisation_metrics["number_of_overflows_in_normalization"] = (
                filtered_matrix.normalise_library_type_by_control_features(
                    ANTIBODY_LIBRARY_TYPE, FBC_SCALE_FACTOR, fbc_control_names
                )
            )

            # Compute normalisation factor for all barcodes in raw matrix
            if fbc_control_names:
                normalization_factor = FBC_SCALE_FACTOR / (
                    raw_matrix.view().select_features_by_ids(fbc_control_names).get_counts_per_bc()
                    + 1
                )
                normalisation_metrics["ANTIBODY_isotype_normalized"] = "On"
            else:
                normalization_factor = FBC_SCALE_FACTOR / (
                    raw_matrix.view()
                    .select_features_by_type(ANTIBODY_LIBRARY_TYPE)
                    .get_counts_per_bc()
                    + 1
                )
                normalisation_metrics["ANTIBODY_isotype_normalized"] = "Off"

            outs.isotype_normalization_factors = martian.make_path(
                "isotype_normalization_factors.csv"
            ).decode()
            filtered_bcs_set = set(filtered_bcs)
            in_tissue = [x in filtered_bcs_set for x in raw_matrix.bcs]
            write_isotype_normalization_csv(
                outs.isotype_normalization_factors, raw_matrix.bcs, in_tissue, normalization_factor
            )

    del raw_matrix

    matrix_attrs = make_matrix_attrs_count(
        args.sample_id, args.gem_groups, chemistry_def[CHEMISTRY_DESCRIPTION_FIELD]
    )
    filtered_matrix.save_h5_file(
        outs.filtered_matrices_h5,
        extra_attrs=matrix_attrs,
        sw_version=martian.get_pipelines_version(),
    )

    save_mex(filtered_matrix, outs.filtered_matrices_mex, martian.get_pipelines_version())
    return normalisation_metrics


# pylint: disable-next=too-many-locals
def get_cell_calling_args(  # noqa: PLR0912, PLR0915
    args: ChunkInputs, outs: ChunkOutputs
) -> CellCallingArgs:
    """Initializes cell calling arguments."""
    chemistry_description = get_primary_chemistry_def(args.chemistry_defs)[
        CHEMISTRY_DESCRIPTION_FIELD
    ]
    # Apply the cell calling config in args.cell_calling_config
    config = CellCalling(args.cell_calling_config)
    assert config.force_cells is not None
    force_cells = get_force_cells(
        config.force_cells,
        args.probe_bc_def.get(PROBE_BC_SAMPLE_ID, None) if args.probe_bc_def else None,
    )
    assert config.recovered_cells is not None
    recovered_cells = get_recovered_cells(
        config.recovered_cells,
        args.probe_bc_def.get(PROBE_BC_SAMPLE_ID, None) if args.probe_bc_def else None,
    )

    # Probe and overhang chunks contain one sample's barcode columns and
    # correction-table rows, both selected by the same probe window.
    is_probe_sample = bool(args.probe_bc_def and args.probe_bc_def[PROBE_BC_SEQS])
    timer = phase_timer("read barcode correction table")
    correction_data: pd.DataFrame | None = None
    if args.barcode_correction_csv is not None:
        try:
            if is_probe_sample:
                correction_data = load_correction_table_for_probe_barcodes(
                    ensure_str(args.barcode_correction_csv),
                    args.probe_bc_def[PROBE_BC_SEQS],
                    int(args.probe_bc_def[PROBE_BC_OFFSET]),
                    int(args.probe_bc_def[PROBE_BC_LEN]),
                )
            else:
                correction_data = load_correction_table(ensure_str(args.barcode_correction_csv))
        except pd.errors.EmptyDataError:
            correction_data = None  # will circumvent aggregate detection below
    timer.log()

    timer = phase_timer("load raw matrix")
    if is_probe_sample:
        raw_matrix = CountMatrix.load_h5_file_for_probe_barcodes(
            args.matrices_h5,
            args.probe_bc_def[PROBE_BC_SEQS],
            int(args.probe_bc_def[PROBE_BC_OFFSET]),
            int(args.probe_bc_def[PROBE_BC_LEN]),
        )
    else:
        raw_matrix = CountMatrix.load_h5_file(args.matrices_h5)
    timer.log()
    has_cmo_data = raw_matrix.feature_ref.has_feature_type(MULTIPLEXING_LIBRARY_TYPE)
    # Always do this whether multiplexed or not so the column is always present.
    # For singleplex data, this will ultimately be the same as FRACION_TOTAL_READS.
    if correction_data is not None:
        augment_correction_table_with_read_fraction(correction_data, FRACTION_SAMPLE_READS)
    method: FilterMethod
    if config.cell_barcodes is not None:
        method = FilterMethod.MANUAL
    elif force_cells is not None:
        method = FilterMethod.TOP_N_BARCODES
    elif config.override_mode is not None:
        method = get_filter_method_from_string(config.override_mode)
    elif args.is_antibody_only:
        method = FilterMethod.ORDMAG
    else:
        method = FilterMethod.ORDMAG_NONAMBIENT

    # Get unique gem groups
    unique_gem_groups = sorted(set(args.gem_groups))

    if config.override_library_types is None:
        if args.is_antibody_only:
            feature_types = [ANTIBODY_LIBRARY_TYPE]
        else:
            feature_types = [GENE_EXPRESSION_LIBRARY_TYPE]
    else:
        feature_types = config.override_library_types

    # For targeted GEX, retrieve target gene indices for cell calling
    if raw_matrix.feature_ref.has_target_features():
        target_features = raw_matrix.feature_ref.get_target_feature_indices()
        assert target_features is not None
        assert all(x in range(raw_matrix.features_dim) for x in target_features), (
            "Invalid index value found in target_features."
        )
    else:
        target_features = None

    num_probe_barcodes = len(args.probe_bc_def[PROBE_BC_SEQS]) if args.probe_bc_def else None
    if (
        method != FilterMethod.MANUAL
        and correction_data is not None
        and any(
            x in correction_data.library_type.unique()
            for x in [ANTIBODY_LIBRARY_TYPE, ANTIGEN_LIBRARY_TYPE]
        )
    ):
        lib_types = (
            MultiGraph.from_path(args.multi_graph).library_types()
            if args.multi_graph
            else raw_matrix.get_library_types()
        )
        timer = phase_timer("remove antibody aggregates")
        matrix, summary, removed_bcs_df = remove_antibody_antigen_aggregates(
            correction_data,
            raw_matrix,
            lib_types,
            config.disable_ab_aggregate_detection,
            num_probe_barcodes=num_probe_barcodes,
        )
        timer.log()
        # report all identified aggregate barcodes, together with their umis,
        # umi corrected reads, fraction of corrected reads, and fraction of total reads
        removed_bcs_df = removed_bcs_df.round(
            {
                FRACTION_CORRECTED_READS: 3,
                FRACTION_TOTAL_READS: 3,
                FRACTION_SAMPLE_READS: 3,
            }
        )
        if len(removed_bcs_df) != 0:
            removed_bcs_df.to_csv(outs.aggregate_barcodes)
    else:
        matrix = raw_matrix
        summary = {}

    if config.cell_barcodes is not None:
        assert method == FilterMethod.MANUAL
    elif force_cells is not None:
        assert method == FilterMethod.TOP_N_BARCODES

    total_diversity_key = (
        args.probe_bc_def[PROBE_BC_SAMPLE_ID] + "_total_diversity"
        if args.probe_bc_def
        else "total_diversity"
    )
    summary[total_diversity_key] = matrix.bcs_dim

    # Get per-gem group cell load
    if recovered_cells is not None:
        gg_recovered_cells = int(float(recovered_cells) / float(len(unique_gem_groups)))
    elif method in (FilterMethod.ORDMAG, FilterMethod.ORDMAG_NONAMBIENT):
        gg_recovered_cells = None
    else:
        gg_recovered_cells = DEFAULT_RECOVERED_CELLS_PER_GEM_GROUP

    genomes = CountMatrix.get_genomes_from_h5(args.matrices_h5) or ["NONE"]
    probe_barcode_sample_id = args.probe_bc_def[PROBE_BC_SAMPLE_ID] if args.probe_bc_def else None

    return CellCallingArgs(
        chemistry_description=chemistry_description,
        config=config,
        feature_types=feature_types,
        force_cells=force_cells,
        genomes=genomes,
        gg_recovered_cells=gg_recovered_cells,
        has_cmo_data=has_cmo_data,
        matrix=matrix,
        method=method,
        num_probe_barcodes=num_probe_barcodes,
        probe_barcode_sample_id=probe_barcode_sample_id,
        summary=summary,
        target_features=target_features,
        unique_gem_groups=unique_gem_groups,
    )


def initial_cell_calling(
    cell_calling_args: CellCallingArgs,
) -> tuple[
    dict[MetricGroups, BarcodeFilterResults],
    dict[tuple[int, str], list[bytes]],
]:
    """Perform initial cell calling."""
    try:
        filtered_metrics_groups, filtered_bcs_groups = call_initial_cells(
            cell_calling_args.matrix,
            cell_calling_args.genomes,
            cell_calling_args.probe_barcode_sample_id,
            cell_calling_args.unique_gem_groups,
            cell_calling_args.method,
            cell_calling_args.gg_recovered_cells,
            cell_calling_args.config.cell_barcodes,
            cell_calling_args.force_cells,
            cell_calling_args.feature_types,
            cell_calling_args.chemistry_description,
            cell_calling_args.target_features,
            cell_calling_args.has_cmo_data,
            num_probe_barcodes=cell_calling_args.num_probe_barcodes,
        )
        return filtered_metrics_groups, filtered_bcs_groups  # noqa: TRY300
    except InvalidCellBarcode as ex:
        # This is thrown deeper in the code, but caught here with a martian.exit call
        msg = (
            "Cell Barcodes did not match list of valid barcodes with observed reads.  "
            "If attempting manual cell calling, please be sure all input "
            f"barcodes are expected for that chemistry.\n\nError: {ex}"
        )
        martian.exit(msg)


def run_empty_drops(
    cell_calling_args: CellCallingArgs,
    filtered_bcs_groups: dict[tuple[int, str], list[bytes]],
) -> tuple[dict[tuple[int, str], list[bytes]], pd.DataFrame, dict[tuple[str, int], int]]:
    """Run the empty drops algorithm to call additional cells."""
    assert cell_calling_args.config.emptydrops_minimum_umis is not None
    (
        filtered_bcs_groups,
        nonambient_summary,
        emptydrops_minimum_umis,
    ) = call_additional_cells(
        cell_calling_args.matrix,
        cell_calling_args.unique_gem_groups,
        cell_calling_args.genomes,
        filtered_bcs_groups,
        cell_calling_args.feature_types,
        cell_calling_args.chemistry_description,
        cell_calling_args.probe_barcode_sample_id,
        num_probe_barcodes=cell_calling_args.num_probe_barcodes,
        emptydrops_minimum_umis=get_emptydrops_minimum_umis(
            cell_calling_args.config.emptydrops_minimum_umis,
            cell_calling_args.probe_barcode_sample_id,
        ),
    )
    return filtered_bcs_groups, nonambient_summary, emptydrops_minimum_umis


def filter_barcodes(args: ChunkInputs, outs: ChunkOutputs):  # noqa: ANN201
    """Identify cell-associated partitions."""
    timer = phase_timer("cell calling arguments")
    cell_calling_args = get_cell_calling_args(args, outs)
    timer.log()

    timer = phase_timer("initial cell calling")
    filtered_metrics_groups, filtered_bcs_groups = initial_cell_calling(cell_calling_args)
    timer.log()

    if cell_calling_args.method == FilterMethod.ORDMAG_NONAMBIENT:
        timer = phase_timer("emptydrops")
        (
            filtered_bcs_groups,
            nonambient_summary,
            emptydrops_minimum_umis,
        ) = run_empty_drops(
            cell_calling_args,
            filtered_bcs_groups,
        )
        timer.log()
        if nonambient_summary.empty:
            outs.nonambient_calls = None
        else:
            nonambient_summary.to_csv(outs.nonambient_calls, index=False)
        for (genome, gg), value in emptydrops_minimum_umis.items():
            cell_calling_args.summary[
                f"{genome}_gem_group_{gg}_{get_filter_method_name(FilterMethod.ORDMAG_NONAMBIENT)}_threshold"
            ] = value
    else:
        outs.nonambient_calls = None

    ### Apply a minimum UMI threshold on cell calls
    if cell_calling_args.method not in [FilterMethod.MANUAL, FilterMethod.TOP_N_BARCODES]:
        assert cell_calling_args.config.global_minimum_umis is not None
        timer = phase_timer("global minimum UMIs threshold")
        filtered_bcs_groups = apply_global_minimum_umis_threshold(
            cell_calling_args.matrix,
            cell_calling_args.unique_gem_groups,
            cell_calling_args.genomes,
            filtered_bcs_groups,
            cell_calling_args.feature_types,
            global_minimum_umis=get_global_minimum_umis(
                cell_calling_args.config.global_minimum_umis,
                cell_calling_args.probe_barcode_sample_id,
            ),
        )

        timer.log()

        ### Apply a max mitochondrial read percentage threshold on cell calls
        max_mito_percent = get_max_mito_percent(
            cell_calling_args.config.max_mito_percent,
            cell_calling_args.probe_barcode_sample_id,
        )
        timer = phase_timer("mitochondrial threshold")
        filtered_bcs_groups, mitochondrial_summary = apply_mitochondrial_threshold(
            cell_calling_args.matrix,
            cell_calling_args.genomes,
            cell_calling_args.unique_gem_groups,
            filtered_bcs_groups,
            max_mito_percent,
        )
        timer.log()
        mitochondrial_summary.to_csv(outs.co_mitochondrial_summary)
    else:
        outs.co_mitochondrial_summary = None

    def remap_keys_metrics(groups):  # noqa: ANN001, ANN202
        return [{"key": k, "value": v.__dict__} for k, v in groups.items()]

    assert outs.filtered_metrics_groups is not None
    with open(outs.filtered_metrics_groups, "w") as f:
        dump_numpy(
            remap_keys_metrics(filtered_metrics_groups),
            f,
            indent=4,
            sort_keys=True,
        )
    assert outs.filtered_bcs_groups is not None
    save_filtered_bcs_groups(filtered_bcs_groups, outs.filtered_bcs_groups)

    # The join removes the cells without any on-target UMIs, which needs the matrix that this
    # chunk has already loaded.
    if not args.is_spatial and cell_calling_args.matrix.feature_ref.has_target_features():
        cell_bcs = sorted({bc for bcs in filtered_bcs_groups.values() for bc in bcs})
        zero_targeted_bcs = find_cells_with_zero_targeted_counts(cell_calling_args.matrix, cell_bcs)
        assert outs.zero_targeted_bcs is not None
        with open(outs.zero_targeted_bcs, "w") as f:
            json.dump([ensure_str(bc) for bc in zero_targeted_bcs], f)
    else:
        outs.zero_targeted_bcs = None

    assert outs.summary is not None
    with open(outs.summary, "w") as f:
        dump_numpy(cell_calling_args.summary, f, indent=4, sort_keys=True)


def parse_chunked_metrics(
    chunk_outs: list[ChunkOutputs],
) -> dict[MetricGroups, BarcodeFilterResults]:
    """Merge per-chunk filtered-metrics JSON files into a single metric-group mapping."""
    filtered_metrics_groups_list = []
    for chunk_out in chunk_outs:
        if chunk_out.filtered_metrics_groups is not None:
            with open(chunk_out.filtered_metrics_groups) as infile:
                filtered_metrics_groups_list.append(json.load(infile))

    filtered_metrics_groups: dict[MetricGroups, BarcodeFilterResults] = {}
    for filtered_metrics in filtered_metrics_groups_list:
        for groups in filtered_metrics:
            key_tuple = MetricGroups(
                groups["key"][0], groups["key"][1], groups["key"][2], groups["key"][3]
            )
            result = BarcodeFilterResults(0)
            result.filtered_bcs = groups["value"]["filtered_bcs"]
            result.filtered_bcs_var = groups["value"]["filtered_bcs_var"]
            result.filtered_bcs_cv = groups["value"]["filtered_bcs_cv"]
            result.filtered_bcs_lb = groups["value"]["filtered_bcs_lb"]
            result.filtered_bcs_ub = groups["value"]["filtered_bcs_ub"]
            result.filtered_bcs_cutoff = groups["value"]["filtered_bcs_cutoff"]
            filtered_metrics_groups[key_tuple] = result
    return filtered_metrics_groups


def parse_chunked_filtered_bcs(
    chunk_outs: list[ChunkOutputs],
) -> tuple[list[bytes], dict[str, list[bytes]]]:
    """Merge per-chunk filtered-barcodes group files into a combined result."""
    filtered_bcs_groups_list = [
        chunk_out.filtered_bcs_groups
        for chunk_out in chunk_outs
        if chunk_out.filtered_bcs_groups is not None
    ]

    return load_filtered_bcs_groups(filtered_bcs_groups_list)


def parse_chunked_zero_targeted_bcs(chunk_outs: list[ChunkOutputs]) -> list[bytes] | None:
    """Merge the per-chunk barcodes without targeted UMIs, or return None for an untargeted assay."""
    files = [chunk.zero_targeted_bcs for chunk in chunk_outs if chunk.zero_targeted_bcs is not None]
    if not files:
        return None
    barcodes: list[bytes] = []
    for file in files:
        with open(file) as infile:
            barcodes.extend(ensure_binary(bc) for bc in json.load(infile))
    return barcodes


def parse_chunked_summary(chunk_outs: list[ChunkOutputs]) -> dict[str, int]:
    """Sum per-chunk summary metric dicts into a single combined summary."""
    summary: dict[str, int] = defaultdict(int)
    for chunk_out in chunk_outs:
        if chunk_out.summary is not None:
            with open(chunk_out.summary) as infile:
                per_chunk_summary = json.load(infile)
                for k, v in per_chunk_summary.items():
                    summary[k] += v
    return dict(summary)


def parse_filtered_bcs_method(
    filtered_metrics_groups: Mapping[MetricGroups, BarcodeFilterResults],
    summary: dict,
) -> None:
    """Record the barcode-filtering method used for each sample/group into the summary dict."""
    for key_tuple in filtered_metrics_groups:
        if key_tuple.sample is not None:
            summary.update({key_tuple.sample + "_filter_barcodes_method": key_tuple.method})
        else:
            summary.update({"filter_barcodes_method": key_tuple.method})
