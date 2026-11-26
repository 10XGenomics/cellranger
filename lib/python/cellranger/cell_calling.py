# Copyright (c) 2024 10X Genomics, Inc. All rights reserved.
#

"""Functions for calling cell-associated barcodes."""

from __future__ import annotations

import resource
import time
from typing import TYPE_CHECKING, NamedTuple

import numpy as np
import numpy.ma as ma

from cellranger.analysis.diffexp import adjust_pvalue_bh
from cellranger.cell_calling_stats import (
    compute_multinomial_ambient_pvalues,
    eval_multinomial_loglikelihoods,
)
from cellranger.chemistry import (
    CHEMISTRY_DESCRIPTION_FIELD,
    FLEX_V2_CHEMISTRIES,
    HT_CHEMISTRIES,
    SC3P_V3_CHEMISTRIES,
    SC3P_V4_CHEMISTRIES,
    SC5P_CHEMISTRIES,
    SC5P_V3_CHEMISTRIES,
)
from cellranger.sgt import SimpleGoodTuringError, sgt_proportions

if TYPE_CHECKING:
    from collections.abc import Iterable

    from cellranger.matrix import CountMatrixView


class PhaseTimer:
    """Time a phase of cell calling from its creation.

    `log` prints the wall time of the phase and the process max RSS so far, which is not a phase
    peak.
    """

    def __init__(self, name: str) -> None:
        self.name = name
        self.start_ns = time.monotonic_ns()

    def elapsed_seconds(self) -> float:
        """Return the wall time since the creation of this timer."""
        return (time.monotonic_ns() - self.start_ns) / 1e9

    def log(self) -> None:
        """Print the wall time since the creation of this timer."""
        seconds = self.elapsed_seconds()
        # ru_maxrss is in KiB on Linux.
        max_rss_gib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20
        print(f"[phase] {self.name}: {seconds:.1f} s, process max RSS so far {max_rss_gib:.1f} GiB")


def phase_timer(name: str) -> PhaseTimer:
    """Return a started timer of the phase `name`."""
    return PhaseTimer(name)


# Minimum number of UMIs for a barcode to be called as a cell
MIN_GLOBAL_UMIS = 0
# Maximum percentage of mitochondrial reads allowed for a barcode to be called a cell
MAX_MITO_PCT = 100.0
# Minimum number of UMIS per barcode to consider after the initial cell calling
MIN_UMIS = 500
# Default number of background simulations to make
NUM_SIMS = 100000
# Minimum number of UMIS per barcode to consider after the initial cell calling for targeted GEX
TARGETED_CC_MIN_UMIS_ADDITIONAL_CELLS = 10
# Minimum number of target gene UMIs per barcode required to be called a cell for targeted GEX
TARGETED_CC_MIN_UMIS_FROM_TARGET_GENES = 1


def estimate_profile_sgt(
    matrix: CountMatrixView,
    barcode_indices: np.ndarray[tuple[int], np.dtype[np.intp]],
    nz_feat: np.ndarray[tuple[int], np.dtype[np.intp]],
) -> np.ndarray[tuple[int], np.dtype[np.float64]]:
    """Estimate a gene expression profile by Simple Good Turing.

    Args:
      matrix: CountMatrixView
      barcode_indices: Barcode indices to use
      nz_feat: Indices of features that are non-zero at least once

    Returns:
      profile (np.array(float)): Estimated probabilities of length len(nz_feat).
    """
    # Initial profile estimate. `nz_feat` is in original-matrix index space (callers map
    # view-positions through `feat_original_indices` before calling); `select_features` is
    # mask-based and takes original-matrix indices, so this form works regardless of whether
    # the input view has already been filtered (multi-feature-type, multi-genome).
    # `barcode_indices` are likewise in original-matrix space; this is valid because the
    # caller (find_nonambient_barcodes) guarantees the view selects all barcodes (it asserts
    # bc_mask.all()), so original-matrix and view barcode indices coincide.
    profile = np.ravel(
        matrix.select_barcodes(barcode_indices).select_features(nz_feat).sum(axis=1)
    ).astype(np.int64)
    zero_feat = np.flatnonzero(profile == 0)

    # Simple Good Turing estimate
    p_smoothed, p0 = sgt_proportions(profile[np.flatnonzero(profile)])

    n0 = len(zero_feat)
    if n0 == 0:
        # Renormalize in absence of 0 class
        p_smoothed = p_smoothed / p_smoothed.sum()
        p0_i = -1.0  # unused
    else:
        # Distribute p0 equally among the zero elements.
        p0_i = p0 / n0

    profile_p = np.repeat(p0_i, len(nz_feat))
    profile_p[np.flatnonzero(profile)] = p_smoothed

    assert np.isclose(profile_p.sum(), 1.0)
    return profile_p


class NonAmbientBarcodeResult(NamedTuple):
    """Per-barcode results of testing candidate barcodes against the ambient RNA profile."""

    eval_bcs: np.ndarray[tuple[int], np.dtype[np.intp]]  # Candidate barcode indices (n)
    log_likelihood: np.ndarray[tuple[int], np.dtype[np.float64]]  # Ambient log likelihoods (n)
    pvalues: np.ndarray[tuple[int], np.dtype[np.float64]]  # pvalues (n)
    pvalues_adj: np.ndarray[tuple[int], np.dtype[np.float64]]  # B-H adjusted pvalues (n)
    is_nonambient: np.ndarray[tuple[int], np.dtype[np.bool_]]  # Boolean nonambient calls (n)
    emptydrops_minimum_umis: int  # Min UMI threshold for empty drops (1)


def _get_empty_drops_fdr(chemistry_description: str) -> float:
    """Gets the maximum adjusted p-value to call a barcode as non-ambient."""
    # The chips used with V4 have roughly double the GEMs as the older V3 chips
    chemistries = SC3P_V4_CHEMISTRIES + SC3P_V3_CHEMISTRIES + SC5P_CHEMISTRIES + HT_CHEMISTRIES
    chem_names = [chem[CHEMISTRY_DESCRIPTION_FIELD] for chem in chemistries]
    return 0.001 if chemistry_description in chem_names else 0.01


def get_empty_drops_range(chemistry_description: str, num_probe_bcs: int | None) -> tuple[int, int]:
    """Gets the range of values to use for empty drops background given a chemistry description.

    Args:
        chemistry_description: A string describing the chemistry
        num_probe_bcs: The number of probe or OCM multiplexing barcodes

    Returns:
        (lower_range, upper_range)
    """
    if any(
        chemistry_description == chem[CHEMISTRY_DESCRIPTION_FIELD]
        for chem in HT_CHEMISTRIES + SC3P_V4_CHEMISTRIES + SC5P_V3_CHEMISTRIES
    ):
        if num_probe_bcs is None:  # noqa: SIM108
            n_partitions = 160000
        else:
            # OCM
            n_partitions = 40000 * num_probe_bcs
    elif any(
        chemistry_description == chem[CHEMISTRY_DESCRIPTION_FIELD] for chem in FLEX_V2_CHEMISTRIES
    ):
        n_partitions = 160000 * (num_probe_bcs or 1)
    elif num_probe_bcs is not None:
        # Flex
        n_partitions = 90000 * num_probe_bcs
    else:
        n_partitions = 90000
    return (n_partitions // 2, n_partitions)


# pylint: disable-next=too-many-locals
def find_nonambient_barcodes(
    matrix: CountMatrixView,
    orig_cell_bcs: Iterable[str],
    chemistry_description,  # noqa: ANN001
    num_probe_bcs: int | None,
    *,
    emptydrops_minimum_umis: int = MIN_UMIS,
    num_sims: int = NUM_SIMS,
) -> NonAmbientBarcodeResult | None:
    """Call barcodes as being sufficiently distinct from the ambient profile.

    Args:
      matrix (CountMatrixView): Full expression matrix.
      orig_cell_bcs (iterable of str): Strings of initially-called cell barcodes.
      chemistry_description: Change ambient RNA estimation
      num_probe_bcs: The number of probe or OCM multiplexing barcodes
      emptydrops_minimum_umis: Minimum UMI threshold
      num_sims: Number of simulations

    Returns:
      NonAmbientBarcodeResult
    """
    # select_barcodes/select_features on a CountMatrixView take indices in the *original*
    # matrix space (mask-AND), but `ambient_bcs`/`eval_bcs` below are in the view's barcode
    # space (get_counts_per_bc / arange(bcs_dim)). They coincide only when no barcode subset
    # is applied. FILTER_BARCODES always runs a single GEM group, so the incoming view selects
    # all barcodes; assert that invariant rather than translating indices. The deeper fix —
    # unifying CountMatrix vs CountMatrixView index conventions — is a follow-up to the
    # CountMatrixView refactor (CELLRANGER-9712).
    assert matrix.bc_mask.all(), (
        "find_nonambient_barcodes requires a view with all barcodes selected; a barcode-subset "
        "view would mis-select columns (view-space vs original-matrix indices in select_barcodes)."
    )

    # Estimate an ambient RNA profile
    timer = phase_timer("emptydrops counts per barcode and empty barcodes")
    umis_per_bc = matrix.get_counts_per_bc()
    empty_bcs, ambient_bcs = _compute_ambient_and_empty_bcs(
        chemistry_description, num_probe_bcs, umis_per_bc
    )
    timer.log()

    if len(ambient_bcs) > 0:
        timer = phase_timer("emptydrops ambient profile")
        try:
            eval_features: np.ndarray[tuple[int], np.dtype[np.intp]] = np.flatnonzero(
                np.asarray(matrix.sum(1))
            )
            eval_features = matrix.feat_original_indices[eval_features]
            ambient_profile_p = estimate_profile_sgt(
                matrix,
                ambient_bcs,
                eval_features,
            )
        except SimpleGoodTuringError as e:
            print(str(e))
            return None
        timer.log()
    else:
        eval_features = np.zeros(0, dtype=np.int64)
        ambient_profile_p = np.zeros(0)

    # Choose candidate cell barcodes
    orig_cell_bcs_set = set(orig_cell_bcs)
    timer = phase_timer("emptydrops initial cell indices")
    orig_cells: np.ndarray[tuple[int], np.dtype[np.intp]] = np.flatnonzero(
        np.fromiter(
            (bc in orig_cell_bcs_set for bc in matrix.get_barcodes()),
            count=matrix.bcs_dim,
            dtype=bool,
        )
    )
    timer.log()

    # No good incoming cell calls
    if orig_cells.sum() == 0:
        return None

    timer = phase_timer("emptydrops candidate barcodes")
    eval_bcs = _compute_eval_bcs(
        matrix,
        orig_cells,
        empty_bcs,
        umis_per_bc,
        emptydrops_minimum_umis,
    )
    timer.log()
    if len(eval_bcs) == 0:
        return None

    assert not np.any(np.isin(eval_bcs, orig_cells))
    assert not np.any(np.isin(eval_bcs, empty_bcs))
    print(f"Number of candidate bcs: {len(eval_bcs)}")
    print(f"Range candidate bc umis: {umis_per_bc[eval_bcs].min()}, {umis_per_bc[eval_bcs].max()}")
    print(f"Number of empty bcs: {len(empty_bcs)}")
    print(f"Number of original cell calls: {len(orig_cells)}")

    if len(ambient_profile_p) == 0:
        return None

    timer = phase_timer("emptydrops p-values")
    obs_loglk, pvalues, pvalues_adj, max_adj_pvalue = _compute_pvalues(
        matrix=matrix,
        eval_features=eval_features,
        eval_bcs=eval_bcs,
        ambient_profile_p=ambient_profile_p,
        umis_per_bc=umis_per_bc,
        chemistry_description=chemistry_description,
        num_sims=num_sims,
    )
    timer.log()
    is_nonambient = pvalues_adj <= max_adj_pvalue

    print(f"Non-ambient bcs identified by empty drops: {sum(is_nonambient)}")

    return NonAmbientBarcodeResult(
        eval_bcs=eval_bcs,
        log_likelihood=obs_loglk,
        pvalues=pvalues,
        pvalues_adj=pvalues_adj,
        is_nonambient=is_nonambient,
        emptydrops_minimum_umis=emptydrops_minimum_umis,
    )


def _compute_eval_bcs(
    matrix: CountMatrixView,
    orig_cells: np.ndarray[tuple[int], np.dtype[np.intp]],
    empty_bcs: np.ndarray[tuple[int], np.dtype[np.intp]],
    umis_per_bc: np.ndarray[tuple[int], np.dtype[np.intp]],
    emptydrops_minimum_umis: int,
) -> np.ndarray[tuple[int], np.dtype[np.intp]]:
    """Identify potential cell barcodes for further evaluation.

    Returns:
        A sorted numpy array of integer indices representing the barcodes to be
        evaluated.
    """
    # Look at non-cell barcodes above a minimum UMI count
    eval_bcs: ma.MaskedArray[tuple[int], np.dtype[np.int_]] = np.ma.array(np.arange(matrix.bcs_dim))
    eval_bcs[orig_cells] = ma.masked

    max_background_umis = np.max(umis_per_bc[empty_bcs], initial=0)
    emptydrops_minimum_umis = max(emptydrops_minimum_umis, 1 + max_background_umis)
    print(f"Max background UMIs: {max_background_umis}")

    eval_bcs[umis_per_bc < emptydrops_minimum_umis] = ma.masked
    n_unmasked_bcs = len(eval_bcs) - eval_bcs.mask.sum()

    result = np.argsort(
        ma.masked_array(
            umis_per_bc,
            mask=eval_bcs.mask,
        )
    )[0:n_unmasked_bcs]
    # SORT the barcodes. This is a critical step; eval_bcs is a list of integers, and these indices are used
    # to get the counts via matrix.select_features_by_genome(genome).select_barcodes(eval_bcs).get_counts_per_bc(),
    # which sorts the input, and also to get the string barcode sequences via np.array(matrix.bcs)[eval_bcs],
    # which doesn't. Without sorting here, the matching between the sequences and their counts from both
    # genomes is essentially random, thus the species assignments will be wrong.
    result.sort()

    return result


def _compute_pvalues(
    matrix: CountMatrixView,
    eval_features: np.ndarray[tuple[int], np.dtype[np.intp]],
    eval_bcs: np.ndarray[tuple[int], np.dtype[np.intp]],
    ambient_profile_p: np.ndarray[tuple[int], np.dtype[np.float64]],
    umis_per_bc: np.ndarray[tuple[int], np.dtype[np.int64]],
    chemistry_description: str,
    num_sims: int,
) -> tuple[
    np.ndarray[tuple[int], np.dtype[np.float64]],
    np.ndarray[tuple[int], np.dtype[np.float64]],
    np.ndarray[tuple[int], np.dtype[np.float64]],
    float,
]:
    """Compute p-values for the evaluation of barcodes.

    Returns:
        obs_loglk: Observed log-likelihoods of barcodes being generated from ambient RNA
        pvalues: P-values of barcodes being generated from ambient RNA
        pvalues_adj: B-H adjusted p-values
        max_adj_pvalue: Maximum adjusted p-value to call a barcode as non-ambient
    """
    # Compute observed log-likelihood of barcodes being generated from ambient RNA and
    # simulate log-likelihoods
    matrix = matrix.select_features(eval_features).select_barcodes(eval_bcs)
    obs_loglk = eval_multinomial_loglikelihoods(
        matrix,
        np.log(ambient_profile_p),
    )
    # `compute_multinomial_ambient_pvalues` runs a seeded N-simulation whose draws are
    # `np.searchsorted(np.cumsum(ambient_profile_p), RNG.random(...))`, so the simulated
    # log-likelihoods depend on the feature ordering of `ambient_profile_p`. Master
    # historically ordered features by feature_id (CELLRANGER-9524) so that runs with and
    # without a reference genome agree; that sort is now done here via `feat_id_perm` below.
    # The view-based code keeps features
    # in mask order (= original-matrix-index ascending), which would produce different
    # simulated p-values for the same input. `obs_loglk` is permutation-invariant in
    # features (sum-of-products), so we can reorder `ambient_profile_p` for the simulation
    # without touching the obs_loglk computation above.
    feat_ids = matrix.matrix.feature_ref.get_feature_ids()
    feat_id_perm = np.argsort([feat_ids[i] for i in eval_features])
    pvalues = compute_multinomial_ambient_pvalues(
        ambient_profile_p[feat_id_perm],
        umis_per_bc[eval_bcs],
        obs_loglk,
        num_sims=num_sims,
    )

    pvalues_adj = adjust_pvalue_bh(pvalues)

    max_adj_pvalue = _get_empty_drops_fdr(chemistry_description)
    print(f"Max adjusted P-value: {max_adj_pvalue}")
    print(f"Min observed P-value: {min(pvalues_adj)}")

    return obs_loglk, pvalues, pvalues_adj, max_adj_pvalue


def _compute_ambient_and_empty_bcs(
    chemistry_description: str,
    num_probe_bcs: int | None,
    umis_per_bc: np.ndarray[tuple[int], np.dtype[np.int64]],
) -> tuple[
    np.ndarray[tuple[int], np.dtype[np.intp]],
    np.ndarray[tuple[int], np.dtype[np.intp]],
]:
    """Get ambient and empty barcodes.

    Returns:
        empty_bcs: Indices of barcodes associated with empty partitions
        ambient_bcs: Indices of barcodes associated with empty partitions that have non-zero UMIs
    """
    bc_order = np.argsort(umis_per_bc)
    low, high = get_empty_drops_range(chemistry_description, num_probe_bcs)

    # Take what we expect to be the barcodes associated w/ empty partitions.
    print(f"Range empty barcodes: {low} - {high}")
    empty_bcs = bc_order[::-1][low:high]
    empty_bcs.sort()

    # Require non-zero barcodes
    nz_bcs = np.flatnonzero(umis_per_bc)
    nz_bcs.sort()

    ambient_bcs = np.intersect1d(empty_bcs, nz_bcs, assume_unique=True)
    return empty_bcs, ambient_bcs
