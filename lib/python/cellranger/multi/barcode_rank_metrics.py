# Copyright (c) 2026 10X Genomics, Inc. All rights reserved.
#
"""Derived metrics of the barcode rank curve: the log-log slope and intercept of the cell-calling cliff."""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

import numpy as np

import cellranger.rna.library as rna_library

if TYPE_CHECKING:
    from collections.abc import Iterable

WINDOW_HALF = 5
MIN_UNIQUE_RANK = 4
KNEE_SLOPE_THRESHOLD = -2.0
CLUSTER_MAX_GAP = 20
MIN_CLUSTER_DEPTH = -3.0
MIN_CLUSTER_LOG_COUNT_RANGE = 0.5
CLIFF_ENTER_THRESHOLD = -5.0
RECOVERY_ABOVE = -3.0
RECOVERY_SUSTAINED_N = 5

KNEE_SLOPE_SUFFIX = "barcode_rank_knee_slope"
KNEE_INTERCEPT_SUFFIX = "barcode_rank_knee_intercept"


def _windowed_fits(log_rank: np.ndarray, log_count: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Least-squares fit of log_count against log_rank in a window centered on each anchor.

    Returns the slope and intercept for the anchors `WINDOW_HALF .. n - WINDOW_HALF - 1`;
    anchors whose window has fewer than `MIN_UNIQUE_RANK` distinct ranks are NaN.
    """
    n = len(log_rank)
    num_anchors = n - 2 * WINDOW_HALF
    slopes = np.full(num_anchors, np.nan)
    intercepts = np.full(num_anchors, np.nan)
    width = 2 * WINDOW_HALF + 1
    for k in range(num_anchors):
        x = log_rank[k : k + width]
        y = log_count[k : k + width]
        if len(np.unique(x)) < MIN_UNIQUE_RANK:
            continue
        mean_x = x.sum() / width
        mean_y = y.sum() / width
        dx = x - mean_x
        var_x = float((dx * dx).sum())
        if var_x <= 0:
            continue
        slope = float((dx * (y - mean_y)).sum()) / var_x
        if not math.isfinite(slope):
            continue
        slopes[k] = slope
        intercepts[k] = mean_y - slope * mean_x
    return slopes, intercepts


def fit_cliff(  # pylint: disable=too-many-locals
    rank: Iterable[float],
    count: Iterable[float],
) -> tuple[float, float] | None:
    """Fit a log-log line to the cell-calling cliff of a barcode rank curve.

    A line is fit to each sliding window of `2 * WINDOW_HALF + 1` points of the curve in
    log10-log10 space. Windows steeper than `KNEE_SLOPE_THRESHOLD` are grouped into clusters
    (tolerating gaps of up to `CLUSTER_MAX_GAP` windows). Clusters whose steepest slope is
    shallower than `MIN_CLUSTER_DEPTH`, or that span fewer than `MIN_CLUSTER_LOG_COUNT_RANGE`
    decades of count, are discarded. Within the leftmost remaining cluster, the cliff is the
    steepest window reached before the slope recovers above `RECOVERY_ABOVE` for
    `RECOVERY_SUSTAINED_N` consecutive windows, once a window has reached
    `CLIFF_ENTER_THRESHOLD`; if the slope never recovers, it is the steepest window of the
    cluster. If no cluster qualifies, the steepest window of the whole curve is used.

    Args:
        rank: Barcode ranks.
        count: UMI counts at each rank.

    Returns:
        The (slope, intercept) of the fit, or None if the curve has too few valid points for
        any window.
    """
    r = np.asarray(list(rank), dtype=float)
    c = np.asarray(list(count), dtype=float)
    valid = np.isfinite(r) & np.isfinite(c) & (r > 0) & (c > 0)
    if valid.sum() < 2 * WINDOW_HALF + 1:
        return None
    r = r[valid]
    c = c[valid]
    order = np.argsort(r, kind="stable")
    r = r[order]
    c = c[order]
    log_rank = np.log10(r)
    log_count = np.log10(c)

    slopes, intercepts = _windowed_fits(log_rank, log_count)
    finite = np.flatnonzero(np.isfinite(slopes))
    if len(finite) == 0:
        return None

    def steepest() -> tuple[float, float]:
        j = finite[np.argmin(slopes[finite])]
        return float(slopes[j]), float(intercepts[j])

    below = np.flatnonzero(np.isfinite(slopes) & (slopes <= KNEE_SLOPE_THRESHOLD))
    if len(below) == 0:
        return steepest()

    cluster_id = np.concatenate(([0], np.cumsum(np.diff(below) > CLUSTER_MAX_GAP)))
    major_ids = []
    for cid in np.unique(cluster_id):
        members = below[cluster_id == cid]
        anchor_counts = c[members + WINDOW_HALF]
        log_range = math.log10(anchor_counts.max()) - math.log10(anchor_counts.min())
        if slopes[members].min() <= MIN_CLUSTER_DEPTH and log_range >= MIN_CLUSTER_LOG_COUNT_RANGE:
            major_ids.append(cid)
    if not major_ids:
        return steepest()

    cluster = below[cluster_id == min(major_ids)]
    cluster_slopes = slopes[cluster]
    running_min = math.inf
    running_min_pos = 0
    in_cliff = False
    peak_pos = None
    for p, slope in enumerate(cluster_slopes):
        if slope < running_min:
            running_min = slope
            running_min_pos = p
            if running_min <= CLIFF_ENTER_THRESHOLD:
                in_cliff = True
        elif in_cliff and slope > RECOVERY_ABOVE:
            lookahead = cluster_slopes[p : p + RECOVERY_SUSTAINED_N]
            if (lookahead > RECOVERY_ABOVE).sum() >= RECOVERY_SUSTAINED_N:
                peak_pos = running_min_pos
                break
    if peak_pos is None:
        peak_pos = int(np.argmin(cluster_slopes))
    j = cluster[peak_pos]
    return float(slopes[j]), float(intercepts[j])


def barcode_rank_knee_metrics(
    lib_type: str, segment_points: Iterable[Iterable[tuple[float, float]]]
) -> dict[str, float]:
    """Knee slope and intercept metrics for one library type's barcode rank curve.

    Args:
        lib_type: Library type of the curve.
        segment_points: The (0-based rank, UMI count) points drawn for each plot segment,
            concatenated in order.

    Returns:
        A dict with the library type's `barcode_rank_knee_slope` and
        `barcode_rank_knee_intercept` metrics, empty if the curve has no defined fit.
    """
    points = [point for segment in segment_points for point in segment]
    if not points:
        return {}
    # The curve is fit at the ranks as plotted, which start at 1 (the log-log plot cannot show rank 0).
    fit = fit_cliff([x + 1 for x, _ in points], [y for _, y in points])
    if fit is None:
        return {}
    prefix = rna_library.get_library_type_metric_prefix(lib_type)
    slope, intercept = fit
    return {
        f"{prefix}{KNEE_SLOPE_SUFFIX}": slope,
        f"{prefix}{KNEE_INTERCEPT_SUFFIX}": intercept,
    }
