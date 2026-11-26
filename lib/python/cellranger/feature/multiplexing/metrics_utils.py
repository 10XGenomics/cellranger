# Copyright (c) 2020 10X Genomics, Inc. All rights reserved.
#
"""Utils for multiplexing."""

from __future__ import annotations

# from collections import defaultdict
from six import ensure_binary

import cellranger.molecule_counter_extensions as cr_mce
import tenkit.stats as tk_stats
from cellranger.fast_utils import reads_per_feature
from cellranger.molecule_counter import (
    COUNT_COL_NAME,
    FEATURE_IDX_COL_NAME,
    LIBRARY_IDX_COL_NAME,
    MoleculeCounter,
)
from cellranger.rna.library import MULTIPLEXING_LIBRARY_TYPE

JIBES_METRIC_SUFFIX = "_jibes"


def add_jibes_suffix(metrics_dict):  # noqa: ANN001, ANN201
    """Add a suffix to metrics json keys for JIBES metrics."""
    old_metric_keys = list(metrics_dict.keys())
    for k in old_metric_keys:
        new_k = k + JIBES_METRIC_SUFFIX
        metrics_dict[new_k] = metrics_dict.pop(k)

    return metrics_dict


def get_tag_read_counts(molecule_info):  # noqa: ANN001, ANN201
    """Returns a dictionary of tag name to total read counts."""
    cnts, feat_id, feat_type, _ = reads_per_feature(molecule_info, False)
    return {
        ensure_binary(y): x
        for x, y, z in zip(cnts, feat_id, feat_type, strict=False)
        if z == MULTIPLEXING_LIBRARY_TYPE
    }


def _get_tag_ids(molecule_info):  # noqa: ANN001, ANN202
    with MoleculeCounter.open(molecule_info, "r") as mc:
        library_info = mc.get_library_info()
        feature_library_indices = {
            i
            for (i, l) in enumerate(library_info)  # noqa: E741
            if l["library_type"] == MULTIPLEXING_LIBRARY_TYPE
        }
        idxs = cr_mce.get_indices_for_values(
            mc, [LIBRARY_IDX_COL_NAME], list(feature_library_indices)
        )
        feature_indices = mc.get_column_with_indices(FEATURE_IDX_COL_NAME, idxs)
        counts = mc.get_column_with_indices(COUNT_COL_NAME, idxs)
        feature_ids = [feature_def.id for feature_def in mc.feature_reference.feature_defs]
    return [feature_ids[x] for x in feature_indices], counts


def get_non_contaminant_tags(tag_assignment):  # noqa: ANN001, ANN201
    """Return the ids of the tags that are not called as contaminants.

    Args:
        tag_assignment (dict): from a TagAssigner object with the following structure:
            {feature_id : FeatureAssigner.FeatureAssignments Object}

    Returns:
        list: the feature ids whose assignments are not flagged as contaminants
    """
    return [tag_id for tag_id, asst in tag_assignment.items() if not asst.is_contaminant]


def get_frac_contaminant_tag_reads(non_contaminant_tags, molecule_info):  # noqa: ANN001, ANN201
    """Calculate the fraction of reads from contaminant tags across all the barcodes.

    A tag in the molecule info is a contaminant unless it is listed in `non_contaminant_tags`.

    Args:
        non_contaminant_tags (Iterable[bytes]): ids of the tags that are not contaminants
        molecule_info (string): path to the molecule_info_h5 file

    Returns:
        float: a fractional value
    """
    non_contaminant_tags = {ensure_binary(tag_id) for tag_id in non_contaminant_tags}
    contam_tag_reads, total_tag_reads = 0, 0
    for tag_id, read_count in get_tag_read_counts(molecule_info).items():
        total_tag_reads += read_count
        if tag_id not in non_contaminant_tags:
            contam_tag_reads += read_count
    return tk_stats.robust_divide(contam_tag_reads, total_tag_reads)
