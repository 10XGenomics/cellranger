# Copyright (c) 2025 10X Genomics, Inc. All rights reserved.
#
"""Copy metrics_json from a molecule_info h5 into one or more matrix h5 files."""

from __future__ import annotations

import shutil
from typing import TYPE_CHECKING

import h5py
import martian

import cellranger.matrix as cr_matrix

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes

__MRO__ = """
stage ADD_H5_METRICS(
    in  h5   molecule_info,
    in  h5   raw_matrix,
    in  h5   filtered_matrix,
    out h5   raw_matrix,
    out h5   filtered_matrix,
    src py   "stages/common/add_h5_metrics",
) using (
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """ADD_H5_METRICS stage inputs."""

    molecule_info: mro_filetypes.h5
    raw_matrix: mro_filetypes.h5 | None
    filtered_matrix: mro_filetypes.h5 | None


class StageOutputs(martian.Record):
    """ADD_H5_METRICS stage outputs."""

    raw_matrix: mro_filetypes.h5 | None
    filtered_matrix: mro_filetypes.h5 | None


def _copy_metrics_json(src_bytes: bytes, dest_path: str) -> None:
    with h5py.File(dest_path, "r+") as f:
        if "metrics_json" in f:
            del f["metrics_json"]
        matrix_group = f.require_group(cr_matrix.MATRIX)
        if "metrics_json" in matrix_group:
            del matrix_group["metrics_json"]
        matrix_group.create_dataset("metrics_json", data=src_bytes)


def main(args: StageInputs, outs: StageOutputs):  # noqa: ANN201
    with h5py.File(args.molecule_info, "r") as f:
        metrics_json = f["metrics_json"][()]

    if args.raw_matrix is not None:
        outs.raw_matrix = martian.make_path("raw_matrix.h5").decode()
        shutil.copyfile(args.raw_matrix, outs.raw_matrix)
        _copy_metrics_json(metrics_json, outs.raw_matrix)

    if args.filtered_matrix is not None:
        outs.filtered_matrix = martian.make_path("filtered_matrix.h5").decode()
        shutil.copyfile(args.filtered_matrix, outs.filtered_matrix)
        _copy_metrics_json(metrics_json, outs.filtered_matrix)
