# Copyright (c) 2025 10X Genomics, Inc. All rights reserved.
#
"""Copy metrics_json from per-sample molecule_info h5 files into per-sample matrix h5 files."""

from __future__ import annotations

import os
import shutil
from typing import TYPE_CHECKING

import h5py
import martian

import cellranger.cr_io as cr_io
import cellranger.matrix as cr_matrix

if TYPE_CHECKING:
    import cellranger.mro_types.structs as mro_structs

__MRO__ = """
stage ADD_H5_METRICS_TO_SAMPLE_MATRICES(
    in  SampleMatrices[]     sample_matrices,
    in  SampleMoleculeInfo[] molecule_infos,
    out SampleMatrices[]     sample_matrices,
    src py                   "stages/common/add_h5_metrics_to_sample_matrices",
) using (
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """ADD_H5_METRICS_TO_SAMPLE_MATRICES stage inputs."""

    sample_matrices: list[mro_structs.SampleMatrices]
    molecule_infos: list[mro_structs.SampleMoleculeInfo]


class StageOutputs(martian.Record):
    """ADD_H5_METRICS_TO_SAMPLE_MATRICES stage outputs."""

    sample_matrices: list[mro_structs.SampleMatrices]


_MATRIX_H5_FIELDS = ("filtered_matrix_h5", "raw_matrix_h5")
_FILE_PASSTHROUGH_FIELDS = ("filtered_barcodes", "aggregate_barcodes")
_MEX_DIR_FIELDS = ("filtered_matrix_mex", "raw_matrix_mex")

# All fields of the `SampleMatrices` MRO struct (mro/rna/_cr_lib_stages.mro), other than
# `sample`, must be accounted for above. This is checked at runtime (rather than relying on
# these tuples alone) so that a field added/renamed/removed in that struct fails.
_ALL_HANDLED_FIELDS = frozenset(
    {"sample", *_MATRIX_H5_FIELDS, *_FILE_PASSTHROUGH_FIELDS, *_MEX_DIR_FIELDS}
)


def _write_metrics_json(metrics_json: bytes, dest_path: str) -> None:
    with h5py.File(dest_path, "r+") as f:
        if "metrics_json" in f:
            del f["metrics_json"]
        matrix_group = f.require_group(cr_matrix.MATRIX)
        if "metrics_json" in matrix_group:
            del matrix_group["metrics_json"]
        matrix_group.create_dataset("metrics_json", data=metrics_json)


def main(args: StageInputs, outs: StageOutputs):  # noqa: ANN201
    mol_info_by_sample = {m["sample"]: m["h5_file"] for m in args.molecule_infos}

    updated = []
    for sample_mat in args.sample_matrices:
        unhandled = sample_mat.keys() - _ALL_HANDLED_FIELDS
        assert not unhandled, (
            f"SampleMatrices has fields not handled by this stage: {sorted(unhandled)}. "
            "Update _MATRIX_H5_FIELDS/_FILE_PASSTHROUGH_FIELDS/_MEX_DIR_FIELDS above."
        )

        sample = sample_mat["sample"]
        mol_info_h5 = mol_info_by_sample.get(sample)
        if mol_info_h5 is None:
            updated.append(sample_mat)
            continue

        with h5py.File(mol_info_h5, "r") as f:
            metrics_json = f["metrics_json"][()]

        new_mat = dict(sample_mat)
        for key in _MATRIX_H5_FIELDS:
            in_path = sample_mat.get(key)
            if in_path is None:
                continue
            out_path = martian.make_path(f"{sample}_{key}.h5").decode()
            shutil.copyfile(in_path, out_path)
            _write_metrics_json(metrics_json, out_path)
            new_mat[key] = out_path

        # Hard-link pass-through file fields so VDR cleanup of the upstream chunk
        # doesn't invalidate paths still referenced in our output struct.
        for key in _FILE_PASSTHROUGH_FIELDS:
            src = new_mat.get(key)
            if src is None:
                continue
            dst = martian.make_path(os.path.basename(src)).decode()
            cr_io.hardlink_with_fallback(src, dst)
            new_mat[key] = dst

        # Hard-link MEX directory contents. `hardlink_with_fallback` recurses into
        # directories itself, so the set of files inside need not be enumerated here.
        for key in _MEX_DIR_FIELDS:
            src_dir = new_mat.get(key)
            if src_dir is None:
                continue
            new_dir = martian.make_path(os.path.basename(src_dir)).decode()
            cr_io.hardlink_with_fallback(src_dir, new_dir)
            new_mat[key] = new_dir

        updated.append(new_mat)

    outs.sample_matrices = updated
