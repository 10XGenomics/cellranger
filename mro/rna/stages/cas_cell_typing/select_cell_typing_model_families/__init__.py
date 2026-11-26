#
# Copyright (c) 2025 10X Genomics, Inc. All rights reserved.
#
"""Select the cell typing model families that have an enabled method."""

from __future__ import annotations

from typing import TYPE_CHECKING

import martian

import cellranger.matrix as cr_matrix
from cellranger.cell_typing.common_cell_typing import model_family_enabled

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes

__MRO__ = """
stage SELECT_CELL_TYPING_MODEL_FAMILIES(
    in  string[]    model_families,
    in  string      cell_annotation_model,
    in  h5          filtered_matrix,
    in  bool        is_pd,
    out string[]    enabled_model_families,
    out map<string> enabled_model_family_map,
    out bool        no_enabled_model_families,
    src py          "stages/cas_cell_typing/select_cell_typing_model_families",
) using (
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """SELECT_CELL_TYPING_MODEL_FAMILIES stage inputs."""

    model_families: list[str]
    cell_annotation_model: str | None
    filtered_matrix: mro_filetypes.h5
    is_pd: bool


class StageOutputs(martian.Record):
    """SELECT_CELL_TYPING_MODEL_FAMILIES stage outputs."""

    enabled_model_families: list[str]
    enabled_model_family_map: dict[str, str]
    no_enabled_model_families: bool


# No split, so ChunkInputs = StageInputs and ChunkOutputs = StageOutputs
ChunkInputs = StageInputs
ChunkOutputs = StageOutputs


def main(args: StageInputs, outs: StageOutputs):  # noqa: ANN201
    genomes = cr_matrix.CountMatrix.get_genomes_from_h5(args.filtered_matrix)
    outs.enabled_model_families = [
        family
        for family in args.model_families
        if model_family_enabled(family, genomes, args.is_pd, args.cell_annotation_model)
    ]
    outs.enabled_model_family_map = {family: family for family in outs.enabled_model_families}
    outs.no_enabled_model_families = not outs.enabled_model_families
