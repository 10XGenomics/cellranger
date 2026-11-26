#
# Copyright (c) 2025 10X Genomics, Inc. All rights reserved.
#

"""Demultiplexing cell typing methods."""

import cellranger.matrix as cr_matrix
from cellranger.cell_typing.common_cell_typing import (
    azimuth_cell_types_disabled,
    cloud_cell_types_disabled,
)

__MRO__ = """
stage CELL_TYPING_DEMULTIPLEXER(
    in  string model_family,
    in  string cell_annotation_model,
    in  h5     filtered_matrix,
    in  bool   is_pd,
    out bool  disable_cloud_cell_types,
    out bool   disable_azimuth_cell_types,
    src py     "stages/cas_cell_typing/cell_typing_demultiplexer",
)
"""


def main(args, outs):  # noqa: ANN001, ANN201
    genomes = cr_matrix.CountMatrix.get_genomes_from_h5(args.filtered_matrix)
    outs.disable_cloud_cell_types = cloud_cell_types_disabled(
        args.model_family, genomes, args.is_pd, args.cell_annotation_model
    )
    outs.disable_azimuth_cell_types = azimuth_cell_types_disabled(args.model_family)
