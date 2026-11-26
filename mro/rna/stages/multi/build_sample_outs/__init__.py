# Copyright (c) 2020 10X Genomics, Inc. All rights reserved.
#
"""A helper stage to build CS outs tailored to the multiplexing strategy."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import martian

from cellranger.multi.build_per_sample_outs import build_sample_outs

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes
    import cellranger.mro_types.structs as mro_structs

__MRO__ = """
stage BUILD_SAMPLE_OUTS(
    in  SampleSlfeOuts      sample_slfe_outs,
    in  path                rna_analysis,
    in  path                crispr_analysis,
    in  cloupe              cloupe,
    in  html                web_summary,
    in  csv                 metrics_summary_csv,
    in  VdjOutputsCS        vdj_b_outs,
    in  VdjOutputsCS        vdj_t_outs,
    in  VdjOutputsCS        vdj_t_gd_outs,
    in  BeamAnalyzerOutputs beam_analyzer,
    in  CellTypesAllMethods cell_types,
    out SampleOutputsCS     sample_outs,
    src py                  "stages/multi/build_sample_outs",
)
"""


class StageInputs(martian.Record):
    """BUILD_SAMPLE_OUTS stage inputs."""

    sample_slfe_outs: mro_structs.SampleSlfeOuts | None
    rna_analysis: mro_filetypes.path | None
    crispr_analysis: mro_filetypes.path | None
    cloupe: mro_filetypes.cloupe | None
    web_summary: mro_filetypes.html | None
    metrics_summary_csv: mro_filetypes.csv | None
    vdj_b_outs: dict[str, Any] | None
    vdj_t_outs: dict[str, Any] | None
    vdj_t_gd_outs: dict[str, Any] | None
    beam_analyzer: dict[str, Any] | None
    cell_types: dict[str, Any] | None


class StageOutputs(martian.Record):
    """BUILD_SAMPLE_OUTS stage outputs."""

    sample_outs: dict[str, Any]


class ChunkInputs(StageInputs):
    """BUILD_SAMPLE_OUTS chunk inputs."""


class ChunkOutputs(StageOutputs):
    """BUILD_SAMPLE_OUTS chunk outputs."""


def main(args: ChunkInputs, outs: ChunkOutputs):  # noqa: ANN201
    """Create the per sample outs.

    Args:
        args:
        outs:

    Returns:
        None
    """
    build_sample_outs(args, outs)
