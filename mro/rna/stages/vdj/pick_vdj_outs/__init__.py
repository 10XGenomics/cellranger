# Copyright (c) 2019 10X Genomics, Inc. All rights reserved.
"""Pick T or B output."""

from __future__ import annotations

from typing import TYPE_CHECKING

import martian

from cellranger.cr_io import hard_link

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes
    from cellranger.mro_types.structs import VdjOutputsCS

__MRO__ = """
stage PICK_VDJ_OUTS(
    in  bool         disable_vdj_t,
    in  bool         disable_vdj_b,
    in  VdjOutputsCS vdj_t_outs,
    in  html         vdj_t_web_summary,
    in  VdjOutputsCS vdj_b_outs,
    in  html         vdj_b_web_summary,
    out VdjOutputsCS vdj_outs,
    out html         web_summary,
    src py           "stages/vdj/pick_vdj_outs",
)
"""


class StageInputs(martian.Record):
    """PICK_VDJ_OUTS stage inputs."""

    disable_vdj_t: bool
    disable_vdj_b: bool
    vdj_t_outs: VdjOutputsCS | None
    vdj_t_web_summary: mro_filetypes.html | None
    vdj_b_outs: VdjOutputsCS | None
    vdj_b_web_summary: mro_filetypes.html | None


class StageOutputs(martian.Record):
    """PICK_VDJ_OUTS stage outputs."""

    vdj_outs: VdjOutputsCS | None
    web_summary: mro_filetypes.html | None


class ChunkInputs(StageInputs):
    """PICK_VDJ_OUTS chunk inputs."""


class ChunkOutputs(StageOutputs):
    """PICK_VDJ_OUTS chunk outputs."""


def main(args: ChunkInputs, outs: ChunkOutputs):  # noqa: ANN201
    # Need to be exclusive. Could have taken just one as input
    assert args.disable_vdj_t ^ args.disable_vdj_b

    vdj_outs = (
        args.vdj_t_outs
        if not args.disable_vdj_t
        else args.vdj_b_outs
        if not args.disable_vdj_b
        else None
    )
    outs.vdj_outs = {k: hard_link(v) for k, v in vdj_outs.items()}  # type: ignore  # noqa: PGH003

    outs.web_summary = hard_link(
        args.vdj_t_web_summary
        if not args.disable_vdj_t
        else args.vdj_b_web_summary
        if not args.disable_vdj_b
        else None
    )
