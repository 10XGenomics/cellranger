# Copyright (c) 2019 10X Genomics, Inc. All rights reserved.
"""Create a config that determines which subpipelines will be run."""

from __future__ import annotations

from typing import TYPE_CHECKING

import martian

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes
    import cellranger.mro_types.structs as mro_structs

__MRO__ = """
stage _MAKE_VDJ_CONFIG(
    in  VdjInputsCS          vdj_t_input,
    in  VdjInputsCS          vdj_t_gd_input,
    in  VdjInputsCS          vdj_b_input,
    in  bool                 disable_vdj,
    in  bool                 disable_count,
    in  path                 vdj_reference_path,
    in  StaticPipelineConfig static_config,
    out bool                 count_is_enabled,
    out bool                 disable_vdj_b,
    out bool                 disable_vdj_t,
    out bool                 disable_vdj_t_gd,
    out bool                 has_no_vdj_ref,
    src py                   "stages/common/make_vdj_config",
) using (
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """_MAKE_VDJ_CONFIG stage inputs."""

    vdj_t_input: mro_structs.VdjInputsCS | None
    vdj_t_gd_input: mro_structs.VdjInputsCS | None
    vdj_b_input: mro_structs.VdjInputsCS | None
    disable_vdj: bool
    disable_count: bool
    vdj_reference_path: mro_filetypes.path | None
    static_config: mro_structs.StaticPipelineConfig | None


class StageOutputs(martian.Record):
    """_MAKE_VDJ_CONFIG stage outputs."""

    count_is_enabled: bool
    disable_vdj_b: bool
    disable_vdj_t: bool
    disable_vdj_t_gd: bool
    has_no_vdj_ref: bool


class ChunkInputs(StageInputs):
    """_MAKE_VDJ_CONFIG chunk inputs."""


class ChunkOutputs(StageOutputs):
    """_MAKE_VDJ_CONFIG chunk outputs."""


def main(args: ChunkInputs, outs: ChunkOutputs) -> None:
    outs.count_is_enabled = not args.disable_count
    outs.disable_vdj_t = args.vdj_t_input is None or args.disable_vdj
    outs.disable_vdj_t_gd = args.vdj_t_gd_input is None or args.disable_vdj
    outs.disable_vdj_b = args.vdj_b_input is None or args.disable_vdj
    outs.has_no_vdj_ref = args.vdj_reference_path is None
    _check_static_config(args, outs)


def _check_static_config(args: ChunkInputs, outs: ChunkOutputs) -> None:
    """Fail if static_config disables a VDJ chain that is enabled at runtime.

    The pipeline prunes the chain's subpipelines using static_config before it
    runs, so such a chain would silently produce no outputs.
    """
    if args.static_config is None:
        return
    enabled_but_pruned = [
        flag
        for flag in ("disable_vdj_t", "disable_vdj_t_gd", "disable_vdj_b")
        if args.static_config[flag] and not getattr(outs, flag)
    ]
    if enabled_but_pruned:
        martian.exit(
            f"static_config disables VDJ chains that are enabled at runtime: {enabled_but_pruned}"
        )
