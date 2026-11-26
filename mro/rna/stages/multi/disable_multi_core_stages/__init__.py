#
# Copyright (c) 2024 10X Genomics, Inc. All rights reserved.
#
"""A helper stage to disable stages in SC_MULTI_CORE."""

from __future__ import annotations

from typing import TYPE_CHECKING

import martian

if TYPE_CHECKING:
    import cellranger.mro_types.structs as mro_structs

__MRO__ = """
stage DISABLE_MULTI_CORE_STAGES(
    in  bool     is_pd,
    in  bool     disable_gex,
    in  bool     disable_multi_count,
    in  bool     disable_count,
    in  bool     no_secondary_analysis,
    in  bool     skip_cell_annotation,
    in  StaticPipelineConfig static_config,
    out bool     disable_sample_cas_celltyping,
    out bool     disable_library_cas_celltyping,
    src py       "stages/multi/disable_multi_core_stages",
) using (
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """DISABLE_MULTI_CORE_STAGES stage inputs."""

    is_pd: bool
    disable_gex: bool
    disable_multi_count: bool
    disable_count: bool
    no_secondary_analysis: bool
    skip_cell_annotation: bool
    static_config: mro_structs.StaticPipelineConfig | None


class StageOutputs(martian.Record):
    """DISABLE_MULTI_CORE_STAGES stage outputs."""

    disable_sample_cas_celltyping: bool
    disable_library_cas_celltyping: bool
    cell_annotation_model_families: list[str]


class ChunkInputs(StageInputs):
    """DISABLE_MULTI_CORE_STAGES chunk inputs."""


class ChunkOutputs(StageOutputs):
    """DISABLE_MULTI_CORE_STAGES chunk outputs."""


def main(args: ChunkInputs, outs: ChunkOutputs) -> None:
    disable_cell_typing_totally = (
        bool(args.disable_gex)
        or bool(args.no_secondary_analysis)
        or bool(args.skip_cell_annotation)
    )
    if args.disable_gex:
        martian.alarm(
            "Not running cell annotation as there is no gene expression library in sample!"
        )
    if args.no_secondary_analysis:
        martian.alarm("Not running cell annotation as secondary analysis has been disabled!")

    outs.disable_sample_cas_celltyping = disable_cell_typing_totally or bool(
        args.disable_multi_count
    )
    outs.disable_library_cas_celltyping = disable_cell_typing_totally or bool(args.disable_count)

    # dont run cell typing at library level if it is run at sample level
    outs.disable_library_cas_celltyping = outs.disable_library_cas_celltyping or (
        not outs.disable_sample_cas_celltyping
    )

    if args.static_config is None:
        return
    # The library-level and per-sample count analyzers are mutually exclusive.
    # The library analyzer is off when the sample analyzer runs or count is off.
    computed = {
        "disable_library_cas": outs.disable_library_cas_celltyping,
        "disable_cell_annotation": bool(args.disable_count) or bool(args.skip_cell_annotation),
        "disable_library_count_analyzer": bool(args.disable_count)
        or not bool(args.disable_multi_count),
    }
    for name, value in computed.items():
        if bool(args.static_config[name]) != value:
            martian.exit(
                f"static_config.{name} ({args.static_config[name]}) does not match the "
                f"computed value ({value})."
            )
