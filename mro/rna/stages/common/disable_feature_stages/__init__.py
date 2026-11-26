# Copyright (c) 2019 10x Genomics, Inc. All rights reserved.
"""Looks at the sample def and determines which feature-counter calls can be disabled."""

from __future__ import annotations

from typing import TYPE_CHECKING

import martian

import cellranger.rna.library as rna_library

if TYPE_CHECKING:
    import cellranger.mro_types.structs as mro_structs

__MRO__ = """
stage DISABLE_FEATURE_STAGES(
    in  map[]                sample_def,
    in  bool                 disable_multi,
    in  bool                 disable_count,
    in  bool                 is_pd,
    in  bool                 in_disable_targeted,
    in  bool                 no_secondary_analysis,
    in  StaticPipelineConfig static_config,
    out bool                 disable_crispr_secondary_analysis,
    out bool                 disable_antibody,
    out bool                 disable_antigen,
    out bool                 disable_multiplexing,
    out bool                 disable_targeted,
    out bool                 disable_calculate_targeted_metrics,
    out string               gex_all_reads_subsampling,
    out bool                 disable_legacy_stages,
    out bool                 disable_library_cloupe,
    out bool                 disable_library_crispr_secondary_analysis,
    out bool                 disable_gex,
    src py                   "stages/common/disable_feature_stages",
) using (
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """DISABLE_FEATURE_STAGES stage inputs."""

    sample_def: list[dict] | None
    disable_multi: bool
    disable_count: bool
    is_pd: bool
    in_disable_targeted: bool
    no_secondary_analysis: bool
    static_config: mro_structs.StaticPipelineConfig | None


class StageOutputs(martian.Record):
    """DISABLE_FEATURE_STAGES stage outputs."""

    disable_crispr_secondary_analysis: bool
    disable_antibody: bool
    disable_antigen: bool
    disable_multiplexing: bool
    disable_targeted: bool
    disable_calculate_targeted_metrics: bool
    gex_all_reads_subsampling: str
    disable_legacy_stages: bool
    disable_library_cloupe: bool
    disable_library_crispr_secondary_analysis: bool
    disable_gex: bool


class ChunkInputs(StageInputs):
    """DISABLE_FEATURE_STAGES chunk inputs."""


class ChunkOutputs(StageOutputs):
    """DISABLE_FEATURE_STAGES chunk outputs."""


# StaticPipelineConfig field -> stage output that it must equal.
_STATIC_FLAGS = {
    "disable_antibody": "disable_antibody",
    "disable_antigen": "disable_antigen",
    "disable_crispr_secondary_analysis": "disable_crispr_secondary_analysis",
    "disable_library_crispr_secondary_analysis": "disable_library_crispr_secondary_analysis",
    "disable_multiplexing": "disable_multiplexing",
}


def main(args: ChunkInputs, outs: ChunkOutputs) -> None:
    _set_flags(args, outs)
    _check_static_config(args, outs)


def _check_static_config(args: ChunkInputs, outs: ChunkOutputs) -> None:
    """Fail if the pipeline's static_config disagrees with the flags computed here.

    The pipeline prunes subpipelines using static_config before it runs, so a
    mismatch would silently skip or run the wrong analyses.
    """
    if args.static_config is None:
        return
    mismatched = {
        flag: (args.static_config[flag], getattr(outs, output))
        for flag, output in _STATIC_FLAGS.items()
        if args.static_config[flag] != getattr(outs, output)
    }
    if mismatched:
        martian.exit(
            "static_config does not match the computed feature flags "
            f"(flag: (static, computed)): {mismatched}"
        )


def _set_flags(args: ChunkInputs, outs: ChunkOutputs) -> None:
    # this is a workaround so that this stage doesn't have to be disabled
    # instead we just instantly return reasonable outputs
    # if this stage can be disabled it causes disabled binding problems downstream
    if args.sample_def is None:
        outs.disable_crispr_secondary_analysis = True
        outs.disable_antibody = True
        outs.disable_antigen = True
        outs.disable_multiplexing = True
        outs.disable_legacy_stages = True
        outs.disable_targeted = True
        outs.disable_calculate_targeted_metrics = True
        outs.gex_all_reads_subsampling = "all"
        outs.disable_library_cloupe = True
        outs.disable_library_crispr_secondary_analysis = True
        outs.disable_gex = True
        return

    sample_def = args.sample_def
    library_types = [x.get("library_type") for x in sample_def if x.get("library_type") is not None]

    found_crispr = rna_library.CRISPR_LIBRARY_TYPE in library_types
    found_antibody = rna_library.ANTIBODY_LIBRARY_TYPE in library_types
    found_antigen = rna_library.ANTIGEN_LIBRARY_TYPE in library_types
    found_multiplexing = rna_library.MULTIPLEXING_LIBRARY_TYPE in library_types
    found_gex = rna_library.GENE_EXPRESSION_LIBRARY_TYPE in library_types

    outs.disable_crispr_secondary_analysis = not found_crispr or args.no_secondary_analysis
    outs.disable_antibody = not found_antibody
    outs.disable_antigen = not found_antigen
    outs.disable_multiplexing = not found_multiplexing or args.disable_multi
    outs.disable_gex = not found_gex
    outs.disable_targeted = args.in_disable_targeted
    # The per-gene targeted metrics are only calculated for PD runs.
    outs.disable_calculate_targeted_metrics = outs.disable_targeted or not args.is_pd
    # The sample pages of the Flex multi web summary show the library-level sequencing saturation
    # plot, so nothing reads the all-reads subsampling of the Gene Expression library per sample.
    # Keep in step with DISABLE_STAGES.gex_all_reads_subsampling, the library-level copy.
    is_flex_cs = not outs.disable_targeted and not args.disable_multi and not args.is_pd
    outs.gex_all_reads_subsampling = "skip" if is_flex_cs else "all"

    outs.disable_legacy_stages = (not args.is_pd) and (
        (not args.disable_multi) or args.disable_count
    )

    # A multi run analyzes counts per sample and has no library-level analysis, which the
    # library cloupe and library RNA analysis need.
    outs.disable_library_cloupe = (not args.disable_multi) or args.disable_count

    # Disable library CRISPR analysis if it's being run per sample.
    outs.disable_library_crispr_secondary_analysis = (
        outs.disable_crispr_secondary_analysis or not args.disable_multi
    )
