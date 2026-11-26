# Copyright (c) 2018 10X Genomics, Inc. All rights reserved
#
"""Stage SUMMARIZE_CRISPR_ANALYSIS: package CRISPR protospacer-calling outputs and metrics."""

from __future__ import annotations

import os
from typing import TYPE_CHECKING

import martian

import cellranger.cr_io as cr_io
import cellranger.feature.crispr.protospacer_calling as protospacer_calling

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes

__MRO__ = """
stage SUMMARIZE_CRISPR_ANALYSIS(
    in  csv  protospacer_calls_summary,
    in  csv  protospacer_calls_per_cell,
    in  json cells_per_protospacer,
    in  csv  protospacer_umi_thresholds_csv,
    in  json protospacer_umi_thresholds_json,
    in  csv  perturbation_efficiencies_by_feature,
    in  csv  perturbations_efficiencies_by_target,
    in  path perturbation_effects_by_feature,
    in  path perturbation_effects_by_target,
    out path crispr_analysis,
    src py   "stages/feature/summarize_crispr_analysis",
) using (
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """SUMMARIZE_CRISPR_ANALYSIS stage inputs."""

    protospacer_calls_summary: mro_filetypes.csv | None
    protospacer_calls_per_cell: mro_filetypes.csv | None
    cells_per_protospacer: mro_filetypes.json | None
    protospacer_umi_thresholds_csv: mro_filetypes.csv | None
    protospacer_umi_thresholds_json: mro_filetypes.json | None
    perturbation_efficiencies_by_feature: mro_filetypes.csv | None
    perturbations_efficiencies_by_target: mro_filetypes.csv | None
    perturbation_effects_by_feature: mro_filetypes.path | None
    perturbation_effects_by_target: mro_filetypes.path | None


class StageOutputs(martian.Record):
    """SUMMARIZE_CRISPR_ANALYSIS stage outputs."""

    crispr_analysis: mro_filetypes.path


class ChunkInputs(StageInputs):
    """SUMMARIZE_CRISPR_ANALYSIS chunk inputs."""


class ChunkOutputs(StageOutputs):
    """SUMMARIZE_CRISPR_ANALYSIS chunk outputs."""


def main(args: ChunkInputs, outs: ChunkOutputs):  # noqa: ANN201
    list_of_files = [
        args.protospacer_calls_summary,
        args.protospacer_calls_per_cell,
        args.cells_per_protospacer,
        args.protospacer_umi_thresholds_csv,
        args.protospacer_umi_thresholds_json,
        args.perturbation_efficiencies_by_feature,
        args.perturbations_efficiencies_by_target,
    ]

    os.makedirs(outs.crispr_analysis, exist_ok=True)

    for file_path, file_name in zip(
        list_of_files, protospacer_calling.CRISPR_ANALYSIS_FILE_NAMES, strict=False
    ):
        if file_path is None:
            continue
        cr_io.hardlink_with_fallback(file_path, os.path.join(outs.crispr_analysis, file_name))

    if args.perturbation_effects_by_feature and os.path.isdir(args.perturbation_effects_by_feature):
        perturbation_effects_by_feature_dir = os.path.join(
            outs.crispr_analysis, "perturbation_effects_by_feature"
        )
        os.makedirs(perturbation_effects_by_feature_dir, exist_ok=True)
        cr_io.hardlink_with_fallback(
            args.perturbation_effects_by_feature,
            perturbation_effects_by_feature_dir,
        )

    if args.perturbation_effects_by_target and os.path.isdir(args.perturbation_effects_by_target):
        perturbation_effects_by_target_dir = os.path.join(
            outs.crispr_analysis, "perturbation_effects_by_target"
        )
        os.makedirs(perturbation_effects_by_target_dir, exist_ok=True)
        cr_io.hardlink_with_fallback(
            args.perturbation_effects_by_target,
            perturbation_effects_by_target_dir,
        )
