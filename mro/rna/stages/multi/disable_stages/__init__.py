# Copyright (c) 2020 10X Genomics, Inc. All rights reserved.
#
"""Disable various stages based on analysis configuration."""

from __future__ import annotations

from typing import TYPE_CHECKING

import martian

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes

__MRO__ = """
stage DISABLE_STAGES(
    in  bool  no_bam,
    in  bool  disable_multi,
    in  bool  is_visium_hd,
    in  bool  is_pd,
    in  bool  is_spatial,
    in  tps.json target_panel_summary,
    in  csf[] probe_barcode_counts,
    in  asf[] alignments,
    in  bam[] unsorted_alignments,
    out bool  disable_legacy_bam,
    out bool  disable_sample_bams,
    out bool  disable_unsorted_bam,
    out bool  disable_subsampling,
    out bool  disable_on_target_subsampling,
    out string gex_all_reads_subsampling,
    out bool  disable_matrix_metrics,
    out bool  disable_calculate_targeted_metrics,
    out bool  no_probe_barcode_counts,
    out bool  no_probe_barcode_matrix_demux,
    src py    "stages/multi/disable_stages",
) using (
    volatile = strict,
)
"""


class StageInputs(martian.Record):
    """DISABLE_STAGES stage inputs."""

    no_bam: bool
    disable_multi: bool
    is_visium_hd: bool | None
    is_pd: bool
    is_spatial: bool
    target_panel_summary: mro_filetypes.tps_json | None
    probe_barcode_counts: list[mro_filetypes.csf] | None
    alignments: list[mro_filetypes.asf] | None
    unsorted_alignments: list[mro_filetypes.bam] | None


class StageOutputs(martian.Record):
    """DISABLE_STAGES stage outputs."""

    disable_legacy_bam: bool
    disable_sample_bams: bool
    disable_unsorted_bam: bool
    disable_subsampling: bool
    disable_on_target_subsampling: bool
    gex_all_reads_subsampling: str
    disable_matrix_metrics: bool
    disable_calculate_targeted_metrics: bool
    no_probe_barcode_counts: bool
    no_probe_barcode_matrix_demux: bool


class ChunkInputs(StageInputs):
    """DISABLE_STAGES chunk inputs."""


class ChunkOutputs(StageOutputs):
    """DISABLE_STAGES chunk outputs."""


def main(args: ChunkInputs, outs: ChunkOutputs) -> None:
    # Create one BAM file for the analysis for count.
    outs.disable_legacy_bam = args.no_bam or not args.disable_multi

    # Create one position-sorted BAM file per sample for multi with align_first=false.
    outs.disable_sample_bams = args.no_bam or args.disable_multi or not args.alignments

    # Create one unsorted BAM file per sample for multi with align_first=true.
    outs.disable_unsorted_bam = args.no_bam or args.disable_multi or not args.unsorted_alignments

    # Disable stages that require probe-barcode counts.
    outs.no_probe_barcode_counts = args.probe_barcode_counts is None

    # Disable demux probe-bc matrix if we are not in multi or have no probe barcode matrix
    outs.no_probe_barcode_matrix_demux = outs.no_probe_barcode_counts or args.disable_multi

    # disable subsampling iff this is a visium HD run
    outs.disable_subsampling = bool(args.is_visium_hd)

    # Subsample the on-target reads of targeted runs, except Visium HD.
    outs.disable_on_target_subsampling = (
        bool(args.is_visium_hd) or args.target_panel_summary is None
    )

    # The library-level sequencing saturation plot of the Flex multi web summary reads only the raw
    # reads per cell duplication fraction of the Gene Expression library from the all-reads
    # subsampling. Keep in step with DISABLE_FEATURE_STAGES.gex_all_reads_subsampling, the
    # per-sample copy.
    is_flex_cs = (
        not outs.disable_on_target_subsampling
        and not args.disable_multi
        and not args.is_pd
        and not args.is_spatial
    )
    outs.gex_all_reads_subsampling = "raw_rpc_only" if is_flex_cs else "all"

    # The on-target matrix metrics are only calculated for targeted runs.
    outs.disable_matrix_metrics = args.target_panel_summary is None

    # The per-gene targeted metrics are only calculated for targeted PD and spatial runs.
    outs.disable_calculate_targeted_metrics = args.target_panel_summary is None or not (
        args.is_pd or args.is_spatial
    )
