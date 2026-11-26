# Copyright (c) 2026 10X Genomics, Inc. All rights reserved.
#
"""Key the per-sample VDJ analyzer outputs by sample ID.

The per-sample VDJ analyzer is map-called over an array, so its fork names are
short and do not depend on sample IDs. This stage pairs each element of that
array with the sample it was split from and returns a map keyed by sample ID.
Hard-linked analyzer file names use the array index rather than the sample ID.
Each sample's metrics summary is also hard-linked as
sample_metrics/<sample_id>_summary.json, the path telemetry reads. The
subdirectory keeps these sample-ID-derived names disjoint from the analyzer
links.
"""

from __future__ import annotations

import os
from typing import TYPE_CHECKING, Any

import martian

import cellranger.cr_io as cr_io

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes
    import cellranger.mro_types.structs as mro_structs

__MRO__ = """
stage KEY_VDJ_ANALYZER_BY_SAMPLE(
    in  VdjDemuxSampleInfo[] per_sample_info,
    in  VDJ_ANALYZER[]       per_sample_analyzer,
    out map<VDJ_ANALYZER>    per_sample,
    out map<json>            metrics_summary,
    src py                   "stages/multi/key_vdj_analyzer_by_sample",
) using (
    volatile = false,
) retain (
    metrics_summary,
)
"""


class StageInputs(martian.Record):
    """KEY_VDJ_ANALYZER_BY_SAMPLE stage inputs."""

    per_sample_info: list[mro_structs.VdjDemuxSampleInfo] | None
    per_sample_analyzer: list[dict[str, Any] | None] | None


class StageOutputs(martian.Record):
    """KEY_VDJ_ANALYZER_BY_SAMPLE stage outputs."""

    per_sample: dict[str, dict[str, Any] | None] | None
    metrics_summary: dict[str, mro_filetypes.json | None] | None


def key_by_sample(
    per_sample_info: list[mro_structs.VdjDemuxSampleInfo] | None,
    per_sample_analyzer: list[dict[str, Any] | None] | None,
) -> dict[str, dict[str, Any] | None]:
    """Return the analyzer outputs keyed by sample ID, hard-linked into this stage.

    Element i of per_sample_analyzer belongs to element i of per_sample_info.
    A null input is treated as empty, so non-multi runs, which have no
    per-sample info, produce an empty map, as downstream stages expect.
    """
    per_sample_info = per_sample_info or []
    per_sample_analyzer = per_sample_analyzer or []
    if len(per_sample_info) != len(per_sample_analyzer):
        martian.throw(
            f"per_sample_info has {len(per_sample_info)} elements "
            f"but per_sample_analyzer has {len(per_sample_analyzer)}"
        )

    per_sample: dict[str, dict[str, Any] | None] = {}
    for index, (info, analyzer) in enumerate(
        zip(per_sample_info, per_sample_analyzer, strict=True)
    ):
        sample_id = info["sample_id"]
        if sample_id in per_sample:
            martian.throw(f"duplicate sample_id {sample_id!r} in per_sample_info")
        per_sample[sample_id] = cr_io.recursive_hard_link_dict(
            analyzer, prefixes=[f"sample{index}"]
        )
    return per_sample


def metrics_summary_by_sample(
    per_sample: dict[str, dict[str, Any] | None] | None,
) -> dict[str, mro_filetypes.json | None] | None:
    """Return each sample's metrics summary hard-linked as sample_metrics/<sample_id>_summary.json."""
    if per_sample is None:
        return None
    metrics_dir = martian.make_path("sample_metrics").decode()
    os.makedirs(metrics_dir, exist_ok=True)
    metrics_summary: dict[str, mro_filetypes.json | None] = {}
    for sample_id, analyzer in per_sample.items():
        report = analyzer["report"] if analyzer is not None else None
        path = report["metrics_summary_json"] if report is not None else None
        if path is None:
            metrics_summary[sample_id] = None
            continue
        new_path = os.path.join(metrics_dir, f"{sample_id}_summary.json")
        if os.path.lexists(new_path):
            martian.throw(f"metrics summary destination already exists: {new_path}")
        cr_io.hardlink_with_fallback(path, new_path)
        metrics_summary[sample_id] = new_path
    return metrics_summary


def main(args: StageInputs, outs: StageOutputs) -> None:
    outs.per_sample = key_by_sample(args.per_sample_info, args.per_sample_analyzer)
    outs.metrics_summary = metrics_summary_by_sample(outs.per_sample)
