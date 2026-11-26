# Copyright (c) 2017 10X Genomics, Inc. All rights reserved.
#
"""Stage that validates VDJ inputs (sample defs, reference, primers) before pipeline execution."""

from __future__ import annotations

from typing import TYPE_CHECKING

import martian

import cellranger.constants as cr_constants
import cellranger.preflight as cr_preflight
import cellranger.vdj.preflight as vdj_preflight
from cellranger.sample_def import SampleDef

if TYPE_CHECKING:
    import cellranger.mro_types.filetypes as mro_filetypes
    import cellranger.mro_types.structs as mro_structs

__MRO__ = """
stage VDJ_PREFLIGHT(
    in  SampleDef[] sample_def,
    in  path        vdj_reference_path,
    in  bool        denovo,
    in  bool        full_check,
    in  path        inner_enrichment_primers,
    in  string      chain_type,
    src py          "stages/vdj/vdj_preflight",
)
"""


class StageInputs(martian.Record):
    """VDJ_PREFLIGHT stage inputs."""

    sample_def: list[mro_structs.SampleDef]
    vdj_reference_path: mro_filetypes.path | None
    denovo: bool
    full_check: bool
    inner_enrichment_primers: mro_filetypes.path | None
    chain_type: str


class StageOutputs(martian.Record):
    """VDJ_PREFLIGHT stage outputs."""


class ChunkInputs(StageInputs):
    """VDJ_PREFLIGHT chunk inputs."""


class ChunkOutputs(StageOutputs):
    """VDJ_PREFLIGHT chunk outputs."""


def run_preflight_checks(args: StageInputs):  # noqa: ANN201
    """Validate the sample defs, VDJ reference, and enrichment primers, raising on failure."""
    print("Checking sample info...")
    sample_defs = [SampleDef.from_dict(s) for s in args.sample_def]
    cr_preflight.check_sample_def(sample_defs, pipeline=cr_constants.PIPELINE_VDJ)

    print("Checking reference...")
    vdj_preflight.check_refdata(args.vdj_reference_path, args.denovo)

    print("Checking inner enrichment primers...")
    vdj_preflight.check_inner_enrichment_primers(
        args.inner_enrichment_primers, args.vdj_reference_path
    )

    print("Checking chain...")
    vdj_preflight.check_chain(args.chain_type)

    # Open file handles limit - per CELLRANGER-824, only check this on the execution machine.
    # We can tell if we're on the execution machine by looking testing `not args.full_check`
    if args.full_check:
        print("Checking system environment...")
        cr_preflight.check_environment()


def main(args: ChunkInputs, _outs: ChunkOutputs):  # noqa: ANN201
    try:
        run_preflight_checks(args)
    except cr_preflight.PreflightException as e:
        martian.exit(e.msg)

    cr_preflight.record_package_versions()
