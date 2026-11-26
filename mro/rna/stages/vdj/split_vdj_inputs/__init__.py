# Copyright (c) 2019 10X Genomics, Inc. All rights reserved.
"""Decide which is T vs B vs T(Gamma/Delta) inputs."""

from __future__ import annotations

import os
from typing import TYPE_CHECKING

import martian

import cellranger.cr_io as cr_io
import cellranger.rna.library as rna_library

if TYPE_CHECKING:
    import cellranger.mro_types.structs as mro_structs

__MRO__ = """
stage SPLIT_VDJ_INPUTS(
    in  VdjInputs[]    vdj_inputs,
    in  ChemistryDef[] vdj_chemistry_defs,
    in  string[]       vdj_receptors,
    in  string[]       vdj_config_declared_platforms,
    out VdjInputs      vdj_t_input,
    out ChemistryDef   vdj_t_chemistry_def,
    out string         vdj_t_receptor,
    out string         vdj_t_config_declared_platform,
    out VdjInputs      vdj_t_gd_input,
    out ChemistryDef   vdj_t_gd_chemistry_def,
    out string         vdj_t_gd_receptor,
    out string         vdj_t_gd_config_declared_platform,
    out VdjInputs      vdj_b_input,
    out ChemistryDef   vdj_b_chemistry_def,
    out string         vdj_b_receptor,
    out string         vdj_b_config_declared_platform,
    src py             "stages/vdj/split_vdj_inputs",
)
"""

TCR_RECEPTOR = "TR"
TCRGD_RECEPTOR = "TR_GD"
BCR_RECEPTOR = "IG"


class StageInputs(martian.Record):
    """SPLIT_VDJ_INPUTS stage inputs."""

    vdj_inputs: list[mro_structs.VdjInputs]
    vdj_chemistry_defs: list[mro_structs.ChemistryDef]
    vdj_receptors: list[str | None]
    vdj_config_declared_platforms: list[str | None]


class StageOutputs(martian.Record):
    """SPLIT_VDJ_INPUTS stage outputs."""

    vdj_t_input: mro_structs.VdjInputs | None
    vdj_t_chemistry_def: mro_structs.ChemistryDef | None
    vdj_t_receptor: str | None
    vdj_t_config_declared_platform: str | None
    vdj_t_gd_input: mro_structs.VdjInputs | None
    vdj_t_gd_chemistry_def: mro_structs.ChemistryDef | None
    vdj_t_gd_receptor: str | None
    vdj_t_gd_config_declared_platform: str | None
    vdj_b_input: mro_structs.VdjInputs | None
    vdj_b_chemistry_def: mro_structs.ChemistryDef | None
    vdj_b_receptor: str | None
    vdj_b_config_declared_platform: str | None


class ChunkInputs(StageInputs):
    """SPLIT_VDJ_INPUTS chunk inputs."""


class ChunkOutputs(StageOutputs):
    """SPLIT_VDJ_INPUTS chunk outputs."""


def hard_link_dynamic_whitelists(chem: mro_structs.ChemistryDef, library_type: str) -> None:
    """Hard link the dynamic translation whitelists of a chemistry def into this stage.

    The whitelists would otherwise be deleted by VDR once the upstream stage
    that generated them is no longer referenced by any unfinished stage.
    Each link is named with the metric prefix of the library type followed by the original
    file name, e.g. `VDJ-T_VDJ_probe_barcode_translation_whitelist.tsv`, which is unique per
    VDJ library type.
    """
    for component in chem["barcode"]:
        whitelist = component["whitelist"]
        path = whitelist["translation_whitelist_path"]
        if path:
            prefix = rna_library.get_library_type_metric_prefix(library_type)
            whitelist["translation_whitelist_path"] = cr_io.hard_link(
                path, f"{prefix}{os.path.basename(path)}"
            )


def hard_link_inner_enrichment_primers(vdj_input: mro_structs.VdjInputs, prefix: str) -> None:
    """Hard link the inner enrichment primers file of a VDJ input into this stage.

    The file is owned by PARSE_MULTI_CONFIG, so VDR would delete it once this stage
    completes, long before the VDJ assembler reads it. The link is named with the
    given prefix, which is unique per VDJ library type, since every library type
    may point at the same source file.
    """
    primers = vdj_input["inner_enrichment_primers"]
    if primers:
        vdj_input["inner_enrichment_primers"] = cr_io.hard_link(
            primers, f"{prefix}_inner_enrichment_primers.txt"
        )


def main(args: ChunkInputs, outs: ChunkOutputs):  # noqa: ANN201
    assert len(args.vdj_inputs) > 0
    assert len(args.vdj_inputs) == len(args.vdj_chemistry_defs)
    assert len(args.vdj_inputs) == len(args.vdj_receptors)
    assert len(args.vdj_inputs) == len(args.vdj_config_declared_platforms)

    # this is paranoid, but ensure we've null outputs
    outs.vdj_t_input = None
    outs.vdj_t_gd_input = None
    outs.vdj_b_input = None
    for inp, chem, receptor, config_declared_platform in zip(
        args.vdj_inputs,
        args.vdj_chemistry_defs,
        args.vdj_receptors,
        args.vdj_config_declared_platforms,
        strict=False,
    ):
        if receptor == TCR_RECEPTOR or receptor is None:  # Denovo or TCR
            if outs.vdj_t_input is None:
                outs.vdj_t_input = inp
                outs.vdj_t_chemistry_def = chem
                outs.vdj_t_receptor = receptor
                outs.vdj_t_config_declared_platform = config_declared_platform
            else:
                assert outs.vdj_t_chemistry_def == chem, (
                    f"mismatched VDJ-T chemistry: {chem} != {outs.vdj_t_chemistry_def}"
                )
                assert outs.vdj_t_receptor == receptor, (
                    f"mismatched VDJ(-T) receptor: {receptor} != {outs.vdj_t_receptor}"
                )
                for k, v in outs.vdj_t_input.items():
                    if k == "sample_def":
                        continue
                    assert v == inp[k], f"mismatched VDJ-T {k}: {v} != {inp[k]}"
                outs.vdj_t_input["sample_def"].extend(inp["sample_def"])
        elif receptor == TCRGD_RECEPTOR:  # TCR Gamma/Delta
            if outs.vdj_t_gd_input is None:
                outs.vdj_t_gd_input = inp
                outs.vdj_t_gd_chemistry_def = chem
                outs.vdj_t_gd_receptor = receptor
                outs.vdj_t_gd_config_declared_platform = config_declared_platform
            else:
                assert outs.vdj_t_gd_chemistry_def == chem, (
                    f"mismatched VDJ-T chemistry: {chem} != {outs.vdj_t_gd_chemistry_def}"
                )
                assert outs.vdj_t_gd_receptor == receptor, (
                    f"mismatched VDJ(-T) receptor: {receptor} != {outs.vdj_t_gd_receptor}"
                )
                for k, v in outs.vdj_t_gd_input.items():
                    if k == "sample_def":
                        continue
                    assert v == inp[k], f"mismatched VDJ-T {k}: {v} != {inp[k]}"
                outs.vdj_t_gd_input["sample_def"].extend(inp["sample_def"])
        elif receptor == BCR_RECEPTOR:
            if outs.vdj_b_input is None:
                outs.vdj_b_input = inp
                outs.vdj_b_chemistry_def = chem
                outs.vdj_b_receptor = receptor
                outs.vdj_b_config_declared_platform = config_declared_platform
            else:
                assert outs.vdj_b_chemistry_def == chem, (
                    f"mismatched VDJ-B chemistry: {chem} != {outs.vdj_b_chemistry_def}"
                )
                assert outs.vdj_b_receptor == receptor, (
                    f"mismatched VDJ(-B) receptor: {receptor} != {outs.vdj_b_receptor}"
                )
                for k, v in outs.vdj_b_input.items():
                    if k == "sample_def":
                        continue
                    assert v == inp[k], f"mismatched VDJ-B {k}: {v} != {inp[k]}"
                outs.vdj_b_input["sample_def"].extend(inp["sample_def"])
        else:
            martian.exit(f"Unknown receptor {receptor}")

    if outs.vdj_t_input is not None:
        hard_link_dynamic_whitelists(outs.vdj_t_chemistry_def, "VDJ-T")
        hard_link_inner_enrichment_primers(outs.vdj_t_input, "vdj_t")
    if outs.vdj_t_gd_input is not None:
        hard_link_dynamic_whitelists(outs.vdj_t_gd_chemistry_def, "VDJ-T-GD")
        hard_link_inner_enrichment_primers(outs.vdj_t_gd_input, "vdj_t_gd")
    if outs.vdj_b_input is not None:
        hard_link_dynamic_whitelists(outs.vdj_b_chemistry_def, "VDJ-B")
        hard_link_inner_enrichment_primers(outs.vdj_b_input, "vdj_b")
