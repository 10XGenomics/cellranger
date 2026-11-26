# Copyright (c) 2016 10X Genomics, Inc. All rights reserved.

"""Report per-barcode and aggregate VDJ assembly and contig metrics for cell and bulk barcodes."""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
from collections import defaultdict
from typing import TYPE_CHECKING

import martian
import pandas as pd
from six import ensure_binary, ensure_str

import cellranger.h5_constants as h5_constants
import cellranger.library_constants as lib_constants
import cellranger.utils as cr_utils
import cellranger.vdj.reference as vdj_ref
import cellranger.vdj.report as vdj_report
import cellranger.vdj.utils as vdj_utils
from cellranger.library_constants import MULTI_REFS_PREFIX

if TYPE_CHECKING:
    from collections.abc import Iterator

    import cellranger.mro_types.filetypes as mro_filetypes

__MRO__ = """
stage REPORT_CONTIGS(
    in  path   vdj_reference_path,
    in  json   cell_barcodes,
    in  fasta  contigs,
    in  json   annotations,
    in  csv    filter_summary,
    in  tsv    umi_summary,
    in  tsv    umi_assignment_summary,
    in  string prefix,
    out json   summary,
    src py     "stages/vdj/report_contigs",
) split (
)
"""


class StageInputs(martian.Record):
    """REPORT_CONTIGS stage inputs."""

    vdj_reference_path: mro_filetypes.path | None
    cell_barcodes: mro_filetypes.json | None
    contigs: mro_filetypes.fasta
    annotations: mro_filetypes.json
    filter_summary: mro_filetypes.csv | None
    umi_summary: mro_filetypes.tsv | None
    umi_assignment_summary: mro_filetypes.tsv | None
    prefix: str | None


class StageOutputs(martian.Record):
    """REPORT_CONTIGS stage outputs."""

    summary: mro_filetypes.json


class ChunkInputs(StageInputs):
    """REPORT_CONTIGS chunk inputs."""


class ChunkOutputs(StageOutputs):
    """REPORT_CONTIGS chunk outputs."""


MIN_CHAIN_TYPE_CONTIG_FRAC = 0.05

MEM_GB_PER_UMI_SUMMARY_GB = 5.0

LIBRARY_TYPE = lib_constants.VDJ_LIBRARY_TYPE


def _iter_umi_assignment_counts_by_sorted_barcode(
    path: mro_filetypes.tsv | None,
) -> Iterator[tuple[bytes, tuple[int, int]]]:
    """Stream (barcode, (good_umi_count, unassigned_good_umi_count)) rows from umi_assignment_summary.

    Rows are sorted by barcode, so callers can merge-join this against another
    sorted barcode sequence (e.g. cell_barcodes.json) without fully loading either
    into memory. Barcode coverage relative to other files (e.g. cell_barcodes.json)
    is not verified here -- that is the caller's responsibility (see the merge-join
    in main()).
    """
    if not (path and os.path.isfile(path) and os.path.getsize(path) > 0):
        return
    with open(path, newline="") as f:
        prev_barcode = None
        for row in csv.DictReader(f, delimiter="\t"):
            barcode = ensure_binary(row["barcode"])
            sort_msg = f"umi_assignment_summary is not sorted: {prev_barcode!r} before {barcode!r}"
            assert prev_barcode is None or prev_barcode <= barcode, sort_msg
            prev_barcode = barcode
            yield barcode, (int(row["good_umi_count"]), int(row["unassigned_good_umi_count"]))


def split(args: StageInputs):  # noqa: ANN201
    mem_gb_annot = vdj_utils.get_mem_gb_from_annotations_json(args.annotations)

    umi_summary_bytes = os.path.getsize(args.umi_summary) if args.umi_summary else 0
    mem_gb_umi = math.ceil(MEM_GB_PER_UMI_SUMMARY_GB * float(umi_summary_bytes) / 1e9)

    mem_gb = max(mem_gb_annot, mem_gb_umi)
    mem_gb = max(mem_gb, 6)

    print(f"requested {mem_gb}")
    return {
        "chunks": [
            {
                "__mem_gb": max(h5_constants.MIN_MEM_GB, mem_gb),
            }
        ]
    }


def main(args: ChunkInputs, outs: ChunkOutputs):  # pylint: disable=too-many-locals  # noqa: ANN201
    prefix = ""
    if args.prefix is not None:
        prefix = ensure_str(args.prefix)
    print(prefix)
    reporter = vdj_report.VdjReporter(prefix)

    # Set a default value of 0 for number of paired cells so that it will be
    # present in the metric summary csv even when there are no paired cells
    # or in denovo mode
    reporter.get_metric_attr(
        prefix + "vdj_assembly_contig_pair_productive_full_len_bc_count", MULTI_REFS_PREFIX
    ).set_value(0)

    barcode_contigs: dict[bytes, list[tuple[bytes, bytes]]] = defaultdict(list)
    contig_annotations = {}

    # Get annotations for each contig
    with open(args.annotations) as f:
        annotations = json.load(f)
    for annotation in iter(annotations):
        contig_annotations[ensure_binary(annotation["contig_name"])] = annotation

    if args.umi_summary and os.path.isfile(args.umi_summary):
        file_size = os.path.getsize(args.umi_summary)
    else:
        file_size = 0
    if args.umi_summary and os.path.isfile(args.umi_summary) and file_size > 0:
        try:
            umi_summary = pd.read_csv(
                args.umi_summary,
                header=0,
                index_col=None,
                sep="\t",
                usecols=["barcode", "good_umi", "reads", "contigs"],
                converters={"barcode": ensure_binary},
            )
            umi_summary["barcode"] = umi_summary["barcode"].astype("S")
            umi_summary = umi_summary.groupby("barcode")
        except KeyError as exc:
            print("Key error when reading umi_summary file.  Diagnostic information below:")
            print(f"File size is: {file_size}")
            print("Decoded columns are: " + ",".join(x for x in umi_summary.columns))
            with open(args.umi_summary) as in_file:
                data = in_file.read()
                print("Start of File:\n" + data[:50] + "\n")
                print("End of File:\n" + data[-50:] + "\n")
            print("Please contact support@10xgenomics.com to report this problem.")
            raise exc  # noqa: TRY201
    else:
        umi_summary = None

    if args.filter_summary:
        filter_summary = vdj_utils.load_contig_summary_table(args.filter_summary)
    else:
        filter_summary = None

    # Get contigs for each barcode
    with open(args.contigs, "rb") as contigs_file:
        for contig_hdr, contig_seq in cr_utils.get_fasta_iter(contigs_file):
            contig_name = contig_hdr.split(b" ")[0]
            if filter_summary is not None and not vdj_utils.is_contig_filtered(
                filter_summary, contig_name
            ):
                continue

            barcode = vdj_utils.get_barcode_from_contig_name(contig_name)
            barcode_contigs[barcode].append((contig_name, contig_seq))

    # Compute metrics for each barcode
    if args.cell_barcodes:
        sorted_cell_barcodes = [
            ensure_binary(bc) for bc in vdj_utils.load_cell_barcodes_json(args.cell_barcodes)
        ]
    else:
        # Pass an empty barcode JSON for bulk
        sorted_cell_barcodes = []

    reference = vdj_ref.VdjReference(args.vdj_reference_path)

    umi_assignment_iter = _iter_umi_assignment_counts_by_sorted_barcode(args.umi_assignment_summary)
    next_umi_assignment = next(umi_assignment_iter, None)

    prev_barcode = None
    for barcode in sorted_cell_barcodes:
        sort_msg = f"cell_barcodes is not sorted: {prev_barcode!r} before {barcode!r}"
        assert prev_barcode is None or prev_barcode <= barcode, sort_msg
        prev_barcode = barcode

        contigs = barcode_contigs[barcode]
        annotations = [contig_annotations[contig[0]] for contig in contigs]
        reporter.vdj_barcode_contig_cb(barcode, contigs, annotations, reference, prefix)

        # Skip past any non-cell barcodes in umi_assignment_summary that are not in cell_barcodes
        while next_umi_assignment is not None and next_umi_assignment[0] < barcode:
            next_umi_assignment = next(umi_assignment_iter, None)

        bc_umi_assignment_counts = None
        if args.umi_assignment_summary:
            # Ensure that every cell barcode from cell_barcodes is present in umi_assignment_summary,
            # and their sorted barcode orders match, as expected.
            assert next_umi_assignment is not None, (
                f"cell barcode {barcode!r} is missing from umi_assignment_summary "
                "(ran out of rows before reaching it)"
            )
            assert next_umi_assignment[0] == barcode, (
                f"cell barcode {barcode!r} is missing from umi_assignment_summary, or "
                "the sorted barcode order differs for cell_barcodes and umi_assignment_summary: "
                f"(next unconsumed row: {next_umi_assignment!r})"
            )
            bc_umi_assignment_counts = next_umi_assignment[1]
            next_umi_assignment = next(umi_assignment_iter, None)

        if bc_umi_assignment_counts is not None:
            reporter.vdj_assembly_cb(
                None,
                annotations,
                reference,
                prefix,
                umi_assignment_counts=bc_umi_assignment_counts,
            )
        else:
            if umi_summary is not None and barcode in umi_summary.groups:
                bc_umi_summary = umi_summary.get_group(barcode)
            else:
                bc_umi_summary = None

            reporter.vdj_assembly_cb(bc_umi_summary, annotations, reference, prefix)

    reporter.report_summary_json(outs.summary)


def join(  # noqa: ANN201
    _args: StageInputs,
    outs: StageOutputs,
    _chunk_defs: list[ChunkInputs],
    chunk_outs: list[ChunkOutputs],
):
    shutil.copy(chunk_outs[0].summary, outs.summary)
