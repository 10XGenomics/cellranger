# Copyright (c) 2017 10X Genomics, Inc. All rights reserved.
#
"""Stage RUN_MULTIGENOME_ANALYSIS: species-mixing (barnyard) analysis for multi-genome references."""

import math

import martian

import cellranger.analysis.multigenome as cr_mg_analysis
import cellranger.cr_io as cr_io
import cellranger.h5_constants as h5_constants
from cellranger.matrix import CountMatrix

__MRO__ = """
stage RUN_MULTIGENOME_ANALYSIS(
    in  h5   filtered_matrices_h5,
    out path multi_genome_csv,
    out path multi_genome_json,
    out json multi_genome_summary,
    src py   "stages/analyzer/run_multigenome_analysis",
) split using (
)
"""


def is_multi_genome_with_cells(filtered_matrices_h5: str) -> bool:
    """Return whether the matrix has more than one genome and more than one barcode."""
    if len(CountMatrix.get_genomes_from_h5(filtered_matrices_h5)) <= 1:
        return False
    _, num_barcodes, _ = CountMatrix.load_dims_from_h5(filtered_matrices_h5)
    return num_barcodes > 1


def split(args):  # noqa: ANN001, ANN201
    if not is_multi_genome_with_cells(args.filtered_matrices_h5):
        return {"chunks": []}

    mem_gb = CountMatrix.get_mem_gb_from_matrix_h5(args.filtered_matrices_h5)

    chunks = [{"__mem_gb": math.ceil(max(h5_constants.MIN_MEM_GB, mem_gb))}]
    return {"chunks": chunks}


def main(args, outs):  # noqa: ANN001, ANN201
    filtered_matrix = CountMatrix.load_h5_file(args.filtered_matrices_h5)
    analysis = cr_mg_analysis.MultiGenomeAnalysis(filtered_matrix)
    analysis.run_all()
    analysis.save_summary_json(outs.multi_genome_summary)
    analysis.save_gem_class_json(outs.multi_genome_json)
    analysis.save_gem_class_csv(outs.multi_genome_csv)


def join(args, outs, chunk_defs, chunk_outs):  # noqa: ANN001, ANN201, ARG001 FIXME
    if not is_multi_genome_with_cells(args.filtered_matrices_h5):
        martian.clear(outs)
        return

    chunk_out = chunk_outs[0]
    cr_io.hardlink_with_fallback(chunk_out.multi_genome_summary, outs.multi_genome_summary)
    cr_io.hardlink_with_fallback(chunk_out.multi_genome_csv, outs.multi_genome_csv)
    cr_io.hardlink_with_fallback(chunk_out.multi_genome_json, outs.multi_genome_json)
