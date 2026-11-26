# Copyright (c) 2017 10X Genomics, Inc. All rights reserved.
#
"""Stage SUMMARIZE_ANALYSIS: package secondary analysis results into the analysis.h5/csv outputs."""

import json
import os

import h5py as h5

import cellranger.cr_io as cr_io
import cellranger.hdf5 as cr_h5

__MRO__ = """
stage SUMMARIZE_ANALYSIS(
    in  h5    matrix_h5,
    in  h5    pca_h5,
    in  h5    clustering_h5,
    in  h5    diffexp_h5,
    in  h5    tsne_h5,
    in  h5    umap_h5,
    in  path  pca_csv,
    in  path  clustering_csv,
    in  path  diffexp_csv,
    in  path  tsne_csv,
    in  path  umap_csv,
    in  json  multi_genome_summary,
    in  path  multi_genome_csv,
    in  path  multi_genome_json,
    in  bool  chemistry_batch_correction,
    in  float batch_score_before_correction,
    in  float batch_score_after_correction,
    out path  analysis,
    out path  analysis_csv,
    out json  summary,
    src py    "stages/analyzer/summarize_analysis",
) using (
    volatile = strict,
)
"""


def main(args, outs):  # noqa: ANN001, ANN201
    # The multi-genome outputs are null unless RUN_MULTIGENOME_ANALYSIS ran on a
    # multi-genome matrix, so spatial jobs have none. The CSV is produced whenever
    # the json is.
    if args.multi_genome_json:
        cr_io.hardlink_with_fallback(args.multi_genome_json, outs.analysis)
        cr_io.hardlink_with_fallback(args.multi_genome_csv, outs.analysis_csv)

    os.makedirs(outs.analysis, exist_ok=True)
    analysis_h5 = os.path.join(outs.analysis, "analysis.h5")

    # Pytables doesn't support variable len strings, so use h5py first
    with h5.File(args.matrix_h5, "r") as matrix, h5.File(analysis_h5, "w") as out:
        keys = list(matrix.keys())
        name = "matrix" if "matrix" in keys else keys[0]

        matrix.copy(matrix[name], out, name="matrix")

    h5s_to_combine = [
        x
        for x in (args.pca_h5, args.clustering_h5, args.diffexp_h5, args.umap_h5, args.tsne_h5)
        if x
    ]
    cr_h5.combine_h5s_into_one(analysis_h5, h5s_to_combine)

    if args.pca_csv:
        pca_dir = os.path.join(outs.analysis_csv, "pca")
        cr_io.hardlink_with_fallback(args.pca_csv, pca_dir)

    if args.clustering_csv:
        clustering_dir = os.path.join(outs.analysis_csv, "clustering")
        cr_io.hardlink_with_fallback(args.clustering_csv, clustering_dir)

    if args.diffexp_csv:
        diffexp_dir = os.path.join(outs.analysis_csv, "diffexp")
        cr_io.hardlink_with_fallback(args.diffexp_csv, diffexp_dir)

    if args.tsne_csv:
        tsne_dir = os.path.join(outs.analysis_csv, "tsne")
        cr_io.hardlink_with_fallback(args.tsne_csv, tsne_dir)

    if args.umap_csv:
        umap_dir = os.path.join(outs.analysis_csv, "umap")
        cr_io.hardlink_with_fallback(args.umap_csv, umap_dir)

    summary = {}

    # batch correction summary
    if args.chemistry_batch_correction is True:
        summary["batch_effect_score_before_correction"] = args.batch_score_before_correction
        summary["batch_effect_score_after_correction"] = args.batch_score_after_correction

    # The multi-genome summary is null unless RUN_MULTIGENOME_ANALYSIS ran on a
    # multi-genome matrix.
    if args.multi_genome_summary:
        with open(args.multi_genome_summary) as reader:
            multi_genome_summary = json.load(reader)
        summary.update(multi_genome_summary)

    with open(outs.summary, "w") as f:
        json.dump(summary, f, indent=4, sort_keys=True)
