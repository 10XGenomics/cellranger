# Copyright (c) 2022 10X Genomics, Inc. All rights reserved.
#

"""Figures out if gDNA stages should be run."""

import martian

import cellranger.csv_io as cr_csv_io

__MRO__ = """
stage DISABLE_TARGETED_STAGES(
    in  csv  probe_set,
    in  h5   raw_probe_bc_matrix,
    out bool disable_targeted_gdna,
    src py   "stages/targeted/disable_targeted_stages",
)
"""
# also in Rust in cr_lib/stages/collate_probe_metrics.rs
GDNA_GENE_THRESHOLD = 25


def main(args, outs):  # noqa: ANN001, ANN201
    """Determine if the gDNA analysis is disabled.

    Disabled if there is no raw probe barcode matrix, which is only produced
    for probe-based chemistries, or if there are fewer than GDNA_GENE_THRESHOLD
    genes with both spliced and unspliced probes.

    Args:
        args (An object with two inputs):
            args.probe_set : path to probe set reference
            args.raw_probe_bc_matrix : path to the raw probe barcode matrix
        outs (An object with one utput):
            outs.disable_targeted_gdna: (bool) True if gDNA analysis should be disable
    """
    if args.raw_probe_bc_matrix is None:
        outs.disable_targeted_gdna = True
        martian.log_info("Skipping gDNA analysis because there is no raw probe barcode matrix")
    elif (
        (args.probe_set is None)
        or ("region" not in cr_csv_io.load_csv_columnnames(args.probe_set))
        or ("gene_id" not in cr_csv_io.load_csv_columnnames(args.probe_set))
    ):
        outs.disable_targeted_gdna = True
        martian.log_info(
            "Skipping gDNA analysis because the probe set reference does not contain region annotations"
        )
    else:
        gene_ids = cr_csv_io.read_target_features_csv(args.probe_set, header="gene_id", comment="#")
        gene_regions = cr_csv_io.read_target_features_csv(
            args.probe_set, header="region", comment="#"
        )

        unspliced_genes = {
            x[0] for x in zip(gene_ids, gene_regions, strict=False) if x[1] == "unspliced"
        }
        spliced_genes = {
            x[0] for x in zip(gene_ids, gene_regions, strict=False) if x[1] == "spliced"
        }

        num_genes_with_spliced_unspliced_probes = len(unspliced_genes.intersection(spliced_genes))
        if num_genes_with_spliced_unspliced_probes < GDNA_GENE_THRESHOLD:
            martian.log_info(
                "Skipping gDNA analysis because the probe set reference has "
                + f"fewer than {GDNA_GENE_THRESHOLD} genes with both spliced and"
                + "unspliced probes."
            )
        outs.disable_targeted_gdna = num_genes_with_spliced_unspliced_probes < GDNA_GENE_THRESHOLD
