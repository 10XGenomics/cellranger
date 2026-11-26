#
# Copyright (c) 2026 10X Genomics, Inc. All rights reserved.
#

"""Replace low UMI cells from cell_types.csv."""

import csv

import martian

from cellranger.cell_typing.broad_tenx.cas_postprocessing import (
    LOW_UMI_BARCODE_KEY,
    MIN_CELL_TYPE_UMI,
)
from cellranger.fast_utils import per_barcode_umis_in_library

__MRO__ = """
stage REPLACE_LOW_UMI_CELLS(
    in  h5   filtered_matrix,
    in  csv cell_types,
    out csv  cell_types,
    src py   "stages/cas_cell_typing/replace_low_umi_cells",
) using (
    mem_gb = 2,
    vmem_gb = 4,
    volatile = strict,
)
"""


def main(args, outs):  # noqa: ANN001, ANN201
    if any(arg is None for arg in args):
        martian.clear(outs)
        return

    umi_dict = per_barcode_umis_in_library(args.filtered_matrix, "Gene Expression")

    with (
        open(args.cell_types, newline="") as infile,
        open(outs.cell_types, "w", newline="") as outfile,
    ):
        reader = csv.DictReader(infile)
        fieldnames = list(reader.fieldnames)
        fieldnames.extend(["coarse_cell_type_unfiltered", "umi_count"])

        writer = csv.DictWriter(outfile, fieldnames=fieldnames)
        writer.writeheader()

        for cell in reader:
            barcode = cell["barcode"]
            umi_count = umi_dict.get(barcode, 0)
            cell["coarse_cell_type_unfiltered"] = cell["coarse_cell_type"]
            cell["umi_count"] = umi_count
            if umi_count < MIN_CELL_TYPE_UMI:
                cell["coarse_cell_type"] = LOW_UMI_BARCODE_KEY
            writer.writerow(cell)
