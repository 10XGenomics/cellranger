# Copyright (c) 2021 10x Genomics, Inc. All rights reserved.
#
"""Prepare inputs to run the PCA for batch correction."""

import numpy as np

import cellranger.rna.library as rna_library
from cellranger.library_constants import ATACSEQ_LIBRARY_TYPE
from cellranger.matrix import CountMatrix

# Memory for one barcode string in the loaded and the filtered barcode lists.
_BYTES_PER_BARCODE = 256

__MRO__ = """
stage PCA_PREP(
    in  h5     matrix_h5,
    in  bool   is_antibody_only,
    in  bool   is_atac,
    out h5     filt_matrix,
    out string library_type,
    src py     "stages/analyzer/pca_prep",
) split (
) using (
    volatile = strict,
)
"""


def split(args):  # noqa: ANN001, ANN201
    assert not (args.is_antibody_only and args.is_atac)

    num_features, num_barcodes, nnz = CountMatrix.load_dims_from_h5(args.matrix_h5)
    # The join holds the matrix as int32 counts and int32 row indices. Past the
    # int32 range scipy widens the row indices to int64 while the int32 copy is
    # still alive, so the peak is 16 bytes per nonzero instead of 8.
    bytes_per_nnz = 16 if nnz > np.iinfo(np.int32).max else 8
    matrix_mem_gib = (bytes_per_nnz * nnz + _BYTES_PER_BARCODE * num_barcodes) / 1024**3
    mem_gib = 1 + 1.2 * matrix_mem_gib
    print(f"{num_features=},{num_barcodes=},{nnz=},{matrix_mem_gib=},{mem_gib=}")
    return {"chunks": [], "join": {"__mem_gb": mem_gib}}


def join(args, outs, _chunk_defs, _chunk_outs):  # noqa: ANN001, ANN201
    outs.library_type = (
        rna_library.ANTIBODY_LIBRARY_TYPE
        if args.is_antibody_only
        else ATACSEQ_LIBRARY_TYPE
        if args.is_atac
        else rna_library.GENE_EXPRESSION_LIBRARY_TYPE
    )
    matrix = CountMatrix.load_data_for_library_type_from_h5(args.matrix_h5, outs.library_type)
    matrix.select_nonzero_barcodes_in_place().save_h5_file(outs.filt_matrix)
