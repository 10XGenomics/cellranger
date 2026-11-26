# Copyright (c) 2021 10X Genomics, Inc. All rights reserved.
"""Stage that filters and preprocesses the feature-barcode matrix ahead of secondary analysis."""

import martian
import numpy as np

import cellranger.csv_io as cr_csv_io
import cellranger.h5_constants as h5_constants
import cellranger.matrix as cr_matrix
from cellranger import cell_calling_helpers
from cellranger.library_constants import ATACSEQ_LIBRARY_TYPE
from cellranger.logperf import LogPerf
from cellranger.matrix import CountMatrix
from cellranger.rna.library import (
    ANTIBODY_LIBRARY_TYPE,
    ANTIGEN_LIBRARY_TYPE,
    GENE_EXPRESSION_LIBRARY_TYPE,
)

# Resident memory per input feature of the FeatureReferences the join can hold at once,
# including the copies made while dropping all-zero features.
MEM_BYTES_PER_FEATURE = 2048

__MRO__ = """
stage PREPROCESS_MATRIX(
    in  h5   matrix_h5,
    in  int  random_seed,
    in  csv  use_genes,
    in  csv  exclude_genes,
    in  csv  use_bcs,
    in  int  num_bcs,
    in  int  force_cells,
    in  bool get_peak_matrix,
    in  bool skip,
    in  bool is_visium_hd,
    in  bool is_pd,
    in  bool is_antibody_only,
    in  bool disable_run_pca,
    in  bool disable_correct_chemistry_batch,
    in  bool skip_multigenome_analysis,
    in  bool enable_tsne,
    in  bool is_standalone_pca_ppln,
    in  bool write_cloupe_matrix,
    out bool skip_antibody_analysis,
    out bool skip_antigen_analysis,
    out h5   cloupe_matrix_h5,
    out h5   preprocessed_matrix_h5,
    out bool skip,
    out bool skip_tsne,
    out bool is_antibody_only,
    out bool disable_run_pca,
    out bool disable_correct_chemistry_batch,
    out bool skip_multigenome_analysis,
    out bool disable_hierarchical_clustering,
    src py   "stages/analyzer/preprocess_matrix",
) split (
) using (
    volatile = strict,
)
"""


def select_barcodes_and_features(  # noqa: ANN201
    matrix,  # noqa: ANN001
    num_bcs=None,  # noqa: ANN001
    use_bcs=None,  # noqa: ANN001
    use_genes=None,  # noqa: ANN001
    exclude_genes=None,  # noqa: ANN001
    force_cells=None,  # noqa: ANN001
):
    """Restrict matrix to the requested barcodes/genes/cell count, in that order of precedence."""
    if force_cells is not None:
        bc_counts = matrix.get_counts_per_bc()
        bc_indices, _, _ = cell_calling_helpers.filter_cellular_barcodes_fixed_cutoff(
            bc_counts, force_cells
        )
        with LogPerf("f1"):
            matrix = matrix.select_barcodes(bc_indices)

    elif use_bcs is not None:
        bc_seqs = cr_csv_io.load_csv_rownames(use_bcs)
        bcs_in_matrix = set(matrix.bcs)
        missing_bcs = [bc for bc in bc_seqs if bc not in bcs_in_matrix]
        if missing_bcs:  # is not empty
            martian.exit(
                "ERROR: The following barcodes are not present in the feature-barcode matrix:\n{}\n\nPlease check the input csv file which lists the barcodes to use.".format(
                    b"\n".join(missing_bcs).decode()
                )
            )
        bc_indices = matrix.bcs_to_ints(bc_seqs)
        with LogPerf("f2"):
            matrix = matrix.select_barcodes(bc_indices)

    elif num_bcs is not None and num_bcs < matrix.bcs_dim:
        bc_indices = np.sort(
            np.random.choice(np.arange(matrix.bcs_dim), size=num_bcs, replace=False)
        )
        with LogPerf("f3"):
            matrix = matrix.select_barcodes(bc_indices)

    if use_genes is None and exclude_genes is None:
        return matrix

    include_indices = list(range(matrix.features_dim))
    if use_genes is not None:
        include_ids = cr_csv_io.load_csv_rownames(use_genes)
        with LogPerf("f4"):
            try:
                include_indices = matrix.feature_ids_to_ints(include_ids)
            except KeyError as e:
                err_message = str(e).strip("'")
                err_message = err_message.replace(
                    "Specified feature ID", "Feature ID specified in genes_csv"
                )
                martian.exit(err_message)

    exclude_indices = []
    if exclude_genes is not None:
        exclude_ids = cr_csv_io.load_csv_rownames(exclude_genes)
        with LogPerf("f5"):
            try:
                exclude_indices = matrix.feature_ids_to_ints(exclude_ids)
            except KeyError as e:
                err_message = str(e).strip("'")
                err_message = err_message.replace(
                    "Specified feature ID", "Feature ID specified in exclude_genes_csv"
                )
                martian.exit(err_message)

    gene_indices = np.array(sorted(set(include_indices) - set(exclude_indices)), dtype=int)
    if len(gene_indices) < matrix.features_dim:
        with LogPerf("ff"):
            matrix = matrix.select_features(gene_indices)

    return matrix


def _has_no_gene_expression_entries(matrix_h5: str, library_types: set[str]) -> bool:
    """Return whether the matrix has antibody features and no gene expression entries.

    Streams the matrix file rather than loading it.
    """
    if ANTIBODY_LIBRARY_TYPE not in library_types:
        return False
    return (
        GENE_EXPRESSION_LIBRARY_TYPE not in library_types
        or CountMatrix.get_non_zero_entries_by_library_type_from_h5(
            matrix_h5, GENE_EXPRESSION_LIBRARY_TYPE
        )
        == 0
    )


def split(args):  # noqa: ANN001, ANN201
    assert (not args.is_antibody_only) or (not args.get_peak_matrix)
    num_features, num_barcodes, nnz = CountMatrix.load_dims_from_h5(args.matrix_h5)
    # The sparse matrix estimate does not cover the FeatureReference, which dominates for large
    # probe panels; the join holds several of them at once while dropping all-zero features.
    mem_gb = (
        CountMatrix.get_mem_gb_from_matrix_dim(num_barcodes, nnz)
        + num_features * MEM_BYTES_PER_FEATURE / 1024**3
    )
    return {"chunks": [], "join": {"__mem_gb": max(mem_gb, h5_constants.MIN_MEM_GB)}}


def join(args, outs, chunk_defs, chunk_outs):  # noqa: ANN001, ANN201, ARG001 FIXME
    outs.skip = args.skip
    outs.skip_tsne = (not args.enable_tsne) or outs.skip or args.is_visium_hd
    outs.is_antibody_only = args.is_antibody_only
    outs.disable_run_pca = args.disable_run_pca
    outs.disable_hierarchical_clustering = (
        outs.skip or not args.is_visium_hd or args.disable_run_pca or not args.is_pd
    )
    outs.disable_correct_chemistry_batch = args.disable_correct_chemistry_batch
    outs.skip_multigenome_analysis = args.skip_multigenome_analysis
    if args.matrix_h5:
        with LogPerf("select"):
            library_types = CountMatrix.load_library_types_from_h5_file(args.matrix_h5)
        outs.skip_antibody_analysis = ANTIBODY_LIBRARY_TYPE not in library_types
        outs.skip_antigen_analysis = ANTIGEN_LIBRARY_TYPE not in library_types
    else:
        library_types = None
        outs.skip_antibody_analysis = True
        outs.skip_antigen_analysis = True
    if args.skip:
        return

    if args.random_seed is not None:
        np.random.seed(args.random_seed)

    assert library_types is not None
    with LogPerf("select"):
        outs.is_antibody_only = args.is_antibody_only or _has_no_gene_expression_entries(
            args.matrix_h5, library_types
        )

    with LogPerf("load"):
        matrix = CountMatrix.load_h5_file(args.matrix_h5)

    with LogPerf("select"):
        library_type = (
            ATACSEQ_LIBRARY_TYPE
            if args.get_peak_matrix
            else ANTIBODY_LIBRARY_TYPE
            if outs.is_antibody_only
            else GENE_EXPRESSION_LIBRARY_TYPE
        )

        matrix = select_barcodes_and_features(
            matrix,
            num_bcs=args.num_bcs,
            use_bcs=args.use_bcs,
            use_genes=args.use_genes,
            exclude_genes=args.exclude_genes,
            force_cells=args.force_cells,
        )

    # Preserve original matrix attributes
    matrix_attrs = cr_matrix.load_matrix_h5_metadata(args.matrix_h5)
    # Including user-specified attrs
    matrix_attrs.update(cr_matrix.load_matrix_h5_custom_attrs(args.matrix_h5))

    # gem groups are needed for cloupe, and older versions of cellranger count
    # may not have added those to the matrix_attrs
    if (
        cr_matrix.get_gem_group_index(args.matrix_h5) is None
        and (library_type is not ATACSEQ_LIBRARY_TYPE)
        and not args.is_standalone_pca_ppln
    ):
        # TODO: Is this is still necessary?
        # Not sure when this broke but the sample_id is not piped to the analyzer.
        martian.throw(
            "Count matrix is missing necessary attributes, possibly because it was produced by an old version of Cellranger."
        )

        # chemistry = CountMatrix.load_chemistry_from_h5(args.matrix_h5)
        # bcs = CountMatrix.load_bcs_from_h5(args.matrix_h5)
        # gem_groups = list(set(cr_utils.split_barcode_seq(bc)[1] for bc in bcs))
        # count_attrs = cr_matrix.make_matrix_attrs_count(args.sample_id, gem_groups, chemistry)
        # matrix_attrs.update(count_attrs)

    # matrix h5 for cloupe (gene with zero count preserved)
    # this is only used in reanalyzer, where user could include/exclude genes
    if args.write_cloupe_matrix:
        with LogPerf("w1"):
            matrix.save_h5_file(
                outs.cloupe_matrix_h5,
                extra_attrs=matrix_attrs,
                sw_version=martian.get_pipelines_version(),
            )
    else:
        outs.cloupe_matrix_h5 = None

    try:
        with LogPerf("selnz"):
            matrix, _, _ = matrix.select_nonzero_axes()
        with LogPerf("w2"):
            matrix.save_h5_file(
                outs.preprocessed_matrix_h5,
                extra_attrs=matrix_attrs,
                sw_version=martian.get_pipelines_version(),
            )
        _, total_bcs = matrix.get_shape()
    except cr_matrix.NullAxisMatrixError:
        total_bcs = 0

    # if we don't have enough barcodes after processing, skip!
    if total_bcs <= 1:
        martian.log_info(
            f"Feature-barcode matrix is tiny (num_cells = {total_bcs}) - skipping analysis."
        )
        outs.skip = True
        outs.disable_run_pca = True
        outs.disable_correct_chemistry_batch = True
        outs.skip_multigenome_analysis = True
        outs.disable_hierarchical_clustering = True
        return

    feature_cnts = matrix.get_count_of_feature_types()
    ab_cnts = feature_cnts.get(ANTIBODY_LIBRARY_TYPE, 0)
    if ab_cnts == 0:
        outs.skip_antibody_analysis = True
    ag_cnts = feature_cnts.get(ANTIGEN_LIBRARY_TYPE, 0)
    if ag_cnts == 0:
        outs.skip_antigen_analysis = True
    # Skip ANTIGEN_ANALYZER in SC_RNA_ANALYZER in aggr, it is called in VDJ AGGR
    if (
        library_type is not ATACSEQ_LIBRARY_TYPE
        and not args.is_standalone_pca_ppln
        and len(cr_matrix.get_gem_group_index(args.matrix_h5)) > 1
    ):
        outs.skip_antigen_analysis = True

    # if we don't have enough features after processing, skip!
    if all(count <= 1 for count in feature_cnts.values()):
        martian.log_info(
            "Feature-barcode matrix is tiny (fewer than 2 features per library type) - skipping analysis."
        )
        outs.skip = True
        outs.disable_run_pca = True
        outs.disable_hierarchical_clustering = True
        outs.disable_correct_chemistry_batch = True
        outs.skip_multigenome_analysis = True
        outs.skip_tsne = True

    # Skip chemistry batch correction if too many GEX features.
    num_gex_features = feature_cnts.get(GENE_EXPRESSION_LIBRARY_TYPE, 0)
    if num_gex_features >= 100000:
        martian.log_info(
            "Disabling chemistry batch correction because the number of GEX features "
            f"{num_gex_features} exceeds 100,000"
        )
        outs.disable_correct_chemistry_batch = True
