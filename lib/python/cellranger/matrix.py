# Copyright (c) 2018 10X Genomics, Inc. All rights reserved.
#
"""Gene-barcode sparse matrix I/O and manipulation: HDF5 and MEX formats."""

# pylint: disable=too-many-lines,too-many-locals,too-many-public-methods
from __future__ import annotations

import copy
import math
import os.path
import pathlib
import shutil
from collections import OrderedDict
from collections.abc import (
    Callable,
    Collection,
    Container,
    Generator,
    Iterable,
    Iterator,
    Mapping,
    Sequence,
)
from io import IOBase
from typing import Any, overload

import h5py as h5
import numpy as np
import scipy.sparse as sp_sparse
from six import ensure_binary, ensure_str

import cellranger.cr_io as cr_io
import cellranger.h5_constants as h5_constants
import cellranger.hdf5 as cr_h5
import cellranger.rna.library as rna_library
import cellranger.sparse as cr_sparse
import cellranger.utils as cr_utils
import tenkit.safe_json as tk_safe_json
from cellranger.fast_utils import (
    MatrixBarcodeIndex,
    load_matrix_by_filtered_feature_type,
    load_matrix_for_probe_barcodes,
    nnz_by_probe_barcode_sets,
    write_mex_gz_triplets,
)
from cellranger.feature_ref import FEATURE_TYPE, GENOME_FEATURE_TAG, FeatureDef, FeatureReference
from cellranger.wrapped_tables import tables

HDF5_COMPRESSION = "gzip"
# Number of elements per chunk. Here, 1 MiB / (12 bytes)
HDF5_CHUNK_SIZE = 80000

# Number of stored entries renumbered per block when loading a feature-type subset.
_REMAP_BLOCK_SIZE = 1 << 24

# Number of stored entries moved per block when selecting barcodes in place.
_MOVE_BLOCK_SIZE = 1 << 24

# Number of elements converted and written per block when saving a matrix; a
# multiple of HDF5_CHUNK_SIZE so each block fills whole chunks.
_WRITE_BLOCK_SIZE = 256 * HDF5_CHUNK_SIZE

DEFAULT_DATA_DTYPE = "int32"

FEATURES_TSV_GZ = "features.tsv.gz"

# Normalization tag in H5
NORMALIZATION_TAG_IN_H5 = "normalized"

# Number of matrix indices read per block when streaming the indices dataset (64 MiB of int64).
_NNZ_BLOCK_SIZE = 1 << 23


# some helper functions from stats
def sum_sparse_matrix(matrix, axis: int = 0) -> np.ndarray:  # noqa: ANN001
    """Sum a sparse matrix along an axis."""
    axis_sum = np.asarray(matrix.sum(axis=axis))  # sum along given axis
    max_dim = np.prod(axis_sum.shape)  # get the max dimension
    return axis_sum.reshape((max_dim,))  # reshape accordingly


def top_n[T: np.generic](array: np.ndarray[Any, np.dtype[T]], n: int) -> Iterable[tuple[int, T]]:
    """Retrieve the N largest elements and their positions in a numpy ndarray.

    Args:
       array (numpy.ndarray): Array
       n (int): Number of elements

    Returns:
       list of tuple of (int, x): Tuples are (original index, value).
    """
    indices = np.argpartition(array, -n)[-n:]
    indices = indices[np.argsort(array[indices])]
    return zip(indices, array[indices], strict=False)


MATRIX_H5_FILETYPE = "matrix"
MATRIX = "matrix"
MATRIX_H5_VERSION_KEY = "version"
MATRIX_H5_VERSION = 2
SOFTWARE_H5_VERSION_KEY = "software_version"

# used to distinguish from user-defined attrs introduced in aggr
MATRIX_H5_BUILTIN_ATTRS = [
    h5_constants.H5_FILETYPE_KEY,
    MATRIX_H5_VERSION_KEY,
    *h5_constants.H5_METADATA_ATTRS,
]


class NullAxisMatrixError(Exception):
    pass


def _ensure_types_match(
    original: sp_sparse.csc_matrix, subset: sp_sparse.csc_matrix
) -> sp_sparse.csc_matrix:
    """Scipy has the fantastic habit of subsetting a matrix of one dtype down to a float64 if no elements are selected.

    This function makes the new matrix have the same type as the old matrix, and can be called after subsetting.

    Args:
        original: The original matrix
        subset: The matrix after subsetting

    Returns:
        A type correct version of the matrix
    """
    if original.dtype != subset.dtype:
        subset = subset.astype(original.dtype)
    return subset


def _save_extra_attrs(
    file: h5.File, extra_attrs: Mapping[str | bytes, str | bytes | Iterable[str | bytes]] | None
) -> None:
    """Set optional top level attributes."""
    if extra_attrs:
        for k, v in sorted(extra_attrs.items()):
            cr_h5.set_hdf5_attr(file, k, v)


def _save_sw_version(file: h5.File, sw_version: str | bytes | None) -> None:
    if sw_version:
        file.attrs[SOFTWARE_H5_VERSION_KEY] = sw_version


class CountMatrixView:
    """Supports summing a sliced CountMatrix w/o copying the whole thing."""

    def __init__(  # noqa: ANN204
        self,
        matrix: CountMatrix,
        feature_indices: Collection[int] | None = None,
        bc_indices: Collection[int] | None = None,
    ):
        self.feature_mask: np.ndarray[tuple[int], np.dtype[np.bool_]] = np.ones(
            matrix.features_dim, dtype="bool"
        )
        self.bc_mask: np.ndarray[tuple[int], np.dtype[np.bool_]] = np.ones(
            matrix.bcs_dim, dtype="bool"
        )
        self.matrix: CountMatrix = matrix

        if feature_indices is not None:
            self.feature_mask.fill(False)
            self.feature_mask[np.asarray(feature_indices)] = True
        if bc_indices is not None:
            self.bc_mask.fill(False)
            self.bc_mask[np.asarray(bc_indices)] = True

        self.update_feature_ref()

    @property
    def bcs_dim(self) -> int:
        return np.count_nonzero(self.bc_mask)

    @property
    def features_dim(self) -> int:
        return np.count_nonzero(self.feature_mask)

    def _copy(self) -> CountMatrixView:
        """Return a copy of this view."""
        view = CountMatrixView(self.matrix)
        view.bc_mask = np.copy(self.bc_mask)
        view.feature_mask = np.copy(self.feature_mask)
        view.update_feature_ref()
        return view

    def view(self) -> CountMatrixView:
        """Return a copy of this view."""
        return self._copy()

    @overload
    def sum(self, axis: None) -> np.int_: ...

    @overload
    def sum(self, axis: int) -> np.ndarray[tuple[int], np.dtype[np.int_]]: ...

    def sum(self, axis: int | None = None):
        """Sum across an axis."""
        return cr_sparse.sum_masked(self.matrix.m, self.feature_mask, self.bc_mask, axis=axis)

    @overload
    def max(self, axis: None) -> np.int_: ...

    @overload
    def max(self, axis: int) -> np.ndarray[tuple[int], np.dtype[np.int_]]: ...

    def max(self, axis: int | None = None):
        """Max across an axis."""
        assert axis in (0, 1, None), f"axis must be 0, 1, or None, got {axis}"
        mx = self.matrix.m.asformat("csr", copy=False)[self.feature_mask, :][:, self.bc_mask].max(
            axis=axis
        )
        if axis is None:
            return mx
        # On scipy >=1.x a sparse `.max(axis=0|1)` returns a coo_matrix (not a numpy matrix),
        # which has no `.flatten()`; densify and ravel to a 1-D array.
        return mx.toarray().ravel()

    def get_barcodes(self) -> np.ndarray[tuple[int], np.dtype[np.bytes_]]:
        """Get the barcode sequences in this view."""
        return self.matrix.bcs[self.bc_mask]

    @overload
    def count_ge(self, axis: None, threshold: int) -> np.uint64: ...

    @overload
    def count_ge(
        self, axis: int, threshold: int
    ) -> np.ndarray[tuple[int], np.dtype[np.uint64]]: ...

    def count_ge(
        self, axis: int | None, threshold: int
    ) -> np.uint64 | np.ndarray[tuple[int], np.dtype[np.uint64]]:
        """Count number of elements >= X over an axis or the whole matrix view.

        Args:
            axis (int | None): 0 or 1. None will return a single count across the matrix view.
            threshold (int): Threshold.

        Returns:
            np.uint64 | np.ndarray[tuple[int], np.dtype[np.uint64]]: Counts across an axis or single
                count across the matrix view
        """
        return cr_sparse.count_ge_masked(
            self.matrix.m, self.feature_mask, self.bc_mask, threshold, axis
        )

    def select_barcodes(
        self,
        indices: list[int] | np.ndarray[tuple[int], np.dtype[np.intp]],
    ) -> CountMatrixView:
        """Subset current view by selecting on barcodes with given indices (referencing original matrix).

        Selecting barcodes that are not in the current view is an error, because the indices
        reference the original matrix, not the current view, which is a surprising footgun.

        Args:
            indices (list[int] | np.ndarray[tuple[int], np.dtype[np.intp]]): Barcode indices
                referencing original matrix.

        Returns:
            CountMatrixView: A new view that subsets current view on barcodes with given indices
        """
        if len(indices) > 0:
            assert self.bc_mask[indices].all(), (
                "Cannot select barcodes that are not in the current view"
            )
        view = self._copy()
        mask = np.bincount(indices, minlength=len(view.bc_mask)).astype(bool)
        mask[mask > 1] = 1
        view.bc_mask &= mask
        return view

    def select_barcodes_by_seq(self, barcode_seqs: list[bytes]) -> CountMatrixView:
        """Subset current view by selecting on barcodes with given sequences.

        Args:
            barcode_seqs (list[bytes]): Barcode sequences

        Returns:
            CountMatrixView: A new view that subsets current view on barcodes with given sequences
        """
        indices = self.matrix.bcs_to_ints(barcode_seqs)
        return self.select_barcodes(indices)

    def select_barcodes_by_gem_group(self, gem_group: int) -> CountMatrixView:
        """Subset current view by selecting on barcode GEM group.

        Args:
            gem_group (int): Barcode GEM group

        Returns:
            CountMatrixView: A new view that subsets current view on barcodes with supplied GEM
                group.
        """
        return self.select_barcodes_by_seq(
            [bc for bc in self.matrix.bcs if gem_group == cr_utils.split_barcode_seq(bc)[1]]
        )

    def update_feature_ref(self) -> None:
        """Make the feature reference consistent with the feature mask."""
        self.feat_original_indices: np.ndarray[tuple[int], np.dtype[np.intp]] = np.flatnonzero(
            self.feature_mask
        )
        self.feat_view_indices: np.ndarray[tuple[int], np.dtype[np.intp]] = (
            np.cumsum(self.feature_mask) - 1
        )
        self.feature_ref = FeatureReference(
            feature_defs=[
                self.matrix.feature_ref.feature_defs[i] for i in self.feat_original_indices
            ],
            all_tag_keys=self.matrix.feature_ref.all_tag_keys,
            target_features=self.matrix.feature_ref.target_features,
        )

    def select_features(
        self,
        indices: list[int] | np.ndarray[tuple[int], np.dtype[np.intp]],
    ) -> CountMatrixView:
        """Subset current view by selecting on features indices (referencing original matrix).

        Selecting features that are not in the current view is an error, because the indices
        reference the original matrix, not the current view, which is a surprising footgun.

        Args:
            indices (list[int] | np.ndarray[tuple[int], np.dtype[np.intp]]): List of feature indices
                referencing the original matrix.

        Returns:
            CountMatrixView: A new view that subsets current view on feature indices
        """
        if len(indices) > 0:
            assert self.feature_mask[indices].all(), (
                "Cannot select features that are not in the current view"
            )
        view = self._copy()
        mask = np.bincount(indices, minlength=len(view.feature_mask)).astype(bool)
        mask[mask > 1] = 1
        view.feature_mask &= mask
        view.update_feature_ref()
        return view

    def select_features_by_genome(self, genome: str) -> CountMatrixView:
        """Select the subset of gene-expression features for genes in a specific genome."""
        indices = []
        for feature in self.matrix.feature_ref.feature_defs:
            if feature.feature_type == rna_library.DEFAULT_LIBRARY_TYPE:  # noqa: SIM102
                if feature.tags["genome"] == genome:
                    indices.append(feature.index)
        return self.select_features(indices)

    def select_features_by_genome_and_types(
        self,
        genome: str,
        feature_types: Container[str],
    ) -> CountMatrixView:
        """Subset the features by types and genome.

        Select the subset of gene-expression features for genes in a specific genome and matching
        one of the types listed in feature_types.
        """
        indices: list[int] = []
        for feature in self.matrix.feature_ref.feature_defs:
            if feature.feature_type in feature_types:
                include_feature = True
                # Genome test only applies to GEX features
                if feature.feature_type == rna_library.DEFAULT_LIBRARY_TYPE:  # noqa: SIM102
                    if feature.tags["genome"] != genome:
                        include_feature = False
                if include_feature:
                    indices.append(feature.index)
        return self.select_features(indices)

    def select_features_by_types(self, feature_types: Container[str]):  # noqa: ANN201
        """Subset the features by type.

        Select the subset of gene-expression features for genes in a specific genome and matching
        one of the types listed in feature_types.
        """
        indices = [
            feature.index
            for feature in self.matrix.feature_ref.feature_defs
            if feature.feature_type in feature_types
        ]
        return self.select_features(indices)

    def select_features_by_type(self, feature_type):  # noqa: ANN001, ANN201
        """Select the subset of features with a particular feature type (e.g. "Gene Expression")."""
        return self.select_features(self.get_feature_indices_by_type(feature_type))

    def select_features_by_ids(self, feature_ids: Iterable[bytes]) -> CountMatrixView:
        """Subset the view by feature IDs.

        Args:
            feature_ids (Iterable[bytes]): Feature IDs

        Returns:
            CountMatrixView: Current view further subset by feature IDs
        """
        return self.select_features(self.matrix.feature_ids_to_ints(feature_ids))

    def get_feature_indices_by_type(self, feature_type: str) -> list[int]:
        """Return the list of indices of features corresponding a feature type.

        Args:
            feature_type (str): Feature type

        Returns:
            list[int]: List of feature indices referencing the original matrix
        """
        return self.matrix.feature_ref.get_indices_for_type(feature_type)

    def get_genomes(self) -> list[str]:
        """Get a list of the distinct genomes represented by gene expression features."""
        return self.feature_ref.get_genomes()

    def bcs_to_ints(self, bcs: list[bytes] | set[bytes]) -> list[int]:
        """Return for every barcode sequence its index in the view.

        Args:
            bcs (list[bytes] | set[bytes]): Barcode sequences

        Raises:
            NotImplementedError: When the view has any barcodes subseting

        Returns:
            list[int]: Barcode indices referencing the view
        """
        # TODO: Use the original index to view index to make this work when the view is subseted
        if np.count_nonzero(self.bc_mask) != self.matrix.bcs_dim:
            raise NotImplementedError(
                "Calling bcs_to_ints on a barcode-sliced matrix view is unimplemented"
            )
        return self.matrix.bcs_to_ints(bcs)

    def ints_to_bcs(
        self,
        bc_ints: list[int] | np.ndarray[tuple[int], np.dtype[np.intp]],
    ) -> list[bytes]:
        """Convert a list of barcode indices to their sequences.

        Args:
            bc_ints (list[int] | np.ndarray[tuple[int], np.dtype[np.intp]]): Barcode indices in the
                current view (not in the original CountMatrix)

        Returns:
            list[bytes]: List of barcode sequences
        """
        if bc_ints is None or len(bc_ints) == 0:
            return []
        sliced_bc_ints = np.flatnonzero(self.bc_mask)
        orig_bc_ints = sliced_bc_ints[np.asarray(bc_ints)]
        return [self.matrix.bcs[i] for i in orig_bc_ints]

    def int_to_feature_id(self, i: int) -> bytes:
        """Feature index (in original matrix) to its ID.

        Args:
            i (int): Feature index in original matrix

        Returns:
            bytes: Feature ID
        """
        return self.feature_ref.feature_defs[i].id

    def get_shape(self) -> tuple[int, int]:
        """Return the shape of the matrix view."""
        return (self.features_dim, self.bcs_dim)

    def get_num_nonzero(self) -> np.uint64:
        """Return the number of nonzero entries in the view."""
        return self.count_ge(axis=None, threshold=1)

    def get_counts_per_bc(self) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
        """Return the counts of each barcode in the view."""
        return self.sum(axis=0)

    def get_per_barcode_counts_and_features(
        self,
    ) -> Generator[
        tuple[
            np.ndarray[tuple[int], np.dtype[np.int_]],  # feature counts
            np.ndarray[tuple[int], np.dtype[np.intp]],  # feature indices
        ],
        None,
        None,
    ]:
        """Generate feature counts and indices for each barcode.

        Yields:
            tuple of (feature counts, feature indices) for each barcode in the view. Feature indices
            reference the view (instead of the original matrix)
        """
        # Get only the barcodes in the view
        for i in np.flatnonzero(self.bc_mask):
            # Get the column for this barcode
            bc_feature_counts_col = self.matrix.m.getcol(i)
            # Get only the features in the view
            in_mask_feature_row_idxs = self.feature_mask.take(bc_feature_counts_col.indices)

            bc_feature_idxs = bc_feature_counts_col.indices[in_mask_feature_row_idxs]
            # Map original matrix feature indices to view feature indices
            bc_feature_idxs = self.feat_view_indices[bc_feature_idxs]
            bc_feature_cnts = bc_feature_counts_col.data[in_mask_feature_row_idxs]
            yield (bc_feature_cnts, bc_feature_idxs)


class CountMatrix:
    """A sparse feature-by-barcode count matrix with associated feature and barcode metadata."""

    # pylint: disable=too-many-public-methods
    def __init__(  # noqa: ANN204
        self,
        feature_ref: FeatureReference,
        bcs: Collection[bytes] | Collection[str],
        matrix: sp_sparse.csc_matrix,
    ):
        # Features (genes, CRISPR gRNAs, antibody barcodes, etc.)
        self.feature_ref = feature_ref
        self.features_dim = len(feature_ref.feature_defs)
        self.feature_ids_map: dict[bytes, int] = {f.id: f.index for f in feature_ref.feature_defs}

        # Cell barcodes
        if isinstance(bcs, np.ndarray) and bcs.dtype.type is np.bytes_:
            bc_array = bcs.copy()
        elif len(bcs) == 0:
            bc_array = np.asarray([], dtype="S")
        else:
            max_len = max(len(bc) for bc in bcs)
            bc_array = np.fromiter(bcs, count=len(bcs), dtype=np.dtype((np.bytes_, max_len)))
        del bcs
        bc_array.flags.writeable = False
        self.bcs: np.ndarray[tuple[int], np.dtype[np.bytes_]] = bc_array
        (self.bcs_dim,) = self.bcs.shape

        self.bcs_idx = MatrixBarcodeIndex.from_raw_bytes(
            self.bcs.tobytes(), self.bcs.dtype.itemsize
        )

        self.m: sp_sparse.csc_matrix = matrix
        assert self.m.shape[1] == len(self.bcs), "Barcodes must be equal to cols of matrix"

    def get_shape(self) -> tuple[int, int]:
        """Return the shape of the sliced matrix."""
        return self.m.shape

    def get_num_nonzero(self) -> int:
        """Return the number of nonzero entries in the sliced matrix."""
        return self.m.nnz

    def is_empty(self) -> bool:
        """Return true if the matrix contains no elements."""
        return self.get_num_nonzero() == 0

    def view(self) -> CountMatrixView:
        """Return a view on this matrix."""
        return CountMatrixView(self)

    @classmethod
    def empty(  # noqa: ANN206
        cls,
        feature_ref: FeatureReference,
        bcs: Collection[bytes],
        dtype=DEFAULT_DATA_DTYPE,  # noqa: ANN001
    ):
        """Create an empty matrix."""
        matrix = sp_sparse.lil_matrix((len(feature_ref.feature_defs), len(bcs)), dtype=dtype)
        return cls(feature_ref=feature_ref, bcs=bcs, matrix=matrix)

    @staticmethod
    def from_legacy_v1_h5(h5_file: h5.File) -> CountMatrix:
        """Create a CountMatrix from a legacy h5py.File (format version 1)."""
        genome_arrays = []
        gene_id_arrays = []
        gene_name_arrays = []
        bc_idx_arrays = []
        feat_idx_arrays = []
        data_arrays = []

        # Map barcode string to column index in new matrix
        barcode_map = OrderedDict()

        # Construct a genome-concatenated matrix and FeatureReference
        for genome_idx, genome in enumerate(h5_file.keys()):
            g = h5_file[genome]

            n_genes = sum(len(x) for x in gene_id_arrays)

            # Offset the row (gene) indices by the number of genes seen so far
            feat_idx_arrays.append(g["indices"][:] + n_genes)

            # Offset the col (barcode) indices by the number of nonzero elements seen so far

            # Map barcode (column) indices to a single unique barcode space
            barcodes = g["barcodes"][:]
            for bc in barcodes:
                if bc not in barcode_map:
                    barcode_map[bc] = len(barcode_map)

            remapped_col_inds = np.fromiter(
                (barcode_map[bc] for bc in barcodes), count=len(barcodes), dtype="uint64"
            )

            indptr = g["indptr"][:]
            assert len(indptr) == 1 + len(remapped_col_inds)

            if genome_idx == 0:
                # For the first set of barcodes encountered, there should
                # be no change in their new indices.
                assert np.array_equal(remapped_col_inds, np.arange(len(indptr) - 1))

            # Convert from CSC to COO by expanding the indptr array out

            nz_elems_per_bc = np.diff(indptr)
            assert len(nz_elems_per_bc) == len(g["barcodes"])

            bc_idx = np.repeat(remapped_col_inds, nz_elems_per_bc)
            assert len(bc_idx) == len(g["indices"])
            assert len(bc_idx) == len(g["data"])

            bc_idx_arrays.append(bc_idx)
            data_arrays.append(g["data"][:])

            gene_id_arrays.append(g["genes"][:])
            gene_name_arrays.append(g["gene_names"][:])
            genome_arrays.append(np.repeat(genome, len(g["genes"])))

        genomes = np.concatenate(genome_arrays)
        gene_ids = np.concatenate(gene_id_arrays)
        gene_names = np.concatenate(gene_name_arrays)

        # Construct FeatureReference
        feature_defs = []
        for gene_id, gene_name, genome in zip(gene_ids, gene_names, genomes, strict=False):
            feature_defs.append(
                FeatureDef(
                    index=len(feature_defs),
                    id=gene_id,
                    name=gene_name,
                    feature_type=rna_library.GENE_EXPRESSION_LIBRARY_TYPE,
                    tags={GENOME_FEATURE_TAG: genome},
                )
            )
        feature_ref = FeatureReference(feature_defs, [GENOME_FEATURE_TAG])

        i = np.concatenate(feat_idx_arrays)
        j = np.concatenate(bc_idx_arrays)
        data = np.concatenate(data_arrays)

        assert isinstance(barcode_map, OrderedDict)

        matrix = sp_sparse.csc_matrix((data, (i, j)), shape=(len(gene_ids), len(barcode_map)))

        return CountMatrix(feature_ref, barcode_map.keys(), matrix)

    def feature_id_to_int(self, feature_id: bytes) -> int:
        """Return the integer row index of the feature with the given ID."""
        if not isinstance(feature_id, bytes):
            raise KeyError(  # noqa: TRY003
                f"feature_id {feature_id} must be bytes, but was {type(feature_id)}"
            )
        if feature_id not in self.feature_ids_map:
            raise KeyError(  # noqa: TRY003
                f"Specified feature ID not found in matrix: {feature_id.decode()}"
            )
        return self.feature_ids_map[feature_id]

    def feature_ids_to_ints(self, feature_ids: Iterable[bytes]) -> list[int]:
        return sorted(self.feature_id_to_int(fid) for fid in feature_ids)

    def feature_id_to_name(self, feature_id: bytes) -> str:
        idx = self.feature_id_to_int(feature_id)
        return self.feature_ref.feature_defs[idx].name

    def int_to_feature_id(self, i: int) -> bytes:
        return self.feature_ref.feature_defs[i].id

    def int_to_feature_name(self, i: int) -> str:
        return self.feature_ref.feature_defs[i].name

    def bc_to_int(self, bc: bytes) -> int:
        """Get the integer index for a barcode.

        Args:
            bc (bytes): The barcode to search for.

        Raises:
            ValueError: `barcode` was not bytes.
            KeyError: `barcode` was not found in the set.

        Returns:
            int: the barcode index.
        """
        return self.bcs_idx.bc_to_int(bc)

    def bcs_to_ints(self, bcs: set[bytes] | list[bytes], return_sorted: bool = True) -> list[int]:
        if isinstance(bcs, set):
            bcs = list(bcs)
        return self.bcs_idx.bcs_to_ints(bcs, sort=return_sorted)

    def int_to_bc(self, j: int) -> bytes:
        return self.bcs[j]

    def ints_to_bcs(self, jj: Iterable[int]) -> list[bytes]:
        return [self.int_to_bc(j) for j in jj]

    def add(self, feature_id: bytes, bc: bytes, value=1) -> None:  # noqa: ANN001
        """Add a count."""
        i, j = self.feature_id_to_int(feature_id), self.bc_to_int(bc)
        self.m[i, j] += value

    def get(self, feature_id: bytes, bc: bytes) -> None:
        i, j = self.feature_id_to_int(feature_id), self.bc_to_int(bc)
        return self.m[i, j]

    def merge(self, other: CountMatrix) -> None:
        """Merge this matrix with another CountMatrix.

        Works by addition, dimensions must be the same.
        """
        assert self.features_dim == other.features_dim
        # Also requires nrows to be the same
        self.m += other.m

    def sort_indices(self) -> None:
        self.tocsc()
        if not self.m.has_sorted_indices:
            self.m.sort_indices()

    def save_h5_file(  # noqa: ANN201
        self,
        filename: str | bytes,
        extra_attrs: Mapping[str | bytes, str | bytes | Iterable[str | bytes]] | None = None,
        sw_version=None,  # noqa: ANN001
    ):
        """Save this matrix to an HDF5 file, optionally with SW version."""
        # Set track_order=True to enable support for large attributes, larger than 64 kiB.
        # See https://docs.h5py.org/en/stable/high/attr.html#large-attributes
        with h5.File(ensure_binary(filename), "w", track_order=True) as f:
            f.attrs[h5_constants.H5_FILETYPE_KEY] = MATRIX_H5_FILETYPE
            f.attrs[MATRIX_H5_VERSION_KEY] = MATRIX_H5_VERSION
            # set the software version key only if it is supplied
            _save_sw_version(f, sw_version)
            _save_extra_attrs(f, extra_attrs)
            self.save_h5_group(f.create_group(MATRIX))

    def save_h5_group(self, group: h5.Group) -> None:
        """Save this matrix to an HDF5 (h5py) group and converts the matrix to csc format if not already."""
        self.sort_indices()

        # Save the feature reference
        feature_ref_group = group.create_group(h5_constants.H5_FEATURE_REF_ATTR)
        self.feature_ref.to_hdf5(feature_ref_group)

        # Store barcode sequences as array of ASCII strings
        cr_h5.create_hdf5_string_dataset(
            group, h5_constants.H5_BCS_ATTR, self.bcs, compression=True
        )

        for attr, dtype in h5_constants.H5_MATRIX_ATTRS.items():
            arr = np.asarray(getattr(self.m, attr))
            dataset = group.create_dataset(
                attr,
                shape=arr.shape,
                dtype=dtype,
                chunks=(HDF5_CHUNK_SIZE,),
                maxshape=(None,),
                compression=HDF5_COMPRESSION,
                shuffle=True,
            )
            # Convert to the on-disk dtype in bounded blocks to avoid a full-size copy.
            for start in range(0, len(arr), _WRITE_BLOCK_SIZE):
                end = start + _WRITE_BLOCK_SIZE
                dataset[start:end] = arr[start:end].astype(dtype, copy=False)

    @staticmethod
    def load_dims(group: h5.Group) -> tuple[int, int, int]:
        """Load the matrix shape from an HDF5 group."""
        rows, cols = group[h5_constants.H5_MATRIX_SHAPE_ATTR][:]
        entries = len(group[h5_constants.H5_MATRIX_DATA_ATTR])
        return (int(rows), int(cols), entries)

    @staticmethod
    def load_dims_from_h5(filename) -> tuple[int, int, int]:  # noqa: ANN001
        """Load the matrix shape from an HDF5 file."""
        return CountMatrix.load_dims_from_h5_file_handle(ensure_binary(filename))

    @staticmethod
    def _load_dims_from_legacy_v1_h5_handle(f: h5.File) -> tuple[int, int, int]:
        # legacy format
        genomes = f.keys()
        num_nonzero_entries = 0
        num_gene_ids = 0
        barcodes = set()
        for genome in genomes:
            g = f[genome]
            num_nonzero_entries += len(g["data"])
            num_gene_ids += len(g["genes"])
            barcodes.update(g["barcodes"])
        return (num_gene_ids, len(barcodes), num_nonzero_entries)

    @staticmethod
    def _load_dims_from_legacy_v1_h5(filename) -> tuple[int, int, int]:  # noqa: ANN001
        """Load the matrix shape from a legacy h5py.File (format version 1)."""
        with h5.File(ensure_binary(filename), "r") as f:
            return CountMatrix._load_dims_from_legacy_v1_h5_handle(f)

    @staticmethod
    def get_anndata_mem_gb_from_matrix_h5(
        filename: str | bytes,
    ) -> float:
        """Estimate memory usage of anndata object from the matrix."""
        num_features, num_bcs, nonzero_entries = CountMatrix.load_dims_from_h5(filename)
        return (
            num_features * h5_constants.MEM_BYTES_PER_MATRIX_FEATURE_H5AD
            + num_bcs * h5_constants.MEM_BYTES_PER_MATRIX_BARCODE_H5AD
            + nonzero_entries * h5_constants.MEM_BYTES_PER_MATRIX_NNZ_H5AD
            + h5_constants.MEM_BYTES_CONSTANT_H5AD
        ) / 1024**3

    @staticmethod
    def get_mem_gb_from_matrix_dim(
        num_barcodes: int,
        nonzero_entries: int,
        scale: float = h5_constants.MATRIX_MEM_GB_MULTIPLIER,
        ceil: bool = True,
    ) -> float:
        """Estimate memory usage of loading a matrix."""
        matrix_mem_gb = float(nonzero_entries) / h5_constants.NUM_MATRIX_ENTRIES_PER_MEM_GB
        # We store a list and a dict of the whitelist. Based on empirical obs.
        matrix_mem_gb += float(num_barcodes) / h5_constants.NUM_MATRIX_BARCODES_PER_MEM_GB
        return scale * (math.ceil(matrix_mem_gb) if ceil else matrix_mem_gb)

    @staticmethod
    def get_mem_gb_from_group(
        group: h5.Group,
        scale: float = h5_constants.MATRIX_MEM_GB_MULTIPLIER,
        ceil: bool = True,
    ) -> float:
        """Estimate memory usage from an HDF5 group."""
        _, num_bcs, nonzero_entries = CountMatrix.load_dims(group)
        return CountMatrix.get_mem_gb_from_matrix_dim(num_bcs, nonzero_entries, scale, ceil)

    @staticmethod
    def get_mem_gb_from_matrix_h5(
        filename: str | bytes,
        scale: float = h5_constants.MATRIX_MEM_GB_MULTIPLIER,
        ceil: bool = True,
        col_start: int | None = None,
        col_end: int | None = None,
    ) -> float:
        """Estimate memory usage from an HDF5 file.

        Args:
            filename: Path to the H5 file.
            scale: Scaling multiplier for the estimate.
            ceil: Whether to ceil the result.
            col_start: First column (barcode) index of the subset (inclusive).
            col_end: Last column (barcode) index of the subset (exclusive).

        Returns:
            Estimated memory in GB.
        """
        if (col_start is None) != (col_end is None):
            raise ValueError(  # noqa: TRY003
                "Both or neither of col_start/col_end must be provided."
            )
        bin_filename = ensure_binary(filename)
        if col_start is not None:
            with h5.File(bin_filename, "r") as f:
                indptr = f[MATRIX][h5_constants.H5_MATRIX_INDPTR_ATTR][col_start : col_end + 1]
                nnz = int(indptr[-1] - indptr[0])
            return CountMatrix.get_mem_gb_from_matrix_dim(col_end - col_start, nnz, scale, ceil)
        return CountMatrix.get_mem_gb_from_matrix_h5_file_handle(bin_filename, scale, ceil)

    @staticmethod
    def get_mem_gb_bcs_only_from_matrix_h5(
        filename: str | bytes,
    ) -> float:
        """Estimate memory usage of just the barcodes from an HDF5 file.

        This method is not compatible with legacy versions of the count matrix.
        """
        with h5.File(filename, "r") as f:
            return cr_h5.estimate_mem_gib_for_dataset(f[MATRIX][h5_constants.H5_BCS_ATTR])

    @staticmethod
    def get_mem_gb_from_matrix_h5_file_handle(
        file_handle: str | bytes | IOBase,
        scale: float = h5_constants.MATRIX_MEM_GB_MULTIPLIER,
        ceil: bool = True,
    ) -> float:
        """Estimate memory usage from an HDF5 file."""
        _, num_bcs, nonzero_entries = CountMatrix.load_dims_from_h5_file_handle(file_handle)
        return CountMatrix.get_mem_gb_from_matrix_dim(num_bcs, nonzero_entries, scale, ceil)

    @staticmethod
    def load_dims_from_h5_file_handle(
        file_handle: str | bytes | IOBase,
    ) -> tuple[int, int, int]:
        """Load the matrix shape from an HDF5 file."""
        with h5.File(file_handle, "r") as f:
            h5_version = CountMatrix._get_format_version_from_handle(f)
            if h5_version == 1:
                return CountMatrix._load_dims_from_legacy_v1_h5_handle(f)
            else:
                return CountMatrix.load_dims(f[MATRIX])

    @staticmethod
    def load_bcs_from_h5_file_handle(file_handle) -> list[bytes]:  # noqa: ANN001
        """Load just the barcode sequences from an HDF5 file hadle."""
        with h5.File(file_handle, "r") as f:
            h5_version = CountMatrix._get_format_version_from_handle(f)
            if h5_version == 1:
                return CountMatrix._load_bcs_from_legacy_v1_h5_file_handle(f)
            else:
                return CountMatrix.load_bcs_from_h5_group(f[MATRIX])

    @staticmethod
    def load_indptr_from_matrix_group(group: h5.Group) -> h5.Series:
        return group[h5_constants.H5_MATRIX_INDPTR_ATTR][:]

    @staticmethod
    def load_indptr_from_file(filename):  # noqa: ANN001, ANN205
        """Load the CSC index pointer array from a matrix HDF5 file."""
        fn, version = CountMatrix._validate_h5_file(filename)
        if version < MATRIX_H5_VERSION:
            raise ValueError(  # noqa: TRY003
                f"Matrix HDF5 file format version ({version}) is an older version that is no longer supported."
            )
        with h5.File(fn, "r") as f:
            mat_group = f[MATRIX]
            return CountMatrix.load_indptr_from_matrix_group(mat_group)

    @classmethod
    def load(cls, group: h5.Group) -> CountMatrix:
        """Load from an HDF5 group."""
        feature_ref = CountMatrix.load_feature_ref_from_h5_group(group)
        bcs = cls.load_bcs_from_h5_group(group)

        shape = group[h5_constants.H5_MATRIX_SHAPE_ATTR][:]
        data = group[h5_constants.H5_MATRIX_DATA_ATTR][:]
        indices = group[h5_constants.H5_MATRIX_INDICES_ATTR][:]
        indptr = CountMatrix.load_indptr_from_matrix_group(group)

        # Check to make sure indptr increases monotonically (to catch overflow bugs)
        assert np.all(np.diff(indptr) >= 0)

        matrix = sp_sparse.csc_matrix((data, indices, indptr), shape=shape)

        return cls(feature_ref=feature_ref, bcs=bcs, matrix=matrix)

    @classmethod
    def load_columns_from_file(cls, group: h5.Group, start: int, end: int) -> CountMatrix:
        """Load from an HDF5 group only a subset of the columns.

        Very similar to CountMatrix.load().

        Args:
            group: The matrix H5 group
            start: the first column to select
            end: the column to select up to.

        Returns:
            A CountMatrix with the relevant columns
        """
        feature_ref = CountMatrix.load_feature_ref_from_h5_group(group)
        bcs = cls.load_bcs_from_h5_group(group)
        n_rows, n_cols, _ = cls.load_dims(group)
        if start < 0 or end > n_cols or start > end:
            raise ValueError(  # noqa: TRY003
                f"The column range you've specified is invalid.  Start Column = {start}, End = {end}, Total Columns = {n_cols}"
            )
        indptr = group[h5_constants.H5_MATRIX_INDPTR_ATTR][start : (end + 1)]
        col_start = indptr[0]
        col_end = indptr[-1]
        shape = np.array([n_rows, (end - start)])
        data = group[h5_constants.H5_MATRIX_DATA_ATTR][col_start:col_end]
        indices = group[h5_constants.H5_MATRIX_INDICES_ATTR][col_start:col_end]
        indptr = indptr - indptr[0]
        # Check to make sure indptr increases monotonically (to catch overflow bugs)
        assert np.all(np.diff(indptr) >= 0)
        matrix = sp_sparse.csc_matrix((data, indices, indptr), shape=shape)
        return cls(feature_ref=feature_ref, bcs=bcs[start:end], matrix=matrix)

    @classmethod
    def _probe_barcode_args(
        cls,
        filename: str | bytes | pathlib.PosixPath,
        probe_bc_offset: int,
        probe_bc_length: int,
    ) -> str:
        """Validate a probe window and version-2 matrix H5, and return its path.

        Raises:
            ValueError: The window is invalid, the file is a legacy v1 matrix,
                or its barcodes are not fixed-width bytes.
            TypeError: ``filename`` is an open file handle rather than a path.
        """
        if probe_bc_offset < 0 or probe_bc_length <= 0:
            msg = (
                "probe_bc_offset must be non-negative and probe_bc_length must be "
                f"positive; got offset={probe_bc_offset}, length={probe_bc_length}."
            )
            raise ValueError(msg)
        fn, version = cls._validate_h5_file(filename)
        if version < MATRIX_H5_VERSION:
            msg = "Loading probe-barcode columns from legacy H5 files is not supported."
            raise ValueError(msg)
        path = ensure_str(os.fspath(fn))
        with h5.File(path, "r") as handle:
            dtype = handle[MATRIX][h5_constants.H5_BCS_ATTR].dtype
            if dtype.kind != "S":
                msg = f"Matrix barcodes must be fixed-width bytes, not {dtype}."
                raise ValueError(msg)
        return path

    @classmethod
    def load_h5_file_for_probe_barcodes(
        cls,
        filename: str | bytes | pathlib.PosixPath,
        probe_bc_seqs: Sequence[str],
        probe_bc_offset: int,
        probe_bc_length: int,
    ) -> CountMatrix:
        """Load the CSC columns whose barcode probe window is in ``probe_bc_seqs``.

        A column is selected when ``barcode[probe_bc_offset:probe_bc_offset +
        probe_bc_length]`` equals one of ``probe_bc_seqs``. Columns come back in
        original order with ``indptr`` starting at 0. Rust reads metadata and
        counts in bounded buffers and retains only the selected columns.

        Probe sequences are ``str``, as in the MRO probe barcode definition.

        Raises:
            ValueError: The window, matrix version, or barcode dtype is invalid.
            TypeError: A probe sequence is ``bytes``, ``probe_bc_seqs`` is a bare
                string, or ``filename`` is an open file handle.
        """
        path = cls._probe_barcode_args(filename, probe_bc_offset, probe_bc_length)
        bcs_flat, bc_width, indptr, indices, data = load_matrix_for_probe_barcodes(
            path, probe_bc_seqs, probe_bc_offset, probe_bc_length
        )
        with h5.File(path, "r") as handle:
            bcs_dtype = handle[MATRIX][h5_constants.H5_BCS_ATTR].dtype
        bcs = bcs_flat.view(f"S{bc_width}").astype(bcs_dtype)
        feature_ref = cls.load_feature_ref_from_h5_file(path)
        shape = (feature_ref.get_num_features(), len(bcs))
        matrix = sp_sparse.csc_matrix((data, indices, indptr), shape=shape)
        return cls(feature_ref=feature_ref, bcs=bcs, matrix=matrix)

    @classmethod
    def nnz_by_probe_barcode_sets(
        cls,
        filename: str | bytes | pathlib.PosixPath,
        probe_bc_offset: int,
        probe_bc_length: int,
        probe_bc_seq_sets: Sequence[Sequence[str]],
    ) -> list[tuple[int, int]]:
        """Return ``(n_barcodes, nnz)`` for each probe-sequence set, without reading counts.

        Uses the same window match and ``str`` probe sequences as
        ``load_h5_file_for_probe_barcodes``. Sets that share a sequence each count its columns.
        """
        path = cls._probe_barcode_args(filename, probe_bc_offset, probe_bc_length)
        return nnz_by_probe_barcode_sets(
            path,
            probe_bc_offset,
            probe_bc_length,
            probe_bc_seq_sets,
        )

    @staticmethod
    def load_bcs_from_h5_group(group: h5.Group) -> list[bytes]:
        """Load just the barcode sequences from an h5 group."""
        if group[h5_constants.H5_BCS_ATTR].shape is not None:
            return list(group[h5_constants.H5_BCS_ATTR][:])
        return []

    @staticmethod
    def load_bcs_from_h5(filename) -> list[bytes]:  # noqa: ANN001
        """Load just the barcode sequences from an HDF5 group."""
        filename = ensure_binary(filename)
        h5_version = CountMatrix.get_format_version_from_h5(filename)
        if h5_version == 1:
            return CountMatrix._load_bcs_from_legacy_v1_h5(filename)
        else:
            with h5.File(filename, "r") as f:
                return CountMatrix.load_bcs_from_h5_group(f[MATRIX])

    @staticmethod
    def load_bcs_array_from_h5(filename: str | bytes) -> np.ndarray:
        """Load just the barcode sequences from a matrix HDF5 file as a fixed-width bytes array.

        Unlike `load_bcs_from_h5`, this does not create a Python object per barcode.
        """
        filename = ensure_binary(filename)
        if CountMatrix.get_format_version_from_h5(filename) == 1:
            return np.array(CountMatrix._load_bcs_from_legacy_v1_h5(filename), dtype=bytes)
        with h5.File(filename, "r") as f:
            barcodes = f[MATRIX][h5_constants.H5_BCS_ATTR]
            assert isinstance(barcodes, h5.Dataset)
            if barcodes.shape is None:
                return np.array([], dtype=bytes)
            return barcodes[:]

    @staticmethod
    def _load_bcs_from_legacy_v1_h5(filename) -> list[bytes]:  # noqa: ANN001
        """Load just the barcode sequences from a legacy h5py.File (format version 1)."""
        with h5.File(ensure_binary(filename), "r") as f:
            return CountMatrix._load_bcs_from_legacy_v1_h5_file_handle(f)

    @staticmethod
    def _load_bcs_from_legacy_v1_h5_file_handle(file_handle) -> list[bytes]:  # noqa: ANN001
        """Load just the barcode sequences from a legacy h5py.File (format version 1)."""
        genomes = file_handle.keys()
        barcodes: set[bytes] = set()
        for genome in genomes:
            group = file_handle[genome]
            barcodes.update(group["barcodes"])
        return list(barcodes)

    @staticmethod
    def load_bcs_from_h5_file(filename) -> list[bytes]:  # noqa: ANN001
        """Load the list of barcodes from a matrix HDF5 file."""
        with h5.File(ensure_binary(filename), "r") as f:
            if (
                h5_constants.H5_FILETYPE_KEY not in f.attrs
                or f.attrs[h5_constants.H5_FILETYPE_KEY] != MATRIX_H5_FILETYPE
            ):
                raise ValueError("HDF5 file is not a valid matrix HDF5 file.")  # noqa: TRY003

            version = f.attrs.get(MATRIX_H5_VERSION_KEY, 1)

            if version > MATRIX_H5_VERSION:
                raise ValueError(  # noqa: TRY003
                    f"Matrix HDF5 file format version ({version}) is a newer version that is not supported by this version of the software."
                )
            if version < MATRIX_H5_VERSION:
                raise ValueError(  # noqa: TRY003
                    f"Matrix HDF5 file format version ({version}) is an older version that is no longer supported."
                )

            if "matrix" not in f:
                raise ValueError(  # noqa: TRY003
                    'Could not find the "matrix" group inside the matrix HDF5 file.'
                )

            return CountMatrix.load_bcs_from_h5_group(f["matrix"])

    @staticmethod
    def load_library_types_from_h5_file(filename) -> set[str]:  # noqa: ANN001
        """Return a set of all library types defined in the Feature Reference."""
        with h5.File(ensure_binary(filename), "r") as f:
            version = CountMatrix._get_format_version_from_handle(f)
            if version < MATRIX_H5_VERSION:
                # Only GEX supported, check for any data and return GEX if any exists
                gene_count, _, _ = CountMatrix._load_dims_from_legacy_v1_h5_handle(f)
                if gene_count > 0:
                    return {rna_library.GENE_EXPRESSION_LIBRARY_TYPE}
                else:
                    return set()
            else:
                return CountMatrix._load_distinct_feature_strings(f[MATRIX], FEATURE_TYPE)

    @staticmethod
    def _load_distinct_feature_strings(group: h5.Group, key: str) -> set[str]:
        """Return the distinct decoded values of one string dataset of the feature reference.

        Reads only that dataset, so memory use is independent of the cost of building the full
        FeatureReference.
        """
        dataset = group[h5_constants.H5_FEATURE_REF_ATTR][key]
        if dataset.shape is None:
            return set()
        return {cr_h5.decode_ascii_xml(x) for x in np.unique(dataset[:])}

    @staticmethod
    def load_feature_type_counts_from_h5_file(filename: str | bytes) -> dict[str, int]:
        """Return the number of features of each feature type in a matrix HDF5 file.

        Reads only the feature_type dataset, so memory use is independent of the cost of
        building the full FeatureReference.
        """
        with h5.File(ensure_binary(filename), "r") as f:
            version = CountMatrix._get_format_version_from_handle(f)
            if version < MATRIX_H5_VERSION:
                raise OSError(  # noqa: TRY003
                    "Direct Feature Ref reading not supported for older H5 files."
                )
            feature_types = f[MATRIX][h5_constants.H5_FEATURE_REF_ATTR][FEATURE_TYPE][:]
        types, counts = np.unique(feature_types, return_counts=True)
        return {ensure_str(t): int(c) for t, c in zip(types, counts, strict=True)}

    def get_library_types(self) -> set[str]:
        """Get the list of feature types."""
        return {f.feature_type for f in self.feature_ref.feature_defs}

    @staticmethod
    def load_feature_ref_from_h5_group(group: h5.Group) -> FeatureReference:
        """Load just the FeatureRef from an h5py.Group."""
        feature_group = group[h5_constants.H5_FEATURE_REF_ATTR]
        return FeatureReference.from_hdf5(feature_group)

    @staticmethod
    def load_feature_ref_from_h5_file(filename) -> FeatureReference:  # noqa: ANN001
        """Load just the FeatureRef from a matrix HDF5 file."""
        with h5.File(ensure_binary(filename), "r") as f:
            version = CountMatrix._get_format_version_from_handle(f)
            if version < MATRIX_H5_VERSION:
                raise OSError(  # noqa: TRY003
                    "Direct Feature Ref reading not supported for older H5 files."
                )
            else:
                return CountMatrix.load_feature_ref_from_h5_group(f[MATRIX])

    def tolil(self):  # noqa: ANN201
        if not isinstance(self.m, sp_sparse.lil_matrix):
            self.m = self.m.tolil()

    def tocoo(self):  # noqa: ANN201
        if not isinstance(self.m, sp_sparse.coo_matrix):
            self.m = self.m.tocoo()

    def tocsc(self):  # noqa: ANN201
        # Convert from lil to csc matrix for efficiency when analyzing data
        if not isinstance(self.m, sp_sparse.csc_matrix):
            self.m = self.m.tocsc()

    def tocsr(self):  # noqa: ANN201
        """Convert to a csr matrix if not already.

        Returns:
            None, mutates in place
        """
        # Convert from lil to csc matrix for efficiency when analyzing data
        if not isinstance(self.m, sp_sparse.csr_matrix):
            self.m = self.m.tocsr()

    def select_axes_above_threshold(
        self, threshold: int = 0
    ) -> tuple[CountMatrix, np.ndarray, np.ndarray]:
        """Select axes with sums greater than the threshold value.

        Returns:
            (CountMatrix, np.array of int, np.array of int):
                New count matrix, non-zero bc indices, feat indices
        """
        new_mat = copy.deepcopy(self)

        nonzero_bcs = np.flatnonzero(new_mat.get_counts_per_bc() > threshold)
        if self.bcs_dim > len(nonzero_bcs):
            new_mat = new_mat.select_barcodes(nonzero_bcs)

        nonzero_features = np.flatnonzero(new_mat.get_counts_per_feature() > threshold)
        if new_mat.features_dim > len(nonzero_features):
            new_mat = new_mat.select_features(nonzero_features)

        if len(nonzero_bcs) == 0 or len(nonzero_features) == 0:
            raise NullAxisMatrixError()

        return new_mat, nonzero_bcs, nonzero_features

    def select_axis_above_threshold(self, axis: int, threshold: int = 0) -> CountMatrix:
        """Select axis given a threshold of features per barcode or total counts per feature.

        Args:
            axis (int): 0 for rows (features) and 1 for columns (barcodes).
            threshold (int): minimum count a feature or barcode must exceed to be kept.

        Returns:
            (CountMatrix):
                New count matrix
        """
        if axis == 0:
            counts = self.get_counts_per_feature()
            indices = np.flatnonzero(counts > threshold)
            return self.select_features(indices)

        elif axis == 1:
            counts = self.get_counts_per_bc()
            indices = np.flatnonzero(counts > threshold)
            return self.select_barcodes(indices)

        else:
            raise ValueError("axis out of range")  # noqa: TRY003

    def select_nonzero_axes(self) -> tuple[CountMatrix, np.ndarray, np.ndarray]:
        """Select axes with nonzero sums.

        Returns:
            (CountMatrix, np.array of int, np.array of int):
                New count matrix, non-zero bc indices, feat indices
        """
        return self.select_axes_above_threshold(0)

    def select_nonzero_axis(self, axis: int) -> tuple[CountMatrix, np.ndarray]:
        """Select axis with nonzero sums.

        Args:
            axis (int): 0 for rows (features) and 1 for columns (barcodes).

        Returns:
            (CountMatrix, np.array of int, np.array of int):
                New count matrix, selected indices
        """
        if axis == 0:
            counts = self.get_counts_per_feature()
            indices = np.flatnonzero(counts > 0)
            return self.select_features(indices), indices

        elif axis == 1:
            counts = self.get_counts_per_bc()
            indices = np.flatnonzero(counts > 0)
            return self.select_barcodes(indices), indices

        else:
            raise ValueError("axis out of range")  # noqa: TRY003

    def select_barcodes(self, indices: Sequence[int]) -> CountMatrix:
        """Select a subset of barcodes and return the resulting CountMatrix."""
        submat = self.m[:, indices]
        submat = _ensure_types_match(self.m, submat)
        return CountMatrix(
            feature_ref=self.feature_ref,
            bcs=[self.bcs[i] for i in indices],
            matrix=submat,
        )

    def select_barcodes_in_place(self, indices: np.ndarray) -> CountMatrix:
        """Select sorted, unique barcodes, reusing this matrix's data and index arrays.

        The stored entries of the kept barcodes are moved toward the front of the
        arrays in bounded blocks, so this matrix must not be used afterwards.
        """
        assert isinstance(self.m, sp_sparse.csc_matrix)
        data, indices_arr, indptr = self.m.data, self.m.indices, self.m.indptr
        bcs = [self.bcs[i] for i in indices]
        if len(indices) == 0:
            submat = sp_sparse.csc_matrix((self.m.shape[0], 0), dtype=data.dtype)
            return CountMatrix(feature_ref=self.feature_ref, bcs=bcs, matrix=submat)
        # Group consecutive kept barcodes into runs that are contiguous in the arrays.
        run_breaks = np.flatnonzero(np.diff(indices) != 1) + 1
        run_first = indices[np.concatenate(([0], run_breaks))]
        run_last = indices[np.concatenate((run_breaks - 1, [len(indices) - 1]))]
        write = 0
        for start, end in zip(indptr[run_first], indptr[run_last + 1], strict=True):
            if write != start:
                for block_start in range(start, end, _MOVE_BLOCK_SIZE):
                    block_end = min(block_start + _MOVE_BLOCK_SIZE, end)
                    dest = slice(write + block_start - start, write + block_end - start)
                    data[dest] = data[block_start:block_end]
                    indices_arr[dest] = indices_arr[block_start:block_end]
            write += end - start
        new_indptr = np.zeros(len(indices) + 1, dtype=indptr.dtype)
        np.cumsum(np.diff(indptr)[indices], out=new_indptr[1:])
        submat = sp_sparse.csc_matrix(
            (data[:write], indices_arr[:write], new_indptr),
            shape=(self.m.shape[0], len(indices)),
            copy=False,
        )
        return CountMatrix(feature_ref=self.feature_ref, bcs=bcs, matrix=submat)

    def select_nonzero_barcodes_in_place(self) -> CountMatrix:
        """Select the barcodes with a nonzero total count, reusing this matrix's storage.

        Requires non-negative counts. This matrix must not be used afterwards.
        """
        assert isinstance(self.m, sp_sparse.csc_matrix)
        assert self.m.data.min(initial=0) >= 0, "count matrix has negative counts"
        # With non-negative counts a barcode has a nonzero total exactly when it
        # has a positive entry; maximum.reduceat avoids widening the counts.
        has_positive = np.zeros(self.m.shape[1], dtype=bool)
        nonempty = np.flatnonzero(np.diff(self.m.indptr))
        if len(nonempty) > 0:
            has_positive[nonempty] = np.maximum.reduceat(self.m.data, self.m.indptr[nonempty]) > 0
        indices = np.flatnonzero(has_positive)
        if len(indices) == self.m.shape[1]:
            return self
        return self.select_barcodes_in_place(indices)

    def select_barcodes_by_seq(self, barcode_seqs: Sequence[bytes]) -> CountMatrix:
        indices = self.bcs_to_ints(barcode_seqs, False)
        return self.select_barcodes(indices)

    def select_barcodes_by_gem_group(self, gem_group: int) -> CountMatrix:
        return self.select_barcodes_by_seq(
            [bc for bc in self.bcs if gem_group == cr_utils.get_gem_group_from_barcode(bc)]
        )

    def select_features(self, indices: Iterable[int]) -> CountMatrix:
        """Select a subset of features and return the resulting matrix.

        We also update FeatureDefs to keep their indices consistent with their new position.
        """
        feature_ref = self.feature_ref.select_features(indices)
        submat = self.m[indices, :]
        submat = _ensure_types_match(self.m, submat)
        return CountMatrix(feature_ref=feature_ref, bcs=self.bcs, matrix=submat)

    def select_features_by_ids(self, feature_ids: Iterable[bytes]) -> CountMatrix:
        return self.select_features(self.feature_ids_to_ints(feature_ids))

    def _non_gex_feature_indices(self) -> Iterator[int]:
        """Yield the indices of all features whose type is not gene expression."""
        return (
            feature.index
            for feature in self.feature_ref.feature_defs
            if feature.feature_type != rna_library.GENE_EXPRESSION_LIBRARY_TYPE
        )

    def remove_genes_not_on_list(self, gene_indices_to_keep: Iterable[int]) -> CountMatrix:
        """Removes all features that are GEX and not on this list, keeping all others.

        Used to subset the matrix down in the targeted assay

        Args:
            gene_indices_to_keep: list of indices of the GEX features to keep

        Returns:
            A copy of this matrix subset to the GEX feature indices requested and all other
            feature types.
        """
        return self.select_features((*gene_indices_to_keep, *self._non_gex_feature_indices()))

    def select_barcodes_and_genes_targeted(
        self,
        bc_indices: Sequence[int] | np.ndarray,
        gene_indices_to_keep: Iterable[int],
    ) -> CountMatrix:
        """Fused select_barcodes + remove_genes_not_on_list.

        Equivalent to `self.select_barcodes(bc_indices).remove_genes_not_on_list(gene_indices_to_keep)`
        but builds the final CSC directly from `self.m` in one walk, skipping the
        intermediate barcode-subsetted matrix. Eliminates ~36 GiB of peak memory on
        384-plex Flex by avoiding the M1 co-residency with `remove_genes_not_on_list`'s
        scipy fancy-index transients.

        Output ordering matches the canonical 2-step:
          - columns in input `bc_indices` order
          - rows = `list(gene_indices_to_keep)` followed by non-GEX features in
            `feature_defs` index order (this is what `remove_genes_not_on_list` produces).
        """
        # Build the full feature index list in the same order as remove_genes_not_on_list.
        return self._select_bcs_and_features_csc(
            bc_indices, [*gene_indices_to_keep, *self._non_gex_feature_indices()]
        )

    def _select_bcs_and_features_csc(  # noqa: PLR0915
        self,
        bc_indices: Sequence[int] | np.ndarray,
        feature_indices: Sequence[int],
    ) -> CountMatrix:
        """Build a fused barcode+feature submatrix from a CSC `self.m` in one walk.

        Two-pass (count, then fill) so we allocate `new_indices` / `new_data` at their
        exact final size - no concatenation step that would briefly hold 2x the output.
        Chunked by NNZ so per-chunk transients are bounded regardless of how uneven
        per-column nnz is.
        """
        self.tocsc()
        assert isinstance(self.m, sp_sparse.csc_matrix)

        bc_arr = np.asarray(bc_indices, dtype=np.intp)
        feat_arr = np.asarray(feature_indices, dtype=np.intp)

        n_features_old = self.m.shape[0]
        n_features_new = len(feat_arr)
        n_bcs_new = len(bc_arr)

        # Map old feature index -> new feature row (-1 if dropped). int32 is enough
        # for any realistic feature count and matches `m.indices` dtype.
        new_feat_index = np.full(n_features_old, -1, dtype=np.int32)
        new_feat_index[feat_arr] = np.arange(n_features_new, dtype=np.int32)

        indptr = self.m.indptr
        indices = self.m.indices
        data = self.m.data

        starts = indptr[bc_arr]
        ends = indptr[bc_arr + 1]
        col_lens = (ends - starts).astype(np.int64)
        total_kept_bc_nnz = int(col_lens.sum())

        # Chunk by source-side nnz so per-chunk transient memory is bounded.
        # Target ~10M source-nnz per chunk → ~250 MiB transient peak across the
        # half-dozen int32/int64 arrays held simultaneously inside _walk_chunk
        # (col_ids, csum-gather, local_pos, src_pos, gathered indices/data,
        # remapped feature lookup, keep mask). On the small/mid targeted cases
        # the whole matrix would otherwise fit in one ~50M chunk and the
        # chunk's transient peak alone exceeds the canonical-2-step working
        # set; chunking down avoids that regression.
        target_nnz_per_chunk = 10_000_000
        if total_kept_bc_nnz == 0:
            new_indptr = np.zeros(n_bcs_new + 1, dtype=indptr.dtype)
            new_indices = np.empty(0, dtype=indices.dtype)
            new_data = np.empty(0, dtype=data.dtype)
        else:
            cum_col_lens = np.cumsum(col_lens)
            n_chunks = max(1, int(np.ceil(total_kept_bc_nnz / target_nnz_per_chunk)))
            chunk_targets = np.arange(1, n_chunks + 1, dtype=np.int64) * target_nnz_per_chunk
            chunk_boundaries = np.searchsorted(cum_col_lens, chunk_targets, side="left")
            chunk_boundaries = np.unique(
                np.concatenate(([0], np.clip(chunk_boundaries, 0, n_bcs_new), [n_bcs_new]))
            )

            def _walk_chunk(c_lo: int, c_hi: int):  # noqa: ANN202
                """Gather kept (col_id, new_feat_index, data) for chunk [c_lo, c_hi).

                Returns (kept_col_ids, kept_feat_new, kept_data). All transients
                proportional to the *source-side* chunk nnz (bounded by
                target_nnz_per_chunk) — we eagerly `del` the largest intermediates
                so chunk-local peak stays close to two arrays in flight at a time.
                """
                chunk_lens = col_lens[c_lo:c_hi]
                chunk_total = int(chunk_lens.sum())
                # Build src_pos: for each entry k of this chunk's output, src_pos[k]
                # is the position in raw_matrix.m.indices/.data of that entry.
                col_ids = np.repeat(np.arange(c_hi - c_lo, dtype=np.int32), chunk_lens)
                csum = np.empty(c_hi - c_lo + 1, dtype=np.int64)
                csum[0] = 0
                np.cumsum(chunk_lens, out=csum[1:])
                src_pos = (np.arange(chunk_total, dtype=np.int64) - csum[col_ids]) + starts[
                    c_lo:c_hi
                ][col_ids].astype(np.int64)
                del csum
                # Gather feature indices + remap to new-feature space; then keep mask.
                chunk_feat_new = new_feat_index[indices[src_pos]]
                kept_mask = chunk_feat_new >= 0
                kept_col_ids = col_ids[kept_mask]
                del col_ids
                kept_feat = chunk_feat_new[kept_mask].astype(indices.dtype, copy=False)
                del chunk_feat_new
                kept_data = data[src_pos][kept_mask]
                del src_pos, kept_mask
                return kept_col_ids, kept_feat, kept_data

            # Pass 1: count kept entries per output column. Drop all transients.
            new_lens = np.zeros(n_bcs_new, dtype=indptr.dtype)
            for i in range(len(chunk_boundaries) - 1):
                c_lo = int(chunk_boundaries[i])
                c_hi = int(chunk_boundaries[i + 1])
                if c_lo == c_hi:
                    continue
                if int(col_lens[c_lo:c_hi].sum()) == 0:
                    continue
                kept_col_ids, _kept_feat, _kept_data = _walk_chunk(c_lo, c_hi)
                new_lens[c_lo:c_hi] = np.bincount(kept_col_ids, minlength=c_hi - c_lo).astype(
                    indptr.dtype, copy=False
                )

            new_indptr = np.zeros(n_bcs_new + 1, dtype=indptr.dtype)
            np.cumsum(new_lens, out=new_indptr[1:])
            new_nnz = int(new_indptr[-1])

            # Pass 2: fill exact-sized arrays. Drop transients after each chunk.
            new_indices = np.empty(new_nnz, dtype=indices.dtype)
            new_data = np.empty(new_nnz, dtype=data.dtype)
            for i in range(len(chunk_boundaries) - 1):
                c_lo = int(chunk_boundaries[i])
                c_hi = int(chunk_boundaries[i + 1])
                if c_lo == c_hi:
                    continue
                if int(col_lens[c_lo:c_hi].sum()) == 0:
                    continue
                _kept_col_ids, kept_feat, kept_data = _walk_chunk(c_lo, c_hi)
                pos_start = int(new_indptr[c_lo])
                pos_end = int(new_indptr[c_hi])
                # kept_feat / kept_data are already in column-major order within
                # the chunk because `col_ids` is monotone non-decreasing.
                assert pos_end - pos_start == kept_feat.shape[0]
                new_indices[pos_start:pos_end] = kept_feat
                new_data[pos_start:pos_end] = kept_data

        submat = sp_sparse.csc_matrix(
            (new_data, new_indices, new_indptr),
            shape=(n_features_new, n_bcs_new),
        )
        # Within-column rows are in source-CSC row order, not new-row order. Sort
        # so the result is canonical CSC matching the saved-then-resorted output
        # that the canonical 2-step would produce after save_mex.sort_indices().
        submat.sort_indices()
        submat = _ensure_types_match(self.m, submat)
        feature_ref = self.feature_ref.select_features(feat_arr.tolist())
        new_bcs = [self.bcs[int(i)] for i in bc_arr]
        return CountMatrix(feature_ref=feature_ref, bcs=new_bcs, matrix=submat)

    def select_features_by_genome(self, genome: str) -> CountMatrix:
        """Select the subset of gene-expression features for genes in a specific genome."""
        indices = []
        for feature in self.feature_ref.feature_defs:
            if feature.feature_type == rna_library.DEFAULT_LIBRARY_TYPE:  # noqa: SIM102
                if feature.tags["genome"] == genome:
                    indices.append(feature.index)
        return self.select_features(indices)

    def select_features_by_types(self, feature_types: Container[str]) -> CountMatrix:
        """Select the subset of gene-expression features by genome and feature type."""
        indices = [
            feature.index
            for feature in self.feature_ref.feature_defs
            if feature.feature_type in feature_types
        ]
        return self.select_features(indices)

    def select_features_by_type(self, feature_type: str) -> CountMatrix:
        """Select the subset of features with a particular feature type (e.g. "Gene Expression")."""
        return self.select_features_by_types({feature_type})

    def select_features_by_type_and_tag(self, feature_type: str, tag_type: str) -> CountMatrix:
        """Select the subset of features with a particular feature type (e.g. "Antibody Capture") and tag (e.g. "Hashtag")."""
        indices = [
            feature.index
            for feature in self.feature_ref.feature_defs
            if feature.feature_type == feature_type and tag_type in feature.tags
        ]
        return self.select_features(indices)

    def get_feature_ids_by_type(self, feature_type: str) -> list[bytes]:
        """Return a list of feature ids of a particular feature type (e.g. "Gene Expression")."""
        return self.feature_ref.get_feature_ids_by_type(feature_type)

    def get_count_of_feature_type(self, feature_type: str) -> int:
        """Count how many features in the matrix are of a given type.

        (e.g. "Gene Expression")
        """
        return self.feature_ref.get_count_of_feature_type(feature_type)

    def get_count_of_feature_types(self) -> dict[str, int]:
        """Get count of each feature by type."""
        return {ft: self.get_count_of_feature_type(ft) for ft in self.get_library_types()}

    def get_genomes(self):  # noqa: ANN201
        """Get a list of the distinct genomes represented by gene expression features."""
        return self.feature_ref.get_genomes()

    @staticmethod
    def get_genomes_from_h5(filename: str | bytes) -> list[str]:
        """Get a sorted list of the distinct genomes from a matrix HDF5 file.

        Excludes the empty-string genome of feature barcoding, matching
        FeatureReference.get_genomes.
        """
        filename = ensure_binary(filename)
        h5_version = CountMatrix.get_format_version_from_h5(filename)
        if h5_version == 1:
            return CountMatrix._get_genomes_from_legacy_v1_h5(filename)
        else:
            with h5.File(filename, "r") as f:
                all_tag_keys = CountMatrix._load_distinct_feature_strings(
                    f[MATRIX], "_all_tag_keys"
                )
                if GENOME_FEATURE_TAG not in all_tag_keys:
                    return []
                genomes = CountMatrix._load_distinct_feature_strings(f[MATRIX], GENOME_FEATURE_TAG)
                return sorted(genome for genome in genomes if genome)

    @staticmethod
    def _get_genomes_from_legacy_v1_h5(filename):  # noqa: ANN001, ANN205
        """Get a list of the distinct genomes from a legacy h5py.File (format version 1)."""
        with h5.File(ensure_binary(filename), "r") as f:
            return list(f.keys())

    def get_numfeatures_per_bc(self) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
        self.m.eliminate_zeros()
        return self.m.getnnz(axis=0)

    def get_counts_per_bc(self) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
        return sum_sparse_matrix(self.m, axis=0)

    def get_counts_per_barcode_for_genome(
        self, genome: str, feature_type: str | None = None
    ) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
        """Sum the count matrix across feature rows with a given genome tag.

        The feature reference
        must contain a 'genome' tag. If feature_type is not null filter on it as well.
        """
        assert "genome" in self.feature_ref.all_tag_keys, "feature reference missing 'genome' tag"
        if feature_type:
            indices = [
                i
                for i, fdef in enumerate(self.feature_ref.feature_defs)
                if fdef.tags["genome"] == genome and fdef.feature_type == feature_type
            ]
        else:
            indices = [
                i
                for i, fdef in enumerate(self.feature_ref.feature_defs)
                if fdef.tags["genome"] == genome
            ]
        if indices:
            view = CountMatrixView(self, feature_indices=indices, bc_indices=None)
            return view.sum(axis=0)
        return np.array([], dtype=self.m.dtype)

    def get_counts_per_feature(self) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
        return sum_sparse_matrix(self.m, axis=1)

    def get_frac_counts_per_feature(self) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
        total_umi = sum(sum_sparse_matrix(self.m))
        return sum_sparse_matrix(self.m, axis=1) / total_umi

    def get_mean_and_var_per_feature(
        self,
    ) -> tuple[
        np.ndarray[tuple[int], np.dtype[np.float64]], np.ndarray[tuple[int], np.dtype[np.float64]]
    ]:
        """Calculate the mean and variance on the sparse matrix efficiently.

        :return: a tuple with numpy arrays for mean and var
        """
        assert isinstance(self.m, sp_sparse.csc_matrix)
        mean_per_feature = self.m.mean(axis=1)
        second_moment = self.m.copy()
        second_moment = second_moment.power(2.0)
        var_per_feature = second_moment.sum(axis=1) / second_moment.shape[1] - np.power(
            mean_per_feature, 2.0
        )
        var_per_feature = np.asarray(var_per_feature)
        return (mean_per_feature, var_per_feature)

    def get_subselected_counts(
        self,
        list_feature_ids=None,  # noqa: ANN001
        list_barcodes=None,  # noqa: ANN001
        log_transform=False,  # noqa: ANN001
        library_type=None,  # noqa: ANN001
    ) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
        """Get counts per barcode, sliced various ways.

        - subset by list of feature IDs
        - subset by list of barcodes
        - subset by library_type
        """
        subselect_matrix = self

        if library_type is not None:
            assert library_type in rna_library.RECOGNIZED_FEATURE_TYPES, (
                "library_type not recognized"
            )
            subselect_matrix = subselect_matrix.select_features_by_type(library_type)

        if list_feature_ids is not None:
            subselect_matrix = subselect_matrix.select_features_by_ids(list_feature_ids)

        if list_barcodes is not None:
            subselect_matrix = subselect_matrix.select_barcodes_by_seq(list_barcodes)

        counts_feature = subselect_matrix.get_counts_per_bc()

        if log_transform:
            return np.log10(1.0 + counts_feature)
        return counts_feature

    def get_numbcs_per_feature(self) -> np.ndarray[tuple[int], np.dtype[np.int_]]:
        """Return the number of barcodes with a nonzero count for each feature."""
        return sum_sparse_matrix(self.m > 0, axis=1)

    def get_top_bcs(self, cutoff: int) -> np.ndarray:
        """Return the indices of the barcodes with the highest counts, up to cutoff."""
        reads_per_bc = self.get_counts_per_bc()
        index = max(0, min(reads_per_bc.size, cutoff) - 1)
        value = sorted(reads_per_bc, reverse=True)[index]
        return np.nonzero(reads_per_bc >= value)[0]

    def get_num_nonzero_features(self) -> int:
        """Return the number of features with at least one nonzero entry across all barcodes."""
        return int(np.count_nonzero(self.get_numbcs_per_feature()))

    def save_mex(  # noqa: ANN201
        self,
        base_dir: str,
        save_features_func: Callable[[FeatureReference, str, bool], None],
        metadata: dict | None = None,
        compress: bool = True,
        num_threads: int = 1,
    ):
        """Save in Matrix Market Exchange format.

        Args:
          base_dir (str): Path to directory to write files in.
          save_features_func (func): Func that takes (FeatureReference, base_dir, compress) and writes
                                     a file describing the features.
          metadata (dict): Optional metadata to encode into the comments as JSON.
          compress: Whether to compress output files with gzip.
          num_threads: Number of threads used to format and compress the matrix entries when
                       writing an integer matrix with `compress`.
        """
        # Stream MEX triples directly from the CSC arrays. The previous implementation
        # called self.tocoo() which allocated a coo_matrix holding nnz-sized copies of
        # row/col/data (~3·nnz·int32 bytes transient) and additionally materialised
        # `row + 1` and `col + 1` as nnz arrays alongside the COO during iteration.
        # Iterating CSC columns produces the same column-major triple order that
        # csc.tocoo() yields after sort_indices(), so the on-disk bytes are unchanged.
        self.sort_indices()
        self.tocsc()

        os.makedirs(base_dir, exist_ok=True)

        out_matrix_fn = os.path.join(base_dir, "matrix.mtx")
        out_barcodes_fn = os.path.join(base_dir, "barcodes.tsv")
        if compress:
            out_matrix_fn += ".gz"
            out_barcodes_fn += ".gz"

        if self.m.dtype in ["uint32", "int32", "uint64", "int64"]:
            field = "integer"
            fmt = b"%i %i %i\n"
        elif self.m.dtype in ["float", "double"]:
            field = "real"
            fmt = b"%i %i %15g\n"
        else:
            raise ValueError(  # noqa: TRY003
                f"Unsupported data type for the matrix: {self.m.dtype}"
            )

        assert isinstance(self.m, sp_sparse.csc_matrix)

        rows, cols = self.m.shape
        # Header fields in the file
        rep = "coordinate"
        symmetry = "general"

        metadata = metadata or {}
        metadata["format_version"] = MATRIX_H5_VERSION

        comment = b"metadata_json: " + tk_safe_json.safe_jsonify(metadata).encode()

        header = b"".join(
            [
                f"%%MatrixMarket matrix {rep} {field} {symmetry}\n".encode(),
                *(b"%" + line + b"\n" for line in comment.split(b"\n")),
                b"%i %i %i\n" % (rows, cols, self.m.nnz),
            ]
        )
        indptr = self.m.indptr.astype(np.int64, copy=False)
        indices = self.m.indices
        data = self.m.data

        if (
            compress
            and field == "integer"
            and indices.dtype in (np.int32, np.int64)
            and data.dtype in (np.uint32, np.int32, np.uint64, np.int64)
            and all(array.flags.c_contiguous for array in (indptr, indices, data))
        ):
            write_mex_gz_triplets(
                out_matrix_fn,
                header,
                indptr,
                indices,
                data,
                level=2,
                num_threads=num_threads,
            )
        else:
            with cr_io.open_maybe_gzip(out_matrix_fn, "wb") as stream:
                stream.write(header)
                # write row, col, val in 1-based indexing, iterating the CSC by column.
                for col in range(cols):
                    col1 = col + 1
                    start = int(indptr[col])
                    end = int(indptr[col + 1])
                    for k in range(start, end):
                        stream.write(fmt % (int(indices[k]) + 1, col1, data[k]))

        # both GEX and ATAC provide an implementation of this in respective feature_ref.py
        save_features_func(self.feature_ref, base_dir, compress=compress)

        with cr_io.open_maybe_gzip(out_barcodes_fn, "wb") as f:
            for bc in self.bcs:
                f.write(bc + b"\n")

    @staticmethod
    def _get_format_version_from_handle(ofile: h5.File) -> int:
        version = ofile.attrs.get(MATRIX_H5_VERSION_KEY, 1)
        return version

    @staticmethod
    def get_format_version_from_h5(filename: bytes | str):  # noqa: ANN205
        with h5.File(ensure_binary(filename), "r") as f:
            return CountMatrix._get_format_version_from_handle(f)

    @staticmethod
    def _validate_h5_file(filename):  # noqa: ANN001, ANN205
        if isinstance(filename, IOBase | pathlib.PosixPath):
            fn = filename
        else:
            fn = ensure_binary(filename)
        with h5.File(fn, "r") as f:
            if (
                h5_constants.H5_FILETYPE_KEY not in f.attrs
                or ensure_str(f.attrs[h5_constants.H5_FILETYPE_KEY]) != MATRIX_H5_FILETYPE
            ):
                raise ValueError("HDF5 file is not a valid matrix HDF5 file.")  # noqa: TRY003
            version = CountMatrix._get_format_version_from_handle(f)
            if version > MATRIX_H5_VERSION:
                raise ValueError(  # noqa: TRY003
                    f"Matrix HDF5 file format version ({version}) is a newer version that is not supported by this version of the software."
                )
            if version >= MATRIX_H5_VERSION and MATRIX not in f:
                raise ValueError(  # noqa: TRY003
                    'Could not find the "matrix" group inside the matrix HDF5 file.'
                )
        return fn, version

    @staticmethod
    def load_h5_file(  # noqa: ANN205
        filename,  # noqa: ANN001
        col_start: int | None = None,
        col_end: int | None = None,
    ):
        """Load a matrix H5 file, optionally subsetting down to a particular range of columns if requests.

        Args:
            filename: The name of the H5 file or a file handle to the file
            col_start: (Optional) The column to select
            col_end: (Optional) End of column select range

        Returns:
            Instance of a CountMatrix

        """
        fn, version = CountMatrix._validate_h5_file(filename)

        with h5.File(fn, "r") as f:
            if version < MATRIX_H5_VERSION:
                if col_start is not None or col_end is not None:
                    raise ValueError(  # noqa: TRY003
                        "Subsetting columns when loading legacy H5 files is not supported."
                    )
                # raise ValueError('Matrix HDF5 file format version (%d) is an older version that is no longer supported.' % version)
                return CountMatrix.from_legacy_v1_h5(f)
            if col_start is not None or col_end is not None:
                if col_start is None or col_end is None:
                    raise ValueError(  # noqa: TRY003
                        "Both or neither argument col_start/col_end must be provided."
                    )
                return CountMatrix.load_columns_from_file(f[MATRIX], col_start, col_end)
            else:
                return CountMatrix.load(f[MATRIX])

    @classmethod
    def load_data_for_library_type_from_h5(  # noqa: ANN206
        cls, filename: str | bytes, library_type: str
    ):
        """Load a matrix H5 file, subsetting to the features of the specified library type."""
        filename = ensure_str(filename)
        indptr, indices, data = load_matrix_by_filtered_feature_type(filename, library_type)
        full_feature_ref = cls.load_feature_ref_from_h5_file(filename)
        feature_ref = full_feature_ref.select_features_by_type(library_type)
        # The loader keeps row indices of the full matrix; renumber them to the selected features.
        selected_rows = np.flatnonzero(
            [fd.feature_type == library_type for fd in full_feature_ref.feature_defs]
        )
        if len(selected_rows) < full_feature_ref.get_num_features():
            new_row_index = np.zeros(full_feature_ref.get_num_features(), dtype=indices.dtype)
            new_row_index[selected_rows] = np.arange(len(selected_rows), dtype=indices.dtype)
            # Renumber in place, in bounded blocks, to avoid a second full-size index array.
            for start in range(0, len(indices), _REMAP_BLOCK_SIZE):
                block = indices[start : start + _REMAP_BLOCK_SIZE]
                np.take(new_row_index, block, out=block)
        # Check to make sure indptr increases monotonically (to catch overflow bugs)
        assert np.all(np.diff(indptr) >= 0)
        rows, cols, _ = cls.load_dims_from_h5(filename)
        assert cols == len(indptr) - 1, "Error loading the filtered matrix, columns don't match"
        assert rows >= feature_ref.get_num_features(), "Failed to subselect features"
        shape = (feature_ref.get_num_features(), cols)
        matrix = sp_sparse.csc_matrix((data, indices, indptr), shape=shape)
        bcs = cls.load_bcs_from_h5(filename)
        return cls(feature_ref=feature_ref, bcs=bcs, matrix=matrix)

    @staticmethod
    def count_cells_from_h5(filename):  # noqa: ANN001, ANN205
        """Return the number of barcodes stored in a matrix HDF5 file."""
        _, bcs, _ = CountMatrix.load_dims_from_h5(filename)
        return bcs

    @staticmethod
    def load_chemistry_from_h5(filename):  # noqa: ANN001, ANN205
        """Return the chemistry description stored in a matrix HDF5 file."""
        with tables.open_file(ensure_str(filename), "r") as f:
            try:
                chemistry = f.get_node_attr("/", h5_constants.H5_CHEMISTRY_DESC_KEY)
            except AttributeError:
                chemistry = "Unknown"
        return chemistry

    def filter_barcodes(self, bcs_per_genome: dict[Any, Iterable[bytes]]) -> CountMatrix:
        """Return CountMatrix containing only the specified barcodes.

        Args:
            bcs_per_genome (dict of str to list): Maps genome to cell-associated barcodes.

        Returns:
            CountMatrix w/ the specified barcodes.
        """
        # Union all the cell-associated barcodes
        bcs = set()
        for x in bcs_per_genome.values():
            bcs |= x
        bcs = sorted(bcs)
        return self.select_barcodes_by_seq(bcs)

    @staticmethod
    def h5_path(base_path):  # noqa: ANN001, ANN205
        return os.path.join(base_path, "hdf5", "matrices.hdf5")

    def normalise_library_type_by_control_features(
        self,
        library_type: str,
        scale_factor: float,
        control_feature_names: list[str] | list[bytes],
    ) -> int:
        """Normalise the features of a library type by control features in the matrix.

        scale by the scale_factor.

        The features in the library are all
        1. divided by 1 plus the sum of control features in each barcode
        2. multiplied by scale factor
        3. floored to be an integer

        If the control features provided are not in the matrix, the division is by
        the sum of all features in the library provided.
        The features that are normalized have NORMALIZATION_TAG_IN_H5 set to TRUE.
        If this tag was not in the H5, all other features have the tag set to FALSE.
        If it was present in the H5, its values for other features is unchanged.

        Args:
            library_type (str): string showing library type
            scale_factor (Union[int, float]): factor to scale by
            control_feature_names (list[Union[str, bytes]]): feature names that are used as control

        Returns:
            int:  Number of entries clipped due to overflow
        """
        number_of_overflow_entries = 0
        assert library_type in self.get_library_types(), (
            f"Library type to normalise not in matrix. Library type passed in {library_type}. "
            + f"Library types in matrix {self.get_library_types()}"
        )

        # If the control features exist, then size factor using those.
        # If not use the total feature count in library as control
        control_features_in_matrix = [x for x in control_feature_names if x in self.feature_ids_map]
        if control_features_in_matrix:
            size_factor = (
                self.view().select_features_by_ids(control_features_in_matrix).get_counts_per_bc()
                + 1
            )
        else:
            size_factor = self.view().select_features_by_type(library_type).get_counts_per_bc() + 1

        # Get row-indices of the library in the matrix
        indices_in_library = sorted(
            self.feature_ids_to_ints(self.get_feature_ids_by_type(library_type))
        )
        # Rescale the rows corresponding to the  by a size factor and upscale by scale factor
        # enables a de facto fixed point representation. Account for the potential of overflow
        # by first computing the matrix in floats and then converting to int.
        # Have to take a roundabout way to do this computation as assigning to a slice of a
        # scipy sparse matrix breaks when the width x height of the matrix is more than
        # the max value of indptr (2 billion for int32).
        # report1: https://github.com/scverse/muon/issues/88
        # report2: https://github.com/scipy/scipy/issues/20311
        # report3: https://github.com/scverse/anndata/issues/339
        matrix_dtype = self.view().matrix.m.dtype
        max_value = np.iinfo(matrix_dtype).max

        indicator_vector_library = np.zeros(self.features_dim).astype(matrix_dtype)
        indicator_vector_library[indices_in_library] = 1

        scale_factor_over_size_factor = scale_factor / size_factor
        # Get a copy of the matrix where all entries not in the libraries we want to
        # normalise are set to 0, and all entries in the libraries we are interested in
        # are appropriately normalised. Have to do this as we need to deal with overflows.
        matrix_restricted_to_library_of_interest = (
            sp_sparse.diags(indicator_vector_library) @ self.m
        ) @ sp_sparse.diags(scale_factor_over_size_factor).astype(np.float64)

        # Clip at max_value - 1 because we often do log1p where the 1 plus will lead to overflow
        # Clip the final matrix at 0 because anything below that is numerical error.
        # this implies a clip of negative of the corresponding entry in the matrix.
        number_of_overflow_entries = (
            (matrix_restricted_to_library_of_interest.data < 0)
            | (matrix_restricted_to_library_of_interest.data > max_value - 1)
        ).sum()
        matrix_restricted_to_library_of_interest.data = np.clip(
            matrix_restricted_to_library_of_interest.data, 0, max_value - 1
        )

        # Zeroing out entries corresponding to libraries of interest
        self.m -= (sp_sparse.diags(indicator_vector_library) @ self.m).astype(matrix_dtype)
        # Setting entries corresponding to libraries of interest to the normalised
        # values.
        self.m += matrix_restricted_to_library_of_interest.astype(matrix_dtype)

        # Update normalize tag in the feature ref of the matrix
        features_normalized_set = set(self.get_feature_ids_by_type(library_type))
        features_label_dict = dict.fromkeys(features_normalized_set, "TRUE")
        if NORMALIZATION_TAG_IN_H5 not in self.feature_ref.all_tag_keys:
            self.feature_ref.add_tag(NORMALIZATION_TAG_IN_H5, features_label_dict, "FALSE")
        else:
            self.feature_ref.update_tag(NORMALIZATION_TAG_IN_H5, features_label_dict)

        return number_of_overflow_entries

    def get_non_zero_entries_by_library_type(self, library_type: str) -> int:
        """Return the number of non-zero entries in the matrix for the specified library type."""
        library_type_indicators = np.fromiter(
            (ftr_def.feature_type == library_type for ftr_def in self.feature_ref.feature_defs),
            dtype=bool,
        )
        return int(sum(library_type_indicators[x] for x in self.m.indices))

    @staticmethod
    def get_non_zero_entries_by_library_type_from_h5(filename: str, library_type: str) -> int:
        """Get the number of non-zero entries in a matrix h5 file for given library type features without loading the matrix into memory.

        Reads only the feature_type dataset and streams the indices dataset in fixed-size
        blocks, so memory use is bounded by the feature count and the block size rather than
        by the number of non-zero entries or the cost of building the full FeatureReference.

        Args:
        filename: Path to the h5 file.
        library_type: Library type for which to count non-zero entries. E.g. "Gene Expression".

        Returns:
        int: Number of non-zero entries for {library_type} features.
        """
        with h5.File(filename, "r") as h5_file:
            matrix_group = h5_file[MATRIX]
            feature_types = matrix_group[h5_constants.H5_FEATURE_REF_ATTR][FEATURE_TYPE][:]
            distinct_types, type_index = np.unique(feature_types, return_inverse=True)
            is_library_type = np.array(
                [cr_h5.decode_ascii_xml(x) == library_type for x in distinct_types], dtype=bool
            )[type_index]
            if not is_library_type.any():
                return 0
            indices = matrix_group[h5_constants.H5_MATRIX_INDICES_ATTR]
            return sum(
                int(np.count_nonzero(is_library_type[indices[start : start + _NNZ_BLOCK_SIZE]]))
                for start in range(0, indices.shape[0], _NNZ_BLOCK_SIZE)
            )


def merge_matrices(h5_filenames: list[str]) -> CountMatrix | None:
    """Merge multiple matrices into a single matrix."""
    matrix = None
    for h5_filename in h5_filenames:
        if matrix is None:
            matrix = CountMatrix.load_h5_file(h5_filename)
        else:
            matrix.merge(CountMatrix.load_h5_file(h5_filename))
    if matrix is not None:
        matrix.tocsc()
    return matrix


def create_merged_matrix_from_col_concat(  # noqa: ANN201
    in_h5_filenames,  # noqa: ANN001
    out_h5_filename,  # noqa: ANN001
    extra_attrs=None,  # noqa: ANN001
    sw_version=None,  # noqa: ANN001
):
    """Merge several h5 files into one larger matrix file.

    An efficient method for doing column concatenation of H5 files.  Assumes the input files all have the same
    features/barcodes in their matrix, and that each only contains a non-overlapping subset of the columns.  Strategy
    is to append the column data directly, rather than merging arbitrary non-distinct columns (As is done in
    merge_matrices).

    Args:
        in_h5_filenames: A list of filenames to column distinct sets of a larger matrix
        out_h5_filename: The desired output filename
        extra_attrs: Similar to the argument to save_h5_file
        sw_version: A version of the software to add into the attributes.

    Returns:
        Nothing
    """
    # Quick sanity check that the dimensions are the same (and hope that implies barcodes/features are the same)
    # Dimensions are tuple of row/column/nnz
    dimensions = [CountMatrix.load_dims_from_h5(f) for f in in_h5_filenames]
    total_nnz = sum(x[2] for x in dimensions)
    assert np.all(x[0] == dimensions[0][0] for x in dimensions), (
        "Not all row dimensions were the same"
    )
    assert np.all(x[1] == dimensions[0][1] for x in dimensions), (
        "Not all col dimensions were the same"
    )

    # Load the indptrs and figure out which columns each file has
    fn_start_ends = []
    for fn in in_h5_filenames:
        indptr = CountMatrix.load_indptr_from_file(fn)
        col_spans = indptr[1:] - indptr[:-1]
        active_cols = np.nonzero(col_spans)
        # TODO: Double pass a bit annoying here, get min/max at once
        start = np.min(active_cols)
        end = np.max(active_cols)
        fn_start_ends.append((fn, start, end))
    fn_start_ends.sort(key=lambda x: x[1])
    # Now check they don't overlap and that we have independent blocks of cols
    last_end = -1
    last_start = -1
    for _, start, end in fn_start_ends:
        if start < last_end or end <= last_end or start < last_start:
            raise ValueError(  # noqa: TRY003
                "H5 files to be concatenated were not unique sets of columns"
            )
        last_end = end
        last_start = start

    # Columnwise concatenate into a new file
    start_file = fn_start_ends[0][0]
    shutil.copyfile(start_file, out_h5_filename)
    to_append = (h5_constants.H5_MATRIX_DATA_ATTR, h5_constants.H5_MATRIX_INDICES_ATTR)
    with h5.File(out_h5_filename, "a") as outfile:
        if sw_version:
            _save_sw_version(outfile, sw_version)
        if extra_attrs:
            _save_extra_attrs(outfile, extra_attrs)
        matrix: h5.Group = outfile[MATRIX]
        ind_ptr = CountMatrix.load_indptr_from_matrix_group(matrix).astype(np.uint64)
        end = len(matrix[to_append[0]])
        # Resize everything to expected total size
        for dset_name in to_append:
            dset = matrix[dset_name]
            dset.resize((total_nnz,))
        # Now append new data to this
        for small_file, s_start, s_end in fn_start_ends[1:]:
            new_mat = CountMatrix.load_h5_file(small_file)
            start = end
            end = len(new_mat.m.data) + end
            matrix[h5_constants.H5_MATRIX_DATA_ATTR][start:end] = new_mat.m.data
            matrix[h5_constants.H5_MATRIX_INDICES_ATTR][start:end] = new_mat.m.indices
            # Update the column index as well, by adding an offset to account for the data we're appending.
            cur_indptr = new_mat.m.indptr.astype(np.uint64)
            cur_indptr += start
            num_entries_before = (  # suspect is zero most of the time as we grouped by columns
                ind_ptr[s_end + 1] - ind_ptr[s_end]
            )
            assert num_entries_before == 0, "Data was not cleanly separated into distinct columns"
            ind_ptr[s_start:] = cur_indptr[s_start:]  # +num_entries_before
            del new_mat
        matrix[h5_constants.H5_MATRIX_INDPTR_ATTR][:] = ind_ptr


def make_matrix_attrs_count(
    sample_id: str, gem_groups: list[int], chemistry: str
) -> dict[
    str,
    str | np.ndarray[tuple[int], np.dtype[np.int_] | np.dtype[np.bytes_]],
]:
    """Build the HDF5 attribute dict for a count matrix (library ID, gem groups, chemistry)."""
    unique_gem_groups = sorted(set(gem_groups))
    matrix_attrs: dict[
        str, str | np.ndarray[tuple[int], np.dtype[np.int_] | np.dtype[np.bytes_]]
    ] = {
        h5_constants.H5_LIBRARY_ID_MAPPING_KEY: np.array(
            [sample_id] * len(unique_gem_groups),
            dtype="S",  # Zero-terminated string (not recommended according to NumPy docs)
        ),
        h5_constants.H5_ORIG_GEM_GROUP_MAPPING_KEY: np.array(
            unique_gem_groups,
            dtype=int,
        ),
    }
    matrix_attrs[h5_constants.H5_CHEMISTRY_DESC_KEY] = chemistry
    return matrix_attrs


def load_matrix_h5_metadata(filename):  # noqa: ANN001, ANN201
    """Get matrix metadata attributes from an HDF5 file."""
    # TODO: Consider moving these to the MATRIX key instead of the root group
    filename = ensure_binary(filename)
    h5_version = CountMatrix.get_format_version_from_h5(filename)
    if h5_version == 1:
        return _load_matrix_legacy_v1_h5_metadata(filename.decode())
    else:
        attrs = {}
        with h5.File(filename, "r") as f:
            for key in h5_constants.H5_METADATA_ATTRS:
                val = f.attrs.get(key)
                if val is not None:
                    if np.isscalar(val) and hasattr(val, "item"):
                        # Coerce numpy scalars to python types.
                        # In particular, force np.unicode_ to unicode (python2)
                        #    or str (python 3)
                        # pylint: disable=no-member
                        attrs[key] = val.item()
                    else:
                        attrs[key] = val
            return attrs


# (needed for compatibility with v1 matrices)
def _load_matrix_legacy_v1_h5_metadata(filename: str):  # noqa: ANN202
    attrs = {}
    with tables.open_file(filename, "r") as f:
        # `_v_attrs` is PyTables' own public naming convention (leading
        # underscore denotes "system", not private).
        all_attrs = f.get_node("/")._v_attrs  # noqa: SLF001, pylint: disable=protected-access
        for key in h5_constants.H5_METADATA_ATTRS:
            if hasattr(all_attrs, key):
                val = getattr(all_attrs, key)
                if np.isscalar(val) and hasattr(val, "item"):
                    # Coerce numpy scalars to python types.
                    # In particular, force np.unicode_ to unicode (python2)
                    #    or str (python 3)
                    attrs[key] = val.item()
                else:
                    attrs[key] = val
    return attrs


def load_matrix_h5_custom_attrs(filename):  # noqa: ANN001, ANN201
    """Get matrix metadata attributes from an HDF5 file."""
    filename = ensure_binary(filename)
    h5_version = CountMatrix.get_format_version_from_h5(filename)
    if h5_version == 1:
        # no support for custom attrs in older versions
        return {}

    with h5.File(filename, "r") as f:
        return {key: val for key, val in f.attrs.items() if key not in MATRIX_H5_BUILTIN_ATTRS}


def make_library_map_aggr(gem_group_index) -> dict[str, np.ndarray]:  # noqa: ANN001
    """Build the library-ID/original-gem-group mapping attrs for an aggregated matrix."""
    # store gem group mapping for use by Cell Loupe
    library_ids = []
    original_gem_groups = []
    # Sort numerically by new gem group
    for _, (lid, og) in sorted(gem_group_index.items(), key=lambda pair: int(pair[0])):
        library_ids.append(lid)
        original_gem_groups.append(og)
    library_map = {
        h5_constants.H5_LIBRARY_ID_MAPPING_KEY: np.array(library_ids, dtype="S"),
        h5_constants.H5_ORIG_GEM_GROUP_MAPPING_KEY: np.array(original_gem_groups, dtype=int),
    }
    return library_map


def get_gem_group_index(matrix_h5: str):  # noqa: ANN201
    """Return the gem-group-number to (library_id, original_gem_group) mapping, or None."""
    with tables.open_file(matrix_h5, mode="r") as f:
        try:
            library_ids = f.get_node_attr("/", h5_constants.H5_LIBRARY_ID_MAPPING_KEY)
            original_gem_groups = f.get_node_attr("/", h5_constants.H5_ORIG_GEM_GROUP_MAPPING_KEY)
        except AttributeError:
            return None
    return {
        ng: (lid, og)
        for ng, (lid, og) in enumerate(zip(library_ids, original_gem_groups, strict=False), start=1)
    }


def inplace_csc_column_normalize_l2(X):  # noqa: ANN001, ANN201
    """Perform in-place column L2-normalization of input matrix X.

    >>> import numpy as np
    >>> import scipy.sparse as sp
    >>> from sklearn.preprocessing import normalize
    >>> a = np.arange(12, dtype='float').reshape((3, 4))
    >>> b = sp.csc_matrix(a)
    >>> inplace_csc_column_normalize_l2(b)
    >>> np.all(normalize(a, axis=0) == b)
    True
    """
    assert X.getnnz() == 0 or isinstance(X.data[0], np.float32 | float)
    assert isinstance(X, sp_sparse.csc_matrix)
    for i in range(X.shape[1]):
        s = 0.0
        for j in range(X.indptr[i], X.indptr[i + 1]):
            s += X.data[j] * X.data[j]
        if s == 0.0:
            continue
        s = np.sqrt(s)
        for j in range(X.indptr[i], X.indptr[i + 1]):
            X.data[j] /= s
