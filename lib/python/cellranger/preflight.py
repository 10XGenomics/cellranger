# Copyright (c) 2022 10X Genomics, Inc. All rights reserved.
#
"""Preflight checks validating pipeline inputs before a run starts."""

from __future__ import annotations

import os
import socket
import sys
from typing import TYPE_CHECKING, NamedTuple

import martian

import cellranger.constants as cr_constants
import cellranger.env as cr_env
import cellranger.reference as cr_reference
import cellranger.rna.feature_ref as rna_feature_ref
import cellranger.rna.library as rna_library
import cellranger.targeted.simple_utils as tgt_simple_utils
import cellranger.universal_io as universal_io
import tenkit.log_subprocess as tk_subproc
import tenkit.preflight as tk_preflight
from cellranger import csv_utils
from cellranger.fast_utils import validate_reference
from cellranger.feature_ref import FeatureDefException
from cellranger.molecule_counter import LIBRARIES_METRIC, MoleculeCounter
from cellranger.reference_paths import get_ref_name_from_genomes, get_reference_genomes
from cellranger.sample_def import FastqMode, SampleDef
from cellranger.targeted.targeted_constants import TARGETING_METHOD_FILE_NAMES, TargetingMethod
from cellranger.targeted.targeted_spatial import SPATIAL_TARGET_DISALLOWED_PANEL_TYPES

ALLOWED_LIBRARY_TYPES = [
    rna_library.GENE_EXPRESSION_LIBRARY_TYPE,
    rna_library.CRISPR_LIBRARY_TYPE,
    rna_library.ANTIBODY_LIBRARY_TYPE,
    rna_library.ANTIGEN_LIBRARY_TYPE,
    rna_library.MULTIPLEXING_LIBRARY_TYPE,
    rna_library.CUSTOM_LIBRARY_TYPE,
]

PUBLIC_LIBRARY_TYPES = [
    rna_library.GENE_EXPRESSION_LIBRARY_TYPE,
    rna_library.CRISPR_LIBRARY_TYPE,
    rna_library.ANTIBODY_LIBRARY_TYPE,
    rna_library.CUSTOM_LIBRARY_TYPE,
]

SPATIAL_ALLOWED_LIBRARY_TYPES = [
    rna_library.GENE_EXPRESSION_LIBRARY_TYPE,
    rna_library.ANTIBODY_LIBRARY_TYPE,
]

if TYPE_CHECKING:
    from cellranger.mro_types import structs as mro_structs


class PreflightException(Exception):  # noqa: N818
    """Error raised when a preflight check fails."""

    def __init__(self, msg):  # noqa: ANN001, ANN204
        super().__init__(msg)
        self.msg = msg

    def __str__(self):  # noqa: ANN204
        return self.msg


def check(result):  # noqa: ANN001, ANN201
    """Translate (ok,msg) style from tenkit into an exception.

    Raises:
        PreflightException: The message as an exception.
    """
    ok, msg = result
    if not ok:
        raise PreflightException(msg)


def is_int(s):  # noqa: ANN001, ANN201
    """Return True if `s` can be parsed as an integer."""
    try:
        int(s)
    except ValueError:
        return False
    return True


def check_gex_or_ab_present(sample_def: list[SampleDef]):  # noqa: ANN201
    """Raise PreflightException unless at least one Gene Expression or Antibody Capture library is present."""
    # Skip this check if library type is all VDJ.
    if all(x.library_type == "VDJ" for x in sample_def):
        return
    # At least one "Gene Expression" or "Antibody Capture" library is required.
    # Treat an empty library_type as GENE_EXPRESSION. This is done to maintain backward compatibility
    # with historical, v2 samples that didn't have a library_type
    if not any(
        x.library_type
        in (rna_library.GENE_EXPRESSION_LIBRARY_TYPE, rna_library.ANTIBODY_LIBRARY_TYPE)
        or x.library_type is None
        for x in sample_def
    ):
        raise PreflightException(
            f"You must specify >= 1 input library with either library_type == '%s' or library_type == '%s' to run '{cr_env.product()} count'"
            % (rna_library.GENE_EXPRESSION_LIBRARY_TYPE, rna_library.ANTIBODY_LIBRARY_TYPE)
        )


def check_os():  # noqa: ANN201
    """Warn if running on a deprecated operating system."""
    tk_preflight.warn_deprecated_os()


def check_sample_def(  # noqa: ANN201
    sample_defs: list[SampleDef],
    feature_ref=None,  # noqa: ANN001
    pipeline=None,  # noqa: ANN001
    is_spatial=False,  # noqa: ANN001
):
    """Validate a list of sample definitions for consistency and required libraries."""
    hostname = socket.gethostname()

    # tenkit defines SampleDef as a TypedDict, so we need to convert to dict here
    # cannot have tenkit depend on cellranger.sample_def due to circular dependency
    sdefs = [sdef.to_dict() for sdef in sample_defs]
    check(tk_preflight.check_gem_groups(sdefs))

    if pipeline != cr_constants.PIPELINE_VDJ:
        check_gex_or_ab_present(sample_defs)
    # Check uniqueness of sample_def entries
    sd_entries = sorted(
        (sd.read_path, sd.sample_names, sd.sample_indices, sd.lanes) for sd in sample_defs
    )

    for i in range(len(sd_entries) - 1):
        if sd_entries[i] == sd_entries[i + 1]:
            msg = "Duplicated entry in the input FASTQ data. Please use a unique combination of fastq path and sample name."
            msg += f"\nPath: {sd_entries[i][0]}"
            msg += "\nNote in demux mode, a unique combination fastq path, sample indices, and lanes is required."
            raise PreflightException(msg)

    print("Checking FASTQ folder...", flush=True)
    for sdef in sample_defs:
        read_path = sdef.read_path
        if read_path.strip() == "":
            raise PreflightException(  # noqa: TRY003
                "Empty fastq path specifed. Please specify an absolute path."
            )
        if universal_io.is_remote_path(read_path):
            # `startswith("/")` and `os.access` are local-filesystem-only
            # questions with no meaning for a remote URI; existence and
            # non-emptiness are the same question for a remote prefix, so
            # `universal_io.is_dir` collapses them into one check, the same way it
            # also rejects a path naming a single remote FASTQ object rather
            # than a directory/prefix of them.
            if not universal_io.is_dir(read_path):
                raise PreflightException(  # noqa: TRY003
                    f"On machine: {hostname}, specified FASTQ folder does not exist or is empty: {read_path}"
                )
        else:
            if not read_path.startswith("/"):
                raise PreflightException(  # noqa: TRY003
                    f"Specified FASTQ folder must be an absolute path: {read_path}"
                )
            if not os.path.exists(read_path):
                raise PreflightException(  # noqa: TRY003
                    f"On machine: {hostname}, specified FASTQ folder does not exist: {read_path}"
                )
            if os.path.isfile(read_path):
                raise PreflightException(  # noqa: TRY003
                    f"Specified FASTQ path {read_path} is a file. The path is expected to be a directory."
                )
            if not os.access(read_path, os.X_OK):
                raise PreflightException(  # noqa: TRY003
                    f"On machine: {hostname}, {cr_env.product()} does not have permission to open FASTQ folder: {read_path}"
                )
            if not os.listdir(read_path):
                raise PreflightException("Specified FASTQ folder is empty: " + read_path)

        lanes = sdef.lanes
        if lanes is not None:
            for lane in lanes:
                if not is_int(lane):
                    raise PreflightException(  # noqa: TRY003
                        "Lanes must be a comma-separated list of numbers."
                    )

        # CLI --fastqs / legacy --libraries format build SampleDefs via FastqArgs::get_sample_defs
        # which sets sample_indices=["any"]. Universal-format SampleDefs from Library::to_sample_def
        # set sample_indices=None for both Bcl2Fastq (Illumina) and long read (ONT/PacBio/Sbx).
        if sdef.sample_indices is not None:
            check(tk_preflight.check_sample_indices(sdef.to_dict()))

        if pipeline == cr_constants.PIPELINE_COUNT:
            if is_spatial:
                options = ", ".join(f"'{x}'" for x in SPATIAL_ALLOWED_LIBRARY_TYPES)
            else:
                options = ", ".join(f"'{x}'" for x in PUBLIC_LIBRARY_TYPES)
            library_type = sdef.library_type

            # Check for empty library_type
            if library_type == "":
                msg = (
                    "library_type field may not be an empty string."
                    "\nThe 'library_type' field in the libraries csv"
                    f" must be one of {options}"
                )
                raise PreflightException(msg)

            # Check for a valid library_type
            if (library_type is not None and library_type not in ALLOWED_LIBRARY_TYPES) or (
                is_spatial and library_type not in SPATIAL_ALLOWED_LIBRARY_TYPES
            ):
                print(library_type)
                msg = (
                    f"Unknown library_type: '{library_type}'."
                    "\nThe 'library_type' field in the libraries csv"
                    f" must be one of {options}"
                )
                raise PreflightException(msg)
            # Check that the library_type exists in the feature_ref
            if (
                feature_ref is not None
                and library_type is not None
                and library_type != rna_library.GENE_EXPRESSION_LIBRARY_TYPE
            ) and not any(x.feature_type == library_type for x in feature_ref.feature_defs):
                raise PreflightException(  # noqa: TRY003
                    "TXRNGR10017: You declared a library with "
                    f"library_type = '{library_type}', but there are no features declared "
                    "with that feature_type in the feature reference.\n"
                    "Check that the 'library_type' field in the libraries csv matches at least "
                    "1 entry in the 'feature_type' field in the feature reference CSV"
                )

        elif pipeline == cr_constants.PIPELINE_VDJ:
            # library type can be missing, or VDJ
            library_type = sdef.library_type
            assert library_type in (None, rna_library.VDJ_LIBRARY_TYPE), (
                f"You declared a library with library_type = '{library_type}'. "
                "For the VDJ pipeline, the library_type field in sample_def must be missing "
                f"or '{rna_library.VDJ_LIBRARY_TYPE}'"
            )


STAR_REQUIRED_FILES = [
    "chrLength.txt",
    "chrNameLength.txt",
    "chrName.txt",
    "chrStart.txt",
    "Genome",
    "genomeParameters.txt",
    "SA",
    "SAindex",
]


def check_refdata(reference_path: str):  # noqa: ANN201
    """Validate that a reference transcriptome directory is complete and indexed."""
    assert reference_path is not None
    hostname = socket.gethostname()
    print(f"Checking reference_path ({reference_path}) on {hostname}...", flush=True)

    required_files = [cr_constants.REFERENCE_METADATA_FILE, cr_constants.REFERENCE_FASTA_PATH]
    for filename in required_files:
        p = os.path.join(reference_path, filename)
        if not os.path.isfile(p):
            raise PreflightException(  # noqa: TRY003
                f"Your reference does not contain the expected files, or they are not readable. Please check your reference folder on {hostname}."
            )

    # check for genes/genes.gtf or genes/getes.gtf.gz
    p_gtf = os.path.join(reference_path, cr_constants.REFERENCE_GENES_GTF_PATH)
    p_gtf_gz = os.path.join(reference_path, cr_constants.REFERENCE_GENES_GTF_PATH + ".gz")

    if not os.path.isfile(p_gtf) and not os.path.isfile(p_gtf_gz):
        raise PreflightException(  # noqa: TRY003
            f"Your reference is missing gene annotations that should be present at {reference_path}/{cr_constants.REFERENCE_GENES_GTF_PATH}[.gz], or they are not readable. Please check your reference folder on {hostname}."
        )

    for filename in STAR_REQUIRED_FILES:
        p = os.path.join(reference_path, cr_constants.REFERENCE_STAR_PATH, filename)
        if not os.path.exists(p):
            raise PreflightException(  # noqa: TRY003
                "Your reference doesn't appear to be indexed. Please rebuild the reference."
            )

    validate_reference(reference_path)


def expand_libraries_csv(csv_path):  # noqa: ANN001, ANN201
    """Parse a libraries CSV into a list of sample definition rows."""
    required_cols = {"fastqs", "sample", rna_library.LIBRARY_TYPE}
    try:
        reader = csv_utils.load_csv_filter_comments(csv_path, "libraries", required_cols)
    except csv_utils.CSVParseException as exc:
        raise PreflightException(str(exc)) from exc

    sample_defs = []

    for row in reader:
        print(row.keys())

        for key in row:
            if key is None or row[key] is None:
                msg = f"Invalid libraries CSV file: incorrrect number of columns on line number (after excluding comment lines) {reader.line_num}"
                raise PreflightException(msg)
            row[key] = row[key].strip()

        if row["sample"].strip() == "":
            raise PreflightException(  # noqa: TRY003
                "Empty sample field in libraries csv. Please specify an non-empty sample value for each library."
            )

        sdef = SampleDef(
            fastq_mode=FastqMode.ILMN_BCL2FASTQ,
            read_path=row["fastqs"],
            library_type=row[rna_library.LIBRARY_TYPE],
            sample_names=[row["sample"]],
            sample_indices=["any"],
        )

        sample_defs.append(sdef)

    return sample_defs


def check_file_properties(path: str, *, file_desc: str = "input"):  # noqa: ANN201
    """Check that the input file exists and is readable, local or remote."""
    if universal_io.is_remote_path(path):
        # Read a byte, not just the metadata: an object store can allow
        # HEAD but deny GET.
        try:
            with universal_io.open(path, "rb") as f:
                f.read(1)
        except OSError as err:
            raise PreflightException(  # noqa: TRY003
                f"{file_desc} file is not readable, please check file permissions: {path}"
            ) from err
    elif not os.access(path, os.R_OK):
        raise PreflightException(  # noqa: TRY003
            f"{file_desc} file is not readable, please check file permissions: {path}"
        )

    if universal_io.size(path) == 0:
        raise PreflightException(f"{file_desc} file {path} is empty.")  # noqa: TRY003


def try_load_feature_ref(transcriptome_ref_path, feature_ref_path):  # noqa: ANN001, ANN201
    """Try creating the feature reference object.

    Raises:
        PreflightException: wrapped FeatureDefException.
    """
    try:
        feature_ref = rna_feature_ref.from_transcriptome_and_csv(
            transcriptome_ref_path, feature_ref_path
        )

        rna_feature_ref.FeatureExtractor(feature_ref)
        return feature_ref  # noqa: TRY300

    except FeatureDefException as ex:
        raise PreflightException(str(ex)) from ex


def check_environment():  # noqa: ANN201
    check(tk_preflight.check_open_fh())


class _VersionCmd(NamedTuple):
    name: str
    cmd: list[str]


_PACKAGE_VERSION_CMDS = [
    _VersionCmd(name="mro", cmd=["mro", "--version"]),
    _VersionCmd(name="mrp", cmd=["mrp", "--version"]),
    _VersionCmd(name="python", cmd=["python", "--version"]),
    _VersionCmd(name="numpy", cmd=["python", "-c", "import numpy; print(numpy.__version__)"]),
    _VersionCmd(name="scipy", cmd=["python", "-c", "import scipy; print(scipy.__version__)"]),
    _VersionCmd(name="pysam", cmd=["python", "-c", "import pysam; print(pysam.__version__)"]),
    _VersionCmd(name="h5py", cmd=["python", "-c", "import h5py; print(h5py.__version__)"]),
    _VersionCmd(name="pandas", cmd=["python", "-c", "import pandas; print(pandas.__version__)"]),
    _VersionCmd(name="STAR", cmd=["STAR", "--version"]),
    _VersionCmd(name="samtools", cmd=["samtools", "--version"]),
]


def record_package_versions(dest=sys.stdout):  # noqa: ANN001, ANN201
    """Print the versions of various dependencies to the given destination.

    Args:
        file (file-like object): The destination to which to print the versions.
    """
    for package in _PACKAGE_VERSION_CMDS:
        name = package.name
        cmd = package.cmd

        version = tk_subproc.check_output(cmd).strip().split(b"\n", maxsplit=1)[0].decode()
        print(name, version, sep=": ", file=dest, flush=True)


def check_read_length(x):  # noqa: ANN001, ANN201
    if x < 1:
        raise PreflightException(  # noqa: TRY003
            "Specified read length must be greater than or equal to 1."
        )


#############################################################################################
def check_feature_preflights(  # noqa: ANN201
    sample_def: list[SampleDef], feature_ref_path: str | None
):
    """If any non "Gene Expression" libraries are present then the feature-ref is required."""

    def is_not_gene_expression(sample: SampleDef):  # noqa: ANN202
        library_type = sample.library_type
        if library_type is None:
            return False
        return library_type != rna_library.GENE_EXPRESSION_LIBRARY_TYPE

    if any(is_not_gene_expression(x) for x in sample_def) and feature_ref_path is None:
        raise PreflightException(  # noqa: TRY003
            "You must specify --feature-ref when using feature barcoding libraries."
        )

    def is_crispr_guide_capture(sample: SampleDef):  # noqa: ANN202
        library_type = sample.library_type
        if library_type is None:
            return False
        return library_type == rna_library.CRISPR_LIBRARY_TYPE

    def is_antigen_capture(sample: SampleDef):  # noqa: ANN202
        library_type = sample.library_type
        if library_type is None:
            return False
        return library_type == rna_library.ANTIGEN_LIBRARY_TYPE

    if any(is_antigen_capture(x) for x in sample_def):
        raise PreflightException(  # noqa: TRY003
            "Analysis of Antigen Capture libraries is unsupported in this product."
        )

    if feature_ref_path:
        try:
            feature_defs, _ = rna_feature_ref.parse_feature_def_file(
                feature_ref_path, index_offset=0
            )
        except FeatureDefException as exc:
            raise PreflightException(str(exc)) from exc

        # if CRISPR Guide Capture library is present, and there is a non targeting feature, make sure it's spelled correctly
        if any(is_crispr_guide_capture(x) for x in sample_def):
            rna_feature_ref.check_crispr_target_gene_name(feature_defs)


MINIMUM_TARGET_PANEL_GENES_PREFLIGHT = 10


def check_targeting_preflights(  # noqa: ANN201
    target_panel: str | None,
    reference_path: str | None,
    feature_reference_path: str | None,
    *,
    parse_files: bool,
    expected_targeting_method: str,
    is_spatial: bool,
):
    """Check preflights for the target panel.

    Args:
        target_panel (str | None): Target panel csv
        reference_path (str | None): Location of the reference
        feature_reference_path (str | None): Location of the feature reference path
        parse_files (bool): Flag to parse the GTF to verify that the gene is present
        expected_targeting_method (str): Type of targeting method used (Need more details)
        is_spatial (bool): Is this a spatial sample or not?

    Raises:
        PreflightException: Any Preflight specific Exception
    """
    if reference_path is None and target_panel is None and feature_reference_path is None:
        raise PreflightException(  # noqa: TRY003
            "Must specify a transcriptome or probe set or feature reference path."
        )

    if target_panel is None:
        return
    check_file_properties(target_panel, file_desc="The probe set CSV")

    try:
        csv_utils.load_csv_filter_comments(
            filename=target_panel,
            descriptive_name=TARGETING_METHOD_FILE_NAMES.get(
                expected_targeting_method, "target panel or probe set"
            ),
            required_cols=["gene_id"],  # always required
        )
    except csv_utils.CSVParseException as err:
        raise PreflightException(str(err)) from err

    if expected_targeting_method is not None:
        check_targeting_method(expected_targeting_method, [target_panel])

    if parse_files:
        if reference_path is None:
            gene_index = None
            gene_name_to_id = None
        else:
            gene_index = cr_reference.NewGeneIndex.load_from_reference(reference_path)
            gene_name_to_id = {gene.name: gene.id for gene in gene_index.genes}

        try:
            target_panel_metadata, target_panel_genes, _ = tgt_simple_utils.parse_target_csv(
                target_panel,
                ref_gene_index=gene_index,
                gene_name_to_id=gene_name_to_id,
                expected_targeting_method=expected_targeting_method,
            )
        except Exception as err:
            raise PreflightException(str(err)) from err

        descriptive_name = (
            TARGETING_METHOD_FILE_NAMES.get(expected_targeting_method, expected_targeting_method)
            if expected_targeting_method is not None
            else "target panel or probe set"
        )
        if len(target_panel_genes) < MINIMUM_TARGET_PANEL_GENES_PREFLIGHT:
            raise PreflightException(  # noqa: TRY003
                f"Ten or more genes must be specified in the {descriptive_name} file for compatibility with downstream analysis. Number of genes found: {len(target_panel_genes)}."
            )

        # Ensure that the reference genome of the transcriptome and probe set are identical for RTL only.
        if reference_path is not None:
            transcriptome_reference_genome = get_ref_name_from_genomes(
                get_reference_genomes(reference_path)
            )
            probe_set_reference_genome = target_panel_metadata["reference_genome"]
            if not transcriptome_reference_genome == probe_set_reference_genome:
                raise PreflightException(  # noqa: TRY003
                    f"The reference genome of the transcriptome '{transcriptome_reference_genome}' and probe set '{probe_set_reference_genome}' must be identical."
                )

        # Ensure that the reference transcriptome and probe set have at least one gene in common.
        if gene_index is not None and all(
            gene_index.gene_id_to_int(gene_id) is None for gene_id in target_panel_genes
        ):
            raise PreflightException(  # noqa: TRY003
                f"There are no gene IDs in common between the reference transcriptome and the {descriptive_name}.",
            )

        panel_type = target_panel_metadata.get("panel_type", None)
        if is_spatial and panel_type in SPATIAL_TARGET_DISALLOWED_PANEL_TYPES:
            martian.alarm(
                f'The provided targeted panel type "{panel_type}" is UNSUPPORTED in this product and results may be incorrect.'
            )

        if gene_index is not None and feature_reference_path is not None:
            gene_id_to_index = {gene.id: id(gene) for gene in gene_index.genes}
            target_set_gene_indices = [
                gene_id_to_index[gene_id]
                for gene_id in target_panel_genes
                if gene_id in gene_id_to_index  # handles features that are not in the gene index
            ]
            target_sets_dict = {"": sorted(target_set_gene_indices)}
            csv_feature_defs, _ = rna_feature_ref.parse_feature_def_file(
                feature_reference_path, index_offset=len(gene_index.genes)
            )
            try:
                rna_feature_ref.check_crispr_target_gene(
                    csv_feature_defs, gene_index.genes, target_sets_dict
                )
            except FeatureDefException as e:
                raise PreflightException(str(e)) from e


def check_molecule_info_contains_library_metrics(  # noqa: ANN201
    mol_info_fn,  # noqa: ANN001
    metrics_expected=None,  # noqa: ANN001
):
    """Raise PreflightException if a molecule info file lacks expected per-library metrics."""
    if metrics_expected is None:
        metrics_expected = []
    with MoleculeCounter.open(mol_info_fn, "r") as mc:
        num_libraries = mc.get_library_info()
        if num_libraries == 0:
            raise PreflightException(  # noqa: TRY003
                f"The molecule info file {mol_info_fn} has no associated libraries."
            )
        # just check the any single library since it'll be the same for all
        for metric in metrics_expected:
            library_metrics = next(iter(mc.get_all_metrics()[LIBRARIES_METRIC].values()))
            if metric not in library_metrics:
                raise PreflightException(  # noqa: TRY003
                    f"The molecule info file {mol_info_fn} is too old and is missing the metric {metric}. Please rerun."
                )


def check_target_features_same(target_sets):  # noqa: ANN001, ANN201
    """Takes in a list of target sets."""
    # TODO: make this check the mol_info hash instead. should be able to just reuse
    # wtv function we use in aggr
    counter = 0
    global_target_set = None
    inconsistent_genes = set()
    for target_set in target_sets:
        if counter == 0:
            global_target_set = target_set
        elif target_set != global_target_set:
            inconsistent_genes.update(target_set.difference(global_target_set))
            inconsistent_genes.update(global_target_set.difference(target_set))
            raise PreflightException(  # noqa: TRY003
                f"Target sets are not the same. Found inconsistent genes: {inconsistent_genes}"
            )
        counter += 1  # noqa: SIM113


def check_sample_info(  # noqa: ANN201
    sample_def: list[SampleDef],
    reference_path,  # noqa: ANN001
    full_check,  # noqa: ANN001
    feature_ref_path=None,  # noqa: ANN001
    is_spatial=False,  # noqa: ANN001
):
    """Validate sample definitions and, if provided, the feature reference file."""
    feature_ref = None
    if feature_ref_path is not None:
        print("Checking feature definition file...", flush=True)
        check_file_properties(feature_ref_path, file_desc="feature reference")
        if full_check and reference_path is not None:
            # This requires loading the reference index and parsing the feature CSV,
            # and we don't want to do that e.g. during local preflight
            feature_ref = try_load_feature_ref(reference_path, feature_ref_path)

    print("Checking sample info...", flush=True)
    check_sample_def(
        sample_def, feature_ref, pipeline=cr_constants.PIPELINE_COUNT, is_spatial=is_spatial
    )


def check_targeting_method(targeting_method, target_sets):  # noqa: ANN001, ANN201
    """Determines the targeting method specified by a given panel or target file and compares the result to the specified value."""
    if targeting_method is None:  # targeting method only passed in by CS pipeline for this check
        return

    if len(target_sets) > 1:
        raise PreflightException(  # noqa: TRY003
            f"Multiple different target sets found:\n\t{target_sets}"
        )
    elif len(target_sets) == 0:
        raise PreflightException(  # noqa: TRY003
            "A target or probe set was expected, but not found"
        )

    expected_name = TargetingMethod.get_file_name(targeting_method)
    check_file_properties(target_sets[0], file_desc=f"The {expected_name} csv")

    try:
        target_set_metadata = tgt_simple_utils.load_target_csv_metadata(
            target_sets[0], expected_name
        )

        if len(target_set_metadata) == 0:
            raise PreflightException(  # noqa: TRY003
                f"The {expected_name} file {target_sets[0]} contains no metadata."
            )

        target_method_info = tgt_simple_utils.determine_targeting_method_info_from_metadata(
            target_set_metadata, targeting_method
        )

        if target_method_info is None:
            raise PreflightException(  # noqa: TRY003
                f"No file format version specified in the {expected_name} file header. Please check your {expected_name} file."
            )

        if target_method_info.method != targeting_method:
            raise PreflightException(  # noqa: TRY003
                f"The header in the {expected_name} file indicates this is a {target_method_info.file_format_tag} file. Please check your {expected_name} file."
            )

        (
            _,
            _,
            required_metadata,
            conflicting_metadata,
        ) = tgt_simple_utils.get_target_panel_or_probe_set_file_format_spec(
            targeting_method, target_method_info.file_version
        )

        tgt_simple_utils.check_target_csv_metadata(
            target_sets[0],
            TargetingMethod.get_file_name(targeting_method),
            required_metadata,
            conflicting_metadata,
        )
    except csv_utils.CSVParseException as err:
        raise PreflightException(str(err)) from err


def check_common_preflights(  # noqa: ANN201
    full_check: bool,
    reference_path: str | None,
    r1_length: int | None,
    r2_length: int | None,
    recovered_cells: mro_structs.CellCallingParam | None,
    force_cells: mro_structs.CellCallingParam | None,
):
    """Run the common set of preflight checks shared across pipelines."""
    print("Checking reference...", flush=True)
    if reference_path is not None:
        check_refdata(reference_path)

    if r1_length is not None:
        print("Checking read 1 length...", flush=True)
        check_read_length(r1_length)
    if r2_length is not None:
        print("Checking read 2 length...", flush=True)
        check_read_length(r2_length)

    # Open file handles limit - per CELLRANGER-824, only check this on the execution machine.
    # We can tell if we're on the execution machine by looking at args.full_check
    if full_check:
        print("Checking system environment...", flush=True)
        check_environment()

    print("Checking optional arguments...", flush=True)
    recovered_cells_val = recovered_cells["per_gem_well"] if recovered_cells else None
    force_cells_val = force_cells["per_gem_well"] if force_cells else None
    if recovered_cells_val is not None and force_cells_val is not None:
        raise PreflightException(  # noqa: TRY003
            "Cannot specify both --force-cells and --expect-cells in the same run."
        )
