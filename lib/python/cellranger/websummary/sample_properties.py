# Copyright (c) 2019 10X Genomics, Inc. All rights reserved.
"""These define information about the sample required to generate a web summary."""

# pylint: disable=too-few-public-methods,missing-class-docstring,missing-function-docstring

from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Self

import martian

from cellranger.chemistry import (
    ChemistryDef,
    ChemistryDefs,
    get_primary_chemistry_def,
)
from cellranger.rna.library import GENE_EXPRESSION_LIBRARY_TYPE
from cellranger.sample_def import SampleDef, platform_for_fastq_mode
from cellranger.spatial.segmentation_constants import (
    FILTERED_CELLS,
    FRACTION_COUNTS_PER_CELL,
    FRACTION_READS_IN_CELLS,
    MEAN_READS_PER_CELL,
    MEDIAN_CELL_AREA,
    MEDIAN_COUNTS_PER_CELL,
    MEDIAN_GENES_PER_CELL,
)
from cellranger.version import get_version

CYTASSIST_RUN_NAME_KEY = "cytassistRunName"
CYTASSIST_SERIAL_KEY = "cytassistInstrumentSerial"
CYTASSIST_SOFTWARE_VERSION = "cytassistInstrumentSoftwareVersion"
CYTASSIST_NOT_FOUND_SENTINEL = "Not Found"


class SampleProperties:
    """Sample properties."""

    sample_id: str
    sample_desc: str
    version_from_git: bool

    def __init__(self, sample_id, sample_desc, version_from_git=False):  # noqa: ANN001, ANN204
        self.sample_id = sample_id
        self.sample_desc = sample_desc
        if not version_from_git:
            self.version = martian.get_pipelines_version()
        else:
            self.version = get_version()


@dataclass
class CytassistRunProperties:
    cytassist_run_name: str
    cytassist_instrument_serial: str
    cytassist_instrument_software_version: str

    @classmethod
    def from_json(cls, json_path: str | bytes) -> Self:
        with open(json_path) as f:
            metadata = json.load(f)

        return cls(
            cytassist_run_name=(
                metadata.get(CYTASSIST_RUN_NAME_KEY) or CYTASSIST_NOT_FOUND_SENTINEL
            ),
            cytassist_instrument_serial=(
                metadata.get(CYTASSIST_SERIAL_KEY) or CYTASSIST_NOT_FOUND_SENTINEL
            ),
            cytassist_instrument_software_version=(
                metadata.get(CYTASSIST_SOFTWARE_VERSION) or CYTASSIST_NOT_FOUND_SENTINEL
            ),
        )


@dataclass
class SegmentationProperties:
    filtered_cells: int
    mean_reads_per_cell: int
    median_counts_per_cell: int
    median_genes_per_cell: int
    median_cell_area: int
    fraction_counts_per_cell: float
    fraction_reads_in_cells: float

    @classmethod
    def from_json(cls, json_path: str | bytes) -> Self:
        with open(json_path) as f:
            metadata = json.load(f)

        return cls(
            filtered_cells=(metadata.get(FILTERED_CELLS, 0)),
            mean_reads_per_cell=(metadata.get(MEAN_READS_PER_CELL, 0)),
            median_counts_per_cell=(metadata.get(MEDIAN_COUNTS_PER_CELL, 0)),
            median_genes_per_cell=(metadata.get(MEDIAN_GENES_PER_CELL, 0)),
            median_cell_area=(metadata.get(MEDIAN_CELL_AREA, 0)),
            fraction_counts_per_cell=(metadata.get(FRACTION_COUNTS_PER_CELL, 0)),
            fraction_reads_in_cells=(metadata.get(FRACTION_READS_IN_CELLS, 0)),
        )


# pylint: disable=too-many-instance-attributes
class CountSampleProperties(SampleProperties):
    """Sample properties for Count, Aggr, Reanalyze, Spatial web summaries."""

    genomes: list[str]
    is_spatial: bool
    target_set: str | None
    target_panel_summary: str | None
    feature_ref_path: str | None
    include_introns: bool
    reorientation_mode: str | None
    filter_probes: bool | None
    aligner: str | None
    redundant_loupe_alignment: bool
    loupe_alignment_file: str | None
    v1_pattern_fix: dict | None
    default_layout: bool | None
    override_id: bool | None
    slide_id_mismatch: bool | None
    is_visium_hd: bool | None
    cmdline: str | None
    itk_error_string: str | None
    grabcut_failed: bool
    cloud_cell_annotation_viable_but_not_requested: bool
    skip_cell_annotation: bool

    # pylint: disable=too-many-locals
    def __init__(  # noqa: ANN204, PLR0913
        self,
        sample_id,  # noqa: ANN001
        sample_desc,  # noqa: ANN001
        genomes,  # noqa: ANN001
        *,
        version_from_git=False,  # noqa: ANN001
        is_spatial=False,  # noqa: ANN001
        target_set=None,  # noqa: ANN001
        target_panel_summary=None,  # noqa: ANN001
        feature_ref_path=None,  # noqa: ANN001
        include_introns=False,  # noqa: ANN001
        reorientation_mode=None,  # noqa: ANN001
        filter_probes=None,  # noqa: ANN001
        aligner=None,  # noqa: ANN001
        redundant_loupe_alignment=False,  # noqa: ANN001
        loupe_alignment_file=None,  # noqa: ANN001
        v1_pattern_fix=None,  # noqa: ANN001
        default_layout=False,  # noqa: ANN001
        override_id=False,  # noqa: ANN001
        slide_id_mismatch=False,  # noqa: ANN001
        is_visium_hd=False,  # noqa: ANN001
        cmdline=None,  # noqa: ANN001
        itk_error_string=None,  # noqa: ANN001
        grabcut_failed=False,  # noqa: ANN001
        cloud_cell_annotation_viable_but_not_requested=False,  # noqa: ANN001
        skip_cell_annotation=False,  # noqa: ANN001
    ):
        super().__init__(sample_id, sample_desc, version_from_git=version_from_git)
        self.genomes = genomes
        self.is_spatial = is_spatial
        self.target_set = target_set
        self.target_panel_summary = target_panel_summary
        self.feature_ref_path = feature_ref_path
        self.include_introns = include_introns
        self.reorientation_mode = reorientation_mode
        self.filter_probes = filter_probes
        self.aligner = aligner
        self.redundant_loupe_alignment = redundant_loupe_alignment
        self.loupe_alignment_file = loupe_alignment_file
        self.v1_pattern_fix = v1_pattern_fix
        self.default_layout = default_layout
        self.override_id = override_id
        self.slide_id_mismatch = slide_id_mismatch
        self.is_visium_hd = is_visium_hd
        self.cmdline = cmdline
        self.itk_error_string = itk_error_string
        self.grabcut_failed = grabcut_failed
        self.cloud_cell_annotation_viable_but_not_requested = (
            cloud_cell_annotation_viable_but_not_requested
        )
        self.skip_cell_annotation = skip_cell_annotation

    @property
    def is_targeted(self):  # noqa: ANN201
        return self.target_set is not None


class ExtendedCountSampleProperties(CountSampleProperties):
    """Properties for a count run."""

    reference_path: str
    chemistry_defs: ChemistryDefs
    cytassist_run_properties: CytassistRunProperties | None
    segmentation_properties: SegmentationProperties | None

    # pylint: disable=too-many-locals
    def __init__(  # noqa: ANN204, PLR0913
        self,
        *,
        sample_id,  # noqa: ANN001
        sample_desc,  # noqa: ANN001
        genomes,  # noqa: ANN001
        reference_path,  # noqa: ANN001
        chemistry_defs,  # noqa: ANN001
        sample_def=None,  # noqa: ANN001
        target_set=None,  # noqa: ANN001
        target_panel_summary=None,  # noqa: ANN001
        feature_ref_path=None,  # noqa: ANN001
        version_from_git=False,  # noqa: ANN001
        is_spatial=False,  # noqa: ANN001
        include_introns=False,  # noqa: ANN001
        reorientation_mode=None,  # noqa: ANN001
        filter_probes=None,  # noqa: ANN001
        disable_ab_aggregate_detection=False,  # noqa: ANN001
        aligner=None,  # noqa: ANN001
        redundant_loupe_alignment=False,  # noqa: ANN001
        loupe_alignment_file=None,  # noqa: ANN001
        v1_pattern_fix=None,  # noqa: ANN001
        default_layout=False,  # noqa: ANN001
        override_id=False,  # noqa: ANN001
        slide_id_mismatch=False,  # noqa: ANN001
        is_visium_hd=False,  # noqa: ANN001
        cmdline=None,  # noqa: ANN001
        cytassist_run_metrics=None,  # noqa: ANN001
        itk_error_string=None,  # noqa: ANN001
        grabcut_failed=False,  # noqa: ANN001
        segmentation_metrics=None,  # noqa: ANN001
        cloud_cell_annotation_viable_but_not_requested=False,  # noqa: ANN001
        skip_cell_annotation=False,  # noqa: ANN001
    ):
        super().__init__(
            sample_id,
            sample_desc,
            genomes,
            version_from_git=version_from_git,
            is_spatial=is_spatial,
            target_set=target_set,
            target_panel_summary=target_panel_summary,
            feature_ref_path=feature_ref_path,
            include_introns=include_introns,
            reorientation_mode=reorientation_mode,
            filter_probes=filter_probes,
            aligner=aligner,
            redundant_loupe_alignment=redundant_loupe_alignment,
            loupe_alignment_file=loupe_alignment_file,
            v1_pattern_fix=v1_pattern_fix,
            default_layout=default_layout,
            override_id=override_id,
            slide_id_mismatch=slide_id_mismatch,
            is_visium_hd=is_visium_hd,
            cmdline=cmdline,
            itk_error_string=itk_error_string,
            grabcut_failed=grabcut_failed,
            cloud_cell_annotation_viable_but_not_requested=cloud_cell_annotation_viable_but_not_requested,
            skip_cell_annotation=skip_cell_annotation,
        )
        self.reference_path = reference_path
        self.chemistry_defs = chemistry_defs
        self.sample_def = sample_def
        self.disable_ab_aggregate_detection = disable_ab_aggregate_detection
        self.cloud_cell_annotation_viable_but_not_requested = (
            cloud_cell_annotation_viable_but_not_requested
        )
        self.skip_cell_annotation = skip_cell_annotation
        if cytassist_run_metrics:
            self.cytassist_run_properties = CytassistRunProperties.from_json(cytassist_run_metrics)
        else:
            self.cytassist_run_properties = None
        if segmentation_metrics:
            self.segmentation_properties = SegmentationProperties.from_json(segmentation_metrics)
        else:
            self.segmentation_properties = None

    def chemistry_description(self) -> str:
        """Return the chemistry description of the primary chemistry."""
        return get_primary_chemistry_def(self.chemistry_defs)["description"]

    def sequencing_platform(self, library_type: str = GENE_EXPRESSION_LIBRARY_TYPE) -> str | None:
        """Return the declared sequencing platform for the given library type, if known."""
        for sd in self.sample_def or []:
            parsed = SampleDef.from_dict(sd)
            if parsed.library_type == library_type:
                return platform_for_fastq_mode(parsed.fastq_mode)
        return None


class AggrCountSampleProperties(CountSampleProperties):
    """Properties from an Aggr Run."""

    def __init__(  # noqa: ANN204, PLR0913
        self,
        *,
        sample_id,  # noqa: ANN001
        sample_desc,  # noqa: ANN001
        genomes,  # noqa: ANN001
        agg_batches,  # noqa: ANN001
        is_spatial,  # noqa: ANN001
        target_set=None,  # noqa: ANN001
        target_panel_summary=None,  # noqa: ANN001
        feature_ref_path=None,  # noqa: ANN001
        version_from_git=False,  # noqa: ANN001
        cloud_cell_annotation_viable_but_not_requested=False,  # noqa: ANN001
    ):
        super().__init__(
            sample_id,
            sample_desc,
            genomes,
            version_from_git=version_from_git,
            is_spatial=is_spatial,
            target_set=target_set,
            target_panel_summary=target_panel_summary,
            feature_ref_path=feature_ref_path,
            cloud_cell_annotation_viable_but_not_requested=cloud_cell_annotation_viable_but_not_requested,
        )
        self.agg_batches = agg_batches


class VdjSampleProperties(SampleProperties):
    chemistry_def: ChemistryDef
    chain_type: str

    def __init__(  # noqa: ANN204
        self,
        sample_id,  # noqa: ANN001
        sample_desc,  # noqa: ANN001
        chemistry_def,  # noqa: ANN001
        chain_type,  # noqa: ANN001
        version_from_git=False,  # noqa: ANN001
    ):
        super().__init__(sample_id, sample_desc, version_from_git=version_from_git)
        self.chemistry_def = chemistry_def
        self.chain_type = chain_type

    def chemistry_description(self) -> str:
        """Return the chemistry description."""
        return self.chemistry_def["description"]

    @property
    def is_spatial(self):  # noqa: ANN201
        return False


class SampleDataPaths:  # pylint: disable=too-many-instance-attributes
    def __init__(  # noqa: ANN204, PLR0913
        self,
        summary_path=None,  # noqa: ANN001
        *,
        barcode_summary_path=None,  # noqa: ANN001
        analysis_path=None,  # noqa: ANN001
        filtered_barcodes_path=None,  # noqa: ANN001
        feature_metrics_path=None,  # noqa: ANN001
        antibody_histograms_path=None,  # noqa: ANN001
        antibody_treemap_path=None,  # noqa: ANN001
        raw_normalized_heatmap_path=None,  # noqa: ANN001
        isotype_scatter_path=None,  # noqa: ANN001
        gex_fbc_correlation_heatmap_path=None,  # noqa: ANN001
        antigen_histograms_path=None,  # noqa: ANN001
        antigen_treemap_path=None,  # noqa: ANN001
        vdj_clonotype_summary_path=None,  # noqa: ANN001
        vdj_cell_barcodes_path=None,  # noqa: ANN001
        vdj_all_contig_annotations_csv_path=None,  # noqa: ANN001
        filtered_matrix_h5_path=None,  # noqa: ANN001
    ):
        assert filtered_barcodes_path is None or vdj_cell_barcodes_path is None
        self.summary_path = summary_path
        self.barcode_summary_path = barcode_summary_path
        self.analysis_path = analysis_path
        self.filtered_barcodes_path = filtered_barcodes_path
        self.filtered_matrix_h5_path = filtered_matrix_h5_path
        self.feature_metrics_path = feature_metrics_path
        self.antibody_histograms_path = antibody_histograms_path
        self.antibody_treemap_path = antibody_treemap_path
        self.raw_normalized_heatmap_path = raw_normalized_heatmap_path
        self.isotype_scatter_path = isotype_scatter_path
        self.gex_fbc_correlation_heatmap_path = gex_fbc_correlation_heatmap_path
        self.antigen_histograms_path = antigen_histograms_path
        self.antigen_treemap_path = antigen_treemap_path
        self.vdj_clonotype_summary_path = vdj_clonotype_summary_path
        self.vdj_cell_barcodes_path = vdj_cell_barcodes_path
        self.vdj_all_contig_annotations_csv_path = vdj_all_contig_annotations_csv_path


class CellTypeDataPaths:
    def __init__(  # noqa: ANN204
        self,
        summary_path=None,  # noqa: ANN001
        cell_type_bar_chart=None,  # noqa: ANN001
        cell_type_umap_plot=None,  # noqa: ANN001
    ):
        self.summary_path = summary_path
        self.cell_type_bar_chart = cell_type_bar_chart
        self.cell_type_umap_plot = cell_type_umap_plot
