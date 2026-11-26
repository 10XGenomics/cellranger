# Copyright (c) 2019 10X Genomics, Inc. All rights reserved.
#
"""Build the count/multi web summary HTML and JSON data from sample analysis results."""

from __future__ import annotations

import copy
from typing import TYPE_CHECKING

import cellranger.rna.library as rna_library
import cellranger.websummary.sample_properties as wsp
import cellranger.websummary.violin_plots as violin_plots
from cellranger.analysis.singlegenome import UMAP_NAME, Projection
from cellranger.rna.library import GENE_EXPRESSION_LIBRARY_TYPE
from cellranger.sample_def import display_q30_scores
from cellranger.targeted.targeted_constants import TARGETING_METHOD_HC, TARGETING_METHOD_TL
from cellranger.webshim.common import load_sample_data
from cellranger.webshim.constants.shared import (
    CELLRANGER_COMMAND_NAME,
    PIPELINE_AGGR,
    PIPELINE_REANALYZE,
)
from cellranger.websummary.analysis_tab_aux import (
    antibody_histogram_plot,
    antibody_qc_plot,
    antibody_treemap_plot,
    antigen_histogram_plot,
    barnyard_table,
    gdna_table,
    median_gene_plot,
    median_umi_plot,
    seq_saturation_plot,
    targeted_table,
)
from cellranger.websummary.analysis_tab_core import analysis_by_clustering, umi_on_projection_plot
from cellranger.websummary.cell_barcode_dataset import build_cell_barcode_dataset
from cellranger.websummary.deprecation import deprecation_alarm
from cellranger.websummary.metrics import (
    INFO_THRESHOLD,
    MetricAnnotations,
    TargetedMetricAnnotations,
)
from cellranger.websummary.react_components import WebSummaryData
from cellranger.websummary.react_summarize import write_html_file
from cellranger.websummary.sample_properties import CountSampleProperties, SampleDataPaths
from cellranger.websummary.summary_tab import (
    ANTIBODY_CELL_CALLING_METRIC_KEYS,
    CELL_CALLING_ALARM_KEYS,
    CELL_CALLING_METRIC_KEYS,
    FEATURE_BARCODINGS,
    FILTERED_BCS_TRANSCRIPTOME_UNION,
    TARGETED_CELL_CALLING_ALARM_KEYS_HC,
    TARGETED_CELL_CALLING_METRIC_KEYS_HC,
    TARGETED_CELL_CALLING_METRIC_KEYS_TL,
    add_data,
    aggregation_by_sample_table,
    batch_correction_table,
    cell_or_spot_calling_table,
    feature_barcode_aggregation_table,
    feature_barcode_application_table,
    feature_barcode_sequencing_table,
    hero_metrics,
    mapping_table,
    normalization_summary_table,
    pipeline_info_table,
    reads_preprocessing_table,
    sequencing_table,
    summary_image_table,
)

if TYPE_CHECKING:
    from cellranger.webshim.data import SampleData
    from cellranger.websummary.react_components import BarnyardPanel


def _build_summary_tab_common(  # noqa: ANN202, PLR0913, PLR0917
    metadata: TargetedMetricAnnotations | MetricAnnotations,
    sample_data: SampleData,
    species_list: list[str],
    sample_properties: CountSampleProperties,
    pipeline: str,
    ws_data,  # noqa: ANN001
    zoom_images,  # noqa: ANN001
    regist_images,  # noqa: ANN001
    sample_defs: list[dict] | None = None,
):
    """Code to create summary tab shared by spatial and single cell, updates ws_data."""
    alarm_list = ws_data.alarms
    summary_tab = ws_data.summary_tab

    add_data(summary_tab, alarm_list, hero_metrics(metadata, sample_data, species_list))
    add_data(
        summary_tab,
        alarm_list,
        pipeline_info_table(
            sample_data,
            sample_properties,
            pipeline,
            metadata,
            species_list,
            sample_defs=sample_defs,
        ),
    )
    if pipeline != PIPELINE_AGGR:
        add_data(
            summary_tab,
            alarm_list,
            mapping_table(metadata, sample_data, species_list),
        )
        platform = (
            sample_properties.sequencing_platform()
            if isinstance(sample_properties, wsp.ExtendedCountSampleProperties)
            else None
        )
        add_data(
            summary_tab,
            alarm_list,
            reads_preprocessing_table(metadata, sample_data, species_list, platform=platform),
        )
        show_q30 = display_q30_scores(
            platform, sample_data.summary.get("inferred_platform") if sample_data.summary else None
        )
        add_data(
            summary_tab,
            alarm_list,
            sequencing_table(
                metadata,
                sample_data,
                species_list,
                is_targeted=sample_data.is_targeted(),
                is_hd=sample_data.is_visium_hd,
                display_q30_scores=show_q30,
            ),
        )
    # TODO: Detecting antibody-only/GEX-Less was done by two different conditions in two different
    # stages before.  In `count` the check was if 'cells' not in web_sum_data.summary_tab
    # and in the check was `aggr` was if len(species_list) == 0:
    # currently trying the condition below which should count for both.

    # Default for Single Cell or Spatial with or without antibody.
    metric_keys = (
        ANTIBODY_CELL_CALLING_METRIC_KEYS
        if sample_data.is_antibody_only()
        else CELL_CALLING_METRIC_KEYS
    )
    alarm_keys = CELL_CALLING_ALARM_KEYS

    # Targeted hybridcap or RTL with or without antibody and not aggr.
    # The aggr pipeline doesn't generate targeted metrics.
    if sample_data.is_targeted() and not isinstance(
        sample_properties, wsp.AggrCountSampleProperties
    ):
        if sample_data.targeting_method == TARGETING_METHOD_HC:
            metric_keys = TARGETED_CELL_CALLING_METRIC_KEYS_HC + ANTIBODY_CELL_CALLING_METRIC_KEYS
            alarm_keys = TARGETED_CELL_CALLING_ALARM_KEYS_HC
        elif sample_data.targeting_method == TARGETING_METHOD_TL:
            metric_keys = TARGETED_CELL_CALLING_METRIC_KEYS_TL + ANTIBODY_CELL_CALLING_METRIC_KEYS
            alarm_keys = CELL_CALLING_ALARM_KEYS

    add_data(
        summary_tab,
        alarm_list,
        cell_or_spot_calling_table(
            metadata,
            sample_data,
            sample_properties,
            species_list,
            metric_keys,
            alarm_keys,
        ),
    )

    if sample_properties.is_spatial and not isinstance(
        sample_properties, wsp.AggrCountSampleProperties
    ):
        add_data(
            summary_tab,
            alarm_list,
            summary_image_table(
                metadata,
                sample_data,
                species_list,
                metric_keys=[],
                alarm_keys=[],
                zoom_images=zoom_images,
                regist_images=regist_images,
            ),
        )
    # Add the command line args to the summary tab
    if sample_properties.cmdline:
        summary_tab["cmdline"] = {
            "help": {
                "data": [
                    [
                        "",
                        [
                            f"<span style='font-size: 18px;'><code><pre style='white-space: pre-wrap;'>{sample_properties.cmdline!s}</pre></code></span>"
                        ],
                    ]
                ],
                "title": "Command Line Arguments",
            },
        }


def _add_gdna_to_websummary(ws_data: WebSummaryData, g_table: BarnyardPanel) -> None:
    """Add the gDNA to the websummary, storing the arrays as shared resources to be unpacked.

    Args:
        ws_data: web summary data
        g_table: a gDNA table

    Returns:
        None
    """
    data = g_table.plot["data"]
    # Convert the x,y arrays for the plots into shared resources to save disk space.
    for i in range(2):
        cdata = data[i]
        for axis in ["x", "y"]:
            cdata[axis] = ws_data.shared_resources.add_shared_resource(cdata[axis])
    ws_data.analysis_tab["gdna"] = g_table


def _build_analysis_tab_common(  # noqa: ANN202
    metadata,  # noqa: ANN001
    sample_data: SampleData,
    species_list,  # noqa: ANN001
    sample_properties,  # noqa: ANN001
    ws_data,  # noqa: ANN001
    *,
    projection: Projection,
):
    """Code to create analysis tab shared by spatial and single cell."""
    alarm_list = ws_data.alarms
    analysis_tab = ws_data.analysis_tab
    add_data(
        analysis_tab,
        alarm_list,
        seq_saturation_plot(sample_data, sample_properties),
    )
    add_data(
        analysis_tab,
        alarm_list,
        median_gene_plot(sample_data, sample_properties, species_list),
    )
    add_data(
        analysis_tab,
        alarm_list,
        median_umi_plot(sample_data, sample_properties, species_list),
    )
    ws_data.clustering_selector = analysis_by_clustering(
        sample_data, spatial=sample_properties.is_spatial, projection=projection
    )
    # gDNA
    g_table = gdna_table(metadata, sample_data, species_list)
    if g_table is not None:
        _add_gdna_to_websummary(ws_data, g_table)

    violin_plot = None
    if sample_properties.is_spatial:
        violin_plot = violin_plots.make_gene_umi_violin_plots(
            sample_data,
            library_type=GENE_EXPRESSION_LIBRARY_TYPE,
            is_spatial=sample_properties.is_spatial,
        )
    if violin_plot:
        add_data(
            analysis_tab,
            alarm_list,
            violin_plot,
        )


def _build_antibody_tab_common(  # noqa: ANN202
    sample_data: SampleData,
    sample_properties,  # noqa: ANN001
    ws_data,  # noqa: ANN001
    *,
    projection: Projection,
):
    """Code to create antibody tab shared by spatial and single cell."""
    alarm_list = ws_data.alarms
    antibody_tab = ws_data.antibody_tab
    add_data(
        antibody_tab,
        alarm_list,
        antibody_histogram_plot(sample_data),
    )
    add_data(
        antibody_tab,
        alarm_list,
        antibody_treemap_plot(sample_data),
    )
    add_data(
        antibody_tab,
        alarm_list,
        antibody_qc_plot(sample_data, "gex_fbc_correlation_heatmap"),
    )
    add_data(
        antibody_tab,
        alarm_list,
        antibody_qc_plot(sample_data, "isotype_scatter"),
    )
    # Raw and isotype normalized count ab correlation matrix plot
    add_data(
        antibody_tab,
        alarm_list,
        antibody_qc_plot(sample_data, "raw_normalized_heatmap"),
    )

    ws_data.antibody_clustering_selector = analysis_by_clustering(
        sample_data,
        spatial=sample_properties.is_spatial,
        library_type=rna_library.ANTIBODY_LIBRARY_TYPE,
        projection=projection,
    )


def _build_antigen_tab_common(sample_data, ws_data):  # noqa: ANN001, ANN202
    """Code to create antibody tab shared by spatial and single cell."""
    alarm_list = ws_data.alarms
    antigen_tab = ws_data.antigen_tab
    add_data(
        antigen_tab,
        alarm_list,
        antigen_histogram_plot(sample_data),
    )


def _build_cell_annotation_tabs(
    ws_data,  # noqa: ANN001
    cell_type_websummary_bundle_value: list[dict | None] | None,
) -> None:
    """Populate cell annotation tabs on ws_data from a list of CellTypeWebSummaryBundleValue dicts.

    Each bundle in the list corresponds to one annotation method/model and produces one tab.
    Tab data is pre-formatted in Rust as CellTypesTabData and passed through directly.
    """
    if not cell_type_websummary_bundle_value:
        return
    for bundle in cell_type_websummary_bundle_value:
        if bundle is None:
            continue
        tab_data = bundle["cell_types_tab_data"]
        if tab_data is not None:
            ws_data.add_cell_annotation_tab(tab_data)


def _build_diagnostic_values(sample_data, ws_data):  # noqa: ANN001, ANN202
    """Some metrics are useful for debugging but not yet ready to be displayed to the customer,.

    we hide these in the web summary json inside a "diagnostics" field if we encounter them.
    """
    # assert isinstance(sample_data, SampleData)
    assert isinstance(ws_data, WebSummaryData)
    diagnostic_metrics = [
        "tso_frac",
        "i1_bases_with_q30_frac",
        "i2_bases_with_q30_frac",
        "low_support_umi_reads_frac",
        "corrected_bc_frac",
        "hd_layout_offset",
    ]
    mets = {}
    for met in diagnostic_metrics:
        if met in sample_data.summary:
            mets[met] = sample_data.summary[met]
    ws_data.diagnostics = mets


def build_web_summary_data_common(  # noqa: ANN201, PLR0913
    sample_properties: CountSampleProperties,
    sample_data: SampleData,
    pipeline: str,
    metadata: TargetedMetricAnnotations | MetricAnnotations,
    command: str,
    zoom_images=None,  # noqa: ANN001
    regist_images=None,  # noqa: ANN001
    sample_defs: list[dict] | None = None,
    *,
    projection: Projection,
):
    """Produce common data shared by both spatial and cell ranger, VDJ is currently independent."""
    is_spatial = command != CELLRANGER_COMMAND_NAME
    wsd = WebSummaryData(sample_properties, command, pipeline)

    species_list = sample_properties.genomes
    _build_summary_tab_common(
        metadata,
        sample_data,
        species_list,
        sample_properties,
        pipeline,
        wsd,
        zoom_images,
        regist_images,
        sample_defs,
    )
    if sample_data.summary is not None and FILTERED_BCS_TRANSCRIPTOME_UNION in sample_data.summary:
        # if the sample is not Ab only build the GEX tab
        _build_analysis_tab_common(
            metadata,
            sample_data,
            species_list,
            sample_properties,
            wsd,
            projection=projection,
        )
    # use presence/absence of the histograms as a proxy for whether to build the antibody/antigen tabs
    if sample_data.antibody_histograms is not None:
        _build_antibody_tab_common(sample_data, sample_properties, wsd, projection=projection)
    if sample_data.antigen_histograms is not None:
        _build_antigen_tab_common(sample_data, wsd)
    _build_diagnostic_values(sample_data, wsd)

    for fb in FEATURE_BARCODINGS:
        # Not all three of theses will be present

        # feature barcoding reads pre-processing (long-read chemistries only)
        fb_platform = None
        if fb == rna_library.ANTIBODY_METRIC_PREFIX and isinstance(
            sample_properties, wsp.ExtendedCountSampleProperties
        ):
            fb_platform = sample_properties.sequencing_platform(rna_library.ANTIBODY_LIBRARY_TYPE)
        add_data(
            wsd.summary_tab,
            wsd.alarms,
            reads_preprocessing_table(
                metadata, sample_data, species_list, feature_barcode=fb, platform=fb_platform
            ),
        )
        fb_show_q30 = display_q30_scores(
            fb_platform,
            sample_data.summary.get(f"{fb}_inferred_platform") if sample_data.summary else None,
        )
        # feature barcoding sequencing info (Count)
        add_data(
            wsd.summary_tab,
            wsd.alarms,
            feature_barcode_sequencing_table(
                metadata, sample_data, species_list, fb, display_q30_scores=fb_show_q30
            ),
        )
        # feature barcoding application metric (Count)
        if sample_properties.is_spatial or pipeline != PIPELINE_AGGR:
            add_data(
                wsd.summary_tab,
                wsd.alarms,
                feature_barcode_application_table(metadata, sample_data, species_list, fb),
            )
        # aggregation metrics (AGGR)
        add_data(
            wsd.summary_tab,
            wsd.alarms,
            feature_barcode_aggregation_table(metadata, sample_data, sample_properties, fb),
        )

    # Targeting
    add_data(
        wsd.analysis_tab,
        wsd.alarms,
        targeted_table(metadata, sample_data, species_list, is_spatial=is_spatial),
    )

    if pipeline != PIPELINE_AGGR and sample_data.cell_barcodes is not None:
        wsd.cell_barcodes = build_cell_barcode_dataset(
            sample_data.cell_barcodes, sample_properties.sample_id
        )

    return wsd


def build_web_summary_html_sc_and_aggr(  # noqa: ANN201, PLR0913
    sample_properties: CountSampleProperties,
    sample_data_paths: wsp.SampleDataPaths,
    pipeline: str,
    metadata: TargetedMetricAnnotations | MetricAnnotations,
    command_name: str,
    *,
    projection: Projection,
    sample_defs: list[dict] | None = None,
    cell_type_websummary_bundle_value: list[dict] | None = None,
    sample_data: SampleData | None = None,
):
    """Produce the main websummary.

    If `sample_data` is provided it must have been loaded from `sample_properties` and
    `sample_data_paths` with the same `projection`; otherwise it is loaded here. Callers
    that already hold a loaded `SampleData` should pass it in, because the loaded
    analysis (in particular its differential expression tables) can be large.
    """
    assert isinstance(sample_properties, CountSampleProperties)
    assert isinstance(sample_data_paths, SampleDataPaths)
    if sample_data is None:
        sample_data = load_sample_data(
            sample_properties, sample_data_paths, projections=(projection,)
        )

    species_list = sample_properties.genomes
    web_sum_data = build_web_summary_data_common(
        sample_properties,
        sample_data,
        pipeline,
        metadata,
        command_name,
        sample_defs=sample_defs,
        projection=projection,
    )

    # Single cell specific stuff
    add_data(
        web_sum_data.summary_tab,
        web_sum_data.alarms,
        normalization_summary_table(metadata, sample_data, sample_properties),
    )
    add_data(
        web_sum_data.summary_tab,
        web_sum_data.alarms,
        aggregation_by_sample_table(metadata, sample_data, sample_properties),
    )
    add_data(
        web_sum_data.summary_tab,
        web_sum_data.alarms,
        batch_correction_table(metadata, sample_data, species_list),
    )

    # If cell annotation could have been run but the user chose not to, add info to the web summary.
    if sample_properties.cloud_cell_annotation_viable_but_not_requested:
        web_sum_data.alarms.append(
            {
                "formatted_value": None,
                "title": "Automated cell type annotation is now available for Cell Ranger!",
                "message": """For details on how to run cell type annotation and which species we have it available for, visit our <a href='https://10xgen.com/cr-cell-annotation-pipeline' target='_blank'
            title='Cell Type Annotation' rel='noopener noreferrer'>support page</a>.</p>""",
                "level": INFO_THRESHOLD,
            }
        )
    # t-SNE/UMAP plot appears as a constant left plot in the Cell Ranger
    # clustering selector
    if web_sum_data.clustering_selector:
        assert sample_data_paths.analysis_path is not None
        web_sum_data.clustering_selector.left_plots = umi_on_projection_plot(
            sample_data_paths.analysis_path,
            sample_data,
            spatial=sample_properties.is_spatial,
            projection=projection,
            library_type=rna_library.GENE_EXPRESSION_LIBRARY_TYPE,
            tag_type=None,
        )
    if web_sum_data.antibody_clustering_selector:
        assert sample_data_paths.analysis_path is not None
        web_sum_data.antibody_clustering_selector.left_plots = umi_on_projection_plot(
            sample_data_paths.analysis_path,
            sample_data,
            projection=projection,
            spatial=sample_properties.is_spatial,
            library_type=rna_library.ANTIBODY_LIBRARY_TYPE,
            tag_type=None,
        )

    # Barnyard
    b_table = barnyard_table(metadata, sample_data, species_list)
    if b_table:
        assert web_sum_data.analysis_tab is not None
        web_sum_data.analysis_tab["barnyard"] = b_table

    # Cell annotation tabs — one tab per annotation model/method
    _build_cell_annotation_tabs(web_sum_data, cell_type_websummary_bundle_value)

    return web_sum_data


def build_web_summary_html_sc(  # noqa: ANN201
    filename: str,
    sample_properties: CountSampleProperties,
    sample_data_paths: SampleDataPaths,
    pipeline: str,
    sample_defs=None,  # noqa: ANN001
    cell_type_websummary_bundle_value: list[dict] | None = None,
    sample_data: SampleData | None = None,
):
    """Build and write the single-sample count web summary HTML to `filename`.

    If `sample_data` is provided it must have been loaded from `sample_properties` and
    `sample_data_paths` with the UMAP projection; otherwise it is loaded here.
    """
    if sample_properties.is_targeted:
        metadata = TargetedMetricAnnotations()
    else:
        metadata = MetricAnnotations(intron_mode_alerts=sample_properties.include_introns)

    command = CELLRANGER_COMMAND_NAME
    web_sum_data = build_web_summary_html_sc_and_aggr(
        sample_properties,
        sample_data_paths,
        pipeline,
        metadata,
        command,
        projection=UMAP_NAME,
        sample_defs=sample_defs,
        cell_type_websummary_bundle_value=cell_type_websummary_bundle_value,
        sample_data=sample_data,
    )
    if pipeline == PIPELINE_REANALYZE:
        web_sum_data.alarms.append(deprecation_alarm("cellranger reanalyze"))
    # to circumvent self._check_valid
    data = copy.deepcopy(web_sum_data)
    data = data.to_dict_for_json()

    write_html_file(filename, web_sum_data)
    return data
