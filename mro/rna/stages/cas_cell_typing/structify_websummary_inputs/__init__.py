# Copyright (c) 2026 10x Genomics, Inc. All rights reserved.
"""Compute segmentation plots for Visium HD data."""

__MRO__ = """
stage STRUCTIFY_WEBSUMMARY_INPUTS(
    in  WebSummaryCellTypeInputs websummary_inputs,
    in  map<json>                cell_type_spatial_plot,
    out WebSummaryCellTypeInputs websummary_inputs_with_spatial_charts,
    src py                       "stages/cas_cell_typing/structify_websummary_inputs",
)
"""

from cellranger.cr_io import hard_link


def hard_link_item[T: dict | bool | float | str | bytes | None](item: T) -> T:
    """Hard link a single item, which can be a dict, a JSON file, or a scalar."""
    match item:
        case dict():
            return hard_link_dict(item)
        case bytes() if item.endswith(b".json"):
            return hard_link(item)
        case str() if item.endswith(".json"):
            return hard_link(item)
        case _:
            return item


def hard_link_dict(files: dict) -> dict:
    """Recursively hard link a dict of JSON files or other scalars."""
    return {key: hard_link_item(value) for key, value in files.items()}


def main(args, outs):  # noqa: ANN001, ANN201
    if args.cell_type_spatial_plot:
        # Deep copy the input to avoid modifying the original
        websummary_inputs = args.websummary_inputs

        cell_type_spatial_plot = args.cell_type_spatial_plot

        # Get the bundles from the websummary_inputs
        bundles = websummary_inputs.get("cell_type_websummary_bundles", {})

        # Update each model family's spatial plot
        for model_family, file_path in cell_type_spatial_plot.items():
            if model_family in bundles:
                # Update the cell_type_spatial_plot field directly
                bundles[model_family]["cell_type_spatial_plot"] = file_path

        websummary_inputs_with_spatial_charts = websummary_inputs
    else:
        websummary_inputs_with_spatial_charts = args.websummary_inputs

    outs.websummary_inputs_with_spatial_charts = hard_link_dict(
        websummary_inputs_with_spatial_charts
    )
