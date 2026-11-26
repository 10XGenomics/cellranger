#
# Copyright (c) 2022 10X Genomics, Inc. All rights reserved.
#

"""Utility functions for dealing with altair plots."""

import altair as alt
import pandas as pd
from pandas.api.types import is_bool_dtype, is_datetime64_any_dtype, is_numeric_dtype

LAYER = "layer"
HCONCAT = "hconcat"
VCONCAT = "vconcat"
DATA = "data"
DATA_NAME = "name"
DATA_FORMAT = "format"
DATASETS_KEY = "datasets"
CSV_PARSE_KEY = "parse"
DATA_FORMAT_CSV_DICT = {"type": "csv"}


def get_vega_dtype(dtype: pd.DataFrame.dtypes):  # noqa: ANN201
    """Convert pandas dtype to vega-lite dtype.

    Vega-lite CSV parse
    dtypes are - https://vega.github.io/vega-lite-api/api/csv.html#parse .
    """
    if is_bool_dtype(dtype):
        return "boolean"
    elif is_datetime64_any_dtype(dtype):
        return "date"
    elif is_numeric_dtype(dtype):  # A little tricky as bools are also considered numeric.
        return "number"
    else:
        raise ValueError("Expected code to be unreachable")  # noqa: TRY003


def sanitise_data_names(chart_dict, name_to_format_dict):  # noqa: ANN001, ANN201
    """Sanitise data names in chart dict.

    Uses name_to_format_dict to get column types to parse.
    """
    if LAYER in chart_dict:
        for layer_dict in chart_dict[LAYER]:
            sanitise_data_names(layer_dict, name_to_format_dict)
    if HCONCAT in chart_dict:
        for hconcat_dict in chart_dict[HCONCAT]:
            sanitise_data_names(hconcat_dict, name_to_format_dict)
    if VCONCAT in chart_dict:
        for vconcat_dict in chart_dict[VCONCAT]:
            sanitise_data_names(vconcat_dict, name_to_format_dict)
    if DATA in chart_dict:
        if DATA_NAME not in chart_dict[DATA]:
            raise ValueError(  # noqa: TRY003
                "Found nameless data in Altair JSON. Not expected VEGA out."
            )
        else:
            old_data_name = chart_dict[DATA][DATA_NAME]
            chart_dict[DATA][DATA_FORMAT] = name_to_format_dict[old_data_name]
            chart_dict[DATA][DATA_NAME] += ".csv"


def sanitise_chart_dict(chart_dict):  # noqa: ANN001, ANN201
    """Clean up the chart dict."""
    # Convert all datasets into CSVs from JSONs
    raw_dataset_names = list(chart_dict[DATASETS_KEY].keys())
    name_to_format_dict = {}
    for raw_dataset in raw_dataset_names:
        name_to_format_dict[raw_dataset] = DATA_FORMAT_CSV_DICT.copy()
        df = pd.DataFrame.from_dict(chart_dict[DATASETS_KEY][raw_dataset])
        csv_string = df.to_csv(index=False)
        # Getting columns with special parse
        name_to_format_dict[raw_dataset][CSV_PARSE_KEY] = {
            x: get_vega_dtype(y)
            for x, y in df.dtypes.items()
            if (is_numeric_dtype(y) or is_datetime64_any_dtype(y) or is_bool_dtype(y))
        }
        new_dataset_name = f"{raw_dataset}.csv"
        chart_dict[DATASETS_KEY][new_dataset_name] = csv_string
        chart_dict[DATASETS_KEY].pop(raw_dataset)
    sanitise_data_names(chart_dict, name_to_format_dict)


def chart_to_json(
    chart: alt.Chart | alt.LayerChart | alt.HConcatChart | alt.VConcatChart,
) -> dict:
    """Convert an altair chart to a Dict.

    We store data in CSV format rather than as a JSON. This avoids having to
    write out field names for all rows and usually saves us a lot in
    storage.

    # TODO: consider rounding float columns (e.g. UMAP coordinates) in the
    # DataFrame before calling this function to reduce the size of the inline
    # CSV. Callers are responsible for rounding as appropriate for their data.

    Args:
        chart (alt.Chart | alt.LayerChart | alt.HConcatChart | alt.VConcatChart):
            Altair Chart of various flavours.

    Returns:
        dict: Dict corresponding to the chart.
    """
    chart_dict = chart.to_dict()
    sanitise_chart_dict(chart_dict)
    return chart_dict


def share_interval_brush_across_layer_views(chart_dict: dict) -> None:
    """Point a shared interval-selection brush at every layered view in a spec.

    Works around an Altair 6.1.0 regression in ``_combine_subchart_params``. When
    a single ``selection_interval`` param is shared across concatenated
    ``LayerChart`` objects (each built as ``alt.layer(...).add_params(brush)``), the
    view name of the first brush-bearing subchart is dropped at every concat
    level: ``_view_name_for_param`` returns ``""`` for a ``LayerChart``, and the
    first occurrence of the param initializes its view list from empty rather
    than from the subchart's own views. The compiled spec therefore lists only a
    subset of the layered views in the param's ``views``, so the brush only
    cross-filters some of the plots.

    The brush is added to each layer's first (background) layer, so
    ``layer[0]["name"]`` is the view it must bind to. This collects those names
    across the whole compiled spec and assigns them to the first interval param's
    ``views``, mutating ``chart_dict`` in place. It assumes a single shared
    interval brush, which is the only supported configuration.

    To check whether the regression still exists in a newer Altair, build a
    ``vconcat`` of two or more ``alt.layer(...).add_params(brush)`` scatters with
    distinct encodings and inspect the compiled interval param's ``views``: if it
    lists every layer's background view, the workaround is no longer needed. The
    buggy logic lives in ``altair.vegalite.v6.api._combine_subchart_params`` /
    ``_view_name_for_param``; the adjacent (related) upstream discussion of
    selection-param combination across views is
    https://github.com/vega/altair/issues/3891.

    Args:
        chart_dict: Compiled Vega-Lite spec, as returned by ``chart_to_json``.
    """
    layer_views: list[str] = []

    def _collect(node):  # noqa: ANN001, ANN202
        if isinstance(node, dict):
            layers = node.get(LAYER)
            if layers and (name := layers[0].get("name")):
                layer_views.append(name)
            for value in node.values():
                _collect(value)
        elif isinstance(node, list):
            for value in node:
                _collect(value)

    _collect(chart_dict)

    for param in chart_dict.get("params", []):
        select = param.get("select")
        if isinstance(select, dict) and select.get("type") == "interval":
            param["views"] = layer_views
            break


def convert_to_dict_list(data, key_str, value_str):  # noqa: ANN001, ANN201
    """Convert a list into a list of dictionaries with specified key and value strings for use with altair plots as input data.

    Args:
        data (list): The input data where each tuple contains two elements.
        key_str (str): The string to be used as the key in the resulting dictionaries.
        value_str (str): The string to be used as the value in the resulting dictionaries.

    Returns:
        list of dict: A list of dictionaries where each dictionary has the specified key and value strings.
                      Both the key and value are converted to integers.
    """
    dict_list = [{key_str: key, value_str: value} for key, value in data]
    for entry in dict_list:
        entry[key_str] = int(entry[key_str])
        entry[value_str] = int(entry[value_str])
    return dict_list
