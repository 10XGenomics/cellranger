# Copyright (c) 2026 10X Genomics, Inc. All rights reserved.
"""Banner shown at the top of the web summary of a deprecated pipeline."""

from __future__ import annotations

from cellranger.websummary.metrics import WARNING_THRESHOLD

SENTIRA_URL = "https://cloud.10xgenomics.com/"


def deprecation_alarm(command: str) -> dict:
    """Return a web summary alarm saying `command` is deprecated in favor of Sentira.

    The wording matches the warning printed by the CLI (`run_deprecated_sentira` in cr_wrap).
    """
    return {
        "formatted_value": None,
        "title": f"{command} is deprecated",
        "message": (
            f"{command} is deprecated and will be removed in a future release. "
            "Similar functionality is supported in Sentira Single Cell Analysis at "
            f"<a href='{SENTIRA_URL}' target='_blank' rel='noopener noreferrer'>{SENTIRA_URL}</a>."
        ),
        "level": WARNING_THRESHOLD,
    }
