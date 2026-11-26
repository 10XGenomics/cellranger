#!/usr/bin/env python3
#
# Copyright (c) 2016 10x Genomics, Inc. All rights reserved.
#

"""Filter a genes GTF file by attribute.

Invoked by the `buildref gtf` / `mkgtf` Rust CLI wrappers, which own the
user-facing argument parsing and help text.
"""

from __future__ import annotations

import argparse
import collections
import sys

import cellranger.cr_io as cr_io
import cellranger.reference as cr_reference


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_gtf")
    parser.add_argument("output_gtf")
    parser.add_argument("--attribute", action="append", default=[])
    return parser.parse_args()


def main():  # noqa: ANN201
    args = _parse_args()
    input_genes_file = cr_io.get_input_path(args.input_gtf)
    output_genes_file = cr_io.get_output_path(args.output_gtf)

    attributes = collections.defaultdict(set)
    for attribute_str in args.attribute:
        parts = attribute_str.split(":")
        if len(parts) != 2:
            sys.exit(f"Attribute option must have format <key:value>: {attribute_str}")
        key, value = parts
        attributes[key].add(value)

    gtf_builder = cr_reference.GtfBuilder(
        input_genes_file, output_genes_file, attributes=attributes
    )
    gtf_builder.build_gtf()


if __name__ == "__main__":
    main()
