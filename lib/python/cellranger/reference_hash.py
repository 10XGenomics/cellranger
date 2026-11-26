#
# Copyright (c) 2023 10X Genomics, Inc. All rights reserved.
#
"""Hash function with no other dependencies."""

from __future__ import annotations

import hashlib


def compute_hash_of_file(filename, block_size_bytes=2**20):  # noqa: ANN001, ANN201
    """Compute the SHA1 hash of a file's contents, reading it in fixed-size blocks."""
    digest = hashlib.sha1()  # noqa: S324
    with open(filename, "rb") as f:
        for chunk in iter(lambda: f.read(block_size_bytes), b""):
            digest.update(chunk)
    return digest.hexdigest()
