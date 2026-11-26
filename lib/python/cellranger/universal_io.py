#
# Copyright (c) 2026 10X Genomics, Inc. All rights reserved.
#

"""Helpers for I/O against paths that may name a local file or a remote object store."""

from __future__ import annotations

from typing import IO

import fsspec
from fsspec.implementations.local import LocalFileSystem

import cellranger.cr_io as cr_io


def is_remote_path(path: str) -> bool:
    """Returns true if path refers to a remote object store location, not a local file.

    Args:
        path: A local filesystem path or a URI such as ``s3://bucket/key``.

    Returns:
        True if the path's protocol resolves to a non-local fsspec filesystem.
    """
    protocol = fsspec.utils.get_protocol(path)
    return not issubclass(fsspec.get_filesystem_class(protocol), LocalFileSystem)


def exists(path: str) -> bool:
    """Returns whether anything exists at path, local or remote.

    ``fsspec.core.url_to_fs`` resolves a plain local path to
    ``LocalFileSystem``, whose ``exists`` matches ``os.path.exists``: true for
    a file or a directory, whether or not that directory is empty. Every
    filesystem fsspec resolves for a remote path -- ``s3fs``, ``gcsfs``,
    ``adlfs`` -- implements (or inherits) an ``exists`` that also recognizes a
    non-empty prefix as existing (an object store has no real directories,
    only objects and prefixes derived from key names) -- so an empty
    "directory" and an absent one are indistinguishable there, same as on the
    Rust side's ``UniversalPath::exists``. There is no need to special case the
    local path here.

    Args:
        path: A local filesystem path or a URI such as ``s3://bucket/key``.

    Returns:
        True if something exists at path.
    """
    fs, fpath = fsspec.core.url_to_fs(path)
    return fs.exists(fpath)


def is_dir(path: str) -> bool:
    """Returns whether path names a directory, or a prefix, that has any contents.

    ``fsspec.core.url_to_fs`` resolves a plain local path to
    ``LocalFileSystem``, whose ``isdir`` matches ``os.path.isdir``: true only
    for a real directory, not a plain file -- unlike ``exists``, which
    does not distinguish the two. Remotely, ``s3fs``'s own ``isdir`` (and
    ``gcsfs``'s, ``adlfs``'s) already lists what lies within the path rather
    than the path itself, so it does the same trailing-slash-style
    disambiguation this function used to hand-roll: a lone complete object
    key is not mistaken for a directory-style prefix of the same name,
    matching the Rust side's ``UniversalPath::is_dir`` -- a lone FASTQ object at
    ``path`` therefore reports ``False`` here, same as it does there. There is
    no need to hand-roll that trick here either.

    Args:
        path: A local filesystem path or a URI such as ``s3://bucket/key``.

    Returns:
        True if path names a local directory, or a remote prefix with at
        least one object under it.
    """
    fs, fpath = fsspec.core.url_to_fs(path)
    return fs.isdir(fpath)


def open(path: str, mode: str = "rb", **kwargs) -> IO:  # noqa: A001, ANN003
    """Open path for reading, local or remote, as a drop-in replacement for ``open``.

    ``fsspec.core.url_to_fs`` resolves a plain local path to ``LocalFileSystem``
    on its own, whose ``open`` is byte-for-byte equivalent to the builtin
    ``open`` (it wraps a real ``open``-ed file, layering ``io.TextIOWrapper``
    for text mode exactly as the builtin does), so there is no need to special
    case the local path here. A remote path gets the same treatment, opened
    through whichever filesystem fsspec resolves for it, which -- unlike a
    plain ``open`` -- gets real retry behavior against transient failures for
    free (see the `s3fs`/`fsspec` retry research this module's callers rely
    on).

    Args:
        path: A local filesystem path or a URI such as ``s3://bucket/key``.
        mode: The mode to open the file in, as for ``open``.
        **kwargs: Passed through to the filesystem's ``open``.

    Returns:
        A file-like object, usable as a context manager.
    """
    fs, fpath = fsspec.core.url_to_fs(path)
    return fs.open(fpath, mode, **kwargs)


def size(path: str) -> int:
    """Returns the size in bytes of the file at path, local or remote.

    ``fsspec.core.url_to_fs`` resolves a plain local path to
    ``LocalFileSystem``, whose ``size`` reads ``os.stat().st_size`` under the
    hood, so there is no need to special case the local path here.

    Args:
        path: A local filesystem path or a URI such as ``s3://bucket/key``.

    Returns:
        The size of the file in bytes.
    """
    fs, fpath = fsspec.core.url_to_fs(path)
    return fs.size(fpath)


def fetch_to_local(src: str, dst: str) -> None:
    """Copy a local-or-remote file to a local destination path.

    Remote sources are downloaded. Local sources are hard-linked, falling back
    to a copy, so that pass-through files keep the inode reference count Martian
    VDR relies on.

    Args:
        src: A local filesystem path or a URI such as ``s3://bucket/key``.
        dst: The local filesystem path to write.
    """
    if is_remote_path(src):
        fs, path = fsspec.core.url_to_fs(src)
        fs.get(path, dst)
    else:
        cr_io.hardlink_with_fallback(src, dst)
