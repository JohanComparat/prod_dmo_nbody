"""Atomic writes: a file appears complete under its name or not at all.

Every file of the pipeline is written to a temporary name in the directory of its target, flushed to
disk and renamed over the target.  A job killed while writing (a walltime, a node failure) leaves the
previous file or none, never a truncated one, and a reader never sees a partial file.
"""

import json
import os
from contextlib import contextmanager
from pathlib import Path


def _fsync(path):
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


@contextmanager
def atomic_path(path):
    """Yield a temporary path next to `path`; on a normal exit, sync it and rename it to `path`.

    On an exception the temporary file is removed and `path` is left as it was.
    The parent directory is created if needed.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        yield tmp
        _fsync(tmp)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def write_text(path, text):
    """Write `text` to `path` atomically and return the path."""
    with atomic_path(path) as tmp:
        Path(tmp).write_text(text)
    return Path(path)


def write_json(path, obj):
    """Write `obj` as indented JSON to `path` atomically and return the path."""
    return write_text(path, json.dumps(obj, indent=1, sort_keys=False) + "\n")
