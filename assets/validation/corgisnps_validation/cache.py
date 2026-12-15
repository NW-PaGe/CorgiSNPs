"""Cache for files derived only from MycoSNP inputs, so repeated validations reuse them.

An entry's name carries a key hashed from everything that determines its content: the input
files' paths, sizes and modification times, the parameters, the code that builds it, and
CACHE_VERSION. Changing any of these gives a new key, so stale entries are never reused; they
are simply left behind (delete the directory to reclaim space). Entries are written to a
temporary name and renamed into place, so concurrent runs sharing a cache never read a partial file.
"""

import hashlib
import json
import os
import re
from contextlib import contextmanager
from typing import Iterator

from .common import LOG

CACHE_VERSION = 1


def file_stamp(path: str) -> list:
    stat = os.stat(path)
    return [os.path.realpath(path), stat.st_size, stat.st_mtime_ns]


def cache_key(*parts) -> str:
    text = json.dumps([CACHE_VERSION] + list(parts), sort_keys=True, default=str)
    return hashlib.sha1(text.encode()).hexdigest()[:16]


class Cache:
    def __init__(self, directory: str):
        self.directory = directory
        os.makedirs(directory, exist_ok=True)

    def path(self, kind: str, label: str, key: str, extension: str) -> str:
        label = re.sub(r"[^A-Za-z0-9.]+", "_", label).strip("_")
        return os.path.join(self.directory, "{}_{}_{}{}".format(kind, label, key, extension))

    @contextmanager
    def writing(self, path: str) -> Iterator[str]:
        """Yield a temporary path to write; it becomes `path` only if the block succeeds."""
        tmp = "{}.tmp{}".format(path, os.getpid())
        try:
            yield tmp
            os.replace(tmp, path)
            LOG.info("Cached %s", path)
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)

    def write_json(self, path: str, data) -> None:
        with self.writing(path) as tmp, open(tmp, "w") as handle:
            json.dump(data, handle, separators=(",", ":"))

    @staticmethod
    def read_json(path: str):
        with open(path) as handle:
            return json.load(handle)
