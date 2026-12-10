"""Which version of a catalog was downloaded.

A folder of downloads has a log of them, ``LOG``: one line of JSON per file. wao-data
publishes a list of the MD5 checksums of every catalog's files. Comparing the two shows
whether files have changed on the server since they were downloaded. Checksums are used
only to tell versions apart, not for security.
"""

from __future__ import annotations

import hashlib
import json
import re
from datetime import UTC, datetime
from pathlib import Path

LOG = ".catshtm-downloads.jsonl"


def checksum(path) -> str:
    with open(path, "rb") as file:
        return hashlib.file_digest(file, lambda: hashlib.md5(usedforsecurity=False)).hexdigest()


def parse_checksums(text: str) -> dict[str, str]:
    """``{filename: checksum}`` from the output of ``md5sum``."""
    lines = re.findall(r"^([0-9a-f]{32})\s+\*?(\S+)\s*$", text, re.MULTILINE)
    return {name.rpartition("/")[2]: md5 for md5, name in lines}


def log_download(path: Path, url: str, listed: str | None) -> str:
    """Log the file just downloaded to ``path``, and return its checksum. ``listed`` is
    the one published for it."""
    md5 = checksum(path)
    time = datetime.now(UTC).isoformat(timespec="seconds")
    entry = {"file": path.name, "md5": md5, "listed": listed, "url": url, "time": time}
    # One short append, so that processes sharing the folder don't undo each other's.
    with (path.parent / LOG).open("a") as log:
        log.write(json.dumps(entry) + "\n")
    return md5


def downloads(directory: Path) -> dict[str, dict]:
    """The log of the files in ``directory`` that were downloaded, by filename."""
    try:
        lines = (directory / LOG).read_text().splitlines()
    except FileNotFoundError:
        return {}
    entries = {}
    for line in lines:
        try:
            entry = json.loads(line)
            name = entry["file"]
            entry["md5"], entry["listed"], entry["time"]
        except (ValueError, KeyError, TypeError):  # cut short, e.g. by a power cut
            continue
        if isinstance(name, str) and name == Path(name).name and (directory / name).is_file():
            entries[name] = entry
    return entries


def changed(directory: Path, published: dict[str, str]) -> list[dict]:
    """The downloads that have since changed on the server."""
    return [
        entry
        for name, entry in sorted(downloads(directory).items())
        # A list can be out of date, so that a file never matched it. What tells is a
        # checksum which is neither the file's, nor the one listed back then.
        if entry["listed"] is not None
        and name in published
        and published[name] not in (entry["md5"], entry["listed"])
    ]


def clear(directory: Path) -> int:
    """Delete the downloads in ``directory``, and only those. Return how many."""
    names = list(downloads(directory))
    for name in names:
        (directory / name).unlink()
    (directory / LOG).unlink(missing_ok=True)
    if directory.is_dir() and not any(directory.iterdir()):
        directory.rmdir()
    return len(names)
