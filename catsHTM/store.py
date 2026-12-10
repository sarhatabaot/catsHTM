"""On-demand trixel store for catsHTM catalogs.

Resolves a catalog's index and per-trixel HDF5 files to local paths, fetching
them from the catalog mirror on first need and caching them under a directory.
Only the sky actually queried is ever downloaded, so a cone search pulls a few
small files rather than the ~1.6 TB full catalog. Fetches are atomic (a
per-process temp file is renamed into place, so concurrent readers never see a
partial file) and retried with capped exponential backoff.

Ported and generalized from the marshal read path (ADR 0005). Used by
``cone_search(..., fetch=True)``.
"""

from __future__ import annotations

import filecmp
import logging
import os
import ssl
import tempfile
import time
import urllib.error
import urllib.request
import warnings
from pathlib import Path

log = logging.getLogger(__name__)

# Default mirror root; a catalog's registry ``base_url`` is the tail under it.
DEFAULT_MIRROR_ROOT = "https://wao-data.org/catsHTM"

_CHUNK = 1 << 20
_RETRYABLE = (urllib.error.URLError, ssl.SSLError, ConnectionError, TimeoutError)
_sleep = time.sleep  # indirection so tests can stub out backoff waits
_warned_tls = False
_compared: set[tuple] = set()  # index files found to be the same as the mirror's


class TrixelStore:
    """Local cache of one catalog's HDF5 files, fetched lazily from a mirror."""

    def __init__(
        self, base_url, cache_dir, *, attempts=6, verify_tls=True, timeout=120, index=None
    ):
        """``index`` is the filename of the catalog's index. With it, files are only
        downloaded into a directory that holds the same catalog as the mirror."""
        self.base_url = str(base_url).rstrip("/")
        self.cache_dir = Path(cache_dir)
        self.index = index
        self.attempts = attempts
        self.timeout = timeout
        self.verify_tls = verify_tls
        if verify_tls:
            self._ctx = None
        else:
            _warn_tls_once(self.base_url)
            self._ctx = ssl._create_unverified_context()

    @classmethod
    def from_catalog(cls, cat, catalogs_dir, mirror_root=DEFAULT_MIRROR_ROOT, **kwargs):
        """Build a store for a registry ``Catalog``: the remote base is
        ``mirror_root`` + the catalog's ``base_url`` tail (or its directory), and the
        local cache is ``catalogs_dir / cat.directory``."""
        tail = (cat.base_url or cat.directory).removeprefix("./").strip("/")
        base_url = f"{str(mirror_root).rstrip('/')}/{tail}"
        kwargs.setdefault("index", cat.index_file_template % cat.name)
        return cls(base_url, Path(catalogs_dir) / cat.directory, **kwargs)

    def ensure(self, filename, *, required=True) -> Path | None:
        """Return the cached path of ``filename``, downloading it if missing.

        A cached non-empty file is returned as-is. On a 404 (or, with
        ``required=False``, any persistent failure) the file is treated as absent:
        ``ensure`` returns ``None`` when ``required=False`` and raises otherwise. It
        always raises if the directory holds a different catalog from the mirror's.
        """
        dst = self.cache_dir / filename
        if dst.exists() and dst.stat().st_size > 0:
            return dst
        if not self._same_catalog(required):
            return None
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        dst = self._fetch(filename, dst, required)
        if dst is not None and filename == self.index:
            _compared.add(self._index_key())
        return dst

    def _index_key(self):
        path = self.cache_dir / self.index
        stat = path.stat()
        return self.base_url, os.path.realpath(path), stat.st_mtime_ns, stat.st_size

    def _same_catalog(self, required):
        """Check, once per session, that the index in the directory, if any, is the
        mirror's. Return False if the mirror's can't be had, and isn't ``required``."""
        if self.index is None:
            return True
        ours = self.cache_dir / self.index
        if not (ours.exists() and ours.stat().st_size > 0) or self._index_key() in _compared:
            return True
        # not in cache_dir, which may be a catalog of the user's
        with tempfile.TemporaryDirectory() as tmp:
            theirs = self._fetch(self.index, Path(tmp) / self.index, required)
            if theirs is None:
                return False
            if not filecmp.cmp(ours, theirs, shallow=False):
                raise RuntimeError(
                    f"catsHTM: {self.cache_dir} is not the same catalog as {self.base_url}: "
                    "their index files differ, so nothing was downloaded into it. If it is an "
                    "old download, delete that folder to download the catalog again. If you "
                    "built it, use another catalogs_dir to download the mirror's."
                )
        _compared.add(self._index_key())
        return True

    def _fetch(self, filename, dst, required) -> Path | None:
        """Download ``filename`` to the path ``dst``."""
        url = f"{self.base_url}/{filename}"
        tmp = dst.with_name(f"{dst.name}.{os.getpid()}.tmp")  # per-process: concurrency-safe
        last = None
        for attempt in range(1, self.attempts + 1):
            try:
                self._download(url, tmp)
                tmp.replace(dst)  # atomic; a partial never lands in place
                log.info("catsHTM fetched %s (%d KB)", filename, dst.stat().st_size // 1024)
                return dst
            except urllib.error.HTTPError as exc:
                tmp.unlink(missing_ok=True)
                if exc.code == 404:
                    if not required:
                        return None
                    raise FileNotFoundError(f"catsHTM: {url} not found on the mirror") from exc
                last = exc  # other HTTP errors are retried
            except _RETRYABLE as exc:
                tmp.unlink(missing_ok=True)
                reason = getattr(exc, "reason", exc)  # URLError wraps the cause
                if isinstance(reason, ssl.SSLCertVerificationError):  # retrying is no use
                    raise RuntimeError(
                        f"catsHTM: the TLS certificate for {url} could not be verified "
                        f"({reason.verify_message}). If you trust this server anyway, pass "
                        "verify_tls=False."
                    ) from exc
                last = exc
            if attempt < self.attempts:
                backoff = min(30, 2**attempt)
                log.warning(
                    "catsHTM fetch %s attempt %d/%d failed (%s); retry in %ds",
                    filename,
                    attempt,
                    self.attempts,
                    last,
                    backoff,
                )
                _sleep(backoff)
        if not required:
            return None
        raise RuntimeError(f"catsHTM fetch failed after {self.attempts} attempts: {url}") from last

    def _download(self, url, tmp: Path) -> None:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with (
            urllib.request.urlopen(req, timeout=self.timeout, context=self._ctx) as resp,
            tmp.open("wb") as out,
        ):
            while True:
                chunk = resp.read(_CHUNK)
                if not chunk:
                    break
                out.write(chunk)


def _warn_tls_once(base_url: str) -> None:
    global _warned_tls
    if _warned_tls:
        return
    _warned_tls = True
    warnings.warn(
        f"catsHTM.TrixelStore: TLS certificate verification is disabled "
        f"(verify_tls=False) for downloads from {base_url!r}.",
        stacklevel=3,
    )
