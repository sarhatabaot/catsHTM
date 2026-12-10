"""Shared pytest fixtures for the catsHTM test suite."""

from __future__ import annotations

import functools
import http.server
import socketserver
import threading
import warnings
from pathlib import Path

import pytest

import catsHTM
from catsHTM import locations, registry, store


@pytest.fixture(autouse=True)
def _clear_index_cache():
    """``script.py`` caches loaded index files in a module-level dict keyed by
    ``<cat>_HTM``; the registry and store warn once per unknown name / TLS-off,
    and the store remembers what it has compared with the mirror. A test
    may call set_locations().
    Clear all of them around every test so fixtures stay isolated."""
    catsHTM.clear_index_cache()
    registry._warned_unknown.clear()
    store._warned_tls = False
    for state in (store._compared, store._published, store._unchanged, store._warned_checksum):
        state.clear()
    locations.set_locations([])
    yield
    catsHTM.clear_index_cache()
    registry._warned_unknown.clear()
    store._warned_tls = False
    for state in (store._compared, store._published, store._unchanged, store._warned_checksum):
        state.clear()
    locations.set_locations([])


class _QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):  # keep test output clean
        pass


@pytest.fixture
def serve_dir(tmp_path):
    """Serve a fresh temp directory over HTTP on a background thread. Yields
    ``(root: Path, base_url: str)``; drop files under ``root`` to make them
    fetchable at ``base_url``."""
    root = tmp_path / "mirror"
    root.mkdir()
    handler = functools.partial(_QuietHandler, directory=str(root))
    httpd = socketserver.TCPServer(("127.0.0.1", 0), handler)
    port = httpd.server_address[1]
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    try:
        yield Path(root), f"http://127.0.0.1:{port}"
    finally:
        httpd.shutdown()
        httpd.server_close()


@pytest.fixture
def suppress_whitelist_warning():
    """Silence the registry's 'catalog not registered' / 'no column map' warnings
    for tests that use unregistered synthetic catalog names on purpose."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*not registered.*")
        warnings.filterwarnings("ignore", message=".*no column map.*")
        yield
