from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("catsHTM-py")
except PackageNotFoundError:  # running from a source tree without an install
    __version__ = "0+unknown"

from .script import *  # noqa: E402,F403  (re-export the __all__ from script.py on `import catsHTM`)
