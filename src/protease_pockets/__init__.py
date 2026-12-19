"""Reproducible serine protease pocket comparison pipeline.

Kept free of heavy imports: this package is also imported by code running under
``$SCHRODINGER/run`` (Schrödinger's own Python), which has a different package set.
"""

from pathlib import Path

_VERSION_FILE = Path(__file__).resolve().parents[2] / "VERSION"


def _read_version() -> str:
    try:
        return _VERSION_FILE.read_text().strip()
    except OSError:
        from importlib.metadata import PackageNotFoundError, version

        try:
            return version("protease-pockets")
        except PackageNotFoundError:
            return "0+unknown"


__version__ = _read_version()
