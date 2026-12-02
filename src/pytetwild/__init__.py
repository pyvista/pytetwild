"""Wrapper for fTetWild."""

# Register the accessor eagerly when the optional PyVista dependency is available.
try:
    from . import _accessor as _accessor
except ModuleNotFoundError as exc:
    if exc.name != "pyvista" and not (exc.name or "").startswith("pyvista."):
        raise

from .pytetwild import tetrahedralize, tetrahedralize_csg, tetrahedralize_pv  # noqa: F401

try:
    # Written by setuptools-scm at build time
    from ._version import version as __version__
except ImportError:  # pragma: no cover
    from importlib.metadata import PackageNotFoundError, version

    try:
        __version__ = version("pytetwild")
    except PackageNotFoundError:
        __version__ = "unknown"
