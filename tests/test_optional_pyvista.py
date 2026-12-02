"""Tests for importing pytetwild with and without PyVista available."""

import subprocess
import sys
from textwrap import dedent


def test_tetrahedralize_without_pyvista():
    """Import the public API and tetrahedralize a surface without PyVista."""
    script = dedent("""\
        import sys

        sys.modules["pyvista"] = None

        import pytetwild
        import numpy as np

        assert callable(pytetwild.tetrahedralize_csg)
        assert callable(pytetwild.tetrahedralize_pv)

        vertices = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=np.float64)
        faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], dtype=np.int32)
        points, tets = pytetwild.tetrahedralize(
            vertices, faces, edge_length_fac=1.0, optimize=False, simplify=False, num_threads=1
        )

        assert points.ndim == 2 and points.shape[1] == 3
        assert tets.ndim == 2 and tets.shape[1] == 4
        assert len(points) >= 4
        assert len(tets) > 0
    """)
    subprocess.run([sys.executable, "-c", script], check=True, timeout=120)


def test_import_propagates_missing_pyvista_dependency(tmp_path):
    """Propagate a missing dependency of an importable PyVista module."""
    dependency = "_pytetwild_test_missing_dependency"
    (tmp_path / "pyvista.py").write_text(f"import {dependency}\n", encoding="utf-8")
    script = dedent("""\
        import sys

        sys.path.insert(0, sys.argv[1])
        try:
            import pytetwild
        except ModuleNotFoundError as exc:
            assert exc.name == sys.argv[2], exc
        else:
            raise AssertionError("pytetwild swallowed the error from importing PyVista")
    """)
    subprocess.run(
        [sys.executable, "-c", script, str(tmp_path), dependency], check=True, timeout=120
    )
