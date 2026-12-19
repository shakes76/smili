"""Shared pytest fixtures and synthetic data factories for PySMILI."""

from __future__ import annotations

import numpy as np
import pytest
import PySMILI


def pytest_configure(config: pytest.Config) -> None:
    config.addinivalue_line(
        "markers",
        "opengl: tests requiring an OpenGL 3.2+ Core context (QVTKOpenGLNativeWidget / Xvfb)",
    )


@pytest.fixture(scope="session")
def qapp():
    """Return a session-wide QApplication initialized after PySMILI.init_opengl()."""
    return PySMILI.ensure_qapp([])


@pytest.fixture()
def synthetic_volume_3d() -> np.ndarray:
    """Asymmetric 3D float32 volume (Z=6, Y=8, X=10) with a unique landmark voxel."""
    arr = np.arange(6 * 8 * 10, dtype=np.float32).reshape((6, 8, 10))
    arr[5, 2, 7] = 42.5
    return arr


@pytest.fixture()
def synthetic_cube_mesh() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Unit cube mesh: 8 vertices (8, 3), 12 triangle faces (12, 3), 8 point scalars."""
    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
        dtype=np.float64,
    )
    faces = np.array(
        [
            [0, 1, 2], [0, 2, 3],
            [4, 6, 5], [4, 7, 6],
            [0, 4, 5], [0, 5, 1],
            [1, 5, 6], [1, 6, 2],
            [2, 6, 7], [2, 7, 3],
            [3, 7, 4], [3, 4, 0],
        ],
        dtype=np.int64,
    )
    scalars = np.linspace(0.0, 7.0, 8, dtype=np.float64)
    return pts, faces, scalars
