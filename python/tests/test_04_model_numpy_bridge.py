"""Tier 1 + Tier 2: NumPy <-> milxQtModel point cloud, mesh, scalars, and non-blocking tests."""

from __future__ import annotations

import gc

import numpy as np
import pytest
import PySMILI


def test_point_cloud_roundtrip_and_ownership(qapp):
    pts = np.array([[0.0, 0.0, 0.0], [1.5, -2.0, 3.25], [4.0, 5.0, -6.0]], dtype=np.float64)
    expected = pts.copy()
    mdl = PySMILI.model_from_numpy(pts)
    del pts
    gc.collect()
    assert int(mdl.GetNumberOfPoints()) == 3
    assert np.allclose(mdl.to_numpy(), expected)

    # Non-contiguous Fortran view + float32
    fpts = np.asfortranarray(expected.astype(np.float32))
    mdl_f = PySMILI.model_from_numpy(fpts)
    assert np.allclose(mdl_f.to_numpy(), expected, atol=1e-6)


def test_big_endian_float32_points_preserved(qapp):
    pts = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype=">f4")
    mdl = PySMILI.model_from_numpy(pts)
    assert np.allclose(mdl.to_numpy(), pts.astype(np.float64))


def test_backward_compat_setinput_2d_and_1d(qapp):
    pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=np.float64)
    mdl = PySMILI.milxQtModel()
    mdl.SetInput(pts)
    assert int(mdl.GetNumberOfPoints()) == 3
    assert np.array_equal(mdl.to_numpy(), pts)

    mdl2 = PySMILI.milxQtModel()
    mdl2.SetInput(pts.ravel())
    assert np.array_equal(mdl2.to_numpy(), pts)


def test_triangulated_cube_full_roundtrip(qapp, synthetic_cube_mesh):
    pts, faces, scalars = synthetic_cube_mesh
    mdl = PySMILI.model_from_numpy(pts, faces=faces, point_scalars=scalars, scalar_name="Height")
    out = mdl.to_numpy(return_dict=True)
    assert np.array_equal(out["points"], pts)
    assert np.array_equal(out["faces"], faces)
    assert np.array_equal(out["scalars"], scalars)


def test_invalid_model_inputs_raise_cleanly(qapp):
    with pytest.raises(ValueError):
        PySMILI.model_from_numpy(np.zeros((4, 2), dtype=np.float64))
    with pytest.raises(ValueError):
        PySMILI.model_from_numpy(np.zeros((4, 4), dtype=np.float64))
    with pytest.raises(ValueError):
        PySMILI.milxQtModel().SetInput(np.zeros(5, dtype=np.float64))
    with pytest.raises(ValueError):
        PySMILI.model_from_numpy(
            np.zeros((3, 3), dtype=np.float64),
            faces=np.array([[0, 1, 99]], dtype=np.int64),
        )
    with pytest.raises(ValueError):
        PySMILI.model_from_numpy(
            np.zeros((3, 3), dtype=np.float64),
            point_scalars=np.zeros(5, dtype=np.float64),
        )


@pytest.mark.opengl
def test_insert_next_point_and_nonblocking_generate_point_model(qapp):
    mdl = PySMILI.milxQtModel()
    mdl.InsertNextPoint(1.0, 0.0, 0.0)
    mdl.InsertNextPoint(0.0, 1.0, 0.0)
    mdl.InsertNextPoint(0.0, 0.0, 1.0)
    assert int(mdl.GetNumberOfPoints()) == 3
    mdl.generateModel()
    # Must NOT pop up a modal QInputDialog when newScale > 0
    mdl.generatePointModel(0.1)
    assert int(mdl.GetNumberOfPoints()) >= 3
