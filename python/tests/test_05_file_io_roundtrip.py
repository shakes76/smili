"""Tier 1: Synthetic milxQtFile I/O round-trips (no external files required)."""

from __future__ import annotations

import numpy as np
import pytest
import PySMILI


@pytest.mark.parametrize("ext", [".nii.gz", ".mha"])
def test_medical_image_io_roundtrip_preserves_values_and_geometry(qapp, tmp_path, synthetic_volume_3d, ext):
    spacing = (0.75, 1.25, 2.0)
    origin = (12.5, 4.0, -7.5)
    img = PySMILI.image_from_numpy(synthetic_volume_3d, spacing=spacing, origin=origin)
    path = tmp_path / f"vol{ext}"

    PySMILI.write_image(path, img)
    assert path.exists()

    reloaded = PySMILI.read_image(path)
    arr, meta = reloaded.to_numpy(return_meta=True)
    assert arr.shape == synthetic_volume_3d.shape
    # Verify NO Y-flip corruption on save/reload
    assert np.allclose(arr, synthetic_volume_3d, atol=1e-4)
    assert np.allclose(meta["spacing"], spacing, atol=1e-4)
    assert np.allclose(meta["origin"], origin, atol=1e-4)


def test_uint8_label_volume_roundtrip(qapp, tmp_path):
    labels = np.zeros((6, 8, 10), dtype=np.uint8)
    labels[4, 2, 7] = 5
    img = PySMILI.image_from_numpy(labels)
    path = tmp_path / "labels.mha"

    PySMILI.write_image(path, img)
    reloaded = PySMILI.read_image(path)
    assert np.array_equal(reloaded.to_numpy(), labels)


def test_2d_png_roundtrip_grayscale_and_rgb(qapp, tmp_path):
    gray = (np.arange(12 * 16, dtype=np.uint8).reshape((12, 16)) * 2) % 255
    gray[2, 11] = 240
    p_gray = tmp_path / "gray.png"
    PySMILI.write_image(p_gray, PySMILI.image_from_numpy(gray))
    assert p_gray.exists() and p_gray.stat().st_size > 0
    re_gray = PySMILI.read_image(p_gray)
    assert re_gray.to_numpy().shape == gray.shape
    assert np.array_equal(re_gray.to_numpy(), gray)

    rgb = np.zeros((12, 16, 3), dtype=np.uint8)
    rgb[3, 10] = [10, 180, 220]
    p_rgb = tmp_path / "rgb.png"
    PySMILI.write_image(p_rgb, PySMILI.image_from_numpy(rgb))
    assert p_rgb.exists() and p_rgb.stat().st_size > 0
    re_rgb = PySMILI.read_image(p_rgb)
    assert re_rgb.to_numpy().shape == rgb.shape
    assert np.array_equal(re_rgb.to_numpy()[3, 10], [10, 180, 220])


def test_2d_float_png_save_does_not_crash(qapp, tmp_path):
    arr = np.linspace(0.0, 10.0, 12 * 16, dtype=np.float32).reshape((12, 16))
    p = tmp_path / "float_scaled.png"
    PySMILI.write_image(p, PySMILI.image_from_numpy(arr))
    assert p.exists() and p.stat().st_size > 0


@pytest.mark.parametrize("ext", [".vtp", ".vtk", ".ply", ".stl"])
def test_model_io_roundtrip(qapp, tmp_path, synthetic_cube_mesh, ext):
    pts, faces, _ = synthetic_cube_mesh
    mdl = PySMILI.model_from_numpy(pts, faces=faces)
    path = tmp_path / f"cube{ext}"

    PySMILI.write_model(path, mdl)
    assert path.exists()

    reloaded = PySMILI.read_model(path)
    out_pts = reloaded.to_numpy()
    assert out_pts.shape[0] >= 8
    assert np.allclose(out_pts.min(axis=0), pts.min(axis=0), atol=1e-5)
    assert np.allclose(out_pts.max(axis=0), pts.max(axis=0), atol=1e-5)


def test_file_io_error_and_null_safety(qapp, tmp_path):
    missing = tmp_path / "does_not_exist.nii.gz"
    with pytest.raises(FileNotFoundError):
        PySMILI.read_image(missing)
    with pytest.raises(FileNotFoundError):
        PySMILI.read_model(tmp_path / "does_not_exist.vtp")

    io = PySMILI.milxQtFile()
    assert io.openImage(str(missing), None) is False
    assert io.saveImage(str(missing), None) is False
    assert io.openModel(str(missing), None) is False
    assert io.saveModel(str(missing), None) is False
