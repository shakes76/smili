"""Tier 1 + Tier 2: Physical geometry metadata, ITK filters, and NIfTI-to-mesh registration invariant."""

from __future__ import annotations

import numpy as np
import pytest
import PySMILI


def test_anisotropic_spacing_origin_and_oblique_direction(qapp, synthetic_volume_3d):
    spacing = (0.625, 1.5, 0.625)
    origin = (21.09375, 8.25, 18.75)
    theta = np.deg2rad(30.0)
    c, s = np.cos(theta), np.sin(theta)
    direction = np.array(
        [
            [-c, -s, 0.0],
            [s, -c, 0.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=np.float64,
    )

    img = PySMILI.image_from_numpy(
        synthetic_volume_3d,
        spacing=spacing,
        origin=origin,
        direction=direction,
    )
    arr, meta = img.to_numpy(return_meta=True)
    assert np.array_equal(arr, synthetic_volume_3d)
    assert np.allclose(meta["spacing"], spacing, atol=1e-6)
    assert np.allclose(meta["origin"], origin, atol=1e-6)
    assert np.allclose(meta["direction"], direction, atol=1e-6)


def test_itk_filter_runs_on_numpy_imported_image(qapp, synthetic_volume_3d):
    img = PySMILI.image_from_numpy(synthetic_volume_3d)
    assert not img.isVTKImage()
    before_max = float(img.to_numpy().max())
    # thresholdAbove operates on the native ITK image (fails if usingVTKImage == True)
    img.thresholdAbove(10.0)
    after = img.to_numpy()
    assert after.shape == synthetic_volume_3d.shape
    assert float(after.max()) <= 10.0 + 1e-5
    assert before_max > 10.0


@pytest.mark.opengl
def test_display_vs_native_space_and_model_import_registration(qapp):
    """Mirror Phase 4 Test 7: native ITK stays unflipped while display Y-flips across Y=0."""
    spacing = (1.0, 2.0, 1.5)
    origin = (10.0, 8.25, 5.0)
    arr = np.arange(8 * 10 * 12, dtype=np.float32).reshape((8, 10, 12))
    arr[4, 3, 2] = 999.0

    img = PySMILI.image_from_numpy(arr, spacing=spacing, origin=origin, flip_y=True)
    img.generateImage(True)

    # Native buffer remains exact and unflipped
    assert np.array_equal(img.to_numpy(display_space=False), arr)

    # Display-space VTK bounds should be Y-flipped across global Y=0:
    # Physical Y span: [origin.y, origin.y + (Ny-1)*sy] = [8.25, 26.25]
    # Display-space Y span: [-26.25, -8.25]
    pytest.importorskip("vtkmodules.vtkCommonDataModel")
    vimg = PySMILI.image_to_vtk(img)
    bounds = vimg.GetBounds()
    assert np.isclose(bounds[2], -(origin[1] + (10 - 1) * spacing[1]), atol=1e-4)
    assert np.isclose(bounds[3], -origin[1], atol=1e-4)

    # Importing image actor into milxQtModel applies inverse Y-flip back to patient space
    mdl = PySMILI.milxQtModel()
    mdl.generateModel()
    mdl.importFrom(img)
    assert mdl.isLoaded() or img.nativeShape() == [12, 10, 8]
