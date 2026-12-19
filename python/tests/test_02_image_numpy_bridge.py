"""Tier 1: Comprehensive NumPy <-> milxQtImage round-trip, layout, dtype, and ownership tests."""

from __future__ import annotations

import gc
import warnings

import numpy as np
import pytest
import PySMILI


@pytest.mark.parametrize(
    ("dtype", "expected_dtype", "expects_warning"),
    [
        (np.uint8, np.uint8, False),
        (np.bool_, np.uint8, False),
        (np.int16, np.int32, False),
        (np.uint16, np.int32, False),
        (np.int32, np.int32, False),
        (np.float32, np.float32, False),
        (np.float64, np.float32, True),
    ],
)
def test_dtype_roundtrip(qapp, dtype, expected_dtype, expects_warning):
    if dtype == np.bool_:
        arr = (np.arange(3 * 4 * 5) % 2).astype(np.bool_).reshape((3, 4, 5))
    else:
        arr = np.arange(3 * 4 * 5, dtype=dtype).reshape((3, 4, 5))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        img = PySMILI.image_from_numpy(arr)
    if expects_warning:
        assert any(issubclass(w.category, UserWarning) for w in caught)
    else:
        assert not any(issubclass(w.category, UserWarning) for w in caught)
    out = img.to_numpy()
    assert out.dtype == expected_dtype
    assert out.shape == (3, 4, 5)
    assert np.array_equal(out, arr.astype(expected_dtype))


def test_asymmetric_2d_grayscale(qapp):
    arr = (np.arange(17 * 29, dtype=np.uint8).reshape((17, 29)) * 3) % 251
    arr[3, 19] = 123
    img = PySMILI.image_from_numpy(arr)
    assert int(img.getActualNumberOfDimensions()) == 2
    assert img.nativeShape() == [29, 17, 1]
    assert np.array_equal(img.to_numpy(axis_order="zyx"), arr)
    out_xyz = img.to_numpy(axis_order="xyz")
    assert out_xyz.shape == (29, 17)
    assert out_xyz[19, 3] == 123


def test_asymmetric_2d_rgb_zyx_and_xyz(qapp):
    rgb = np.zeros((17, 29, 3), dtype=np.uint8)
    rgb[3, 19] = [10, 200, 30]
    img = PySMILI.image_from_numpy(rgb, axis_order="zyx")
    assert int(img.getActualNumberOfDimensions()) == 2
    assert int(img.numberOfComponents()) == 3
    assert np.array_equal(img.to_numpy(axis_order="zyx"), rgb)

    rgb_xyz = np.transpose(rgb, (1, 0, 2)).copy()
    img_xyz = PySMILI.image_from_numpy(rgb_xyz, axis_order="xyz")
    assert int(img_xyz.getActualNumberOfDimensions()) == 2
    assert int(img_xyz.numberOfComponents()) == 3
    assert np.array_equal(img_xyz.to_numpy(axis_order="xyz"), rgb_xyz)
    assert img_xyz.to_numpy(axis_order="zyx")[3, 19, 1] == 200


def test_bool_and_explicit_rgb_disambiguation(qapp):
    # A 3D bool mask with last dim 3 must stay 3D single-component
    bmask = np.zeros((5, 4, 3), dtype=np.bool_)
    bmask[2, 1, 2] = True
    img_b = PySMILI.image_from_numpy(bmask)
    assert int(img_b.numberOfComponents()) == 1
    assert int(img_b.getActualNumberOfDimensions()) == 3
    assert img_b.to_numpy().shape == (5, 4, 3)

    # Explicit rgb=False forces narrow uint8 (5, 4, 3) to be treated as 3D scalar
    slab = np.arange(5 * 4 * 3, dtype=np.uint8).reshape((5, 4, 3))
    img_s = PySMILI.image_from_numpy(slab, rgb=False)
    assert int(img_s.numberOfComponents()) == 1
    assert int(img_s.getActualNumberOfDimensions()) == 3
    assert np.array_equal(img_s.to_numpy(), slab)


def test_asymmetric_3d_axis_orders(qapp, synthetic_volume_3d):
    img = PySMILI.image_from_numpy(synthetic_volume_3d, axis_order="zyx")
    out_zyx = img.to_numpy(axis_order="zyx")
    out_xyz = img.to_numpy(axis_order="xyz")
    assert out_zyx.shape == (6, 8, 10)
    assert out_xyz.shape == (10, 8, 6)
    assert out_zyx[5, 2, 7] == 42.5
    assert out_xyz[7, 2, 5] == 42.5
    assert np.array_equal(out_zyx, synthetic_volume_3d)

    img_from_xyz = PySMILI.image_from_numpy(out_xyz, axis_order="xyz")
    assert np.array_equal(img_from_xyz.to_numpy(axis_order="zyx"), synthetic_volume_3d)


def test_4d_multicomponent_dti(qapp):
    arr = np.arange(4 * 6 * 8 * 6, dtype=np.float32).reshape((4, 6, 8, 6))
    arr[3, 5, 7, 4] = -12.25
    img = PySMILI.image_from_numpy(arr)
    assert img.isVectorImage()
    assert int(img.numberOfComponents()) == 6
    out = img.to_numpy()
    assert out.shape == (4, 6, 8, 6)
    assert np.array_equal(out, arr)


def test_4d_int32_warns_on_float32_cast(qapp):
    arr = np.arange(2 * 3 * 4 * 2, dtype=np.int32).reshape((2, 3, 4, 2))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        img = PySMILI.image_from_numpy(arr)
    assert any(issubclass(w.category, UserWarning) for w in caught)
    assert img.to_numpy().dtype == np.float32


def test_non_contiguous_views_and_endianness(qapp):
    base = np.arange(12 * 15 * 14, dtype=np.float32).reshape((12, 15, 14))
    views = [
        np.asfortranarray(base[:6, :8, :10]),
        base[::2, 1::3, ::2],
        base[:6, :8, :10][::-1, :, ::-1],
        base[:6, :8, :10].transpose(2, 0, 1),
        base[:6, :8, :10].astype(">f4"),
    ]
    for view in views:
        img = PySMILI.image_from_numpy(view)
        assert np.array_equal(img.to_numpy(), np.asarray(view, dtype=np.float32))


def test_memory_ownership_after_source_deleted(qapp):
    arr = np.arange(8 * 10 * 12, dtype=np.float32).reshape((8, 10, 12)) + 1.5
    expected = arr.copy()
    img = PySMILI.image_from_numpy(arr)
    del arr
    gc.collect()
    # Allocate overwriting memory
    _noise = [np.full((8, 10, 12), -999.0, dtype=np.float32) for _ in range(8)]
    assert np.array_equal(img.to_numpy(), expected)
    del _noise


def test_backward_compat_setdata_wrapper(qapp, synthetic_volume_3d):
    img = PySMILI.milxQtImage()
    img.setData(synthetic_volume_3d, spacing=(1.0, 2.0, 3.0))
    assert np.array_equal(img.to_numpy(), synthetic_volume_3d)
    assert img.spacing() == [1.0, 2.0, 3.0]

    # Legacy 1D raveled form
    img1d = PySMILI.milxQtImage()
    img1d.setData(synthetic_volume_3d.ravel(), 10, 8, 6, 1.5)
    assert np.array_equal(img1d.to_numpy(), synthetic_volume_3d)
    assert img1d.spacing() == [1.5, 1.5, 1.5]

    with pytest.raises(TypeError):
        img.setData(synthetic_volume_3d, 10, 8, 6)


def test_invalid_inputs_raise_cleanly(qapp):
    with pytest.raises(ValueError):
        PySMILI.image_from_numpy(np.array(1.0, dtype=np.float32))
    with pytest.raises(ValueError):
        PySMILI.image_from_numpy(np.zeros((2, 2, 2, 2, 2), dtype=np.float32))
    with pytest.raises(ValueError):
        PySMILI.image_from_numpy(np.zeros((0, 4, 4), dtype=np.float32))
    with pytest.raises(TypeError):
        PySMILI.image_from_numpy(np.zeros((4, 4, 4), dtype=np.complex64))
    with pytest.raises(TypeError):
        PySMILI.image_from_numpy(np.zeros((4, 4, 4), dtype=np.float64), allow_cast=False)
    with pytest.raises(ValueError):
        PySMILI.image_from_numpy(np.zeros((4, 4, 4), dtype=np.float32), spacing=(1.0, -1.0, 1.0))
    with pytest.raises(ValueError):
        PySMILI.image_from_numpy(np.zeros((4, 4, 4), dtype=np.float32), axis_order="bad")
    with pytest.raises(ValueError):
        PySMILI.image_from_numpy(np.zeros((4, 4, 4), dtype=np.float32), direction=np.zeros((3, 3)))
