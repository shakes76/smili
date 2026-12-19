# =========================================================================
#   The Software is copyright (c) Commonwealth Scientific and Industrial
#   Research Organisation (CSIRO), ABN 41 687 119 230.
#   Licensed under the CSIRO BSD 3-Clause License.
# =========================================================================
"""Idiomatic NumPy, pathlib, and optional native VTK bridges for PySMILI."""

from __future__ import annotations

import os
import warnings
from typing import Any

import numpy as np
from PySide6.QtCore import QByteArray

from ._pysmili import milxQtFile, milxQtImage, milxQtModel

_SCALAR_TYPE_TO_DTYPE: dict[str, np.dtype[Any]] = {
    "uint8": np.dtype(np.uint8),
    "int8": np.dtype(np.int8),
    "int16": np.dtype(np.int16),
    "uint16": np.dtype(np.uint16),
    "int32": np.dtype(np.int32),
    "uint32": np.dtype(np.uint32),
    "float32": np.dtype(np.float32),
    "float64": np.dtype(np.float64),
}

_IMAGE_NATIVE_DTYPES: dict[np.dtype[Any], str] = {
    np.dtype(np.uint8): "uint8",
    np.dtype(np.int32): "int32",
    np.dtype(np.float32): "float32",
}

_IMAGE_CAST_MAP: dict[np.dtype[Any], tuple[str, np.dtype[Any], bool]] = {
    # source dtype -> (cpp_type_name, target_dtype, lossy)
    np.dtype(np.bool_): ("uint8", np.dtype(np.uint8), False),
    np.dtype(np.int8): ("int32", np.dtype(np.int32), False),
    np.dtype(np.int16): ("int32", np.dtype(np.int32), False),
    np.dtype(np.uint16): ("int32", np.dtype(np.int32), False),
    np.dtype(np.uint32): ("float32", np.dtype(np.float32), True),
    np.dtype(np.int64): ("float32", np.dtype(np.float32), True),
    np.dtype(np.uint64): ("float32", np.dtype(np.float32), True),
    np.dtype(np.float16): ("float32", np.dtype(np.float32), False),
    np.dtype(np.float64): ("float32", np.dtype(np.float32), True),
}

_MODEL_SCALAR_CAST_MAP: dict[np.dtype[Any], tuple[str, np.dtype[Any]]] = {
    np.dtype(np.uint8): ("uint8", np.dtype(np.uint8)),
    np.dtype(np.bool_): ("uint8", np.dtype(np.uint8)),
    np.dtype(np.int8): ("int32", np.dtype(np.int32)),
    np.dtype(np.int16): ("int32", np.dtype(np.int32)),
    np.dtype(np.uint16): ("int32", np.dtype(np.int32)),
    np.dtype(np.int32): ("int32", np.dtype(np.int32)),
    np.dtype(np.float32): ("float32", np.dtype(np.float32)),
    np.dtype(np.float16): ("float32", np.dtype(np.float32)),
    np.dtype(np.float64): ("float64", np.dtype(np.float64)),
    np.dtype(np.uint32): ("float64", np.dtype(np.float64)),
    np.dtype(np.int64): ("float64", np.dtype(np.float64)),
    np.dtype(np.uint64): ("float64", np.dtype(np.float64)),
}


def _normalize_axis_order(axis_order: str) -> str:
    norm = axis_order.strip().lower()
    if norm not in ("zyx", "xyz"):
        raise ValueError(f"axis_order must be 'zyx' or 'xyz', got {axis_order!r}")
    return norm


def _normalize_vec3(
    value: float | tuple[float, ...] | list[float] | np.ndarray | None,
    *,
    name: str,
    default: tuple[float, float, float],
    require_positive: bool = False,
) -> list[float]:
    if value is None:
        return list(default)
    if np.isscalar(value):
        if isinstance(value, (str, bytes, bool, np.bool_)):
            raise TypeError(f"{name} must be numeric, got {type(value).__name__}")
        v = float(value)
        if not np.isfinite(v):
            raise ValueError(f"{name} must be finite, got {value!r}")
        if require_positive and v <= 0.0:
            raise ValueError(f"{name} must be positive, got {v!r}")
        return [v, v, v]
    arr = np.asarray(value, dtype=np.float64)
    if arr.ndim != 1 or arr.size not in (2, 3):
        raise ValueError(f"{name} must be a scalar or 2-/3-element sequence, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must contain only finite values")
    if require_positive and np.any(arr <= 0.0):
        raise ValueError(f"{name} must contain only positive values, got {value!r}")
    if arr.size == 2:
        return [float(arr[0]), float(arr[1]), float(default[2])]
    return [float(arr[0]), float(arr[1]), float(arr[2])]


def _normalize_direction(direction: np.ndarray | list[float] | tuple[float, ...] | None) -> list[float]:
    if direction is None:
        return [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
    arr = np.asarray(direction, dtype=np.float64)
    if arr.shape == (9,):
        arr = arr.reshape((3, 3))
    elif arr.shape != (3, 3):
        raise ValueError(f"direction must have shape (3, 3) or (9,), got {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError("direction matrix must contain only finite values")
    if abs(float(np.linalg.det(arr))) < 1e-12:
        raise ValueError("direction matrix must be non-singular")
    return [float(v) for v in arr.ravel(order="C")]


def _to_qbytearray(arr: np.ndarray) -> QByteArray:
    c_arr = np.ascontiguousarray(arr)
    return QByteArray(c_arr.tobytes(order="C"))


def _parse_vtk_address(vtk_obj: Any, expected_class: str) -> int:
    if vtk_obj is None:
        raise ValueError(f"Expected a VTK {expected_class} instance, got None")
    if not hasattr(vtk_obj, "GetAddressAsString"):
        raise TypeError(
            f"Expected a native VTK object with GetAddressAsString(), got {type(vtk_obj).__name__}"
        )
    if hasattr(vtk_obj, "IsA") and not vtk_obj.IsA(expected_class):
        raise TypeError(
            f"Expected a VTK {expected_class} instance, got {type(vtk_obj).__name__}"
        )
    addr_str = vtk_obj.GetAddressAsString(expected_class)
    if "=" in addr_str:
        addr_str = addr_str.split("=", 1)[1]
    addr_str = addr_str.strip()
    if addr_str.lower() in ("(nil)", "(null)", "0x0", "0", ""):
        raise ValueError(f"VTK object returned null address for {expected_class}")
    try:
        addr = int(addr_str, 16)
    except ValueError as exc:
        raise ValueError(
            f"Could not parse VTK address string {addr_str!r} for {expected_class}"
        ) from exc
    if addr == 0:
        raise ValueError(f"VTK object returned null address for {expected_class}")
    return addr


def image_from_numpy(
    array: np.ndarray,
    *,
    spacing: float | tuple[float, ...] | list[float] | np.ndarray | None = None,
    origin: tuple[float, float, float] | list[float] | np.ndarray | None = (0.0, 0.0, 0.0),
    direction: np.ndarray | list[float] | tuple[float, ...] | None = None,
    axis_order: str = "zyx",
    rgb: bool | None = None,
    flip_y: bool = True,
    allow_cast: bool = True,
    target: milxQtImage | None = None,
) -> milxQtImage:
    """Import a 2D, 2D RGB, 3D, or 4D multi-component NumPy array into a milxQtImage.

    Parameters
    ----------
    array:
        NumPy array (channels-last; channels-first CHW is not supported):
        - ``(Ny, Nx)`` for 2D scalar images
        - ``(Ny, Nx, 3)`` ``uint8`` for 2D RGB images (or pass ``rgb=True`` / ``rgb=False``
          to disambiguate 2D RGB vs a narrow 3-voxel 3D slab)
        - ``(Nz, Ny, Nx)`` for 3D scalar volumes (when ``axis_order='zyx'``)
        - ``(Nz, Ny, Nx, C)`` for 3D multi-component/RGB/DTI volumes (note: ``C=1`` is stored
          as a 3D scalar image and exports as ``(Nz, Ny, Nx)``)
    axis_order:
        ``'zyx'`` (default, matches ITK/SimpleITK/VTK-NumPy memory layout) or
        ``'xyz'`` (spatial axes transposed to ``(Nx, Ny)`` / ``(Nx, Ny, Nz)``).
    rgb:
        Explicitly treat a 3D ``(H, W, 3)`` ``uint8`` array as 2D RGB (``True``) or a 3D
        scalar volume (``False``). Default ``None`` auto-detects ``uint8`` shape ``(..., 3)``.
    spacing, origin, direction:
        Optional physical geometry in ``(x, y, z)`` order and 3x3 row-major matrix.
    """
    order = _normalize_axis_order(axis_order)
    arr = np.asarray(array)
    if arr.size == 0:
        raise ValueError("Input image array must be non-empty")
    if arr.ndim not in (2, 3, 4):
        raise ValueError(f"Image array must be 2D, 3D, or 4D, got {arr.ndim}D with shape {arr.shape}")

    # Normalize endianness and dtype
    native_dtype = arr.dtype.newbyteorder("=")
    if native_dtype in (np.dtype(np.complex64), np.dtype(np.complex128)) or native_dtype.kind in (
        "O",
        "U",
        "S",
        "V",
        "M",
        "m",
    ):
        raise TypeError(f"Unsupported image dtype: {arr.dtype}")

    if native_dtype in _IMAGE_NATIVE_DTYPES:
        cpp_type = _IMAGE_NATIVE_DTYPES[native_dtype]
        target_dtype = native_dtype
    elif native_dtype in _IMAGE_CAST_MAP:
        if not allow_cast:
            raise TypeError(
                f"Dtype {arr.dtype} is not natively supported by milxQtImage "
                f"(supported: uint8, int32, float32). Pass allow_cast=True to convert."
            )
        cpp_type, target_dtype, lossy = _IMAGE_CAST_MAP[native_dtype]
        if lossy:
            warnings.warn(
                f"Casting image array from {arr.dtype} to {target_dtype} for milxQtImage.",
                UserWarning,
                stacklevel=2,
            )
    else:
        raise TypeError(f"Unsupported image dtype: {arr.dtype}")

    # Determine (sizeZ, sizeY, sizeX, numComponents, actualDims)
    if arr.ndim == 2:
        actual_dims = 2
        if order == "xyz":
            arr_zyx = np.transpose(arr, (1, 0))[None, :, :]
        else:
            arr_zyx = arr[None, :, :]
        size_z, size_y, size_x = arr_zyx.shape
        num_components = 1
    elif arr.ndim == 3:
        is_auto_rgb = (rgb is None) and (native_dtype == np.dtype(np.uint8)) and (arr.shape[2] == 3)
        if rgb is True:
            if arr.shape[2] != 3 or native_dtype != np.dtype(np.uint8):
                raise ValueError(
                    f"rgb=True requires shape (H, W, 3) and dtype uint8, got shape {arr.shape}, dtype {arr.dtype}"
                )
            treat_as_rgb = True
        elif rgb is False:
            treat_as_rgb = False
        else:
            treat_as_rgb = is_auto_rgb

        if treat_as_rgb:
            actual_dims = 2
            if order == "xyz":
                arr_zyx = np.transpose(arr, (1, 0, 2))[None, :, :, :]
            else:
                arr_zyx = arr[None, :, :, :]
            size_z, size_y, size_x, num_components = arr_zyx.shape
        else:
            actual_dims = 3
            if order == "xyz":
                arr_zyx = np.transpose(arr, (2, 1, 0))
            else:
                arr_zyx = arr
            size_z, size_y, size_x = arr_zyx.shape
            num_components = 1
    else:  # arr.ndim == 4
        actual_dims = 3
        if order == "xyz":
            arr_zyx = np.transpose(arr, (2, 1, 0, 3))
        else:
            arr_zyx = arr
        size_z, size_y, size_x, num_components = arr_zyx.shape

    if num_components < 1:
        raise ValueError(f"num_components must be >= 1, got {num_components}")

    # Multi-component non-RGB images are stored as ITK VectorImage<float, 3>
    if num_components > 1 and not (cpp_type == "uint8" and num_components == 3):
        if not allow_cast and cpp_type != "float32":
            raise TypeError(
                f"Multi-component images ({num_components} comps) require float32; got {arr.dtype}"
            )
        if cpp_type != "float32":
            warnings.warn(
                f"Casting multi-component image ({num_components} comps) from {arr.dtype} "
                f"to float32 for ITK VectorImage storage.",
                UserWarning,
                stacklevel=2,
            )
        cpp_type = "float32"
        target_dtype = np.dtype(np.float32)

    sp = _normalize_vec3(spacing, name="spacing", default=(1.0, 1.0, 1.0), require_positive=True)
    org = _normalize_vec3(origin, name="origin", default=(0.0, 0.0, 0.0))
    dir_flat = _normalize_direction(direction)

    arr_c = np.ascontiguousarray(arr_zyx, dtype=target_dtype)
    qbytes = _to_qbytearray(arr_c)

    img = target if target is not None else milxQtImage()
    ok = img.setImageBuffer(
        qbytes,
        int(size_x),
        int(size_y),
        int(size_z),
        int(num_components),
        cpp_type,
        sp,
        org,
        dir_flat,
        bool(flip_y),
        int(actual_dims),
    )
    if not ok:
        raise RuntimeError("milxQtImage.setImageBuffer() failed")
    return img


def image_to_numpy(
    image: milxQtImage,
    *,
    axis_order: str = "zyx",
    display_space: bool = False,
    return_meta: bool = False,
) -> np.ndarray | tuple[np.ndarray, dict[str, Any]]:
    """Export a milxQtImage to a NumPy array (plus optional geometry metadata dict)."""
    if image is None:
        raise ValueError("image must not be None")
    order = _normalize_axis_order(axis_order)

    stype = image.scalarType()
    if stype not in _SCALAR_TYPE_TO_DTYPE:
        raise RuntimeError(f"Unsupported or unloaded image scalarType: {stype!r}")
    dtype = _SCALAR_TYPE_TO_DTYPE[stype]
    num_comps = int(image.numberOfComponents())
    dims_xyz = image.shape() if display_space else image.nativeShape()
    if len(dims_xyz) != 3 or any(d <= 0 for d in dims_xyz):
        raise RuntimeError(f"Invalid image dimensions: {dims_xyz!r}")
    size_x, size_y, size_z = (int(dims_xyz[0]), int(dims_xyz[1]), int(dims_xyz[2]))

    raw = image.getImageBuffer(bool(display_space))
    arr = np.frombuffer(bytes(raw), dtype=dtype).copy()
    expected = size_x * size_y * size_z * num_comps
    if arr.size != expected:
        raise RuntimeError(
            f"Image buffer element count mismatch: got {arr.size}, expected {expected} "
            f"for shape {(size_z, size_y, size_x, num_comps)} ({stype})"
        )

    actual_dims = int(image.getActualNumberOfDimensions())
    if num_comps > 1:
        arr = arr.reshape((size_z, size_y, size_x, num_comps))
        if order == "xyz":
            arr = np.transpose(arr, (2, 1, 0, 3)).copy()
        if actual_dims == 2 and size_z == 1:
            arr = arr[0] if order == "zyx" else arr[:, :, 0, :]
    else:
        arr = arr.reshape((size_z, size_y, size_x))
        if order == "xyz":
            arr = np.transpose(arr, (2, 1, 0)).copy()
        if actual_dims == 2 and size_z == 1:
            arr = arr[0] if order == "zyx" else arr[:, :, 0]

    if return_meta:
        if display_space and not image.isVTKImage():
            warnings.warn(
                "display_space=True returns display-space voxels, while spacing/origin/direction "
                "in meta reflect the native ITK image geometry (always in (x, y, z) order).",
                UserWarning,
                stacklevel=2,
            )
        meta = {
            "spacing": tuple(float(v) for v in image.spacing()),
            "origin": tuple(float(v) for v in image.origin()),
            "direction": np.array(image.direction(), dtype=np.float64).reshape((3, 3)),
            "axis_order": order,
            "scalar_type": stype,
            "num_components": num_comps,
            "actual_dimensions": actual_dims,
            "display_space": bool(display_space),
        }
        return arr, meta
    return arr


def model_from_numpy(
    points: np.ndarray,
    *,
    faces: np.ndarray | None = None,
    point_scalars: np.ndarray | None = None,
    scalar_name: str = "Scalars",
    target: milxQtModel | None = None,
) -> milxQtModel:
    """Import a NumPy point cloud ``(N, 3)`` (and optional faces/scalars) into a milxQtModel."""
    pts = np.asarray(points)
    if pts.ndim != 2 or pts.shape[1] != 3:
        raise ValueError(f"points must have shape (N, 3), got {pts.shape}")
    if pts.dtype.kind not in ("f", "i", "u", "b"):
        raise TypeError(f"Unsupported points dtype: {pts.dtype}")

    pts_native_dtype = pts.dtype.newbyteorder("=")
    pts_dtype = (
        np.dtype(np.float32) if pts_native_dtype == np.dtype(np.float32) else np.dtype(np.float64)
    )
    pts_cpp_type = "float32" if pts_dtype == np.dtype(np.float32) else "float64"
    pts_c = np.ascontiguousarray(pts, dtype=pts_dtype)
    if not np.all(np.isfinite(pts_c)):
        raise ValueError("points must contain only finite values")

    model = target if target is not None else milxQtModel()
    if not model.setPointsBuffer(_to_qbytearray(pts_c), int(pts_c.shape[0]), pts_cpp_type):
        raise RuntimeError("milxQtModel.setPointsBuffer() failed")

    if faces is not None:
        f_arr = np.asarray(faces)
        if f_arr.ndim != 2 or f_arr.shape[1] < 3:
            raise ValueError(f"faces must have shape (M, K) with K >= 3, got {f_arr.shape}")
        if f_arr.dtype.kind not in ("i", "u"):
            raise TypeError(f"faces must have integer dtype, got {f_arr.dtype}")
        f_c = np.ascontiguousarray(f_arr, dtype=np.int64)
        if f_c.size > 0 and (int(f_c.min()) < 0 or int(f_c.max()) >= int(pts_c.shape[0])):
            raise ValueError("faces contain vertex indices out of bounds for points")
        if not model.setPolysBuffer(_to_qbytearray(f_c), int(f_c.shape[0]), int(f_c.shape[1]), "int64"):
            raise RuntimeError("milxQtModel.setPolysBuffer() failed")

    if point_scalars is not None:
        sc = np.asarray(point_scalars)
        if sc.ndim == 1:
            num_tuples, num_comps = sc.shape[0], 1
        elif sc.ndim == 2:
            num_tuples, num_comps = sc.shape
        else:
            raise ValueError(f"point_scalars must be 1D (N,) or 2D (N, C), got shape {sc.shape}")
        if num_tuples != pts_c.shape[0]:
            raise ValueError(
                f"point_scalars length ({num_tuples}) must match number of points ({pts_c.shape[0]})"
            )
        sc_native = sc.dtype.newbyteorder("=")
        if sc_native not in _MODEL_SCALAR_CAST_MAP:
            raise TypeError(f"Unsupported point_scalars dtype: {sc.dtype}")
        sc_cpp_type, sc_dtype = _MODEL_SCALAR_CAST_MAP[sc_native]
        sc_c = np.ascontiguousarray(sc, dtype=sc_dtype)
        if not model.setPointScalarsBuffer(
            _to_qbytearray(sc_c), int(num_tuples), int(num_comps), sc_cpp_type, str(scalar_name)
        ):
            raise RuntimeError("milxQtModel.setPointScalarsBuffer() failed")

    return model


def model_to_numpy(
    model: milxQtModel,
    *,
    return_dict: bool = False,
    scalar_name: str = "",
) -> np.ndarray | dict[str, np.ndarray | None]:
    """Export a milxQtModel's points (and optionally faces & point scalars) to NumPy."""
    if model is None:
        raise ValueError("model must not be None")

    num_pts = int(model.GetNumberOfPoints())
    if num_pts > 0:
        pts_raw = model.getPointsBuffer("float64")
        pts = np.frombuffer(bytes(pts_raw), dtype=np.float64).copy().reshape((num_pts, 3))
    else:
        pts = np.empty((0, 3), dtype=np.float64)

    if not return_dict:
        return pts

    num_polys = int(model.numberOfPolys())
    vpc = int(model.polysVertsPerCell())
    if num_polys > 0 and vpc > 0:
        poly_raw = model.getPolysBuffer()
        faces: np.ndarray | None = (
            np.frombuffer(bytes(poly_raw), dtype=np.int64).copy().reshape((num_polys, vpc))
        )
    elif num_polys == 0:
        faces = np.empty((0, 3), dtype=np.int64)
    else:
        faces = None  # mixed polygon cell sizes

    sc_type = model.pointScalarsType(scalar_name)
    sc_comps = int(model.pointScalarsComponents(scalar_name))
    scalars: np.ndarray | None = None
    if sc_type in _SCALAR_TYPE_TO_DTYPE and sc_comps > 0 and num_pts > 0:
        sc_raw = model.getPointScalarsBuffer(scalar_name)
        sc_arr = np.frombuffer(bytes(sc_raw), dtype=_SCALAR_TYPE_TO_DTYPE[sc_type]).copy()
        scalars = sc_arr.reshape((num_pts,)) if sc_comps == 1 else sc_arr.reshape((num_pts, sc_comps))
    elif sc_type and sc_comps > 0 and num_pts > 0:
        warnings.warn(
            f"Unsupported point scalars dtype {sc_type!r}; returning scalars=None.",
            UserWarning,
            stacklevel=2,
        )

    return {"points": pts, "faces": faces, "scalars": scalars}


def image_from_vtk(vtk_img: Any, *, target: milxQtImage | None = None) -> milxQtImage:
    """Import a native Python vtk/vtkmodules vtkImageData via pointer-address bridge.

    Requires ``vtkmodules`` and ``libmilx-Qt`` to be loaded against the same VTK ABI/libraries.
    """
    addr = _parse_vtk_address(vtk_img, "vtkImageData")
    img = target if target is not None else milxQtImage()
    if not img.setVTKImageFromAddress(addr):
        raise RuntimeError("milxQtImage.setVTKImageFromAddress() failed")
    dims = vtk_img.GetDimensions()
    if len(dims) == 3 and dims[2] == 1:
        img.setActualNumberOfDimensions(2)
    else:
        img.setActualNumberOfDimensions(3)
    return img


def image_to_vtk(image: milxQtImage) -> Any:
    """Export a deep-copied native Python vtkmodules vtkImageData from a milxQtImage.

    Note: exports the VTK display-space ``imageData`` (which may be Y-flipped for ITK-backed
    images and requires ``generateImage()`` to have been called first). Use
    ``image_to_numpy()`` to access native ITK voxel data directly.
    Requires ``vtkmodules`` and ``libmilx-Qt`` to share the same VTK ABI/libraries.
    """
    if image is None:
        raise ValueError("image must not be None")
    from vtkmodules.vtkCommonDataModel import vtkImageData

    addr = int(image.vtkImageAddress())
    if addr == 0:
        raise RuntimeError("milxQtImage has no backing vtkImageData")
    borrowed = vtkImageData(f"_{addr:016x}_p_vtkImageData")
    if borrowed.GetNumberOfPoints() == 0 or any(d <= 0 for d in borrowed.GetDimensions()):
        raise RuntimeError(
            "milxQtImage display-space vtkImageData is empty; call generateImage() first "
            "or use image_to_numpy() for native ITK data."
        )
    out = vtkImageData()
    out.DeepCopy(borrowed)
    return out


def model_from_vtk(vtk_pd: Any, *, target: milxQtModel | None = None) -> milxQtModel:
    """Import a native Python vtk/vtkmodules vtkPolyData via pointer-address bridge.

    Requires ``vtkmodules`` and ``libmilx-Qt`` to share the same VTK ABI/libraries.
    """
    addr = _parse_vtk_address(vtk_pd, "vtkPolyData")
    model = target if target is not None else milxQtModel()
    if not model.setVTKPolyDataFromAddress(addr):
        raise RuntimeError("milxQtModel.setVTKPolyDataFromAddress() failed")
    return model


def model_to_vtk(model: milxQtModel) -> Any:
    """Export a deep-copied native Python vtkmodules vtkPolyData from a milxQtModel.

    Requires ``vtkmodules`` and ``libmilx-Qt`` to share the same VTK ABI/libraries.
    """
    if model is None:
        raise ValueError("model must not be None")
    from vtkmodules.vtkCommonDataModel import vtkPolyData

    addr = int(model.vtkPolyDataAddress())
    if addr == 0:
        raise RuntimeError("milxQtModel has no backing vtkPolyData")
    borrowed = vtkPolyData(f"_{addr:016x}_p_vtkPolyData")
    out = vtkPolyData()
    out.DeepCopy(borrowed)
    return out


def read_image(path: str | os.PathLike[str], *, target: milxQtImage | None = None) -> milxQtImage:
    """Open an image file into a milxQtImage, accepting str or pathlib.Path."""
    fpath = os.fspath(path)
    if not os.path.exists(fpath):
        raise FileNotFoundError(f"Image file not found: {fpath}")
    io = milxQtFile()
    img = target if target is not None else milxQtImage()
    if not io.openImage(fpath, img):
        raise RuntimeError(f"Failed to read image: {fpath}")
    return img


def write_image(path: str | os.PathLike[str], image: milxQtImage) -> None:
    """Write a milxQtImage to disk, accepting str or pathlib.Path."""
    fpath = os.fspath(path)
    io = milxQtFile()
    if not io.saveImage(fpath, image):
        raise RuntimeError(f"Failed to write image: {fpath}")


def read_model(path: str | os.PathLike[str], *, target: milxQtModel | None = None) -> milxQtModel:
    """Open a mesh/model file into a milxQtModel, accepting str or pathlib.Path."""
    fpath = os.fspath(path)
    if not os.path.exists(fpath):
        raise FileNotFoundError(f"Model file not found: {fpath}")
    io = milxQtFile()
    model = target if target is not None else milxQtModel()
    if not io.openModel(fpath, model):
        raise RuntimeError(f"Failed to read model: {fpath}")
    return model


def write_model(path: str | os.PathLike[str], model: milxQtModel, *, binary: bool = True) -> None:
    """Write a milxQtModel to disk, accepting str or pathlib.Path."""
    fpath = os.fspath(path)
    io = milxQtFile()
    if not io.saveModel(fpath, model, bool(binary)):
        raise RuntimeError(f"Failed to write model: {fpath}")


def _attach_methods() -> None:
    """Attach ergonomic NumPy convenience methods and backward-compatible wrappers (idempotent)."""
    if getattr(milxQtImage, "_pysmili_bridge_attached", False):
        return

    orig_image_set_data = milxQtImage.setData
    orig_model_set_input = milxQtModel.SetInput

    def _img_from_numpy(self: milxQtImage, array: np.ndarray, **kwargs: Any) -> milxQtImage:
        return image_from_numpy(array, target=self, **kwargs)

    def _img_to_numpy(self: milxQtImage, **kwargs: Any) -> Any:
        return image_to_numpy(self, **kwargs)

    def _img_set_data_compat(self: milxQtImage, data: Any, *args: Any, **kwargs: Any) -> Any:
        """Assign image data from a NumPy array (2D/3D/4D or 1D with dims) or C++ overload."""
        if isinstance(data, np.ndarray):
            if data.ndim >= 2:
                if args:
                    raise TypeError(
                        "Pass spacing/origin/direction/axis_order as keyword arguments when "
                        "calling setData() with a multi-dimensional NumPy array."
                    )
                image_from_numpy(data, target=self, **kwargs)
                return None
            if len(args) >= 3:
                width, height, depth = int(args[0]), int(args[1]), int(args[2])
                spacing = float(args[3]) if len(args) >= 4 else float(kwargs.get("spacing", 1.0))
                if width <= 0 or height <= 0 or depth <= 0:
                    raise ValueError("Image dimensions must be positive")
                if data.size != width * height * depth:
                    raise ValueError(
                        f"Array size ({data.size}) does not match dimensions ({width}x{height}x{depth})"
                    )
                reshaped = data.reshape((depth, height, width))
                image_from_numpy(
                    reshaped,
                    spacing=spacing,
                    axis_order=kwargs.get("axis_order", "zyx"),
                    target=self,
                )
                return None
        return orig_image_set_data(self, data, *args, **kwargs)

    def _mdl_from_numpy(self: milxQtModel, points: np.ndarray, **kwargs: Any) -> milxQtModel:
        return model_from_numpy(points, target=self, **kwargs)

    def _mdl_to_numpy(self: milxQtModel, **kwargs: Any) -> Any:
        return model_to_numpy(self, **kwargs)

    def _mdl_set_input_compat(self: milxQtModel, data: Any, *args: Any, **kwargs: Any) -> Any:
        """Assign point coordinates from a NumPy array ((N, 3) or 1D raveled) or C++ overload."""
        if isinstance(data, np.ndarray) and not args:
            if data.ndim == 2:
                model_from_numpy(data, target=self, **kwargs)
                return None
            if data.ndim == 1:
                if data.size % 3 != 0:
                    raise ValueError(f"1D points array length must be divisible by 3, got {data.size}")
                model_from_numpy(data.reshape((-1, 3)), target=self, **kwargs)
                return None
        return orig_model_set_input(self, data, *args, **kwargs)

    milxQtImage.from_numpy = _img_from_numpy
    milxQtImage.to_numpy = _img_to_numpy
    milxQtImage.setData = _img_set_data_compat
    milxQtImage._pysmili_bridge_attached = True

    milxQtModel.from_numpy = _mdl_from_numpy
    milxQtModel.to_numpy = _mdl_to_numpy
    milxQtModel.SetInput = _mdl_set_input_compat
    milxQtModel._pysmili_bridge_attached = True


__all__ = [
    "image_from_numpy",
    "image_from_vtk",
    "image_to_numpy",
    "image_to_vtk",
    "model_from_numpy",
    "model_from_vtk",
    "model_to_numpy",
    "model_to_vtk",
    "read_image",
    "read_model",
    "write_image",
    "write_model",
]
