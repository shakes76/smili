# Phase 6: Cross-Platform Shiboken6 (`PySMILI`) Python Bindings

**Date**: 2026-12-19  
**Branch**: `topic-python-bindings`  
**Base Commit**: `7bf5fd0` (`topic-review`)  
**Commits**: `171cf71`, `3ce5802`, `1a31eb1`, `35bfc8e`  
**Reviewers**:
- **Qt C++ & Shiboken6 Developer (`qt-cpp-developer`)** — C++, CMake, Shiboken6 typesystem, symbol linkage, ownership, and `HANDOVER.md` §5 invariants (**APPROVED**)
- **NumPy & Scientific Python Developer (`numpy-python-developer`)** — NumPy/VTK/Qt facade ergonomics, NumPy 2.x & Python 3.10–3.14 safety, headless pytest suite, and CTest portability (**Signed off — zero blockers**)

---

## 1. Scope & Architectural Decisions

- **Direct Shiboken6 wrapping of VTK data classes was dropped**: `vtkImageData`, `vtkPolyData`, `vtkPoints`, and `vtkPointSet` are no longer wrapped as `<object-type>` entries in `typesystem_pyside6_smili.xml`. This eliminates VTK minor-version breakage (9.6 -> 9.7), protected-destructor / refcount double-free hazards, and incompatibility with native Python `vtk` / `vtkmodules` / `pyvista`. Only `QVTKOpenGLNativeWidget` remains wrapped (required Qt base class of `milxQtWindow`).
- **Two-layer zero-ABI-coupling bridge**:
  1. **C++ / Shiboken6 layer**: Typed `QByteArray`-backed buffer and metadata bridges on `milxQtImage`, `milxQtModel`, and `milxQtPlot` (no NumPy C-API header coupling), plus optional pointer-address bridges (`setVTKImageFromAddress` / `vtkImageAddress`, `setVTKPolyDataFromAddress` / `vtkPolyDataAddress`) for native `vtkmodules` interoperability.
  2. **Python facade (`PySMILI/numpy_bridge.py` + `PySMILI/__init__.py`)**: Idiomatic NumPy 2D / 2D-RGB / 3D / 4D-DTI image API, `(N, 3)` mesh/point-cloud/scalar API, `pathlib.Path` I/O helpers, `init_opengl()` / `ensure_qapp()` bootstrap, and lazy `vtkmodules` interop.
- **Out of scope**: `plugin/python` (`PythonQt` scripting console plugin, `BUILD_PYTHON_PLUGIN=OFF`) remains deferred.

---

## 2. Verified Toolchain & Dependencies

### Arch Linux (Verified Host Environment)
| Component | Version | Notes |
| :--- | :--- | :--- |
| **OS / Compiler** | Arch Linux, GCC, CMake 3.20+, C++17 | Build in `build/` (`Release`) |
| **Qt** | `6.12.1` | System `/usr/lib/libQt6*.so.6` |
| **VTK** | `9.7.2` | With native Python `vtk` / `vtkmodules` |
| **ITK** | `5.4.8` | `/usr/lib/cmake/ITK-5.4` |
| **Python / NumPy** | `3.14.10` / `2.5.5` | System Python |
| **PySide6 / Shiboken6** | `6.12.1-1` | `pyside6`, `shiboken6`, `shiboken6-generator`, `pyside6-tools` |
| **Testing** | `pytest 9.2.0` + `xvfb-run` | `python-pytest`, `xorg-server-xvfb` |

Install on Arch Linux:
```bash
sudo pacman -S --needed pyside6 shiboken6 shiboken6-generator pyside6-tools python-pytest xorg-server-xvfb
```

> **Critical ABI Rule:** Never mix `pip install PySide6` with system Qt 6 on Linux — PyPI wheels bundle their own `libQt6*.so.6`, causing duplicate Qt loading and crashes with `libmilx-Qt.so`. On **Windows (MSVC)**, install `PySide6`, `shiboken6`, and `shiboken6_generator` matching the exact Qt 6 version (`major.minor`, ideally patch) linked by VTK and SMILI, plus `numpy` and `pytest`.

---

## 3. Summary of Changes by Commit

| Commit | Step | Summary |
| :--- | :--- | :--- |
| `171cf71` | **Stage 6.1** | Guarded all `qApp->processEvents()` calls (`milxQtWindow.h`, `milxQtImage.h`, `milxQtFile.h`, `milxQtMain.h`, `milxQtFile.cpp`, `milxQtUnifiedWindow.cpp`); fixed 32-bit overflow in `milxQtImage::setData(vector)`, stale buffer fallback in `getFloatData()`, null guards in `getData()`; fixed unconditional modal `QInputDialog` and Cancel fallthrough in `milxQtModel::generatePointModel()`; removed dead code in `milxQtModel::getData()`, switched `vtkCellArray` traversal to `NewIterator()`, validated `targetType` in `getPointsBuffer()`; added null guards and float/int/RGB PNG/JPG handling in `milxQtFile.cpp` without mutating VTK-backed images or calling `generateImage()`; added typed `QByteArray` buffer, metadata, and VTK pointer-address bridges on `milxQtImage`, `milxQtModel`, and `milxQtPlot`. |
| `3ce5802` | **Stage 6.2** | Removed stale `CMake/FindPySide6.cmake`; promoted `VTK_MAJOR_VERSION`, `ITK_VERSION_MAJOR`, `ITK_REVIEW`, and include dirs to `PUBLIC` on `milx-Qt` (deduplicating `${VTK_LIBRARIES}`); guarded `PYTHON_BINDINGS` on `BUILD_MILXQT` / `BUILD_SHARED_LIBS`; removed hardcoded `D:/WPy64-...` path; added Arch Linux `IMPORTED_LOCATION_NONE` fallback for `Shiboken6::shiboken6`; renamed extension target to `_pysmili` outputting directly into `build/python/PySMILI/`; removed duplicate `${MILXQT_MOCS}` from `_pysmili`; added VTK 9.7 `FILE_SET HEADERS` / `Eigen3` / `ITKCommon` include-dir forwarding with per-directory `-I` flags and OS-aware `--include-paths`; fixed RPATH and install path (`${Python3_SITELIB}/PySMILI`); updated `smili_global.h` and `typesystem_pyside6_smili.xml` with ownership transfers on `addRender`/`addImage`/`addModel`/`display`/`predisplay`. |
| `1a31eb1` | **Stage 6.3** | Implemented `python/PySMILI/numpy_bridge.py` (`image_from_numpy`, `image_to_numpy`, `model_from_numpy`, `model_to_numpy`, `image_from_vtk`, `image_to_vtk`, `model_from_vtk`, `model_to_vtk`, `read_image`, `write_image`, `read_model`, `write_model`, attached convenience methods + backward-compatible `setData`/`SetInput` wrappers); finalized `python/PySMILI/__init__.py.cmake` (`init_opengl()`, `ensure_qapp()`, `_qapp_existed_before_load` check, no `sys.modules` pollution); moved and modernized all 10 legacy demo scripts into `python/examples/` (PySide6 + `app.exec()` + new API). |
| `35bfc8e` | **Stage 6.4** | Created 46-test synthetic pytest suite under `python/tests/` (`conftest.py`, `test_01_import_and_abi.py` through `test_07_gui_mdi_lifecycle.py`) and `python/tests/CMakeLists.txt` registering `py_smili_smoke`, `py_smili_unit`, and `py_smili_gui_opengl` using `ENVIRONMENT_MODIFICATION` and labels (`python`, `smoke`, `unit`, `opengl`, `gui`); moved `enable_testing()` above `add_subdirectory(python)` in root `CMakeLists.txt`; added Python cache ignores to `.gitignore`. |

---

## 4. `PySMILI` Quick-Reference

```python
import numpy as np
import PySMILI

# Always import PySMILI (or call PySMILI.init_opengl()) BEFORE creating QApplication
app = PySMILI.ensure_qapp([])

# 3D asymmetric NumPy volume (canonical (Z, Y, X) order, also supports axis_order="xyz")
vol = np.zeros((6, 8, 10), dtype=np.float32)
vol[5, 2, 7] = 42.5
img = PySMILI.image_from_numpy(vol, spacing=(0.625, 1.5, 0.625), origin=(21.0, 8.25, 18.75))
arr, meta = img.to_numpy(return_meta=True)

# Point cloud / triangulated mesh + scalars
pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=np.float64)
faces = np.array([[0, 1, 2]], dtype=np.int64)
mdl = PySMILI.model_from_numpy(pts, faces=faces, point_scalars=np.array([1.0, 2.0, 3.0]))
mesh_dict = mdl.to_numpy(return_dict=True)

# Native vtkmodules interoperability (deep-copied, ABI-safe pointer bridge)
from vtkmodules.vtkFiltersSources import vtkSphereSource
sph = vtkSphereSource(); sph.Update()
mdl_vtk = PySMILI.model_from_vtk(sph.GetOutput())
pd_copy = PySMILI.model_to_vtk(mdl_vtk)

# File I/O with pathlib support
PySMILI.write_image("out.nii.gz", img)
reloaded = PySMILI.read_image("out.nii.gz")
```

---

## 5. Verification Results

### Configure, Build & Run
```bash
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DPYTHON_BINDINGS=ON
cmake --build build -j8
PYTHONPATH=build/python xvfb-run -a -s "-screen 0 1280x1024x24" \
  env LIBGL_ALWAYS_SOFTWARE=1 QT_QPA_PLATFORM=xcb \
  ctest --test-dir build --output-on-failure
```

### Symbol & Linkage Verification
- `ldd build/python/PySMILI/_pysmili.cpython-314-x86_64-linux-gnu.so`: links single system `/usr/lib/libQt6*.so.6`, `libpyside6...so.6.12`, `libshiboken6...so.6.12`, and `build/lib/lib{milx-Qt,milx-SMILI,vtk-ext}.so.1`.
- `nm -D build/python/PySMILI/_pysmili.cpython-314-x86_64-linux-gnu.so | grep staticMetaObject`: **all 9 `staticMetaObject` symbols are `U` (undefined)** — zero duplicate `D`/`B` definitions across `libmilx-Qt.so` and `_pysmili`.

### Final CTest Suite (`11/11` Passed — 32.85s)
```text
 1/11 Test  #1: py_smili_smoke ....................   Passed    1.85 sec
 2/11 Test  #2: py_smili_unit .....................   Passed    9.77 sec   (40/40 pytest)
 3/11 Test  #3: py_smili_gui_opengl ...............   Passed    6.59 sec   (6/6 pytest)
 4/11 Test  #4: cli_milxImageApp_help .............   Passed    1.45 sec
 5/11 Test  #5: cli_milxDICOMApp_help .............   Passed    1.49 sec
 6/11 Test  #6: cli_milxModelApp_help .............   Passed    1.55 sec
 7/11 Test  #7: cli_milxDeformableModelApp_help ...   Passed    1.45 sec
 8/11 Test  #8: cli_milxHausdorffDistance_help ....   Passed    1.36 sec
 9/11 Test  #9: test_vtk9_itk5_pipeline ...........   Passed    2.17 sec
10/11 Test #10: test_qt6_smilx_gui ................   Passed    3.00 sec
11/11 Test #11: test_smili_imaging_workflows ......   Passed    2.15 sec

100% tests passed out of 11
```

---

## 6. Deferred / Non-Blocking Follow-Ups
1. **`plugin/python` (`PythonQt` console plugin)**: Kept `BUILD_PYTHON_PLUGIN=OFF` and out of scope for Phase 6.
2. **Windows install packaging**: `install()` copies `milx-SMILI`, `milx-Qt`, `vtk-ext`, and runs `windeployqt`, but does not yet copy VTK/ITK/zlib runtime DLLs into `<site-packages>/PySMILI` (build-tree works via `POST_BUILD` `$<TARGET_RUNTIME_DLLS:milx-Qt>`). Also verify repeated `--include-paths=` expansion on a Windows VTK 9.6 build tree with per-module include dirs.
3. **Minor Python/C++ polish**: legacy 1D `setData(..., spacing=tuple)` cast in `numpy_bridge.py:632`, `point_scalars` shape `(N, 0)` validation & lossy cast warning in `model_from_numpy`, `DYLD_LIBRARY_PATH` on macOS in `python/tests/CMakeLists.txt`, and strengthening the `mdl.importFrom(img)` assertion in `test_03_image_geometry.py`.
