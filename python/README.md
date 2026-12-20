# PySMILI — Building, Installing, and Running the SMILI Python Bindings

`PySMILI` provides Python 3 bindings for the **Simple Medical Imaging Library Interface (SMILI)** built on **PySide6 / Shiboken6**, **Qt 6**, **VTK 9**, and **ITK 5**.

## Package Architecture

```text
PySMILI/
├── __init__.py       # OpenGL 3.2 Core bootstrap, DLL setup (Windows), PySide6 preload & public exports
├── numpy_bridge.py   # NumPy, pathlib, and optional native vtkmodules interoperability helpers
└── _pysmili*.so/.pyd # Compiled Shiboken6 C++ extension wrapping milxQt* & QVTKOpenGLNativeWidget
```

Wrapped C++ classes: `milxQtMain`, `milxQtWindow`, `milxQtRenderWindow`, `milxQtImage`, `milxQtModel`, `milxQtPlot`, `milxQtFile`, and `QVTKOpenGLNativeWidget` (plus global enums `ViewType`, `ViewerType`, `OrientationType`, and `GlyphType`).

> **Design Note:** Direct Shiboken6 wrapping of VTK data classes (`vtkImageData`, `vtkPolyData`, `vtkPoints`, `vtkPointSet`) was intentionally dropped in Phase 6 to avoid VTK minor-version breakage, reference-counting crashes, and incompatibility with native Python `vtk`. Instead, `PySMILI` provides:
> 1. Fast `QByteArray`-backed **NumPy** bridges (no NumPy C-API ABI lock-in across Python 3.10–3.14 / NumPy 1.x–2.x).
> 2. Optional **pointer-address bridges** to interoperate directly with native Python `vtk` / `vtkmodules` / `pyvista`.

For full engineering notes and verification results, see [`docs/review/phase6-python-shiboken-bindings.md`](../docs/review/phase6-python-shiboken-bindings.md).

---

## 1. Prerequisites & ABI Version Matching

### Core Requirements
- **CMake 3.20+**, **C++17** compiler (GCC/Clang on Linux, MSVC 2022 on Windows)
- **Qt 6.x** (`Core`, `Gui`, `Widgets`, `OpenGL`, `OpenGLWidgets`, `WebEngineWidgets`, `WebEngineCore`)
- **VTK 9.x** built with Qt 6 support (`VTK::GUISupportQt`)
- **ITK 5.x** built with `Module_ITKVtkGlue=ON`
- **Python 3.10+** with development headers and **NumPy**
- **PySide6**, **Shiboken6**, and **Shiboken6 generator** (`shiboken6`) matching your installed **Qt 6** version
- Optional test tooling: **`pytest`**, **`xvfb-run`** (for headless OpenGL tests on Linux), and **`vtk`** Python package (for `vtkmodules` interop tests)

> **Critical ABI Rule:** Do **not** install `PySide6` via `pip` on Linux alongside system Qt 6 packages. PyPI wheels bundle their own `libQt6*.so.6`, causing duplicate Qt library loading and segfaults because `libmilx-Qt.so` links system `/usr/lib/libQt6*.so.6`. Always match **Qt 6 == PySide6 == Shiboken6** version and build source.

### Arch Linux (Verified Reference Environment)
Verified with Qt `6.12.1`, VTK `9.7.2`, ITK `5.4.8`, Python `3.14.10`, NumPy `2.5.5`, PySide6/Shiboken6 `6.12.1`, and `pytest 9.2.0`:

```bash
sudo pacman -S --needed \
  qt6-base qt6-webengine vtk itk \
  python python-numpy \
  pyside6 shiboken6 shiboken6-generator pyside6-tools \
  python-pytest xorg-server-xvfb
```

Verify exact version alignment:
```bash
qmake6 -v
python3 -c "import PySide6, shiboken6, numpy; print('PySide6:', PySide6.__version__, 'shiboken6:', shiboken6.__version__, 'numpy:', numpy.__version__)"
shiboken6 --version
```

### Other Linux Distributions
Install matching distribution packages for Qt 6 development headers, VTK 9 (with Qt 6), ITK 5, Python 3 dev headers, NumPy, PySide6, Shiboken6, Shiboken6 generator, `pytest`, and `xvfb` (optional, for headless OpenGL tests).

### Windows (MSVC 2022)
1. Ensure **Qt 6**, **VTK 9**, and **ITK 5** are built/installed in `Release` (`x64`) with matching compiler and Qt version.
2. In your target Python environment (system or venv), install matching PySide6/Shiboken6 wheels plus NumPy and pytest:
   ```powershell
   pip install "PySide6==6.10.*" "shiboken6==6.10.*" "shiboken6-generator==6.10.*" numpy pytest
   ```
   *(Replace `6.10.*` with the exact `major.minor` version of your Qt 6 installation.)*

---

## 2. Building `PySMILI`

`PYTHON_BINDINGS=ON` requires `BUILD_SHARED_LIBS=ON` and `BUILD_GUI_RELATED=ON` (`milx-Qt`). Single-config Windows `Debug` builds are rejected because release Python/PySide6 wheels cannot safely mix with debug CRT/Qt builds.

### Linux (Make or Ninja)
```bash
cmake -B build -S . \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_SHARED_LIBS=ON \
  -DBUILD_GUI_RELATED=ON \
  -DPYTHON_BINDINGS=ON \
  -DBUILD_TESTS=ON

cmake --build build -j$(nproc)
```

To build only the bindings (plus required shared libs `vtk-ext`, `milx-SMILI`, `milx-Qt`):
```bash
cmake --build build --target _pysmili -j$(nproc)
```

### Windows (Visual Studio 2022)
```powershell
cmake -S . -B build-vs2022 -G "Visual Studio 17 2022" -A x64 `
  -DVTK_DIR="D:/Dev/VTK-9.6.0/build-vs2022" `
  -DITK_DIR="D:/Dev/InsightToolkit-5.4.3/build-vs2022" `
  -DCMAKE_PREFIX_PATH="D:/Qt/6.10.2/msvc2022_64" `
  -DCMAKE_BUILD_TYPE=Release `
  -DBUILD_SHARED_LIBS=ON `
  -DBUILD_GUI_RELATED=ON `
  -DPYTHON_BINDINGS=ON `
  -DBUILD_TESTS=ON

cmake --build build-vs2022 --config Release --parallel 8
```

### Useful CMake Options
| Option | Default | Description |
| :--- | :--- | :--- |
| `PYTHON_BINDINGS` | `OFF` | Enable building the `PySMILI` (`_pysmili`) Shiboken6 bindings |
| `Python3_EXECUTABLE` | *(auto)* | Select a specific Python interpreter (e.g., a virtualenv) |
| `Python3_ROOT_DIR` | *(auto)* | Hint root directory for Python discovery |
| `SMILI_PYTHON_BINDINGS_INSTALL_PREFIX` | `${Python3_SITELIB}/PySMILI` | Override installation directory for the `PySMILI` package |
| `BUILD_TESTS` | `OFF` | Register `py_smili_smoke`, `py_smili_unit`, and `py_smili_gui_opengl` in CTest |
| `BUILD_PYTHON_PLUGIN` | `OFF` | Separate embedded `PythonQt` console plugin for `sMILX` (currently deferred) |

### Verify Linkage & Symbols (Linux)
```bash
ldd build/python/PySMILI/_pysmili*.so | grep -E 'milx|Qt6|shiboken|pyside|vtk-ext'
nm -D build/python/PySMILI/_pysmili*.so | grep staticMetaObject
```
All `staticMetaObject` entries must be `U` (undefined, resolved from `libmilx-Qt.so.1`), with zero duplicate `D`/`B` definitions.

---

## 3. Installing & Using `PySMILI`

### Option A: Run Directly from the Build Tree (No Install Needed)
CMake places `_pysmili*.so/.pyd`, `__init__.py`, and `numpy_bridge.py` together inside `build/python/PySMILI/`, with build-tree RPATHs pointing to `build/lib/` on Linux/macOS.

Linux/macOS:
```bash
export PYTHONPATH=/path/to/smili-release/build/python
python3 -c "import PySMILI; print(PySMILI.__all__)"
```

Windows (PowerShell):
```powershell
$env:PYTHONPATH = "C:\path\to\smili-release\build-vs2022\python"
python -c "import PySMILI; print(PySMILI.__all__)"
```
On Windows, `PySMILI/__init__.py` automatically registers `Shiboken`, `PySide6`, the package directory, and build-tree `bin/<Config>` directories via `os.add_dll_directory()` and `PATH`.

### Option B: Install into Python `site-packages`
```bash
cmake --install build
```

For staged/package builds or a custom destination:
```bash
# Staged root (e.g. distro packaging)
DESTDIR=/path/to/stage cmake --install build

# Custom Python site-packages / prefix
cmake -B build -S . -DSMILI_PYTHON_BINDINGS_INSTALL_PREFIX=/custom/site-packages/PySMILI
cmake --install build
```

On **Windows**, `cmake --install` installs `PySMILI` (`__init__.py`, `numpy_bridge.py`, `_pysmili.pyd`), `milx-SMILI.dll`, `milx-Qt.dll`, `vtk-ext.dll`, and runs `windeployqt` for Qt DLLs. Ensure your **VTK**, **ITK**, and **zlib** runtime DLL directories are on `PATH` (or copied alongside `PySMILI`) when importing outside the build tree.

---

## 4. Running & Usage Examples

### Important: OpenGL 3.2 Core Initialization Order
Always **`import PySMILI` (or call `PySMILI.ensure_qapp()`) before creating `QApplication`**, so `QVTKOpenGLNativeWidget.defaultFormat()` (OpenGL 3.2 Core Profile) is configured in time:

```python
import PySMILI

app = PySMILI.ensure_qapp()  # calls PySMILI.init_opengl(), then creates/reuses QApplication
```

If `PySMILI` is imported after an existing `QApplication`, it emits a `RuntimeWarning`.

### NumPy Images (2D, 2D RGB, 3D, 4D / DTI)
The canonical NumPy axis order is **`"zyx"`** (`(Nz, Ny, Nx)` or `(Nz, Ny, Nx, C)`), matching ITK, SimpleITK, and `vtk.util.numpy_support`. Pass `axis_order="xyz"` when working with `(Nx, Ny, Nz)` arrays.

```python
import numpy as np
import PySMILI

app = PySMILI.ensure_qapp()

# 3D asymmetric float32 volume with physical geometry metadata
vol = np.zeros((6, 8, 10), dtype=np.float32)
vol[5, 2, 7] = 42.5
img = PySMILI.image_from_numpy(
    vol,
    spacing=(0.625, 1.5, 0.625),     # (sx, sy, sz)
    origin=(21.0, 8.25, 18.75),      # (ox, oy, oz)
    direction=np.eye(3),             # 3x3 row-major direction cosines
    axis_order="zyx",
)

arr, meta = img.to_numpy(return_meta=True)
assert arr[5, 2, 7] == 42.5
print(meta["spacing"], meta["origin"], meta["direction"])

# 2D grayscale & RGB uint8
gray = np.zeros((17, 29), dtype=np.uint8)
rgb = np.zeros((17, 29, 3), dtype=np.uint8)
img_rgb = PySMILI.image_from_numpy(rgb, rgb=True)  # pass rgb=False for a narrow (Z, Y, 3) uint8 slab

# 4D multi-component / DTI volume (float32 VectorImage)
dti = np.zeros((4, 6, 8, 6), dtype=np.float32)
img_dti = PySMILI.image_from_numpy(dti)
```

Native lossless image dtypes are `uint8` (1-ch or 3-ch RGB), `int32`, and `float32` (1-ch or multi-component). With `allow_cast=True` (default), `bool`→`uint8`, `int8`/`int16`/`uint16`→`int32`, and `float64`→`float32` (emits a `UserWarning`). Non-contiguous, Fortran-order, strided, negative-stride, and big-endian arrays are handled automatically.

> **Display vs Native Space:** `img.to_numpy()` returns the unflipped native ITK buffer by default (`display_space=False`), valid even before `generateImage()`. Call `img.generateImage()` before displaying in a Qt window or calling `img.to_numpy(display_space=True)` / `image_to_vtk(img)`.

### Point Clouds, Meshes & Scalars (`milxQtModel`)
```python
import numpy as np
import PySMILI

pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=np.float64)
faces = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64)
scalars = np.array([0.0, 1.0, 2.0, 3.0], dtype=np.float64)

mdl = PySMILI.model_from_numpy(pts, faces=faces, point_scalars=scalars, scalar_name="Height")
data = mdl.to_numpy(return_dict=True)  # {"points": (N, 3), "faces": (M, 3), "scalars": (N,)}

# Non-blocking point-model generation (pass newScale > 0 to skip the scale dialog)
mdl.generatePointModel(0.1)
```

Backward-compatible wrappers also allow passing NumPy arrays directly to `img.setData(arr, spacing=...)` and `mdl.SetInput(pts)`.

### File I/O (`str` or `pathlib.Path`)
```python
from pathlib import Path
import PySMILI

PySMILI.write_image(Path("volume.nii.gz"), img)
reloaded_img = PySMILI.read_image(Path("volume.nii.gz"))

PySMILI.write_model(Path("mesh.vtp"), mdl)
reloaded_mdl = PySMILI.read_model(Path("mesh.vtp"))
```

### Native `vtkmodules` / `vtk` Interoperability
When `vtkmodules` and `libmilx-Qt` share the same VTK ABI/libraries:
```python
from vtkmodules.vtkFiltersSources import vtkSphereSource
import PySMILI

sphere = vtkSphereSource()
sphere.Update()

mdl = PySMILI.model_from_vtk(sphere.GetOutput())   # deep-copies into SMILI
pd_copy = PySMILI.model_to_vtk(mdl)                # returns deep-copied Python vtkPolyData

# For images: call img.generateImage() before exporting display-space vtkImageData
img.generateImage(True)
vimg_copy = PySMILI.image_to_vtk(img)
```

### Interactive Viewer (`milxQtMain` / `sMILX` MDI)
```python
import sys
import numpy as np
import PySMILI

app = PySMILI.ensure_qapp(sys.argv)
main = PySMILI.milxQtMain()

img = PySMILI.image_from_numpy(np.random.normal(size=(32, 48, 64)).astype(np.float32))
img.setName("RandomVolume")
img.generateImage()

main.addImage(img)  # Ownership transfers to C++ (QMdiSubWindow with WA_DeleteOnClose)
main.show()
sys.exit(app.exec())
```

### Running the Included Examples
Modernized interactive demo scripts are located in [`examples/`](examples/):

```bash
PYTHONPATH=build/python python3 python/examples/test_import.py
PYTHONPATH=build/python python3 python/examples/test_numpy_image.py
PYTHONPATH=build/python python3 python/examples/test_numpy_polydata.py
PYTHONPATH=build/python python3 python/examples/test_vtk_polydata.py
PYTHONPATH=build/python python3 python/examples/test_image_smilx.py /path/to/volume.nii.gz
PYTHONPATH=build/python python3 python/examples/test_polydata.py /path/to/mesh.vtp
```

---

## 5. Running the Automated Test Suite

All tests under [`tests/`](tests/) use 100% synthetic data and `tmp_path` (no external datasets or `matplotlib` required).

### Via CTest (Recommended)
```bash
# Run all Python CTest suites (smoke, unit, gui/opengl)
ctest --test-dir build -L python --output-on-failure

# Run only headless offscreen unit tests (no X11/GPU required)
ctest --test-dir build -L unit --output-on-failure

# Run only OpenGL / GUI MDI tests (uses xvfb-run + Mesa software GL on Linux when installed)
ctest --test-dir build -L opengl --output-on-failure

# Run the entire C++ + Python suite (11 tests)
xvfb-run -a -s "-screen 0 1280x1024x24" env LIBGL_ALWAYS_SOFTWARE=1 QT_QPA_PLATFORM=xcb \
  ctest --test-dir build --output-on-failure
```

### Directly with `pytest`
```bash
# Tier 1: headless unit & bridge tests
PYTHONPATH=build/python QT_QPA_PLATFORM=offscreen \
  python3 -m pytest -v -m "not opengl" python/tests

# Tier 2: OpenGL 3.2 Core & MDI lifecycle tests (headless Linux)
PYTHONPATH=build/python QT_QPA_PLATFORM=xcb LIBGL_ALWAYS_SOFTWARE=1 \
  xvfb-run -a -s "-screen 0 1280x1024x24" \
  python3 -m pytest -v -m opengl python/tests
```

---

## 6. Troubleshooting

| Symptom | Cause & Fix |
| :--- | :--- |
| `ImportError` / segfault on `import PySMILI` | **Qt / PySide6 ABI mismatch** (e.g., `pip` PySide6 mixed with system Qt 6 on Linux). Remove pip wheels and install system `pyside6`/`shiboken6`/`shiboken6-generator` matching `qmake6 -v`. |
| `shiboken_path-NOTFOUND` during build | Older distro Shiboken6 built with `CMAKE_BUILD_TYPE=None`. Already handled by the `IMPORTED_LOCATION_NONE` fallback in [`python/CMakeLists.txt`](CMakeLists.txt). |
| `RuntimeWarning: PySMILI.init_opengl() called after QApplication was created` | `QApplication` was constructed before `import PySMILI`. Move `import PySMILI` (or use `PySMILI.ensure_qapp()`) before creating any `QApplication`. |
| `Could not load the Qt platform plugin` / `QOpenGLWidget is not supported` | Bare `QT_QPA_PLATFORM=offscreen` cannot run OpenGL 3.2 Core (`QVTKOpenGLNativeWidget`). Use a real display or `xvfb-run -a -s "-screen 0 1280x1024x24" env LIBGL_ALWAYS_SOFTWARE=1 QT_QPA_PLATFORM=xcb`. |
| `image_to_vtk()` raises `RuntimeError: display-space vtkImageData is empty` | For ITK-backed images, `imageData` is only populated during `generateImage()`. Call `img.generateImage(True)` first, or use `img.to_numpy()` for native ITK data. |
| `Python Bindings are disabled in Windows Debug builds` | Build with `Release` (or `RelWithDebInfo`) when `PYTHON_BINDINGS=ON` on Windows. |
| Looking for the in-app `sMILX` Python console? | That is the separate `plugin/python` (`PythonQt`) plugin (`BUILD_PYTHON_PLUGIN=OFF`), currently deferred and independent of `PySMILI`. |
