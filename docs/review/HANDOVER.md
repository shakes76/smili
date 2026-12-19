# SMILI & sMILX — Project Handover Document

**Date**: 2026-12-19  
**Branch**: `topic-review`  
**Baseline Commit**: `987adba`  
**Current HEAD (prior to handover commit)**: `abfe18c`  
**Primary Reference**: [Chandra et al., *Computer Methods and Programs in Biomedicine*, vol. 164, pp. 193–205, 2018](../../papers/CMPB_Chandra2018.pdf)

---

## 1. Handover Overview & Repository State

The structured 5-phase **VTK 9.6 / ITK 5.4 / Qt 6.10** code review, remediation, and CTest verification campaign for the **Simple Medical Imaging Library Interface (SMILI)** and **`sMILX`** is **complete and signed off**. Subsequent hotfixes resolved Windows runtime DLL deployment, a NIfTI-to-mesh patient-space misregistration regression, root README/documentation alignment, and VTK 9.7.1 API removal errors (with backward-compatible `#if VTK_MAJOR_VERSION` guards).

### Verified Environment (Windows)
| Component | Version | Path / Notes |
| :--- | :--- | :--- |
| **OS / Generator** | Windows, Visual Studio 17 2022 (`x64`) | MSVC 19.44, C++17 |
| **CMake** | 3.20+ | Out-of-source build in `build-vs2022/` |
| **VTK** | 9.6.0 | `D:\Dev\VTK-9.6.0\build-vs2022` |
| **ITK** | 5.4.3 | `D:\Dev\InsightToolkit-5.4.3\build-vs2022` |
| **Qt** | 6.10.2 (`msvc2022_64`) | `D:\Qt\6.10.2\msvc2022_64` |

### Partial Linux Verification (Arch Linux / VTK 9.7.1)
- Compilation failures reported on **Arch Linux with VTK 9.7.1** (`vtkRenderer::AddActor2D` removed) and matching VTK 9.5/9.6 deprecations (`vtkOBJExporter::SetInput`, `vtkThreshold::ThresholdByUpper`) were fixed in `62d72e6` and guarded for VTK 5–8 compatibility in `abfe18c`.
- A **full Arch Linux GCC build and CTest run** has not yet been executed in this workspace and is tracked in Section 7.

### Working Tree Note
- The `papers/` directory (containing `papers/CMPB_Chandra2018.pdf`) is **untracked** in Git. Decide whether to commit it, ignore it via `.gitignore`, or leave it untracked before merging `topic-review`.

---

## 2. Plan Completion Matrix (Original 6-Phase Plan)

| Phase | Scope | Status | Commit(s) | Documentation |
| :--- | :--- | :--- | :--- | :--- |
| **Phase 1** | CMake 3.20+ build system audit, `vtk_module_autoinit`, ITK 5 `zlib`, Qt 6 targets, DLL exports, CTest enablement | **Completed & Verified** | `b971431` | [`phase1-cmake-audit.md`](phase1-cmake-audit.md) |
| **Phase 2** | VTK 9.6 & ITK 5.4 rendering pipeline, `QVTKOpenGLNativeWidget`, OpenGL 3.2 Core Profile, 64-bit mesh bridge, `vtk-ext` | **Completed & Verified** | `b6e1191` | [`phase2-vtk9-itk5-pipeline.md`](phase2-vtk9-itk5-pipeline.md) |
| **Phase 3** | Qt 6 GUI signal/slot modernization, `QMdiArea` lifecycle, `sMILX` stability, UI forms & viewers | **Completed & Verified** | `a8f1753` | [`phase3-qt6-gui-stability.md`](phase3-qt6-gui-stability.md) |
| **Phase 4** | Biomedical imaging orientation, multi-component/4D volumes, mesh collections, VNL & `std::vector` array bridges | **Completed & Verified** | `74b9f85` | [`phase4-medical-imaging-workflows.md`](phase4-medical-imaging-workflows.md) |
| **Phase 5** | End-to-end verification (`8/8` CTest passed), consolidated review report & Phase 6 roadmap | **Completed & Verified** | `43f1cab` | [`phase5-remediation-roadmap.md`](phase5-remediation-roadmap.md) |
| **Hotfixes** | Windows DLL deployment, NIfTI-to-mesh registration fix, README update, VTK 9.7.1 compatibility + VTK 5–8 guards | **Completed & Verified** | `31da423`, `d3c7f39`, `9d252f4`, `62d72e6`, `abfe18c` | See Section 3 |
| **Phase 6** | **Cross-Platform Python Bindings (`PySMILI` / Shiboken6 & `PythonQt` plugin) on Windows & Linux** | **Outstanding (Deferred as Planned)** | — | Target: `phase6-python-shiboken-bindings.md` |

> **Short answer**: Phases 1–5 and all post-review hotfixes are **complete**. The only item remaining from the original plan is **Phase 6 (Python/Shiboken6 and PythonQt bindings)**, alongside recommended post-plan QA/plugin/Linux follow-ups in Section 7.

---

## 3. Completed Tasks & Commit History (`b971431`..`abfe18c`)

| Commit | Category | Key Changes & Verification |
| :--- | :--- | :--- |
| `b971431` | **Phase 1** | Modernized root and subdirectory CMake files (`cmake_minimum_required(VERSION 3.20)`, C++17); fixed `include(find)`/`include(zlib)` ordering & ITK 5 `ITKZLIB_LIBRARIES`/`VTK::zlib`; fixed `Qt6::*` target setup (`Core`, `Gui`, `Widgets`, `OpenGL`, `OpenGLWidgets`, `WebEngineWidgets`); added `vtk_module_autoinit`; introduced `VTKEXT_EXPORT` and `SMILI_TEMPLATEDLL`; fixed `plugin/animate` (OggTheora fallback) and `plugin/dicom` (ITK 5 2D `SpatialObjectPoint`); fixed `CMake/Windeployqt.cmake`; enabled CTest. |
| `b6e1191` | **Phase 2** | Fixed 64-bit `PointIdentifier` truncation in `include/itkVTKGlue/itkVTKPolyDataToMesh.txx`; guarded `milxQtVTKInit` and preserved `QVTKOpenGLNativeWidget::defaultFormat()` (OpenGL 3.2 Core Profile); removed shadowed uninitialized `renderWindow` in `include/Qt/milxQtRenderWindow.h`; persisted `vtkContextView` in `milxQtPlot`; set `"Point IDs"` active scalars on `vtkGenerateIds` in `src/milxModel.cxx`; connected `SetSourceConnection` in `Model::GenerateTensorField`; added `CreateDefaultRepresentation()` for VTK 9 widgets; fixed `vtkImageViewer3` `UpdateWholeExtent()` & cursor center; added `test_vtk9_itk5_pipeline`. |
| `a8f1753` | **Phase 3** | Replaced removed Qt 4 `SIGNAL(activated())` with `SIGNAL(triggered())` in `plugin/dicom`, `milxImageViewer`, and `milxModelViewer`; replaced `QSignalMapper::mapped(QWidget*)` with a direct lambda in `milxQtMain::windowActionList()`; fixed `milxQtMain::setActiveWindow()` & `addRender()` (`subWindow->show()`); removed duplicate `restoreDockWidget()` crash in `milxQtMain::readSettings()`; initialized `updateBar = NULL` and guarded `updateCoords()`; fixed `activeWebView()`, `save()`, `saveScreen()`, `tileTabVertically()`/`Horizontally()`, and `dropEvent()` (`toLocalFile()`); fixed `basicContextMenu()` overwrite and `QObject::tr()` menu titles; fixed `bool ok = false` silent aborts; restored `milxQtImage*` removal in `milxQtUnifiedWindow::removeFromWindow()`; fixed UI form bugs; added `test_qt6_smilx_gui`. |
| `74b9f85` | **Phase 4** | Preserved origin & direction cosines in `milx::Image<T>::ResizeImage()`; fixed $>3$-component DTI/4D allocation in `ConvertITKVectorImageToVTKImage()`; fixed 1-channel vs 3-channel 8-bit & 32-bit image save in `milxQtFile::saveImage()`; switched VNL imports (`ImportVectorToImage`, `ImportMatrixToImage`) to `= nullptr` defaults and deep-copy ownership; fixed `milx::Model` collection algorithms (`ClearArrays`, `MaskScalars`, `ScalarThresholdCollection`, `ClipCollection`, `MeanSquaredErrorCollection`, `ProcrustesAlignCollection`, `IterativeClosestPointsAlignCollection`); fixed `std::vector` bridges in `milxQtModel` and `milxQtImage`; fixed `SetupWidgets()`, `generateVoxelisedSurface()` bounds preservation, and interpolation flags; added `test_smili_imaging_workflows`. |
| `43f1cab` | **Phase 5** | Completed end-to-end build and CTest verification (`8/8` passing) and wrote consolidated report [`phase5-remediation-roadmap.md`](phase5-remediation-roadmap.md). |
| `31da423` | **Hotfix (Windows DLLs)** | Unified Windows runtime output to `build-vs2022/bin/<Config>/` for DLLs & EXEs; deployed VTK, ITK, and Qt 6 DLLs/plugins via `POST_BUILD` and `windeployqt` (scanning both `smilx.exe` and `milx-Qt.dll`); updated `milxQtMain::loadPlugins()` to resolve `plugins/<Config>/` on multi-config builds. Resolved `0xC0000135` launch errors. |
| `d3c7f39` | **Hotfix (NIfTI-Mesh Registration)** | Root-caused and fixed the `-2*origin.y` patient-space shift when placing MRI actors into `milxQtModel`: restored `Concatenate(transformMatrix)`-first order in `ApplyOrientationToVTKImage` and `ApplyOrientationToITKImage` (`include/milxImage.h`), restored original transform order in `DeformableModel::ApplyOrientation` (`include/milxDeformableModel.h`), restored orthogonal camera setup in `milxQtModel` and `defaultViewMode = 2` in `milxQtMain`, added self-import guard (`currentWindow == this`) in `milxQtRenderWindow::customOperation()`, and added **Test 7** in `test_smili_imaging_workflows` verifying exact registration on `AverageNonrigid_R_MR2_x2.nii.gz` & `AverageNonrigid_R_combined.vtk`. |
| `9d252f4` | **Docs** | Updated root [`README.md`](../../README.md) and [`docs/review/README.md`](README.md) with Qt 6/VTK 9/ITK 5 build steps, Gemini multi-agent review process, and documentation index. |
| `62d72e6` | **Hotfix (VTK 9.7.1)** | Scanned VTK 9.6 headers for all `VTK_DEPRECATED_IN_9_5_0` / `VTK_DEPRECATED_IN_9_6_0` symbols used by SMILI and replaced: `renderer->AddActor2D` → `renderer->AddViewProp` (`milxQtRenderWindow.h`), `vtkOBJExporter::SetInput` → `SetRenderWindow` (`src/Qt/milxQtFile.cpp`), and `vtkThreshold::ThresholdByUpper` → `SetUpperThreshold` + `SetThresholdFunction(vtkThreshold::THRESHOLD_UPPER)` (`plugin/ssm/itkStatisticalShapeModelBase.txx`). |
| `abfe18c` | **Hotfix (VTK 5–8 Guards)** | Added `#if VTK_MAJOR_VERSION <= 8` guards around `AddActor2D`/`AddViewProp` in `include/Qt/milxQtRenderWindow.h` and `#if VTK_MAJOR_VERSION <= 5` guards around `SetInput`/`SetRenderWindow` in `src/Qt/milxQtFile.cpp` so legacy VTK 5–8 builds continue to compile. |

---

## 4. Build, Run & Test Quick-Reference

### Exact CMake Options (from root [`CMakeLists.txt`](../../CMakeLists.txt))
| Option | Default | Description |
| :--- | :--- | :--- |
| `BUILD_SHARED_LIBS` | `ON` | Build `vtk-ext`, `milx-SMILI`, `milx-Qt` as shared libraries |
| `BUILD_GUI_RELATED` | `ON` | Enable `milx-Qt` (`BUILD_MILXQT`) and Qt GUI applications |
| `BUILD_VIEWER` | `ON` | Build `sMILX` (`apps/smilx`) |
| `BUILD_APPLICATIONS` | `ON` | Build standalone CLI & GUI apps under `apps/` |
| `BUILD_PLUGINS` | `OFF` | Master switch for `sMILX` plugins under `plugin/` |
| `BUILD_DICOM_PLUGIN` | `OFF` | Build `plugin/dicom` (available when `BUILD_PLUGINS=ON`) |
| `BUILD_ANIMATE_PLUGIN` | `OFF` | Build `plugin/animate` (available when `BUILD_PLUGINS=ON`) |
| `BUILD_SSM_PLUGIN` | `OFF` | Build `plugin/ssm` *(not yet audited for VTK 9/Qt 6)* |
| `BUILD_DTI_PLUGIN` | `OFF` | Build `plugin/dti` *(not yet audited for VTK 9/Qt 6)* |
| `BUILD_FTL_PLUGIN` | `OFF` | Build `plugin/finitetransform` *(not yet audited for VTK 9/Qt 6)* |
| `BUILD_REGISTRATION_PLUGIN` | `OFF` | Build `plugin/registration` *(not yet audited for VTK 9/Qt 6)* |
| `BUILD_PYTHON_PLUGIN` | `OFF` | Build `plugin/python` *(Phase 6)* |
| `PYTHON_BINDINGS` | `OFF` | Build Shiboken6 `PySMILI` bindings under `python/` *(Phase 6)* |
| `BUILD_TESTS` | `OFF` | Enable CTest and build `tests/` |
| `BUILD_PROTOTYPES` | `OFF` | Build prototype targets under `tests/` (advanced option) |

### Windows Configure, Build & Test
```powershell
cmake -S . -B build-vs2022 -G "Visual Studio 17 2022" -A x64 `
  -DVTK_DIR="D:/Dev/VTK-9.6.0/build-vs2022" `
  -DITK_DIR="D:/Dev/InsightToolkit-5.4.3/build-vs2022" `
  -DCMAKE_PREFIX_PATH="D:/Qt/6.10.2/msvc2022_64" `
  -DBUILD_SHARED_LIBS=ON `
  -DBUILD_GUI_RELATED=ON `
  -DBUILD_APPLICATIONS=ON `
  -DBUILD_VIEWER=ON `
  -DBUILD_PLUGINS=ON `
  -DBUILD_DICOM_PLUGIN=ON `
  -DBUILD_ANIMATE_PLUGIN=ON `
  -DBUILD_TESTS=ON `
  -DBUILD_PROTOTYPES=ON

cmake --build build-vs2022 --config Release --parallel 8
ctest --test-dir build-vs2022 -C Release --output-on-failure
```

### Passing CTest Suite (`8/8` passing at `abfe18c`)
1. `cli_milxImageApp_help`
2. `cli_milxDICOMApp_help`
3. `cli_milxModelApp_help`
4. `cli_milxDeformableModelApp_help`
5. `cli_milxHausdorffDistance_help`
6. `test_vtk9_itk5_pipeline` — ITK/VTK image & 64-bit mesh round-trips, `vtkImageViewer3`, `milxQtRenderWindow`, `milxQtPlot`.
7. `test_qt6_smilx_gui` — `milxQtMain` MDI lifecycle, context menus, programmatic non-interactive calls, zero-window safety, `milxQtUnifiedWindow` cleanup.
8. `test_smili_imaging_workflows` — Physical coordinate preservation, 6-component DTI/4D volumes, VNL & `std::vector` ownership, `milx::Model` collections, voxelization bounds, and **Test 7** NIfTI-to-mesh patient-space registration (synthetic + real dataset if present on `E:/data/SyngoData_focused/`).

---

## 5. Key Architectural Invariants & Pitfalls to Preserve

1. **`ApplyOrientationToVTKImage` / `ApplyOrientationToITKImage` Matrix Order (`include/milxImage.h`)**:
   - `milxQtImage` stores `imageData` in Y-flipped display space $p_{\text{image}} = F \cdot p_{\text{patient}}$ where $F = \text{diag}(1, -1, 1, 1)$ (`transformMatrix`), flipped across global $Y = 0$.
   - When placing an image actor into `milxQtModel` (`importFrom` / `customOperation`), `SetUserMatrix(transformMatrix->Invert())` applies $F^{-1} = F$ to map `imageData` back to physical patient space.
   - Because `vtkImageReslice::SetResliceAxes()` defines the **output-to-input** transform $p_{\text{in}} = o + D^T (F \cdot p_{\text{image}} - o)$, under `transform->PostMultiply()`, `transform->Concatenate(transformMatrix)` **must** precede `transform->Translate(-origin)`. Swapping them introduces a $-2 o_y$ patient-space shift in `milxQtModel`.
2. **`QVTKOpenGLNativeWidget` OpenGL Context & Member Naming**:
   - Always call `QSurfaceFormat::setDefaultFormat(QVTKOpenGLNativeWidget::defaultFormat())` (OpenGL 3.2 Core Profile) **before** creating `QApplication` (handled by `milxQtVTKInit`). Never override it with `CompatibilityProfile` or static header-level constructors.
   - Never shadow `milxQtWindow::renderWindow()` with a subclass member named `renderWindow`.
   - Always call `CreateDefaultRepresentation()` on VTK 9 widgets (`vtkContourWidget`, `vtkCheckerboardWidget`, etc.) before calling `GetRepresentation()`.
3. **Backward Compatibility (`#if VTK_MAJOR_VERSION`)**:
   - Keep `#if VTK_MAJOR_VERSION` guards when updating VTK APIs removed in VTK 9.5–9.7 so builds against legacy VTK 5–8 remain viable (matching SMILI's `SetInput`/`SetInputData` convention).
4. **Shared `importFromMenu` Context Menu Guard**:
   - Preserve `if (currentWindow == 0 || currentWindow == this) return;` in `milxQtRenderWindow::customOperation()` so non-active windows do not import actors from themselves when the shared `importFromMenu` fires.

---

## 6. Outstanding Work from the Plan (Phase 6 — Highest Priority)

### 6.1 Shiboken6 (`PySMILI`) Bindings (`python/`)
- **Files**:
  - [`python/CMakeLists.txt`](../../python/CMakeLists.txt)
  - [`python/PySMILI/CMakeLists.txt`](../../python/PySMILI/CMakeLists.txt)
  - [`python/PySMILI/typesystem_pyside6_smili.xml`](../../python/PySMILI/typesystem_pyside6_smili.xml)
  - [`python/PySMILI/smili_global.h`](../../python/PySMILI/smili_global.h)
  - [`python/PySMILI/__init__.py.cmake`](../../python/PySMILI/__init__.py.cmake)
- **Tasks**:
  1. Remove the hardcoded Windows path `set(Python3_ROOT_DIR "D:/WPy64-31090/python-3.10.9.amd64" ...)` in `python/CMakeLists.txt` and replace with portable discovery (`find_package(Python3 REQUIRED COMPONENTS Interpreter Development NumPy)`, `Shiboken6Tools`, and `PySide6`) for both Windows and Linux.
  2. Audit `PySMILI_include_paths` and wrapper sources in `python/PySMILI/CMakeLists.txt` against VTK 9.6/9.7 (`VTK::*`), ITK 5.4, and Qt 6.10 headers/targets (and note `PYTHON_BINDINGS` is currently disabled in Debug/static builds in `CMakeLists.txt:194-198`).
  3. Wire existing Python test scripts into CTest when `PYTHON_BINDINGS=ON`, verifying NumPy array ordering, image orientation fidelity, and memory ownership against the Phase 4 C++ array-bridge fixes:
     - `python/test_import.py`
     - `python/test_numpy_image.py`, `python/test_numpy_image_export.py`, `python/test_image_smilx.py`
     - `python/test_numpy_polydata.py`, `python/test_numpy_polydata_smilx.py`, `python/test_polydata.py`, `python/test_vtk_polydata.py`, `python/test_points.py`
  4. Document findings and verification in `docs/review/phase6-python-shiboken-bindings.md` and commit on `topic-review` (or a new Phase 6 branch).

### 6.2 Embedded `PythonQt` Scripting Console Plugin (`plugin/python/`)
- **Files**:
  - [`plugin/python/CMakeLists.txt`](../../plugin/python/CMakeLists.txt)
  - [`plugin/python/milxQtPythonPlugin.h`](../../plugin/python/milxQtPythonPlugin.h) / [`.cpp`](../../plugin/python/milxQtPythonPlugin.cpp)
  - [`plugin/python/milxQtPythonConsole.h`](../../plugin/python/milxQtPythonConsole.h) / [`.cpp`](../../plugin/python/milxQtPythonConsole.cpp)
- **Tasks**:
  1. Modernize `plugin/python/CMakeLists.txt` for `Qt6::*` targets and `Python3::Python` (replacing legacy Qt 4/5 variables).
  2. Verify compatibility with Qt 6-ported `PythonQt` (e.g., `commontk/PythonQt`) and `VTK::WrappingPythonCore` on Windows and Linux.
  3. Add a CTest check verifying `sMILX` loads the Python plugin cleanly and executes a smoke script.

---

## 7. Additional Recommended Work (Post-Plan Engineering & QA)

1. **Audit & Test Optional Plugins** (not built/tested in Phases 1–5):
   - `plugin/ssm` (`BUILD_SSM_PLUGIN`) — verify remaining VTK 9/ITK 5 compatibility beyond the `vtkThreshold` fix already applied in `itkStatisticalShapeModelBase.txx`.
   - `plugin/dti` (`BUILD_DTI_PLUGIN`) — check `vtkDiffusionTensorGlyphFilter.cxx` for deprecated VTK 9.6 APIs (`output->Allocate(...)`, `newPts->Allocate(...)`, `source->GetCell(...)`).
   - `plugin/registration` (`BUILD_REGISTRATION_PLUGIN`) — verify ITK 5.4 compatibility and optional NiftyReg integration.
   - `plugin/finitetransform` (`BUILD_FTL_PLUGIN`) — verify build and linking.
2. **Full Linux (Arch Linux / VTK 9.7.1 + GCC) Build & CTest Verification**:
   - Configure and build all targets (including `BUILD_PLUGINS=ON` and `BUILD_TESTS=ON`) on Arch Linux with VTK 9.7.1.
   - Run `ctest --output-on-failure` and resolve any GCC/Clang warnings or additional VTK 9.7 removals.
   - Verify Unix install rules and CPack packaging in [`apps/smilx/CMakeLists.txt`](../../apps/smilx/CMakeLists.txt).
3. **Expanded Automated & Manual Clinical QA**:
   - Add automated CTest coverage for interactive measurement widgets (`vtkAngleWidget`, `vtkDistanceWidget`, `vtkBiDimensionalWidget`, `vtkSphereWidget2`, `vtkContourWidget`), Radiological vs. Neurological visual flips, and core `milx::Image`/`milx::Model` algorithms (smoothing, signed distance maps, Hausdorff distance, clipping, decimation).
   - Perform manual clinical QA in `sMILX` covering:
     - Oblique NIfTI/DICOM reslicing and orientation labels.
     - Multi-window linked views and shared 3D crosshair cursor (`vtkResliceCursor`).
     - Label-overlay contrast retention and CT dual-slider window/level (see [`docs/todo.txt`](../todo.txt)).
4. **CMake & Repository Polish**:
   - Consider making `Qt6::WebEngineWidgets` optional (currently `REQUIRED` in `CMakeLists.txt:65`) for lightweight/headless builds.
   - Modernize macOS packaging in `apps/smilx/CMakeLists.txt` (still references legacy `DeployQt4`).
   - Decide whether to track or `.gitignore` the untracked `papers/` directory prior to merging `topic-review`.

---

## 8. Documentation & Artifact Map

### Review Reports (`docs/review/`)
- [`README.md`](README.md) — Review team roles, toolchain matrix, and phase index.
- [`HANDOVER.md`](HANDOVER.md) — This handover document.
- [`phase1-cmake-audit.md`](phase1-cmake-audit.md) — CMake, `vtk_module_autoinit`, `zlib`, Qt 6 targets, DLL exports & runtime deployment.
- [`phase2-vtk9-itk5-pipeline.md`](phase2-vtk9-itk5-pipeline.md) — VTK 9.6/9.7 & ITK 5.4 rendering pipeline, `QVTKOpenGLNativeWidget`, 64-bit mesh bridge.
- [`phase3-qt6-gui-stability.md`](phase3-qt6-gui-stability.md) — Qt 6 signals/slots, `QMdiArea` lifecycle, `sMILX` stability.
- [`phase4-medical-imaging-workflows.md`](phase4-medical-imaging-workflows.md) — Orientation, NIfTI-to-mesh registration, 4D/DTI volumes, mesh collections, array bridges.
- [`phase5-remediation-roadmap.md`](phase5-remediation-roadmap.md) — Consolidated executive sign-off, verification matrix, and Phase 6 roadmap.

### Automated Test Suites (`tests/`)
- [`tests/CMakeLists.txt`](../../tests/CMakeLists.txt)
- [`tests/test_vtk9_itk5_pipeline/test_vtk9_itk5_pipeline.cpp`](../../tests/test_vtk9_itk5_pipeline/test_vtk9_itk5_pipeline.cpp)
- [`tests/test_qt6_smilx_gui/test_qt6_smilx_gui.cpp`](../../tests/test_qt6_smilx_gui/test_qt6_smilx_gui.cpp)
- [`tests/test_smili_imaging_workflows/test_smili_imaging_workflows.cpp`](../../tests/test_smili_imaging_workflows/test_smili_imaging_workflows.cpp)

### Project & Legacy Documentation (`docs/` & root)
- [`README.md`](../../README.md) — Updated root README with Qt 6/VTK 9/ITK 5 build guide and review summary.
- [`docs/qt6_port.txt`](../qt6_port.txt) — Initial Qt 5.15 → Qt 6 porting notes.
- [`docs/development-notes.txt`](../development-notes.txt) — Internal architecture notes (context menus, linked views, auto-level, 3D cursor).
- [`docs/paradigm.txt`](../paradigm.txt) — Coding and smart-pointer conventions.
- [`docs/todo.txt`](../todo.txt) — Tracked wishlist and historical UI/imaging items.
