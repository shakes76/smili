"""Tier 1: Package import, exports, PySide6/Shiboken6 ABI, and OpenGL bootstrap checks."""

from __future__ import annotations

import subprocess
import sys

from PySide6 import QtCore, QtGui, QtWidgets
import PySMILI


def test_public_exports_present():
    required = [
        "milxQtWindow",
        "milxQtRenderWindow",
        "milxQtImage",
        "milxQtModel",
        "milxQtFile",
        "milxQtPlot",
        "milxQtMain",
        "QVTKOpenGLNativeWidget",
        "ViewType",
        "ViewerType",
        "OrientationType",
        "GlyphType",
        "init_opengl",
        "ensure_qapp",
        "image_from_numpy",
        "image_to_numpy",
        "model_from_numpy",
        "model_to_numpy",
        "image_from_vtk",
        "image_to_vtk",
        "model_from_vtk",
        "model_to_vtk",
        "read_image",
        "write_image",
        "read_model",
        "write_model",
    ]
    for name in required:
        assert name in PySMILI.__all__, f"Missing {name} in __all__"
        assert hasattr(PySMILI, name), f"Missing attribute {name}"


def test_no_legacy_sys_modules_pollution():
    assert "PySide" not in sys.modules
    assert "Shiboken" not in sys.modules


def test_qwidget_inheritance_and_signal_connection(qapp):
    assert issubclass(PySMILI.milxQtImage, QtWidgets.QWidget)
    assert issubclass(PySMILI.milxQtModel, QtWidgets.QWidget)
    assert issubclass(PySMILI.milxQtPlot, QtWidgets.QWidget)
    assert issubclass(PySMILI.milxQtMain, QtWidgets.QMainWindow)

    received: list[str] = []
    img = PySMILI.milxQtImage()
    img.nameChanged.connect(lambda name: received.append(name))
    img.setName("SyntheticTest")
    QtCore.QCoreApplication.processEvents()
    assert received == ["Img: SyntheticTest"]


def test_opengl_surface_format_core_profile(qapp):
    fmt = QtGui.QSurfaceFormat.defaultFormat()
    assert (fmt.majorVersion(), fmt.minorVersion()) >= (3, 2)
    assert fmt.profile() == QtGui.QSurfaceFormat.OpenGLContextProfile.CoreProfile


def test_warns_if_imported_after_qapplication():
    code = (
        "import warnings\n"
        "from PySide6.QtWidgets import QApplication\n"
        "app = QApplication([])\n"
        "with warnings.catch_warnings(record=True) as w:\n"
        "    warnings.simplefilter('always')\n"
        "    import PySMILI\n"
        "    assert any(issubclass(x.category, RuntimeWarning) for x in w), 'Expected RuntimeWarning'\n"
    )
    env = {"QT_QPA_PLATFORM": "offscreen"}
    import os

    full_env = os.environ.copy()
    full_env.update(env)
    proc = subprocess.run([sys.executable, "-c", code], env=full_env, capture_output=True, text=True)
    assert proc.returncode == 0, f"stderr: {proc.stderr}\nstdout: {proc.stdout}"
