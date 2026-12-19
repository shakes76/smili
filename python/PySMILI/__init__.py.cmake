# =========================================================================
#   The Software is copyright (c) Commonwealth Scientific and Industrial
#   Research Organisation (CSIRO), ABN 41 687 119 230.
#   Licensed under the CSIRO BSD 3-Clause License.
# =========================================================================
"""PySMILI — Python bindings for SMILI built on Shiboken6 / PySide6."""

from __future__ import annotations

import os
import sys
import warnings


def _setup_windows_dll_paths() -> None:
    if sys.platform != "win32":
        return

    from shiboken6 import Shiboken
    from PySide6 import QtCore

    pkg_dir = os.path.abspath(os.path.dirname(__file__))
    candidates = [
        os.path.abspath(os.path.dirname(Shiboken.__file__)),
        os.path.abspath(os.path.dirname(QtCore.__file__)),
        pkg_dir,
    ]
    # Include build-tree bin/<Config> directories when imported from a build folder
    for rel in (
        os.path.join("..", "..", "bin", "Release"),
        os.path.join("..", "..", "bin", "RelWithDebInfo"),
        os.path.join("..", "..", "bin"),
        os.path.join("..", "..", "lib"),
    ):
        cand = os.path.abspath(os.path.join(pkg_dir, rel))
        if os.path.isdir(cand):
            candidates.append(cand)

    for dll_dir in candidates:
        if hasattr(os, "add_dll_directory"):
            try:
                os.add_dll_directory(dll_dir)
            except OSError:
                pass
        os.environ["PATH"] = os.fspath(dll_dir) + os.pathsep + os.environ.get("PATH", "")


# Preload required PySide6 modules (no sys.modules["PySide"] / ["Shiboken"] pollution)
from shiboken6 import Shiboken  # noqa: F401
from PySide6 import QtCore, QtGui, QtOpenGL, QtOpenGLWidgets, QtWidgets  # noqa: F401

_setup_windows_dll_paths()

from ._pysmili import *  # noqa: F401, F403, E402
from ._pysmili import (  # noqa: E402
    GlyphType,
    OrientationType,
    QVTKOpenGLNativeWidget,
    ViewerType,
    ViewType,
    milxQtFile,
    milxQtImage,
    milxQtMain,
    milxQtModel,
    milxQtPlot,
    milxQtRenderWindow,
    milxQtWindow,
)


def init_opengl() -> bool:
    """Configure Qt's default QSurfaceFormat for VTK OpenGL 3.2 Core Profile.

    Must be called before creating QApplication for QVTKOpenGLNativeWidget rendering.
    Returns True if the format was applied before QApplication existed.
    """
    fmt = QVTKOpenGLNativeWidget.defaultFormat()
    if QtCore.QCoreApplication.instance() is None:
        QtGui.QSurfaceFormat.setDefaultFormat(fmt)
        return True

    current = QtGui.QSurfaceFormat.defaultFormat()
    if (current.majorVersion(), current.minorVersion()) < (3, 2) or (
        current.profile() != QtGui.QSurfaceFormat.OpenGLContextProfile.CoreProfile
    ):
        warnings.warn(
            "PySMILI.init_opengl() called after QApplication was created; "
            "default QSurfaceFormat is not OpenGL 3.2+ Core Profile. "
            "Import PySMILI (or call init_opengl()) before creating QApplication.",
            RuntimeWarning,
            stacklevel=2,
        )
    return False


def ensure_qapp(argv: list[str] | None = None) -> QtWidgets.QApplication:
    """Return the active QApplication, creating one after init_opengl() if needed."""
    init_opengl()
    app = QtWidgets.QApplication.instance()
    if app is None:
        app = QtWidgets.QApplication(list(argv) if argv is not None else sys.argv)
    elif not isinstance(app, QtWidgets.QApplication):
        raise RuntimeError(
            "Existing QCoreApplication instance is not a QApplication."
        )
    return app


init_opengl()

__all__ = [
    "GlyphType",
    "OrientationType",
    "QVTKOpenGLNativeWidget",
    "ViewerType",
    "ViewType",
    "ensure_qapp",
    "init_opengl",
    "milxQtFile",
    "milxQtImage",
    "milxQtMain",
    "milxQtModel",
    "milxQtPlot",
    "milxQtRenderWindow",
    "milxQtWindow",
]
