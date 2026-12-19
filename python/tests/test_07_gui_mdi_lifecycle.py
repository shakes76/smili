"""Tier 2: milxQtMain MDI window lifecycle, ownership transfer, and clean GC shutdown tests."""

from __future__ import annotations

import gc

import pytest
from PySide6 import QtCore
from shiboken6 import Shiboken
import PySMILI


@pytest.mark.opengl
def test_mdi_add_image_model_tabs_and_clean_shutdown(qapp, synthetic_volume_3d, synthetic_cube_mesh):
    main = PySMILI.milxQtMain()

    img = PySMILI.image_from_numpy(synthetic_volume_3d, spacing=(1.0, 1.0, 1.5))
    img.setName("SyntheticVol")
    img.generateImage(True)

    pts, faces, scalars = synthetic_cube_mesh
    mdl = PySMILI.model_from_numpy(pts, faces=faces, point_scalars=scalars)
    mdl.setName("SyntheticCube")
    mdl.generateModel()

    main.addImage(img)
    main.addModel(mdl)
    main.setActiveWindow(img)
    QtCore.QCoreApplication.processEvents()

    assert int(main.getNumberOfWindows()) == 2
    assert int(main.getNumberOfImageWindows()) == 1
    assert int(main.getNumberOfModelWindows()) == 1
    assert main.activeImage() is not None

    main.tileTab()
    main.newTab()
    QtCore.QCoreApplication.processEvents()
    main.closeTab(1)
    QtCore.QCoreApplication.processEvents()

    # Closing main window must destroy owned WA_DeleteOnClose child widgets cleanly
    # without double-free during Python garbage collection.
    main.close()
    QtCore.QCoreApplication.processEvents()
    del img, mdl, main
    for _ in range(3):
        gc.collect()
        QtCore.QCoreApplication.processEvents()


@pytest.mark.opengl
def test_shiboken_ownership_transferred_on_add_image(qapp, synthetic_volume_3d):
    main = PySMILI.milxQtMain()
    img = PySMILI.image_from_numpy(synthetic_volume_3d)
    img.generateImage(True)
    main.addImage(img)
    assert Shiboken.isValid(img)
    # Dropping the Python variable alone must NOT destroy the C++ widget held by milxQtMain
    del img
    gc.collect()
    QtCore.QCoreApplication.processEvents()
    assert int(main.getNumberOfImageWindows()) == 1
    main.close()
    QtCore.QCoreApplication.processEvents()
    del main
    gc.collect()
