"""Tier 2 + optional vtkmodules: milxQtPlot and native VTK Python bridge tests."""

from __future__ import annotations

import numpy as np
import pytest
import PySMILI


@pytest.mark.opengl
def test_plot_xy_and_xyz(qapp):
    x = [0.0, 1.0, 2.0, 3.0, 4.0]
    y = [0.0, 1.0, 4.0, 9.0, 16.0]
    z = [0.0, 0.5, 1.0, 1.5, 2.0]

    plot = PySMILI.milxQtPlot()
    assert plot.setXYData(x, y, "X", "Y")
    plot.generatePlot()

    plot3d = PySMILI.milxQtPlot()
    assert plot3d.setXYZData(x, y, z, "X", "Y", "Z")
    plot3d.generatePlot()

    assert plot.setXYData([], []) is False
    assert plot.setXYData([1.0], [1.0, 2.0]) is False


@pytest.mark.opengl
def test_plot_surface_from_image(qapp):
    y, x = np.mgrid[-2:2:16j, -2:2:16j]
    z = np.exp(-(x**2 + y**2)).astype(np.float32)
    img = PySMILI.image_from_numpy(z)

    plot = PySMILI.milxQtPlot()
    assert plot.setSourceImage(img)
    plot.setPlotTypeSurface()
    plot.generatePlot()


def test_vtkmodules_image_and_polydata_interop(qapp):
    dm = pytest.importorskip("vtkmodules.vtkCommonDataModel")
    src = pytest.importorskip("vtkmodules.vtkFiltersSources")

    # 3D vtkImageData round-trip (requires generateImage() for display-space export)
    vimg = dm.vtkImageData()
    vimg.SetDimensions(7, 5, 4)
    vimg.SetSpacing(1.0, 1.5, 2.0)
    vimg.AllocateScalars(10, 1)  # VTK_FLOAT
    ref_before = vimg.GetReferenceCount()
    img = PySMILI.image_from_vtk(vimg)
    assert vimg.GetReferenceCount() == ref_before
    assert img.nativeShape() == [7, 5, 4]
    assert img.to_numpy().shape == (4, 5, 7)

    # 2D vtkImageData preserves 2D dimension
    vimg2 = dm.vtkImageData()
    vimg2.SetDimensions(10, 7, 1)
    vimg2.AllocateScalars(10, 1)
    img2 = PySMILI.image_from_vtk(vimg2)
    assert img2.to_numpy().shape == (7, 10)

    # image_to_vtk rejects empty display-space imageData
    fresh = PySMILI.image_from_numpy(np.ones((4, 5, 6), dtype=np.float32))
    with pytest.raises(RuntimeError):
        PySMILI.image_to_vtk(fresh)

    # Export VTK-backed image directly
    vimg_out = PySMILI.image_to_vtk(img)
    assert vimg_out.GetDimensions() == (7, 5, 4)

    # vtkPolyData round-trip
    sphere = src.vtkSphereSource()
    sphere.SetThetaResolution(12)
    sphere.SetPhiResolution(12)
    sphere.Update()
    pd = sphere.GetOutput()
    pd_ref_before = pd.GetReferenceCount()
    mdl = PySMILI.model_from_vtk(pd)
    assert pd.GetReferenceCount() == pd_ref_before
    assert int(mdl.GetNumberOfPoints()) == pd.GetNumberOfPoints()

    pd_out = PySMILI.model_to_vtk(mdl)
    assert pd_out.GetNumberOfPoints() == pd.GetNumberOfPoints()

    # None / wrong-type safety
    with pytest.raises(ValueError):
        PySMILI.image_from_vtk(None)
    with pytest.raises(ValueError):
        PySMILI.image_to_vtk(None)
    with pytest.raises(TypeError):
        PySMILI.image_from_vtk(pd)
    with pytest.raises(TypeError):
        PySMILI.model_from_vtk(vimg)
