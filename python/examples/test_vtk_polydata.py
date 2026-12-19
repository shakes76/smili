"""Interactive example: bridge a native Python vtkmodules vtkPolyData into PySMILI."""
import sys
from PySide6 import QtWidgets
from vtkmodules.vtkFiltersSources import vtkSphereSource
import PySMILI

if __name__ == "__main__":
    app = PySMILI.ensure_qapp(sys.argv)
    mainWindow = QtWidgets.QMainWindow()
    app.setOrganizationName("PySMILI")
    app.setApplicationName("VTK PolyData Bridge Viewer")

    sphere = vtkSphereSource()
    sphere.SetThetaResolution(32)
    sphere.SetPhiResolution(32)
    sphere.Update()

    model = PySMILI.model_from_vtk(sphere.GetOutput())
    model.setParent(mainWindow)
    model.generateModel()
    model.colourMapToJet()
    model.setWindowTitle("VTK Sphere in PySMILI")

    mainWindow.setCentralWidget(model)
    mainWindow.resize(512, 512)
    mainWindow.show()

    sys.exit(app.exec())
