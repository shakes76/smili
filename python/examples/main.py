"""Interactive example: load and display a surface mesh in PySMILI."""
import sys
from PySide6 import QtWidgets
import PySMILI

filename = sys.argv[1] if len(sys.argv) > 1 else "femur.vtk"

if __name__ == "__main__":
    app = PySMILI.ensure_qapp(sys.argv)
    mainWindow = QtWidgets.QMainWindow()
    app.setOrganizationName("PySMILI")
    app.setApplicationName("Model Viewer")

    model = PySMILI.read_model(filename)
    model.setParent(mainWindow)
    model.generateModel()
    model.colourMapToJet()
    model.setWindowTitle("Model")

    mainWindow.setCentralWidget(model)
    mainWindow.resize(512, 512)
    mainWindow.show()

    sys.exit(app.exec())
