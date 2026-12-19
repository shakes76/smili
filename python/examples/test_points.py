"""Interactive example: build a point model via InsertNextPoint."""
import sys
from PySide6 import QtWidgets
import PySMILI

if __name__ == "__main__":
    app = PySMILI.ensure_qapp(sys.argv)
    mainWindow = QtWidgets.QMainWindow()
    app.setOrganizationName("PySMILI")
    app.setApplicationName("PolyData Viewer")

    model = PySMILI.milxQtModel(mainWindow)
    model.InsertNextPoint(1.0, 0.0, 0.0)
    model.InsertNextPoint(0.0, 1.0, 0.0)
    model.InsertNextPoint(0.0, 0.0, 1.0)
    model.generatePointModel(0.1)
    model.setWindowTitle("Model")

    mainWindow.setCentralWidget(model)
    mainWindow.resize(512, 512)
    mainWindow.show()

    sys.exit(app.exec())
