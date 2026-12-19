"""Interactive example: display a NumPy (N, 3) point cloud in milxQtModel."""
import sys
import numpy as np
from PySide6 import QtWidgets
import PySMILI

if __name__ == "__main__":
    app = PySMILI.ensure_qapp(sys.argv)
    mainWindow = QtWidgets.QMainWindow()
    app.setOrganizationName("PySMILI")
    app.setApplicationName("PolyData Viewer")

    points_array = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        dtype=np.float64,
    )

    model = PySMILI.model_from_numpy(points_array)
    model.setParent(mainWindow)
    model.generatePointModel(0.1)
    model.setWindowTitle("Model")

    mainWindow.setCentralWidget(model)
    mainWindow.resize(512, 512)
    mainWindow.show()

    sys.exit(app.exec())
