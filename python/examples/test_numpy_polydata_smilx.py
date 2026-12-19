"""Interactive example: display a NumPy (N, 3) point cloud inside milxQtMain."""
import sys
import numpy as np
import PySMILI

if __name__ == "__main__":
    app = PySMILI.ensure_qapp(sys.argv)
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

    mainWindow = PySMILI.milxQtMain()
    model = PySMILI.model_from_numpy(points_array)
    model.generatePointModel(0.1)
    model.setWindowTitle("Model")

    mainWindow.addModel(model)
    mainWindow.show()

    sys.exit(app.exec())
