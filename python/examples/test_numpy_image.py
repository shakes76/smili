"""Interactive example: display a 3D NumPy array in milxQtImage."""
import sys
import numpy as np
from PySide6 import QtWidgets
import PySMILI

if __name__ == "__main__":
    app = PySMILI.ensure_qapp(sys.argv)
    mainWindow = QtWidgets.QMainWindow()
    app.setOrganizationName("PySMILI")
    app.setApplicationName("Image Viewer")

    # Canonical NumPy layout is (Z, Y, X)
    image_array = np.random.normal(loc=0.0, scale=1.0, size=(64, 96, 128)).astype(np.float32)
    print("image array shape:", image_array.shape)

    image = PySMILI.image_from_numpy(image_array, spacing=(1.0, 1.0, 1.5))
    image.setParent(mainWindow)
    image.generateImage()
    image.setWindowTitle("Image")

    mainWindow.setCentralWidget(image)
    mainWindow.resize(512, 512)
    mainWindow.show()

    sys.exit(app.exec())
