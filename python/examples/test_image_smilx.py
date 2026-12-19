"""Interactive example: load an image file into milxQtMain (sMILX MDI)."""
import sys
import PySMILI

filename = sys.argv[1] if len(sys.argv) > 1 else "brainweb165a10f17.mha"

if __name__ == "__main__":
    app = PySMILI.ensure_qapp(sys.argv)
    app.setOrganizationName("PySMILI")
    app.setApplicationName("Image Viewer")

    mainWindow = PySMILI.milxQtMain()
    image = PySMILI.read_image(filename)
    image.generateImage()
    image.setWindowTitle("Image")
    print("image shape (zyx):", image.to_numpy().shape)

    mainWindow.addImage(image)
    mainWindow.show()

    sys.exit(app.exec())
