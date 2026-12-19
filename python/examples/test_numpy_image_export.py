"""Interactive example: load an image file and export to a NumPy array."""
import sys
import PySMILI

filename = sys.argv[1] if len(sys.argv) > 1 else "brainweb165a10f17.mha"

if __name__ == "__main__":
    app = PySMILI.ensure_qapp(sys.argv)
    app.setOrganizationName("PySMILI")
    app.setApplicationName("Image Viewer")

    image = PySMILI.read_image(filename)
    arr, meta = image.to_numpy(return_meta=True)
    print("image array shape:", arr.shape, "dtype:", arr.dtype, "spacing:", meta["spacing"])

    import matplotlib.pyplot as plt

    slice_img = arr if arr.ndim == 2 or (arr.ndim == 3 and arr.shape[2] == 3) else arr[arr.shape[0] // 2]
    plt.imshow(slice_img)
    plt.title(f"Middle slice ({filename})")
    plt.show()
