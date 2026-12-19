"""Inspect exported members of PySMILI."""
import inspect
import PySMILI

for name, value in inspect.getmembers(PySMILI):
    if not name.startswith("_"):
        print(f"Name: {name}, Type: {type(value)}")
