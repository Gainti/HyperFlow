"""Compatibility entry point for hyperflow.mesh.sphere."""
if __name__ == "__main__":
    from runpy import run_module
    run_module("hyperflow.mesh.sphere", run_name="__main__")
else:
    from hyperflow.mesh.sphere import *
