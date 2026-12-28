"""Compatibility entry point for hyperflow.runtime.runner."""
if __name__ == "__main__":
    from runpy import run_module
    run_module("hyperflow.runtime.runner", run_name="__main__")
else:
    from hyperflow.runtime.runner import *
