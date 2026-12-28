"""Compatibility entry point for hyperflow.post.stagnation."""
if __name__ == "__main__":
    from runpy import run_module
    run_module("hyperflow.post.stagnation", run_name="__main__")
else:
    from hyperflow.post.stagnation import *
