"""Compatibility entry point for hyperflow.post.profiles."""
if __name__ == "__main__":
    from runpy import run_module
    run_module("hyperflow.post.profiles", run_name="__main__")
else:
    from hyperflow.post.profiles import *
