"""Compatibility entry point for hyperflow.post.diagnose."""
if __name__ == "__main__":
    from runpy import run_module
    run_module("hyperflow.post.diagnose", run_name="__main__")
else:
    from hyperflow.post.diagnose import *
