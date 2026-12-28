"""Exercise both the package API and the original source-tree commands."""
import os
from pathlib import Path
import subprocess
import sys

from hyperflow.config.prepare import prepare
from hyperflow.runtime.runner import root, run


def test_compatibility_imports():
    import hf
    import grid
    from hyperflow.mesh.grid import convert
    assert hf.root == root == Path(__file__).resolve().parents[2]
    assert hf.prepare is prepare and hf.run is run
    assert grid.convert is convert


def test_cli_from_outside_checkout(tmp_path):
    env = os.environ.copy()
    # Keep dependency paths, remove the checkout from the module search path.
    env['PYTHONPATH'] = os.pathsep.join(
        p for p in env.get('PYTHONPATH', '').split(os.pathsep)
        if p and Path(p).resolve() != root/'python')
    subprocess.run([sys.executable, root/'python/hf.py', 'mesh', '-o', 'mesh'],
                   cwd=tmp_path, env=env, check=True)
    assert (tmp_path/'mesh/input.h5').is_file()


def test_script_aliases():
    for path in (root/'scripts').iterdir():
        if path.is_symlink():
            assert path.resolve(strict=True).is_relative_to(root), path
