"""Compare physical time increments on the same semi-discrete problem."""
from pathlib import Path
import subprocess
import h5py
import numpy as np
import yaml
from hyperflow.runtime.runner import binary, prepare, root


def test_bdf2_time_order(tmp_path):
    # Two-cell acoustic relaxation with a small initial pressure jump.
    # Fixed first-order flux avoids changing the spatial operator on refinement.
    states = []
    for steps in (10, 20, 40, 80):
        d = tmp_path/str(steps)
        d.mkdir()
        cfg = dict(mesh=str(root/'cases/basic/meshes/two.msh'), geometry='planar',
                   scale=1, boundaries={'outside':'outlet'}, model='perfect',
                   initial=[1,0,0,0,1], right=[1,0,0,0,.9], split=1,
                   scheme='bdf2', cfl=2, steps=steps, end_time=.5)
        f = d/'case.yaml'
        f.write_text(yaml.safe_dump(cfg))
        prepare(f, d, 'solve')
        subprocess.run([binary, 'input.h5'], cwd=d, check=True)
        with h5py.File(d/'latest.h5') as h:
            np.testing.assert_allclose(h['state'][:].ravel(), [steps,.5])
            states.append(h['U'][:])
    changes = np.linalg.norm(np.diff(states,axis=0),axis=(1,2))
    orders = np.log2(changes[:-1]/changes[1:])
    print('BDF2', changes, orders)
    assert np.all((orders>1.8) & (orders<2.2))


def test_air5_bdf2_time_order(tmp_path):
    import pytest
    if not (binary.parent/'air_probe').exists():
        pytest.skip('requires AIR_PROBE')
    base = root/'cases/basic/air'
    cfg = yaml.safe_load((base/'case.yaml').read_text())
    cfg.update(mesh=str(base/cfg['mesh']), scheme='bdf2', cfl=1.)
    states = []
    for steps in (10, 20, 40, 80):
        d = tmp_path/str(steps)
        d.mkdir()
        cfg['steps'] = steps
        f = d/'case.yaml'
        f.write_text(yaml.safe_dump(cfg))
        prepare(f, d, 'solve')
        subprocess.run([binary, 'input.h5'], cwd=d, check=True)
        with h5py.File(d/'latest.h5') as h:
            states.append(h['properties'][0,:2])
    changes = np.abs(np.diff(states,axis=0))
    orders = np.log2(changes[:-1]/changes[1:])
    print('Air-5 T, Tv', changes, orders)
    assert np.all((orders>1.8) & (orders<2.2))


def test_bdf2_warmup(tmp_path):
    cfg = yaml.safe_load((root/'cases/basic/two/case.yaml').read_text())
    cfg.update(mesh=str(root/'cases/basic/meshes/two.msh'), scheme='bdf2',
               steps=3, end_time=1.e-5, warmup_steps=2)
    f = tmp_path/'case.yaml'
    f.write_text(yaml.safe_dump(cfg))
    prepare(f, tmp_path, 'solve')
    subprocess.run([binary, 'input.h5'], cwd=tmp_path, check=True)
    h = np.genfromtxt(tmp_path/'history.csv', names=True, delimiter=',')
    np.testing.assert_array_equal(h['step'], [-1,0,1,2,3])
    np.testing.assert_allclose(h['time'], [0,0,1.e-5/3,2.e-5/3,1.e-5])
