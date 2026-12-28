"""CFL controls are optional and must survive checkpoints exactly."""
import h5py
import numpy as np
import pytest
from hyperflow.runtime.runner import run
from test_flow import case, state


@pytest.mark.parametrize('opts', [
    dict(cfl_start=1), dict(cfl_adaptive=True), dict(cfl_ramp_steps=5,cfl_start=0),
    dict(sgs_relaxation=0), dict(sgs_relaxation=1.1), dict(sgs_mode_diffusion=True),
    dict(sgs_flux_jacobian=True),dict(cfl=10001), dict(cfl=11,scheme='bdf2',end_time=1e-5)])
def test_bad_cfl(tmp_path,opts):
    with pytest.raises(ValueError):
        run('mesh',case(tmp_path,**opts),tmp_path/'bad')


def test_adaptive_restart(tmp_path):
    opts = dict(cfl_start=.5,cfl=100,cfl_ramp_steps=50,cfl_backoff=True,
                cfl_adaptive=True,initial=[1,0,0,0,1],right=[.9,0,0,0,.95],
                split=1,boundaries={'outside':'outlet'})
    run('solve',case(tmp_path,steps=23,**opts),tmp_path/'first')
    f = case(tmp_path,steps=60,**opts)
    run('solve',f,tmp_path/'full')
    run('resume',f,tmp_path/'rest',tmp_path/'first')
    np.testing.assert_array_equal(state(tmp_path/'full'),state(tmp_path/'rest'))
    def history(name):
        return np.genfromtxt(tmp_path/name/'history.csv',names=True,delimiter=',')['cfl']
    assert history('full')[0]==pytest.approx(.5)
    np.testing.assert_equal(history('full')[23:],history('rest'))
    with h5py.File(tmp_path/'first/latest.h5') as h:
        assert h['cfl_cap'].shape==(2,1)


def test_common_relaxation(tmp_path):
    opts = dict(initial=[1,0,0,0,1],right=[.8,0,0,0,.9],split=1,
                boundaries={'outside':'outlet'},steps=1,cfl=5)
    run('solve',case(tmp_path,**opts),tmp_path/'full')
    run('solve',case(tmp_path,**opts,sgs_relaxation=.5),tmp_path/'half')
    initial = np.array([[1.,0,0,0,2.5],[.8,0,0,0,2.25]])
    np.testing.assert_allclose(state(tmp_path/'half'),(initial+state(tmp_path/'full'))/2,
                               rtol=1e-13,atol=1e-14)


def test_fixed_high_cfl_reached(tmp_path):
    f = case(tmp_path,steps=11,cfl=10000.,cfl_start=.5,cfl_ramp_steps=10)
    run('solve',f,tmp_path/'high')
    h = np.genfromtxt(tmp_path/'high/history.csv',names=True,delimiter=',')
    np.testing.assert_allclose(h['cfl'],np.geomspace(.5,10000,11))
    np.testing.assert_array_equal(h['cfl'],h['peak_sgs_cfl'])


@pytest.mark.parametrize('settings', [dict(cfl_finish=.5),dict(cfl_finish_step=20),
    dict(cfl_finish=.5,cfl_finish_step=10),dict(cfl_finish=100,cfl_finish_step=12)])
def test_invalid_finish(tmp_path,settings):
    with pytest.raises(ValueError):
        run('mesh',case(tmp_path,cfl=100,cfl_ramp_steps=10,**settings),tmp_path/'bad')


def test_finishing_stage_across_restart(tmp_path):
    controls = dict(cfl=100,cfl_start=.5,cfl_ramp_steps=5,cfl_finish_step=10,cfl_finish=1.)
    run('solve',case(tmp_path,steps=8,**controls),tmp_path/'before')
    cfg = case(tmp_path,steps=15,**controls)
    run('resume',cfg,tmp_path/'after',tmp_path/'before')
    h = np.genfromtxt(tmp_path/'after/history.csv',names=True,delimiter=',')
    np.testing.assert_array_equal(h['cfl'],[100.,100.,1.,1.,1.,1.,1.])
