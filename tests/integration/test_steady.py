"""Pseudo-time defaults, CFL ramp, stopping criteria and restart."""
import h5py
import numpy as np
import pytest
from hyperflow.runtime.runner import run
from test_flow import case, state
from hyperflow.post.diagnose import evaluate


@pytest.mark.parametrize('model', ['perfect','air5-1T','air5-2T','air11-1T','air11-2T'])
def test_default_scheme(tmp_path,model):
    opts = {} if model == 'perfect' else dict(
        chemistry='frozen', heavy_mass_fractions={'N2':1.}, ne_threshold=1e15)
    for transient in [False,True]:
        d = tmp_path/str(transient)
        f = case(tmp_path,model=model,end_time=1e-8 if transient else 0,**opts)
        run('mesh',f,d)
        with h5py.File(d/'input.h5') as h:
            implicit = not (transient or model.startswith('air11'))
            assert h.attrs['scheme']==('lu-sgs' if implicit else 'explicit')
            assert h['params'][7]==int(implicit)


@pytest.mark.parametrize('opts', [
    {'scheme':'local','cfl_ramp_steps':4},
    {'scheme':'explicit','cfl':1.1},
    {'scheme':'lu-sgs','end_time':1.},
    {'cfl_ramp_steps':-1}, {'cfl_ramp_steps':1.5}, {'steady_window':1},
    {'scheme':'explicit','steady_window':10}])
def test_reject_inconsistent_controls(tmp_path,opts):
    with pytest.raises(ValueError):
        run('mesh',case(tmp_path,**opts),tmp_path/'bad')


def test_ramp_restart(tmp_path):
    opts = dict(initial=[1,0,0,0,1],right=[.125,0,0,0,.1],split=1,
                boundaries={'outside':'outlet'},steps=1,cfl=2.,cfl_ramp_steps=6)
    run('solve',case(tmp_path,**opts),tmp_path/'one')
    run('solve',case(tmp_path,**dict(opts,cfl=.2,cfl_ramp_steps=0)),tmp_path/'slow')
    np.testing.assert_allclose(state(tmp_path/'one'),state(tmp_path/'slow'),rtol=1e-14)
    f = case(tmp_path,**dict(opts,steps=9))
    run('solve',f,tmp_path/'full')
    run('resume',f,tmp_path/'resumed',tmp_path/'one')
    np.testing.assert_array_equal(state(tmp_path/'full'),state(tmp_path/'resumed'))
    with h5py.File(tmp_path/'resumed/latest.h5') as ck:
        assert ck['state'][:,0].tolist()==[9,0]


def test_steady_stop(tmp_path):
    d = tmp_path/'steady'
    run('solve',case(tmp_path,steps=40,steady_window=8,cfl_ramp_steps=10),d)
    assert evaluate(d,8)['debug_pass']
    with h5py.File(d/'latest.h5') as ck:
        assert ck['state'][:,0].tolist()==[11,0]


def test_backoff_restart(tmp_path):
    opts = dict(initial=[1,10,0,0,1],right=[.125,-10,0,0,.1],split=1,
                boundaries={'outside':'outlet'},steps=1,cfl=10,cfl_backoff=True)
    run('solve',case(tmp_path,**opts),tmp_path/'one')
    with h5py.File(tmp_path/'one/latest.h5') as ck:
        assert 0 < ck['cfl_cap'][0,0] < 10
    f = case(tmp_path,**dict(opts,steps=5))
    run('solve',f,tmp_path/'full')
    run('resume',f,tmp_path/'resumed',tmp_path/'one')
    np.testing.assert_array_equal(state(tmp_path/'full'),state(tmp_path/'resumed'))


@pytest.mark.parametrize('value',[0,-1,1,True,'.nan','inf','bad'])
def test_invalid_tolerance(tmp_path,value):
    with pytest.raises(ValueError):
        run('mesh',case(tmp_path,residual_tolerance=value),tmp_path/'bad')


def test_yaml_stopping(tmp_path):
    import yaml
    f=case(tmp_path,steady_window=4)
    config=yaml.safe_load(f.read_text())
    del config['steps']
    f.write_text(yaml.safe_dump(config))
    run('mesh',f,tmp_path/'defaults')
    with h5py.File(tmp_path/'defaults/input.h5') as h:
        assert h['params'][0]==10000 and h['residual_tolerance'][0]==1e-4
    f=case(tmp_path,steps=8,residual_tolerance='1e-7')
    run('solve',f,tmp_path/'limited')
    result=evaluate(tmp_path/'limited')
    assert result['residual_tolerance']==1e-7 and result['steps']==8
    assert result['window']==200 and not result['debug_pass']


def test_residual_threshold_changes_stop(tmp_path):
    # The stationary contact diffuses under HLLE with zero net boundary flux.
    steps=[]
    for tol in ('1e-3','1e-7'):
        d=tmp_path/tol
        run('solve',case(tmp_path,initial=[1,0,0,0,1],right=[.125,0,0,0,1],
            boundaries={'outside':'slip'},split=1,steps=500,cfl=1,
            steady_window=2,residual_tolerance=tol),d)
        result=evaluate(d)
        assert result['debug_pass'] and max(result['residual'].values())<=float(tol)
        steps.append(result['steps'])
    assert steps[0]<steps[1]<500


@pytest.mark.parametrize('method',['analytic','unsupported'])
def test_invalid_chemistry_jacobian(tmp_path,method):
    with pytest.raises(ValueError,match='chemistry_jacobian'):
        run('mesh',case(tmp_path,chemistry_jacobian=method),tmp_path/'bad')


def test_failed_jacobian_report(tmp_path,monkeypatch):
    import json
    import subprocess

    def fail(command,cwd,check):
        (cwd/'advance_failure.txt').write_text('7 source Jacobian perturbation local cell 2 column 0')
        raise subprocess.CalledProcessError(1,command)

    monkeypatch.setattr(subprocess,'run',fail)
    d=tmp_path/'failed'
    with pytest.raises(subprocess.CalledProcessError):
        run('solve',case(tmp_path),d)
    failure=json.loads((d/'diagnostic.json').read_text())
    assert not failure['debug_pass'] and 'jacobian_failure' in failure['issues']
    assert 'local cell 2' in failure['failures']['advance_failure.txt']


def test_monitor_alignment(tmp_path):
    d=tmp_path/'history'
    run('solve',case(tmp_path,steps=3),d)
    path=d/'engineering.csv'
    rows=path.read_text().splitlines()
    path.write_text('\n'.join(rows[:-1]))
    with pytest.raises(ValueError,match='incomplete engineering'):
        evaluate(d)
