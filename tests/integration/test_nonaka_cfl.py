"""Nonaka gas and shock data, independent of previous computed fields."""
import os
import sys


import h5py
import numpy as np
import pytest
import yaml

import hyperflow.runtime.runner as hf
from hyperflow.mesh.sphere import sphere

sys.path.insert(0,str(hf.root/'cases/engineering/nonaka/scripts'))
from nonaka import reference


def test_tutorial_coordinates():
    ref = reference()
    assert len(ref['upper'][0])==len(ref['lower'][0])==18
    np.testing.assert_allclose(ref['Eilmer'][:,0],[0,.102957],atol=1e-6)
    for name in ['T','Tv','N','O','NO','N2','O2']:
        x,v = ref[name]
        assert (np.diff(x)>0).all() and 0<x.min()<.002 and .10<x.max()<.11
        assert (v>0).all()
    # The PDF simplifies nearly flat paths independently for each species.
    x = np.linspace(.001,.10,40)
    total = sum(np.interp(x,*ref[k]) for k in ('N','O','NO','N2','O2'))
    np.testing.assert_allclose(total,1,atol=.015)


@pytest.mark.skipif('GDTK_RATES' not in os.environ or not (hf.binary.parent/'air_probe').exists(),
                    reason='requires AIR_PROBE and Park rates')
def test_air5_flux_restart(tmp_path):
    base = tmp_path/'mesh'
    sphere(base,8,8,140.)
    f = base/'case.yaml'
    c = yaml.safe_load(f.read_text())
    c.update(chemistry='park93-gdtk',scheme='lu-sgs',order=2,cfl=20,
             cfl_start=.5,cfl_ramp_steps=100,sgs_flux_jacobian=True,
             cfl_backoff=True,cfl_adaptive=True,sgs_mode_diffusion=True,sgs_cold_cfl=.5,sgs_relaxation=.65,steps=21)
    f.write_text(yaml.safe_dump(c))
    hf.run('solve',f,tmp_path/'begin')
    c['steps']=45
    f.write_text(yaml.safe_dump(c))
    hf.run('solve',f,tmp_path/'full')
    hf.run('resume',f,tmp_path/'rest',tmp_path/'begin')
    with h5py.File(tmp_path/'full/latest.h5') as a,h5py.File(tmp_path/'rest/latest.h5') as b:
        for key in ['U','partial','properties','cfl_cap','frozen_sound']:
            np.testing.assert_allclose(a[key][:],b[key][:],rtol=1e-10,atol=1e-12)
        assert (a['frozen_sound'][:]>0).all()
