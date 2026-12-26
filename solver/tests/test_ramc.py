import numpy as np
from ramc import grid, trajectory, length, R, angle, xt, generate
import yaml


def test_ramc(tmp_path):
    x,y=grid(12,8,True)
    assert x.shape==(33,13)
    assert np.isclose(x[-1,-1],length)
    assert np.allclose(y[0],0)
    assert np.allclose((x[:9,-1]-R)**2+y[:9,-1]**2,R**2)
    assert np.allclose(y[8:,-1],R*np.cos(angle)+(x[8:,-1]-xt)*np.tan(angle))
    assert np.all(np.diff(y[1:],axis=1)<0)
    generate(tmp_path/'case',12,8,ft=230000,stretch=True)
    cfg=yaml.safe_load((tmp_path/'case/case.yaml').read_text())
    assert cfg['initial'][1]==7680
    assert trajectory(225000)[4]>cfg['initial'][4]>trajectory(235000)[4]


def test_rake_layers():
    x,y=grid(16,8,rake=True)
    assert np.all(np.diff(y[1:],axis=1)<0)
    distances=np.hypot(x[-1]-x[-1,-1],y[-1]-y[-1,-1])[::-1]
    probes=np.array([.96,1.84,2.70,3.58,4.46,5.34,6.20,7.08])/100
    assert len(np.unique(np.searchsorted(distances,probes)))==8
    assert np.isclose(trajectory(235000)[4],3.83996)
