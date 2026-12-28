from test_flow import case,state
from hyperflow.mesh.channel import channel
import numpy as np
from hyperflow.runtime.runner import run


def test_couette(tmp_path):
    mesh=tmp_path/'couette.msh'
    channel(mesh,1,10)
    d=tmp_path/'couette'
    f=case(tmp_path,mesh=str(mesh),initial=[1,0,0,0,287.05*300],steps=8000,
           scheme='lu-sgs',mu=10,k=10045,wall_T=300,lid=1,flux='hllc',cfl=1,
           boundaries=dict(top='wall',bottom='wall',left='outlet',right='outlet'))
    run('solve',f,d)
    u=state(d)
    err=max(abs(u[:,1]/u[:,0]-(np.arange(10)+.5)/10))
    print('Couette Linf',err)
    assert err<1e-5


def test_balance(tmp_path):
    mesh=tmp_path/'box.msh'
    channel(mesh,1,10)
    d=tmp_path/'box'
    f=case(tmp_path,mesh=str(mesh),initial=[1,0,0,0,287.05*310],steps=1,
           scheme='explicit',mu=1,k=1000,wall_T=300,flux='hllc',
           boundaries=dict(top='wall',bottom='wall',left='slip',right='slip'))
    run('solve',f,d)
    heat=np.genfromtxt(d/'monitor.csv',delimiter=',',names=True)['heat_W']
    np.testing.assert_allclose(heat,2*1000*10/.05,rtol=1e-12)
    t=np.loadtxt(d/'history.csv',delimiter=',',skiprows=1)[1]
    loss=287.05*310/.4-state(d)[:,4].mean()
    np.testing.assert_allclose(loss,t*heat,rtol=1e-9)
