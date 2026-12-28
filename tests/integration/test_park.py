import json
import os
import subprocess
import yaml
import numpy as np
import h5py
from hyperflow.runtime.runner import binary, root, run
import pytest
from test_flow import case
import hyperflow.physics.park as park

pytestmark=pytest.mark.skipif('GDTK_RATES' not in os.environ or not (binary.parent/'air_probe').exists(),
                              reason='needs optional GDTk source and Mutation++')


def test_park_data():
    a,_=park.load(5)
    b,_=park.load(11)
    np.testing.assert_array_equal(a[:,:4],b[:5,:4])
    for start in [4,15,26]:
        np.testing.assert_array_equal(a[:,start:start+5],b[:5,start+6:start+11])
    A,n,E,s=a[0,:4]
    np.testing.assert_allclose(A*6000**n*np.exp(-E/6000),7e15*6000**(-1.6)*np.exp(-113200/6000),rtol=1e-13)


@pytest.mark.parametrize('model',['air5-1T','air5-2T','air11-1T','air11-2T'])
@pytest.mark.parametrize('geom',['planar','axisymmetric','3d'])
def test_park_flow(tmp_path,model,geom):
    from hyperflow.mesh.channel import channel
    mesh=tmp_path/'grid.msh'
    channel(mesh,2,2)
    bc=dict(top='slip',bottom='axis' if geom=='axisymmetric' else 'slip',left='outlet',right='outlet')
    if geom=='3d':
        mesh=root/'cases/basic/meshes/cube.msh'
        bc={'outside':'outlet'}
    y={'N2':.767,'O2':.233}
    opts=dict(mesh=str(mesh),geometry=geom,model=model,boundaries=bc,steps=20,cfl=1e-6,
        chemistry='park93-gdtk',heavy_mass_fractions=y,ne_threshold=1e15,
        Tv_T=.8 if '2T' in model else 1,initial=[.1,10,0,0,172914.1193690364])
    d=tmp_path/'run'
    run('solve',case(tmp_path,**opts),d)
    with h5py.File(d/'latest.h5') as ck:
        p=ck['properties'][:]
        assert np.all((p[:,0]>4000)&(p[:,0]<6000))
        assert (p[0,3]>0)==('11' in model)
        np.testing.assert_allclose(ck['U'][:,0],.1,rtol=1e-10)
        assert ck['partial'][:].min()>=0
        assert ck['partial'][0,6 if '11' in model else 1]>0

@pytest.mark.skipif(not (binary.parent/'reactor').exists(),reason='build REACTOR')
def test_park_integrators():
    table,_=park.load(5)
    data=' '.join(map(str,table.ravel()))
    result=subprocess.check_output([binary.parent/'reactor','--park'],text=True,input=data)
    print(result)
    assert len(result.splitlines())==9

def test_ion_line(tmp_path):
    from hyperflow.post.profiles import profile
    d=tmp_path/'ion'
    run('solve',root/'cases/basic/ion/case.yaml',d)
    r=profile(d,[0.,.5,0.],[1.,0.,0.],1.99,101)
    assert r['profiles'][1]['peak']>0
    assert len(r['profiles'])==3

@pytest.mark.parametrize('ion',[0,1e-12,1e-5])
def test_ion_diffusion(tmp_path,ion):
    c=yaml.safe_load((root/'cases/basic/ion/case.yaml').read_text())
    del c['mesh']
    c.update(transport='mutation',steps=5,chemistry='frozen',
             heavy_mass_fractions={'N2':.767-ion,'O2':.233,'N2+':ion})
    d=tmp_path/'diff'
    run('solve',case(tmp_path,**c),d)
    with h5py.File(d/'latest.h5') as ck:
        assert np.isfinite(ck['U'][:]).all()
        assert (ck['properties'][0,3]==0)==(ion==0)

@pytest.mark.parametrize('scheme',['explicit','lu-sgs'])
def test_steady_air(tmp_path,scheme):
    # Uniform open volume at 6000 K. Both steps start with a chemical imbalance.
    f=case(tmp_path,model='air5-2T',initial=[.1,0,0,0,172914.1193690364],
        scheme=scheme,steps=3,cfl=1e-6,chemistry='park93-gdtk',Tv_T=.8,
        heavy_mass_fractions={'N2':.767,'O2':.233},boundaries={'outside':'outlet'})
    d=tmp_path/'case'
    run('solve',f,d)
    with h5py.File(d/'latest.h5') as h:
        assert h['partial'][0,1]>0
        assert (h['state'][1,0]==0)==(scheme=='lu-sgs')
        assert h['properties'][0,0]<6000

def test_trace_implicit(tmp_path):
    from hyperflow.mesh.sphere import sphere
    sphere(tmp_path/'input',6,8)
    f=tmp_path/'input/case.yaml'
    c=yaml.safe_load(f.read_text())
    c.update(steps=5,chemistry='park93-gdtk',scheme='lu-sgs',cfl=1)
    f.write_text(yaml.safe_dump(c))
    run('solve',f,tmp_path/'sgs')
    history=np.genfromtxt(tmp_path/'sgs/history.csv',names=True,delimiter=',')
    assert history['block_fallback_cells'].sum()>0
    d=tmp_path/'sgs'
    report=json.loads((d/'diagnostic.json').read_text())
    cells=np.genfromtxt(d/'cell_health.csv',names=True,delimiter=',',ndmin=1)
    assert cells['fallback_count'].sum()==history['block_fallback_cells'].sum()
    assert report['health']['fallback_fraction']==pytest.approx(
        cells['fallback_count'].sum()/cells['sweeps'].sum())
    assert 'local_fallback' in report['issues']
    assert cells['jacobian_condition_estimate'].min()>=1
    series=np.genfromtxt(d/'convergence.csv',names=True,delimiter=',',ndmin=1)
    assert series['R_N2'][-1]==pytest.approx(report['equations']['N2'])


def probe_balance(*args):
    import io
    probe = binary.parent/'park_balance'
    if not probe.exists():
        pytest.skip('requires park_balance')
    data = ' '.join(map(str,park.load(5)[0].ravel()))
    return np.loadtxt(io.StringIO(subprocess.check_output([probe,*args],text=True,input=data)))


def test_park_detailed_balance():
    result = probe_balance()
    assert result.shape==(80,6)
    assert np.all(np.isfinite(result)) and np.all(result[:,4]>0)
    assert np.max(result[:,5])<1e-9


def test_park_forward_sources():
    # Independent SI rates for the specified reactants, including atomic colliders.
    result = probe_balance('--forward')
    assert result.shape==(10,7)
    nu = np.array([[2,0,0,-1,0],[0,2,0,0,-1],[1,1,-1,0,0],
                   [1,-1,-1,0,1],[1,-1,1,-1,0]])
    for two,k,*values in result:
        t = 6000 if two else 8000
        rates = [7e15*t**-1.6*np.exp(-113200/t)*3*(5+2*4.2857),
                 2e15*t**-1.5*np.exp(-59500/t)*(5+2*5),
                 5e9*np.exp(-75500/t)*(5+2*20),
                 8.4e6*np.exp(-19450/8000)*2,
                 6.4e11/8000*np.exp(-38400/8000)*6]
        np.testing.assert_allclose(values,rates[int(k)]*nu[int(k)],rtol=1e-11,atol=1e-12)


def test_analytic_park_jacobian(tmp_path):
    opts=dict(model='air5-2T',chemistry='park93-gdtk',scheme='lu-sgs',
              chemistry_jacobian='analytic',heavy_mass_fractions={'N2':.767,'O2':.233},
              initial=[.1,3200,0,0,130000],Tv_T=.8,steps=5,sgs_flux_jacobian=True)
    run('solve',case(tmp_path,**opts),tmp_path/'analytic')
    path=tmp_path/'analytic/input.h5'
    subprocess.run([binary.parent/'park_jacobian_check',path],check=True)
    opts['chemistry_jacobian']='finite-difference'
    run('solve',case(tmp_path,**opts),tmp_path/'fd')
    with h5py.File(tmp_path/'analytic/latest.h5') as a,h5py.File(tmp_path/'fd/latest.h5') as b:
        np.testing.assert_allclose(a['U'][:],b['U'][:],rtol=1e-6,atol=1e-12)
        np.testing.assert_allclose(a['partial'][:],b['partial'][:],rtol=1e-5,atol=1e-12)
