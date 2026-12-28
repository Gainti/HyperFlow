import json
from test_flow import case
import subprocess
import yaml
import numpy as np
import h5py
from hyperflow.config.prepare import prepare
from hyperflow.runtime.runner import binary, root, run
from hyperflow.mesh.channel import channel
from hyperflow.physics.mixtures import intervals
import pytest

def test_profile():
    assert intervals([0,1,2,3,4],[0,2,0,2,0],1)['segments']==[[.5,1.5],[2.5,3.5]]
    assert not intervals([0,1],[0,0],1)['segments']
    assert intervals([0,1],[2,2],1)['right_open']

air=pytest.mark.skipif(not (binary.parent/'air_probe').exists(),reason='build with AIR_PROBE')

@air
@pytest.mark.parametrize('model',['air5-1T','air5-2T','air11-1T','air11-2T'])
@pytest.mark.parametrize('geom',['3d','planar','axisymmetric'])
def test_frozen(tmp_path,model,geom):
    mesh=tmp_path/'grid.msh'
    channel(mesh,2,2)
    bc=dict(top='slip',bottom='axis' if geom=='axisymmetric' else 'slip',
            left='farfield',right='outlet')
    if geom=='3d':
        mesh=root/'cases/basic/meshes/cube.msh'
        bc={'outside':'farfield'}
    y={'N2':.767,'O2':.233}
    if '11' in model:
        y['N2']-=1e-8
        y['N2+']=1e-8
    f=case(tmp_path,mesh=str(mesh),geometry=geom,model=model,boundaries=bc,steps=3,
        chemistry='frozen',heavy_mass_fractions=y,ne_threshold=1e15,
        Tv_T=.8 if '2T' in model else 1,initial=[.1,120,0,0,120000])
    d=tmp_path/'air'
    run('solve',f,d)
    result=json.loads((d/'diagnostic.json').read_text())
    assert result['stop_reason']=='step_limit'
    assert ('Ev' in result['equations'])==model.endswith('2T')
    assert ('N2+' in result['equations'])==('11' in model)
    assert result['budget']['N_relative']<1e-12
    assert result['budget']['O_relative']<1e-12
    if '11' in model:
        assert result['budget']['quasineutrality']<1e-14
    assert 'shock_distance_m' not in result['targets']
    with h5py.File(d/'latest.h5') as ck:
        np.testing.assert_allclose(ck['properties'][:,2],120000,rtol=1e-9)
        np.testing.assert_allclose(ck['U'][:,1],12,rtol=1e-9)
        assert (ck['properties'][0,3]>0)==('11' in model)
        import vtk
        from vtk.util.numpy_support import vtk_to_numpy
        reader=vtk.vtkXMLUnstructuredGridReader()
        reader.SetFileName(str(d/'volume/field_000003.vtu'))
        reader.Update()
        data=reader.GetOutput().GetCellData()
        assert data.HasArray('fallback_count') and data.HasArray('limiter_strength')
        assert not data.HasArray('U')
        assert bool(data.HasArray('Y_e'))==('11' in model)
        fractions=[vtk_to_numpy(data.GetArray(i)) for i in range(data.GetNumberOfArrays())
                   if data.GetArrayName(i).startswith('Y_')]
        np.testing.assert_allclose(sum(fractions),1,rtol=1e-12)
        np.testing.assert_allclose(vtk_to_numpy(data.GetArray('Mach')),
                                   120/ck['frozen_sound'][:].ravel(),rtol=1e-9)

@air
def test_air_source(tmp_path):
    run('solve',root/'cases/basic/air/case.yaml',tmp_path/'react')
    with h5py.File(tmp_path/'react/latest.h5') as h:
        print('react',h['properties'][0],h['state'][:])
        assert h['state'][1,0]==1e-7
        np.testing.assert_allclose(h['properties'][0,:2],[5838.60964476,3820.14069363],rtol=.005)

@air
@pytest.mark.parametrize('order',[1,2])
def test_forebody_trace(tmp_path,order):
    from hyperflow.mesh.sphere import sphere
    from hyperflow.post.stagnation import extract
    sphere(tmp_path/'input',12,16,100 if order==2 else None)
    f=tmp_path/'input/case.yaml'
    c=yaml.safe_load(f.read_text())
    c.update(chemistry='mutation-reference',steps=10,order=order)
    f.write_text(yaml.safe_dump(c))
    d=tmp_path/'out'
    run('solve',f,d)
    extract(d)
    with h5py.File(d/'latest.h5') as h:
        assert h['partial'][:].min()>=0
        np.testing.assert_allclose(h['partial'][:,:5].sum(1),h['U'][:,0],rtol=1e-13)
    assert np.loadtxt(d/'history.csv',skiprows=1,delimiter=',')[:,-1].sum()>0


def test_radial_layers():
    from hyperflow.mesh.sphere import radii
    r = radii(16,50)
    assert len(r)==17 and r[0]==.012 and r[-1]==.007
    widths = -np.diff(r)
    np.testing.assert_allclose(widths[-1],50e-6)
    assert np.all(np.diff(widths)<0)
    np.testing.assert_array_equal(radii(16),np.linspace(.012,.007,17))
    for bad in (0,400,-1):
        with pytest.raises(ValueError):
            radii(16,bad)


@air
@pytest.mark.parametrize('model',['air5-1T','air5-2T','air11-1T','air11-2T'])
def test_air_entropy_wave(tmp_path,model):
    # Supersonic frozen entropy wave. Measure the spatial operator at t=0.
    errors=[]
    for n in (40,80,160):
        mesh=tmp_path/f'{n}.msh'
        channel(mesh,n)
        d=tmp_path/str(n)
        d.mkdir()
        f=case(tmp_path,mesh=str(mesh),model=model,chemistry='frozen',
               heavy_mass_fractions=({'N2':.76699999,'N2+':1e-8,'O2':.233} if '11' in model else {'N2':.767,'O2':.233}),ne_threshold=1e16,
               initial=[1,800,0,0,101325],scheme='explicit',order=2,steps=1,
               boundaries=dict(top='slip',bottom='slip',left='outlet',right='outlet'))
        prepare(f,d,'solve')
        with h5py.File(d/'input.h5','r+') as h:
            x=h['cells'][:,0]
            rho=1+.2*np.sin(2*np.pi*x)*np.sinc(1/n)
            h['initial'][:,0]=rho
        subprocess.run([binary,'input.h5'],cwd=d,check=True)
        with h5py.File(d/'latest.h5') as h:
            dt=h['state'][1,0]
            rate=(h['U'][:,0]-rho)/dt
            np.testing.assert_allclose(h['partial'][:,:10].sum(axis=1),h['U'][:,0])
            assert h['partial'][:].min()>=0
        exact=-800*.4*np.pi*np.cos(2*np.pi*x)*np.sinc(1/n)
        errors.append(np.mean(abs(rate[2:-2]-exact[2:-2]))/800)
    orders=np.log2(np.divide(errors[:-1],errors[1:]))
    print(model,'density L1 / speed',errors,orders)
    assert orders.min()>1.8


@air
def test_air11_wall_atom_recombination(tmp_path):
    # Homogeneous initial gas in a sealed box. Only surface reactions
    # can change atomic mass. An N atom returns in N2, O in O2.
    f=case(tmp_path,model='air11-2T',chemistry='frozen',order=2,
           heavy_mass_fractions={'N':.1,'O':.2,'N2':.5,'O2':.2},
           initial=[.01,0,0,0,5000],ne_threshold=1.e16,transport='mutation',
           wall_gamma=.1,wall_T=1500,boundaries={'outside':'wall'},steps=1,cfl=.1)
    dest=tmp_path/'air'
    run('solve',f,dest)
    with h5py.File(dest/'latest.h5') as h:
        a=h['partial'][:,5:10]
        assert np.all(a[:,0]<.001) and np.all(a[:,1]<.002)
        np.testing.assert_allclose(a[:,0]+a[:,3],.006,rtol=1e-12)
        np.testing.assert_allclose(a[:,1]+a[:,4],.004,rtol=1e-12)
    wall=np.genfromtxt(dest/'wall.csv',delimiter=',',names=True)
    assert np.all(wall['q_diff']>0)


@air
def test_air11_parallel_local(tmp_path,monkeypatch):
    # Retain the thread consistency check on a synthetic pressure jump.
    channel(tmp_path/'grid.msh',17,8,length=2)
    f=tmp_path/'case.yaml'
    cfg=yaml.safe_load((root/'cases/basic/ion/case.yaml').read_text())
    cfg.update(mesh='grid.msh',steps=12,order=2,scheme='local',
               boundaries=dict(left='outlet',right='outlet',top='slip',bottom='slip'))
    f.write_text(yaml.safe_dump(cfg))
    for t in ['1','4']:
        monkeypatch.setenv('OMP_NUM_THREADS',t)
        run('solve',f,tmp_path/t)
    with h5py.File(tmp_path/'1/latest.h5') as a,h5py.File(tmp_path/'4/latest.h5') as b:
        for key in ['U','partial','properties']:
            np.testing.assert_array_equal(a[key][:],b[key][:])
        assert a['state'][1,0]==0
    cfg.update(end_time=.001)
    f.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ValueError,match='pseudo-time'):
        run('solve',f,tmp_path/'unsteady')
