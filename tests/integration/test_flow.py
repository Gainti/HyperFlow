import subprocess
import yaml
import numpy as np
import h5py
from hyperflow.config.prepare import prepare
from hyperflow.runtime.runner import binary, post, root, run
import pytest
import vtk
from vtk.util.numpy_support import vtk_to_numpy

def case(tmp,**opts):
    c=yaml.safe_load((root/'cases/basic/two/case.yaml').read_text())
    c['mesh']=str(root/'cases/basic/meshes/two.msh')
    c.update(opts)
    f=tmp/'test.yaml'
    f.write_text(yaml.safe_dump(c))
    return f

def state(d):
    with h5py.File(d/'latest.h5') as h:
        return h['U'][:]

def test_uniform(tmp_path):
    d=tmp_path/'out'
    run('solve',case(tmp_path),d)
    reader=vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(d/'field.vtu'))
    reader.Update()
    grid=reader.GetOutput()
    assert grid.GetNumberOfCells()==2 and grid.GetCell(0).GetNumberOfPoints()==4
    data=grid.GetCellData()
    np.testing.assert_array_equal(vtk_to_numpy(data.GetArray('cell_id')),[10,11])
    assert not data.HasArray('U')
    np.testing.assert_allclose(vtk_to_numpy(data.GetVectors()),[[120,0,0]]*2,atol=1e-10)
    for key,value in [('density',1),('pressure',101325),('T',101325/287.05),
                      ('Mach',120/np.sqrt(1.4*101325))]:
        np.testing.assert_allclose(vtk_to_numpy(data.GetArray(key)),value,rtol=1e-12)
    np.testing.assert_allclose(state(d),[[1,120,0,0,260512.5]]*2,atol=1e-10,rtol=1e-12)

@pytest.mark.parametrize('bad',['2 5 a b','5 2 a f'])
def test_invalid(tmp_path,bad):
    mesh=tmp_path/'bad.msh'
    mesh.write_text((root/'cases/basic/meshes/two.msh').read_text().replace('5 2 a b',bad))
    with pytest.raises(ValueError):
        run('mesh',case(tmp_path,mesh=str(mesh)),tmp_path/'bad')

def test_exchange(tmp_path):
    opts=dict(scheme='explicit',initial=[1,0,0,0,1],right=[.125,0,0,0,.1],split=1,steps=1,boundaries={'outside':'outlet'})
    run('solve',case(tmp_path,**opts),tmp_path/'one')
    u=state(tmp_path/'one')
    assert u[0,0]<1 and u[1,0]>.125
    np.testing.assert_allclose(u.sum(0)[[0,4]],[1.125,2.75],rtol=1e-13)
    opts.update(steps=6,interval=2)
    f=case(tmp_path,**opts)
    run('solve',f,tmp_path/'full')
    run('resume',f,tmp_path/'restart',tmp_path/'one')
    np.testing.assert_array_equal(state(tmp_path/'restart'),state(tmp_path/'full'))
    (tmp_path/'restart/latest.h5').write_bytes(b'broken')
    run('resume',f,tmp_path/'fallback',tmp_path/'restart')
    np.testing.assert_array_equal(state(tmp_path/'fallback'),state(tmp_path/'full'))

from hyperflow.mesh.channel import channel

def test_cube(tmp_path):
    d=tmp_path/'cube'
    run('solve',root/'cases/basic/cube/case.yaml',d)
    with h5py.File(d/'input.h5') as h:
        np.testing.assert_allclose(h['cells'][0],[.5,.5,.5,1,0])
        assert h['faces'][:,9].sum()==6
    np.testing.assert_allclose(state(d)[0,:4],[1,120,30,-45])

def test_axis(tmp_path):
    mesh=tmp_path/'axis.msh'
    channel(mesh,3,3)
    d=tmp_path/'cyl'
    run('solve',case(tmp_path,mesh=str(mesh),geometry='axisymmetric',boundaries=dict(
        bottom='axis',top='slip',left='farfield',right='outlet')),d)
    with h5py.File(d/'input.h5') as h:
        np.testing.assert_allclose(h['cells'][:,3].sum(),np.pi)
        f=h['faces'][:]
        np.testing.assert_allclose(f[f[:,1]<0,9].sum(),4*np.pi)
    np.testing.assert_allclose(state(d)[:,2],0,atol=1e-10)

def test_cff(tmp_path):
    mesh=tmp_path/'two.msh.h5'
    with h5py.File(mesh,'w') as h:
        m=h.create_group('meshes/1')
        m['nodes/coords/1']=[[0,0],[1,0],[2,0],[0,1],[1,1],[2,1]]
        for name,values in [('cells',[[1],[10],[11]]),('faces',[[2,3],[1,2],[1,7]])]:
            for k,v in zip(['id','minId','maxId'],values):
                m[name+'/zoneTopology/'+k]=v
        m['faces/zoneTopology/name']=[b'interior;outside']
        m['faces/nodes/1/nnodes']=[2]*7
        m['faces/nodes/1/nodes']=[5,2,2,1,3,2,6,3,5,6,4,5,1,4]
        m['faces/c0/1']=[10,10,11,11,11,10,10]
        m['faces/c1/1']=[11]
        for key in ['nodes/coords','faces/nodes','faces/c0','faces/c1']:
            m[key+'/1'].attrs['minId']=1
    run('mesh',case(tmp_path,mesh=str(mesh)),tmp_path/'cff')
    run('mesh',case(tmp_path),tmp_path/'ascii')
    with h5py.File(tmp_path/'cff/input.h5') as a,h5py.File(tmp_path/'ascii/input.h5') as b:
        for key in ['nodes','faces','ring','cells','cell_id']:
            np.testing.assert_array_equal(a[key][:],b[key][:])

def test_sod(tmp_path):
    n=200
    f=root/'cases/verification/sod/case.yaml'
    d=tmp_path/'sod'
    run('solve',f,d)
    with h5py.File(d/'latest.h5') as h:
        assert h['state'][1,0]==.2
    u=state(d)
    # Exact self-similar rarefaction, contact and shock for gamma=1.4.
    xi=((np.arange(n)+.5)/n-.5)/.2
    a=np.sqrt(1.4)
    rho=np.select([xi<-a,xi<-.07027281,xi<.92745262,xi<1.75215573],
                  [1,((5-xi/a)/6)**5,.42631943,.26557371],default=.125)
    error=np.mean(abs(u[:,0]-rho))
    print('Sod L1',error)
    assert error<.012
    np.testing.assert_allclose(u.mean(0)[[0,1,4]],[.5625,.18,1.375],atol=1e-9)

def test_contact(tmp_path):
    run('solve',case(tmp_path,initial=[1,0,0,0,1],right=[.1,0,0,0,1],split=1,
        boundaries={'outside':'outlet'},scheme='lu-sgs',flux='hllc'),tmp_path/'contact')
    np.testing.assert_allclose(state(tmp_path/'contact')[:,0],[1,.1],atol=1e-14)

def test_conduction(tmp_path):
    mesh=tmp_path/'box.msh'
    channel(mesh,1,4)
    d=tmp_path/'box'
    run('solve',case(tmp_path,mesh=str(mesh),initial=[1,0,0,0,287.05*310],
        steps=1,k=.1,wall_T=300,scheme='lu-sgs',
        boundaries=dict(top='wall',bottom='wall',left='slip',right='slip')),d)
    q=np.loadtxt(d/'wall.csv',delimiter=',',skiprows=1)
    # The residual used the initial 310 K. Wall output uses the accepted state.
    with h5py.File(d/'input.h5') as h:
        owner=h['faces'][:][q[:,0].astype(int),0].astype(int)
    u=state(d)[owner]
    pressure=.4*(u[:,4]-.5*(u[:,1:4]**2).sum(axis=1)/u[:,0])
    np.testing.assert_allclose(q[:,7],pressure,rtol=1e-13)
    np.testing.assert_allclose(q[:,2],.1*(pressure/(287.05*u[:,0])-300)/.125,rtol=1e-12)
    reader=vtk.vtkXMLPolyDataReader()
    reader.SetFileName(str(d/'surface/wall_000001.vtp'))
    reader.Update()
    data=reader.GetOutput().GetCellData()
    np.testing.assert_allclose(vtk_to_numpy(data.GetArray('q_total_W_m2')),q[:,2])
    np.testing.assert_allclose(vtk_to_numpy(data.GetArray('shear_Pa')),0,atol=1e-10)
    assert state(d)[:,4].mean()<287.05*310/.4

@pytest.mark.parametrize('geometry',['planar','axisymmetric','3d'])
def test_smooth(tmp_path,geometry):
    # d(rho)/dt = -u d(rho)/dx for a smooth advected entropy wave.
    errors=[]
    for n in [40,80,160]:
        mesh=tmp_path/f'smooth{n}.msh'
        channel(mesh,n)
        d=tmp_path/str(n)
        d.mkdir()
        bc=dict(top='slip',bottom='slip',left='outlet',right='outlet')
        if geometry=='axisymmetric':
            bc['bottom']='axis'
        if geometry=='3d':
            from hyperflow.mesh.extrude import extrude
            target=tmp_path/f'prisms{n}.msh'
            extrude(mesh,target,1.)
            mesh=target
            bc['ends']='slip'
        f=case(tmp_path,mesh=str(mesh),geometry=geometry,initial=[1,1,0,0,1],steps=1,order=2,scheme='explicit',flux='hllc',boundaries=bc)
        prepare(f,d,'solve')
        with h5py.File(d/'input.h5','r+') as h:
            x=h['cells'][:,0]
            u=1+.2*np.sin(2*np.pi*x)*np.sinc(1/n)
            h['initial'][:,0]=u
        subprocess.run([binary,'input.h5'],cwd=d,check=True)
        with h5py.File(d/'latest.h5') as h:
            rate=(h['U'][:,0]-u)/h['state'][1,0]
        exact=-.4*np.pi*np.cos(2*np.pi*x)*np.sinc(1/n)
        errors.append(np.mean(abs(rate[2:-2]-exact[2:-2])))
    order=np.log2(np.array(errors[:-1])/errors[1:])
    print('smooth interior L1',errors,order)
    assert min(order)>=1.8

def test_output_series(tmp_path):
    import xml.etree.ElementTree as ET
    d=tmp_path/'series'
    run('solve',case(tmp_path,output_interval=4,interval=3),d)
    post(d)
    frames=ET.parse(d/'volume/field.pvd').findall('.//DataSet')
    assert [x.get('timestep') for x in frames]==['4','8','10']
    assert [x.get('file') for x in frames]==[f'field_{k:06}.vtu' for k in (4,8,10)]
    assert not list(d.glob('hf_snapshot_*'))
    with h5py.File(d/'checkpoints/previous.h5') as ck:
        assert ck['state'][0,0]==9
    assert (d/'history/history.csv').samefile(d/'history.csv')


def test_wedge(tmp_path):
    from hyperflow.mesh.extrude import extrude
    mesh=tmp_path/'2.msh'
    target=tmp_path/'3.msh'
    channel(mesh,2,2)
    angle=.05
    extrude(mesh,target,angle,True)
    d=tmp_path/'wedge'
    f=case(tmp_path,geometry='3d',mesh=str(target),
           boundaries=dict(left='farfield',right='outlet',top='slip',ends='slip'))
    run('solve',f,d)
    with h5py.File(d/'input.h5') as h:
        np.testing.assert_allclose(h['cells'][:,3].sum(),np.sin(angle)/2,rtol=1e-12)
    np.testing.assert_allclose(state(d)[:,1],120,atol=1e-10)
