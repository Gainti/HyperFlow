"""Optional MPI regression. Invoke directly under scripts/env.sh (see cases/checks/mpi/README.md)."""
from pathlib import Path
import sys
import h5py
import numpy as np
import yaml
from hyperflow.mesh.channel import channel
from hyperflow.runtime.runner import run


def solve(base, label, cfg, ranks, restart=None):
    file=base/(label+'.yaml')
    file.write_text(yaml.safe_dump(cfg))
    dest=base/label
    run('resume' if restart else 'solve',file,dest,restart,ranks)
    return dest


def compare(a,b,tol=0):
    with h5py.File(a/'latest.h5') as left,h5py.File(b/'latest.h5') as right:
        for key in ('state','U','partial','properties','cell_id','cfl_cap'):
            if key not in left:
                continue
            x,y=left[key][:],right[key][:]
            print(a.name,b.name,key,'max abs',abs(x-y).max())
            np.testing.assert_allclose(x,y,rtol=tol,atol=tol)
        if 'partial' in left:
            assert left['partial'][:].min()>=0
            np.testing.assert_allclose(left['partial'][:,:5].sum(axis=1),left['U'][:,0],rtol=1e-13)


def regression(base):
    channel(base/'grid.msh',24,8,length=.0024,height=.0008)
    uniform=dict(mesh='grid.msh',geometry='planar',scale=1,model='perfect',
                 boundaries=dict(top='slip',bottom='slip',left='outlet',right='outlet'),
                 initial=[1,0,0,0,1],steps=20,cfl=1,steady_window=10)
    stopped=solve(base,'uniform2',dict(uniform,residual_tolerance='1e-7'),2)
    for rank in range(2):
        with h5py.File(stopped/f'rank{rank}/input.h5') as h:
            assert h['residual_tolerance'][0]==1e-7
    with h5py.File(stopped/'latest.h5') as ck:
        assert ck['state'][:,0].tolist()==[10,0]
    shock=dict(uniform,initial=[1,10,0,0,1],right=[.125,-10,0,0,.1],split=.001,
               steps=5,cfl=10,cfl_backoff=True,steady_window=0)
    one=solve(base,'shock_first',dict(shock,steps=1),2)
    with h5py.File(one/'latest.h5') as ck:
        assert 0 < ck['cfl_cap'][0,0] < 10
    compare(solve(base,'shock_full',shock,2),solve(base,'shock_resume',shock,2,one))
    cfg=dict(mesh='grid.msh',geometry='axisymmetric',scale=1,model='air5-2T',
             boundaries=dict(top='wall',bottom='axis',left='inlet',right='outlet'),
             initial=[.1,3200,0,0,130000],right=[.09,3100,0,0,110000],split=.0012,
             steps=12,cfl=.2,order=2,interval=6,chemistry='park93-gdtk',transport='mutation',
             heavy_mass_fractions={'N2':.767,'O2':.233},Tv_T=.8,wall_T=1500)
    for scheme in ('explicit','local'):
        case=dict(cfg,scheme=scheme)
        serial=solve(base,scheme+'1',case,1)
        parallel=solve(base,scheme+'2',case,2)
        compare(serial,parallel)
        for name in ('monitor.csv','history.csv','wall.csv'):
            tables=[np.loadtxt(d/name,delimiter=',',skiprows=1) for d in (serial,parallel)]
            np.testing.assert_allclose(*tables,rtol=1e-10,atol=1e-12)
    case=dict(cfg,scheme='lu-sgs',cfl_backoff=True)
    serial=solve(base,'implicit1',case,1)
    two=solve(base,'implicit2',case,2)
    for d in (serial,two):
        with h5py.File(d/'latest.h5') as ck:
            assert ck['partial'][:,1].max()>0
    for name in ('monitor.csv','history.csv','wall.csv'):
        tables=[np.loadtxt(d/name,delimiter=',',skiprows=1) for d in (serial,two)]
        if name!='wall.csv':
            np.testing.assert_allclose(tables[0][0],tables[1][0],rtol=1e-10,atol=1e-12)
        else:
            np.testing.assert_array_equal(tables[0][:,0],tables[1][:,0])
    first=solve(base,'first2',dict(case,steps=6),2)
    compare(two,solve(base,'resume2',case,2,first))
    # With rank-block SGS changed partitions have different update paths.
    # Check the first residual after repartition, before the SGS sweep.
    four=solve(base,'resume4',case,4,first)
    for rank in range(4):
        with h5py.File(first/'latest.h5') as src,h5py.File(four/f'rank{rank}'/'start.h5') as dst:
            assert src['cfl_cap'][0,0] == case['cfl']
            np.testing.assert_array_equal(src['cfl_cap'][:],dst['cfl_cap'][:])
    for name in ('monitor.csv','history.csv'):
        x,y=[np.genfromtxt(d/name,delimiter=',',names=True) for d in (two,four)]
        for k in x.dtype.names:
            if k not in ('dt','retries','block_fallback_cells'):
                np.testing.assert_allclose(x[k][6],y[k][0],rtol=1e-10,atol=1e-12)


if __name__=='__main__':
    out=Path(sys.argv[1]).resolve()
    out.mkdir(parents=True)
    regression(out)
