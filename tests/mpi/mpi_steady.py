"""Compare converged serial/MPI reacting channel and fixed-work timing."""
import sys
from pathlib import Path
from hyperflow.mesh.channel import channel
from mpi_air5 import solve, compare
from hyperflow.post.diagnose import evaluate
import numpy as np


def run_cases(base,bench=False):
    base.mkdir(parents=True)
    nx,ny=(64,24) if bench else (12,4)
    channel(base/'grid.msh',nx,ny,length=nx*1e-4,height=ny*1e-4)
    cfg=dict(mesh='grid.msh',geometry='axisymmetric',scale=1,model='air5-2T',
             boundaries=dict(top='wall',bottom='axis',left='inlet',right='outlet'),
             initial=[.1,3200,0,0,130000],right=[.09,3100,0,0,110000],split=.5e-4*nx,
             steps=50 if bench else 600,cfl=1.0,order=2,chemistry='park93-gdtk',
             transport='mutation',scheme='lu-sgs',heavy_mass_fractions={'N2':.767,'O2':.233},
             Tv_T=.8,wall_T=1500)
    for ranks in (1,2,4):
        print('ranks',ranks,flush=True)
        d=solve(base,str(ranks),cfg,ranks)
        if bench:
            continue
        result=evaluate(d,window=100)
        print(result,flush=True)
        assert result['debug_pass']
        if ranks>1:
            compare(base/'1',d,tol=1e-8)
            serial,parallel=[np.loadtxt(path/'wall.csv',delimiter=',',skiprows=1)
                             for path in (base/'1',d)]
            np.testing.assert_allclose(serial,parallel,rtol=1e-8,atol=1e-8)


if __name__=='__main__':
    run_cases(Path(sys.argv[1]).resolve(),'--bench' in sys.argv)
