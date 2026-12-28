"""Timing to the same steady tolerances for a heated reacting channel."""
import csv
import sys
from pathlib import Path
from time import perf_counter

import h5py
import numpy as np
from hyperflow.mesh.channel import channel
from hyperflow.post.diagnose import evaluate
from mpi_air5 import solve


def metrics(base,d):
    with h5py.File(base/'1/latest.h5') as ref,h5py.File(d/'latest.h5') as ck:
        np.testing.assert_array_equal(ref['cell_id'][:],ck['cell_id'][:])
        def scaled(key):
            a,b=ref[key][:],ck[key][:]
            return float(np.max(np.sum(abs(b-a),axis=0)/np.maximum(np.sum(abs(a),axis=0),1e-30)))
        diff=[scaled(key) for key in ('U','partial','properties')]
    a,b=[np.loadtxt(path/'wall.csv',delimiter=',',skiprows=1) for path in (base/'1',d)]
    np.testing.assert_array_equal(a[:,0],b[:,0])
    return [*diff,np.max(abs(b[:,2]/a[:,2]-1))]


def run(base):
    base.mkdir(parents=True)
    nx,ny=48,40
    channel(base/'grid.msh',nx,ny,length=nx*1e-4,height=ny*1e-4)
    cfg=dict(mesh='grid.msh',geometry='axisymmetric',scale=1,model='air5-2T',
             boundaries=dict(top='wall',bottom='axis',left='inlet',right='outlet'),
             initial=[.1,3200,0,0,130000],right=[.09,3100,0,0,110000],split=.5e-4*nx,
             steps=2400,cfl=1.2,order=2,chemistry='park93-gdtk',
             transport='mutation',scheme='lu-sgs',heavy_mass_fractions={'N2':.767,'O2':.233},
             Tv_T=.8,wall_T=1500,steady_window=100,interval=250)
    with (base/'cost.csv').open('w') as fp:
        writer=csv.writer(fp,lineterminator='\n')
        writer.writerow(['ranks','steps','total_s','debug_pass','max_residual','max_budget','max_drift',
                         'U_rel','partial_rel','props_rel','q_max_rel'])
        for ranks in (1,2,4):
            print('ranks',ranks,flush=True)
            start=perf_counter()
            d=solve(base,str(ranks),cfg,ranks)
            elapsed=perf_counter()-start
            result=evaluate(d,window=100)
            row=[ranks,result['steps'],elapsed,result['debug_pass'],
                 *(max(result[k].values()) for k in ('residual','budget','drift')),*metrics(base,d)]
            writer.writerow(row)
            fp.flush()
            print(row,flush=True)
            assert result['debug_pass'] and max(row[-4:])<1e-4


if __name__=='__main__':
    run(Path(sys.argv[1]).resolve())
