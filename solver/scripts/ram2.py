"""Steady RAM C-II grid transfer by nearest cell center. New iteration history."""
from pathlib import Path
import argparse
import numpy as np
import h5py,yaml
from ramc import generate
from hf import run
from scipy.spatial import cKDTree

def solve(name,n,m,steps,cfl,ft,wall,source,gamma,no_diffusion,scheme,rake):
    root=Path(name)
    generate(root/'case',n,m,steps,cfl,ft,not rake,rake)
    f=root/'case/case.yaml'
    cfg=yaml.safe_load(f.read_text())
    cfg.update(order=2,wall_T=wall,scheme=scheme)
    if gamma: cfg['wall_gamma']=gamma
    if no_diffusion: cfg['species_diffusion']=False
    f.write_text(yaml.safe_dump(cfg))
    if not source:
        return run('solve',f,root/'out')
    seed=root/'seed'
    run('mesh',f,seed)
    with h5py.File(seed/'input.h5') as dest,h5py.File(source/'input.h5') as src,h5py.File(source/'latest.h5') as old,h5py.File(seed/'latest.h5','w') as out:
        assert np.array_equal(old['digest'][:].ravel(),src['digest'][:].ravel())
        assert np.array_equal(src['air'][:],dest['air'][:])
        assert np.array_equal(src['far'][:],dest['far'][:])
        idx=cKDTree(src['cells'][:,:2]).query(dest['cells'][:,:2])[1]
        out.attrs['initial_guess_from']=str(source)
        out['state']=np.zeros((2,1))
        for key in ('cell_id','digest'):
            out[key]=dest[key][:].astype(float).reshape(-1,1)
        for key in ('partial','U'):
            out[key]=old[key][:][idx]
    run('resume',f,root/'out',seed)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name')
    for key,val in [('n',12),('m',8),('steps',5000),('cfl',.45),('ft',230000),('wall',1500)]:
        p.add_argument('--'+key,type=type(val),default=val)
    p.add_argument('--source',type=Path)
    p.add_argument('--gamma',type=float,default=0)
    p.add_argument('--no-diffusion',action='store_true')
    p.add_argument("--rake",action="store_true")
    p.add_argument('--scheme',default='explicit')
    solve(**vars(p.parse_args()))
