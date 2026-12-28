"""Compare steady Air-5 convergence at matched debug gates (single thread)."""
import argparse
from pathlib import Path
import subprocess
import csv
import os
import hashlib
import yaml
import h5py
import numpy as np
from hyperflow.runtime.runner import binary, prepare
from hyperflow.post.diagnose import evaluate
from hyperflow.mesh.sphere import sphere


def first_hit(d, window=200):
    """First step meeting the existing offline gates, including startup peaks."""
    h,m = (np.genfromtxt(d/name,delimiter=',',names=True,ndmin=1)
           for name in ('history.csv','monitor.csv'))
    ok = (h['step']>=window) & (m['mass_relative']<=1e-5) & (m['energy_relative']<=1e-5)
    for data,keys in ((h,['rho','mx','my','mz','E']),
                      (m,[k for k in m.dtype.names if k.startswith('extra')])):
        for k in keys:
            v = abs(data[k])
            peak = np.maximum.accumulate(v)
            ok &= v<=1e-6*np.where(peak>1e-14,peak,1.)
    for k in ['heat_W','peak_W_m2','force_x_N','peak_ne']:
        windows = np.lib.stride_tricks.sliding_window_view(m[k],window)
        ok[window-1:] &= np.ptp(windows,axis=1)<=1e-4*np.maximum(abs(windows).max(axis=1),1e-14)
    if not ok.any():
        raise ValueError(f'no converged state in {d}')
    return int(h['step'][ok][0])


def compare(dest,baseline,repeats):
    sphere(dest/'mesh',6,8)
    original = yaml.safe_load((dest/'mesh/case.yaml').read_text())
    original.update(chemistry='park93-gdtk',steps=4000,interval=0)
    rows = []
    jobs = [('explicit',binary,dict(scheme='explicit',cfl=.25)),
            ('implicit',binary,dict(cfl=1.)),
            ('ramp',binary,dict(cfl=4.,cfl_ramp_steps=100,steady_window=200))]
    if baseline:
        jobs.insert(1,('baseline',baseline.resolve(),dict(cfl=1.,scheme='lu-sgs')))
    for name,exe,opts in jobs:
        cfg = original | opts
        path = dest/'mesh'/(name+'.yaml')
        def execute(d):
            d.mkdir()
            path.write_text(yaml.safe_dump(cfg))
            prepare(path,d,'solve')
            log = subprocess.check_output([exe,'input.h5'],cwd=d,text=True)
            (d/'stdout.log').write_text(log)
            return float(log.split()[-2])
        if not cfg.get('steady_window'):
            execute(dest/(name+'-search'))
            cfg['steps'] = first_hit(dest/(name+'-search'))
        seconds = []
        for k in range(repeats):
            d = dest/(name+str(k))
            seconds.append(execute(d))
            diagnosis = evaluate(d)
            assert diagnosis['debug_pass'] and first_hit(d)==diagnosis['steps']
        with h5py.File(d/'latest.h5') as ck:
            values = {key:ck[key][:] for key in ('U','partial','properties')}
        wall = np.genfromtxt(d/'wall.csv',names=True,delimiter=',')
        values['heat'] = wall['q_total_W_m2']
        if name=='explicit':
            ref = values
        def relative(key):
            return np.linalg.norm(ref[key]-values[key])/np.linalg.norm(ref[key])
        row=dict(name=name,steps=diagnosis['steps'],seconds=np.median(seconds),
                 retries=diagnosis['retries'],peak_W_m2=max(abs(values['heat'])),
                 residual=max(diagnosis['residual'].values()),
                 **{key+'_rel':relative(key) for key in ref},
                 sha256=hashlib.sha256(exe.read_bytes()).hexdigest())
        rows.append(row)
        print(row,flush=True)
        with (dest/'summary.csv').open('w') as out:
            writer=csv.DictWriter(out,fieldnames=row.keys())
            writer.writeheader()
            writer.writerows(rows)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('dest',type=Path)
    ap.add_argument('--baseline',type=Path)
    ap.add_argument('--repeats',type=int,default=3)
    os.environ['OMP_NUM_THREADS']='1'
    compare(**vars(ap.parse_args()))
