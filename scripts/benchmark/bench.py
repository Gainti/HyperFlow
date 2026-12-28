"""Small single-process timings. Run from the repository root with FLOW set."""
import os
import sys
from pathlib import Path
import subprocess
import time
import csv
import resource
import yaml
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'python'))
from hyperflow.runtime.runner import prepare,binary,root
from hyperflow.mesh.channel import channel
from hyperflow.mesh.sphere import sphere
import numpy as np
import h5py

base=Path(sys.argv[1])
base.mkdir(parents=True)
os.environ['OMP_NUM_THREADS']='1'
with (base/'times.csv').open('w') as out:
    w=csv.writer(out)
    w.writerow(['case','cells','steps','trial','kernel_s','process_s','cells_per_second','maxrss_kib','max_delta'])
    for name in ['small','medium','chemistry']:
        d=base/name
        if name=='chemistry':
            sphere(d,12,16)
            f=d/'case.yaml'
            cfg=yaml.safe_load(f.read_text())
            cfg.update(chemistry='park93-gdtk',steps=100,interval=0)
        else:
            d.mkdir()
            n=16 if name=='small' else 96
            channel(d/'grid.msh',n,n)
            f=d/'case.yaml'
            cfg=dict(model='perfect',initial=[1,120,0,0,101325],scale=1,geometry='planar',order=2,
                     flux='hllc',mesh='grid.msh',cfl=.6,steps=100,
                     boundaries=dict(left='farfield',right='outlet',top='slip',bottom='slip'))
        f.write_text(yaml.safe_dump(cfg))
        prepare(f,d,'solve')
        for trial in range(3):
            t=time.perf_counter()
            info=subprocess.check_output([binary,'input.h5'],cwd=d,text=True)
            elapsed=time.perf_counter()-t
            kernel=float(info.strip().splitlines()[-1].split()[2])
            with h5py.File(d/'latest.h5') as h:
                u=h['U'][:]
            if trial==0:
                ref=u
            w.writerow([name,len(u),100,trial,kernel,elapsed,len(u)*100/kernel,
                        resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,np.max(abs(u-ref))])
