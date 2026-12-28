import os
import shutil
from pathlib import Path
import yaml
import numpy as np
import h5py
from hyperflow.config.prepare import prepare
from hyperflow.runtime.runner import binary, run
from hyperflow.runtime.distributed import split,join
from hyperflow.mesh.channel import channel
import sys

base=Path(sys.argv[1]).resolve()
if sys.argv[2]=='setup':
    base.mkdir(parents=True)
    channel(base/'grid.msh',80,8)
    cfg=dict(mesh='grid.msh',geometry='planar',model='perfect',scale=1,
        boundaries=dict(top='slip',bottom='slip',left='outlet',right='outlet'),
        initial=[1,0,0,0,1],right=[.125,0,0,0,.1],split=.5,
        scheme='explicit',steps=25,cfl=.7,order=2,flux='hllc',interval=10)
    file=base/'case.yaml'
    file.write_text(yaml.safe_dump(cfg))
    for t in (1,4):
        os.environ['OMP_NUM_THREADS']=str(t)
        run('solve',file,base/f't{t}')
    for p in (2,4):
        d=base/str(p)
        d.mkdir()
        prepare(file,d,'solve')
        split(d,binary,p)
elif sys.argv[2]=='repartition':
    join(base/'2',2,'previous.h5')
    d=base/'restart4'
    d.mkdir()
    prepare(base/'case.yaml',d,'resume')
    shutil.copyfile(base/'2/previous.h5',d/'start.h5')
    split(d,binary,4)
elif sys.argv[2]=='compare':
    join(base/'restart4',4)
    with h5py.File(base/'restart4/latest.h5') as a,h5py.File(base/'t1/latest.h5') as b:
        np.testing.assert_array_equal(a['U'][:],b['U'][:])
        np.testing.assert_array_equal(a['state'][:],b['state'][:])
else:
    with h5py.File(base/'t1/latest.h5') as ref:
        for k in ('t4','2','4'):
            if k!='t4':
                join(base/k,int(k))
            with h5py.File(base/k/'latest.h5') as ck:
                print(k,'max abs',abs(ck['U'][:]-ref['U'][:]).max())
                np.testing.assert_array_equal(ck['U'][:],ref['U'][:])
