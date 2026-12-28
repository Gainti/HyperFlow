"""Stage or launch the 70 km StarShip case on a shared filesystem."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

import h5py
import numpy as np
import yaml

here=Path(__file__).resolve().parent
root=here.parents[2]
sys.path.insert(0,str(root/'python'))
from hf import binary,prepare,require
from distributed import split,join,diagnostics


def stage(dest,ranks,source,stop):
    dest.mkdir(parents=True,exist_ok=False)
    file=here/'70km-aoa60-air5/case.yaml'
    prepare(file,dest,'resume' if source else 'solve',source)
    with h5py.File(dest/'input.h5','r+') as h:
        if stop:
            require(stop>0,'target step must be positive')
            h['params'][0]=stop
            config=yaml.safe_load(h.attrs['config'])
            config['steps']=stop
            h.attrs['config']=yaml.safe_dump(config)
        if source:
            ck=source/'latest.h5'
            with h5py.File(ck) as restart:
                require(np.array_equal(h['digest'][:],restart['digest'][:].ravel()),'case digest mismatch')
                require(np.array_equal(h['cell_id'][:],restart['cell_id'][:].ravel()),'global cell order mismatch')
                start=int(restart['state'][0,0])
                require(start<h['params'][0],'target must exceed checkpoint step')
                for name in ('state','U','partial','cfl_cap'):
                    require(np.isfinite(restart[name][:]).all(),f'invalid {name}')
                print(f'Resume at step {start+1}, target {int(h["params"][0])}',flush=True)
            shutil.copyfile(ck,dest/'start.h5')
            (dest/'restart.txt').write_text(str(ck.resolve())+'\n')
    split(dest,binary,ranks)
    (dest/'ranks.txt').write_text(str(ranks)+'\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--ranks',type=int,required=True)
    parser.add_argument('--source',type=Path,help='directory containing merged latest.h5')
    parser.add_argument('--stop',type=int,help='absolute final step')
    parser.add_argument('--launcher',choices=['mpirun','srun'],default='mpirun')
    parser.add_argument('--prepare-only',action='store_true')
    parser.add_argument('--merge-only',action='store_true',help='recover global checkpoint from matching rank files')
    args=parser.parse_args()
    require(args.ranks>=2,'MPI requires at least two ranks')
    d=args.output.resolve()
    if args.merge_only:
        require(int((d/'ranks.txt').read_text())==args.ranks,'rank count mismatch')
        join(d,args.ranks)
        return
    os.environ['OMP_NUM_THREADS']='1'
    stage(d,args.ranks,args.source,args.stop)
    if args.prepare_only:
        return
    launch=[args.launcher,'-n',str(args.ranks),str(binary.parent/'flow_mpi'),'input.h5']
    print(' '.join(launch),flush=True)
    with (d/'mpi.log').open('w') as f:
        rc=subprocess.call(launch,cwd=d,stdout=f,stderr=subprocess.STDOUT)
    (d/'exit.code').write_text(str(rc)+'\n')
    if rc:
        sys.exit(rc)
    join(d,args.ranks)
    diagnostics(d,args.ranks)
    from report import report
    report(d,0)
    with h5py.File(d/'latest.h5') as ck:
        step=int(ck['state'][0,0])
    out=d/f'results-{step}'
    for name in ('history.csv','monitor.csv'):
        shutil.copyfile(d/name,out/name)
    from overview import overview
    overview(out)


if __name__=='__main__':
    main()
