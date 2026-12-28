import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import yaml
import h5py
import numpy as np
from hyperflow.mesh.grid import convert, require

from hyperflow.config.prepare import prepare

root = Path(__file__).resolve().parents[3]
binary = Path(os.getenv('FLOW',root/'build-release/flow')).resolve()


def post(dest,cleanup=False):
    from hyperflow.post.visualization import export
    export(dest,cleanup)


def run(cmd,file,dest,source=None,ranks=1):
    require(ranks>=1,'rank count')
    if cmd=='post':
        return post(dest)
    dest.mkdir(parents=True,exist_ok=False)
    prepare(file,dest,cmd,source)
    if ranks>1:
        with h5py.File(dest/'input.h5') as h:
            require(h['params'][7]!=3, 'BDF2 is serial only')
            require('air' not in h or h['air'][0] == 5,'MPI supports perfect gas and Air-5')
    if cmd=='mesh':
        return
    if cmd=='resume':
        for name in ['latest.h5','previous.h5']:
            try:
                with h5py.File(source/name) as ck:
                    require(np.isfinite(ck['U'][:]).all(),'bad restart')
                    ck['state'][:],ck['cell_id'][:],ck['digest'][:]
                    with h5py.File(dest/'input.h5') as inp:
                        if len(inp['params'])>=15 and inp['params'][14]:
                            cap = ck['cfl_cap'][:]
                            size = 2 if len(inp['params'])==17 and inp['params'][16] else 1
                            require(cap.shape==(size,1) and np.isfinite(cap).all() and 0<cap[0,0]<=inp['params'][1],'bad CFL checkpoint')
                        if 'air' in inp:
                            require(np.isfinite(ck['partial'][:]).all(),'bad partial')
                    require(ck['state'].shape==(2,1) and ck['U'].shape==(len(ck['cell_id']),5),'bad shape')
                shutil.copyfile(source/name,dest/'start.h5')
                (dest/'restart.txt').write_text(str(source/name))
                break
            except (OSError,KeyError,ValueError):
                continue
        else:
            raise ValueError('no readable checkpoint')
    try:
        if ranks>1 and cmd!='check':
            from hyperflow.runtime.distributed import distributed
            distributed(dest,binary,ranks)
        else:
            subprocess.run([binary,'input.h5'],cwd=dest,check=True)
    except subprocess.CalledProcessError as exc:
        failures={str(path.relative_to(dest)):path.read_text().strip()
                  for path in dest.rglob('advance_failure.txt')}
        issues=['solver_failed']
        if any('Jacobian' in msg for msg in failures.values()):
            issues.append('jacobian_failure')
        failure=dict(debug_pass=False,issues=issues,exit_code=exc.returncode,failures=failures)
        (dest/'diagnostic.json').write_text(json.dumps(failure,indent=2))
        raise
    if cmd!='check':
        from hyperflow.post.diagnose import evaluate
        with (dest/'history.csv').open() as stream:
            next(stream, None)
            if next(stream, None):
                evaluate(dest)
        post(dest,cleanup=True)



if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('cmd',choices='mesh check solve resume post verify bench'.split())
    parser.add_argument('case',type=Path,nargs='?',default=root/'cases/basic/two/case.yaml')
    parser.add_argument('-o',type=Path,default=Path('runs/example'))
    parser.add_argument('--source',type=Path)
    parser.add_argument('--ranks',type=int,default=1)
    a=parser.parse_args()
    if a.cmd=='verify':
        sys.exit(subprocess.call([sys.executable,'-m','pytest','-q','tests'],cwd=root))
    if a.cmd=='bench':
        prepare_dir=a.o
        prepare_dir.mkdir(parents=True)
        prepare(a.case,prepare_dir,'solve')
        for _ in range(3):
            subprocess.run([binary,'input.h5'],cwd=a.o,check=True)
    else:
        run(a.cmd,a.case,a.o,a.source,a.ranks)
