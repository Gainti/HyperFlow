"""Fresh-start LU-SGS comparison. Time only the solver subprocess."""
import argparse
import json
from pathlib import Path
import subprocess
import time

import yaml
import hyperflow.runtime.runner as hf
from hyperflow.post.diagnose import evaluate
from hyperflow.post.stagnation import extract


def run(root, n, target, steps, adaptive, ramp, flux, relax, mode, cold, finish):
    base = hf.root/'cases/engineering/nonaka'/f'grid{n}'
    cfg = yaml.safe_load((base/'case.yaml').read_text())
    cfg.update(sgs_flux_jacobian=flux,mesh=str(base/'sphere.msh'),steps=steps,cfl=target,
               cfl_backoff=adaptive,cfl_adaptive=adaptive,cfl_ramp_steps=ramp)
    d = root/f'g{n}-c{target:g}-{"adaptive" if adaptive else "fixed"}'
    if flux:
        d = d.with_name(d.name+'-flux')
    if relax!=1:
        d = d.with_name(d.name+f'-w{relax:g}')
    if mode:
        d = d.with_name(d.name+'-mode')
    cfg['sgs_mode_diffusion'] = mode
    cfg['sgs_relaxation'] = relax
    cfg.pop('sgs_cold_cfl',None)
    if cold is not None:
        cfg['sgs_cold_cfl'] = cold
        d = d.with_name(d.name+f'-cold{cold:g}')
    cfg.pop('cfl_finish',None)
    cfg.pop('cfl_finish_step',None)
    if finish:
        k,c = finish
        if not k.is_integer():
            raise ValueError('finish step must be integral')
        cfg.update(cfl_finish_step=int(k),cfl_finish=c)
        d = d.with_name(d.name+f'-finish{k:g}-{c:g}')
    d.mkdir()
    case = d/'case.yaml'
    case.write_text(yaml.safe_dump(cfg))
    hf.prepare(case,d,'solve')
    print(d,flush=True)
    with (d/'solve.log').open('w') as log:
        start = time.monotonic()
        result = subprocess.run([hf.binary,'input.h5'],cwd=d,stdout=log,stderr=subprocess.STDOUT)
        elapsed = time.monotonic()-start
    meta = dict(finish=finish,cold=cold,mode=mode,relax=relax,flux=flux,seconds=elapsed,exit=result.returncode,grid=n,target=target,adaptive=adaptive)
    # Publish timing only after the report inputs are available.
    if result.returncode:
        (d/'timing.json').write_text(json.dumps(meta,indent=2))
    print(meta,flush=True)
    if not result.returncode:
        print(evaluate(d),flush=True)
        extract(d)
        (d/'timing.json').write_text(json.dumps(meta,indent=2))
    return result.returncode


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--grid',type=int,choices=[48,72,96,144],default=48)
    parser.add_argument('--cfl',type=float,nargs='+',default=[1,2,5,10,20,50])
    parser.add_argument('--adaptive',action='store_true')
    parser.add_argument('--steps',type=int,default=50000)
    parser.add_argument('--ramp',type=int,default=500)
    parser.add_argument('--flux',action='store_true')
    parser.add_argument('--relax',type=float,default=1.)
    parser.add_argument('--mode',action='store_true')
    parser.add_argument('--cold',type=float)
    parser.add_argument('--finish',type=float,nargs=2,metavar=('STEP','CFL'))
    args = parser.parse_args()
    args.root.mkdir(parents=True)
    codes = [run(args.root,args.grid,c,args.steps,args.adaptive,args.ramp,args.flux,args.relax,args.mode,args.cold,args.finish) for c in args.cfl]
    raise SystemExit(int(any(codes)))
