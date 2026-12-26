"""Extend an existing run, preserving every segment. Check full history."""
from pathlib import Path
import sys
import yaml
from hf import run
from ramc_report import diagnostics

def extend(root,step):
    prior=root/'out'
    while (prior/'continued.txt').exists():
        prior=Path((prior/'continued.txt').read_text())
    if not (prior/'field.vtu').exists():
        raise ValueError('wait for run to finish')
    config=root/'case'/'case.yaml'
    more=config.with_name(f'until-{step}.yaml')
    cfg=yaml.safe_load(config.read_text())
    cfg['steps']=step
    more.write_text(yaml.safe_dump(cfg))
    dest=root/f'step-{step}'
    run('resume',more,dest,prior)
    diag=diagnostics(dest)
    (prior/'continued.txt').write_text(str(dest))
    print(root,step,diag['debug_pass'],max(diag['residual'].values()))

if __name__=='__main__':
    extend(Path(sys.argv[1]),int(sys.argv[2]))
