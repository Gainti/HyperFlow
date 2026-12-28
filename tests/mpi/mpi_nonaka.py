"""MPI checkpoint and halo test with Air-5 flux linearization and CFL control."""
import sys
from pathlib import Path

import yaml

from mpi_air5 import compare, solve
from hyperflow.mesh.sphere import sphere

if __name__=='__main__':
    base = Path(sys.argv[1]).resolve()
    sphere(base,12,12,100.)
    cfg = yaml.safe_load((base/'case.yaml').read_text())
    cfg.update(chemistry='park93-gdtk',order=2,scheme='lu-sgs',sgs_flux_jacobian=True,
               sgs_mode_diffusion=True,sgs_cold_cfl=.5,sgs_relaxation=.65,cfl=10,cfl_start=.5,cfl_ramp_steps=25,cfl_finish_step=35,cfl_finish=.8,cfl_backoff=True,cfl_adaptive=True,steps=45)
    first = solve(base,'start',dict(cfg,steps=25),2)
    full = solve(base,'full',cfg,2)
    resumed = solve(base,'resume',cfg,2,first)
    compare(full,resumed,tol=1e-10)
