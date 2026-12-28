"""Time the MPI process group with a monotonic clock."""
from pathlib import Path
import os
import subprocess
import sys
import time

run = Path(sys.argv[1])
binary = Path(os.environ['FLOW']).resolve().with_name('flow_mpi')
with (run/'solver.log').open('x') as log:
    start = time.monotonic()
    result = subprocess.run(['mpirun','-np','8',binary,'input.h5'], cwd=run,
                            stdout=log, stderr=subprocess.STDOUT)
    elapsed = time.monotonic()-start
(run/'timing.txt').write_text(f'mpirun {elapsed:.6f} s, exit {result.returncode}\n')
print(elapsed, result.returncode)
result.check_returncode()
