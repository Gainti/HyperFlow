#!/usr/bin/env bash
# Run from the repository root after sourcing scripts/env.sh.
set -eo pipefail
case_dir=$(cd "$(dirname "$0")" && pwd)
run=$(realpath -m "${1:?provide a new run directory}")
export FLOW=$(realpath "${FLOW:-build-release/flow}")
python3 "$case_dir/generate.py"
python3 - "$case_dir/case.yaml" "$run" <<'PY'
import sys
from pathlib import Path
import hf
import distributed

case, run = map(Path, sys.argv[1:])
run.mkdir(parents=True)
hf.prepare(case, run, 'solve', None)
distributed.split(run, hf.binary, 8)
PY
(
    cd "$run"
    /usr/bin/time -o timing.txt -f '%e real %U user %S sys' \
        mpirun -np 8 "$(dirname "$FLOW")/flow_mpi" input.h5 >solver.log 2>&1
)
python3 "$case_dir/post.py" "$run" | tee "$run/post.log"
