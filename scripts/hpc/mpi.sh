#!/bin/bash
set -euo pipefail
cd "$(dirname "$(realpath "$0")")/../.."
export PYTHONPATH="$PWD/python:${PYTHONPATH:-}"
export FLOW=${FLOW:-$PWD/build-release/flow}
base=${1:-runs/mpi}
python3 tests/mpi/mpi_check.py "$base" setup
export OMP_NUM_THREADS=1
for p in 2 4; do
  (cd "$base/$p" && mpirun -np "$p" "${FLOW}_mpi" input.h5)
done
python3 tests/mpi/mpi_check.py "$base" check
python3 tests/mpi/mpi_check.py "$base" repartition
(cd "$base/restart4" && mpirun -np 4 "${FLOW}_mpi" input.h5)
python3 tests/mpi/mpi_check.py "$base" compare
