#!/bin/bash
# Each invocation uses a fresh directory. Select the grid and CFL list explicitly.
set -euo pipefail
cd "$(dirname "$(realpath "$0")")/../../../.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH="$PWD/python:${PYTHONPATH:-}"
python3 cases/engineering/nonaka/scripts/nonaka_run.py "$@"
