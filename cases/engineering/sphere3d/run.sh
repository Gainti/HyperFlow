#!/usr/bin/env bash
# From repo root after sourcing scripts/env.sh.
set -eo pipefail
dir=$(cd "$(dirname "$0")" && pwd)
run=$(realpath -m "${1:?provide a fresh directory}")
export FLOW=$(realpath "${FLOW:-build-release/flow}")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$dir/generate.py"
python3 "$dir/prepare.py" "$run"
python3 "$dir/solve.py" "$run"
python3 "$dir/post.py" "$run" | tee "$run/post.log"
