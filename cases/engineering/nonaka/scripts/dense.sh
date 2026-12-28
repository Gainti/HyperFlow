#!/bin/bash
# Run from the repository root after sourcing scripts/setup/env.sh. Use a fresh output root.
set -euo pipefail
out=${1:-runs/dense}
mkdir "$out"
export CFL=0.85
run_grid() {
  local name=$1"x"$2
  /usr/bin/time -v bash cases/engineering/nonaka/scripts/refine.sh "$out/$name" "$1" "$2" 2 "$4" --wall-um "$3" >"$out/$name.log" 2>&1
}
# Run independent serial cases. Check the exit status of every child.
pids=()
for grid in '48 96 37.5 11000' '48 48 37.5 11000' '48 24 37.5 11000' \
            '24 24 75 6000' '24 48 75 6000' '96 96 18.75 500' '192 192 9.375 100'; do
  run_grid $grid &
  pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do
  wait "$pid" || failed=1
done
if (( failed )); then exit 1; fi
CFL=0.45 bash cases/engineering/nonaka/scripts/refine.sh "$out/48x24-low" 48 24 2 17000 --wall-um 37.5 >"$out/48x24-low.log" 2>&1
python3 cases/engineering/nonaka/scripts/dense_report.py "$out"
