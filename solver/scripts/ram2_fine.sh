#!/bin/bash
set -eu
root=${1:-runs/r3}
pids=()
for n in 32 48 64; do
  OMP_NUM_THREADS=$((n/16+1)) python3 scripts/ram2.py "$root/grid$n" \
    --source "runs/r2/f$n/out" --n "$n" --m $((n/2)) --steps $((n*190)) \
    --cfl .55 --scheme local >"$root/grid$n.log" 2>&1 &
  pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
exit "$failed"
