#!/bin/bash
set -eu
root=${1:-runs/r3}
run_sensitivity() {
  name=$1; seed=$2; shift 2
  python3 scripts/ram2.py "$root/$name" --source "runs/ram/$seed" --scheme local --steps 7400 --cfl .18 "$@" >"$root/$name.log" 2>&1
}
run_sensitivity low s225000 --ft 225000 &
run_sensitivity mid ref12 &
run_sensitivity high high --ft 235000 &
run_sensitivity cold ref12 --wall 1000 &
run_sensitivity hot ref12 --wall 2000 &
run_sensitivity cat ref12 --gamma .1 &
run_sensitivity nodiff ref12 --no-diffusion &
wait
