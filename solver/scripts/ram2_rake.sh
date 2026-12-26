#!/bin/bash
set -eu
root=${1:-runs/r3}
run_rake() {
    name=$1
    shift
    python3 scripts/ram2.py "$root/r-$name" --source "$root/$name/out" --n 16 --m 8 --rake \
        --scheme local --cfl .20 --steps 7800 "$@" >"$root/r-$name.log" 2>&1
}
run_rake mid &
run_rake low --ft 225000 &
run_rake high --ft 235000 &
wait
run_rake cold --wall 1000 &
run_rake hot --wall 2000 &
run_rake cat --gamma .1 &
run_rake nodiff --no-diffusion &
wait
