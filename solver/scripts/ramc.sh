#!/bin/bash
# From solver/ after sourcing scripts/env.sh. Use a fresh output root.
set -euo pipefail
out=${1:-runs/ramc-replay}
mkdir "$out"
run_case() {
    local name=$1
    shift
    python3 python/ramc.py "$out/input-$name" "$@"
    python3 python/hf.py solve "$out/input-$name/case.yaml" -o "$out/$name"
    python3 scripts/ramc_report.py "$out/$name"
}
run_case s225000 --ft 225000 --n 12 --m 8 --stretch --steps 13500 --cfl .28
run_case s230000 --ft 230000 --n 12 --m 8 --stretch --steps 13500 --cfl .28
run_case high --ft 235000 --n 12 --m 8 --stretch --steps 9000 --cfl .55
run_case ref12 --ft 230000 --n 12 --m 8 --stretch --steps 7800 --cfl .55
run_case rake --ft 230000 --n 16 --m 8 --rake --steps 10500 --cfl .55
run_case final20 --ft 230000 --n 20 --m 10 --stretch --steps 13000 --cfl .55
