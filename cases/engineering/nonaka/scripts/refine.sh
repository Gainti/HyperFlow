#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1
d=$1
n=$2
m=$3
order=$4
steps=$5
shift 5
python3 python/sphere.py "$d/input" "$n" "$m" "$@"
sed -i "s/frozen/park93-gdtk/;s/steps: 30/steps: $steps/;s/interval: 10/interval: 500/;s/cfl: 0.25/cfl: ${CFL:-0.25}/" "$d/input/case.yaml"
echo "scheme: explicit" >> "$d/input/case.yaml"
echo "order: $order" >> "$d/input/case.yaml"
python3 python/hf.py solve "$d/input/case.yaml" -o "$d/result"
python3 python/stagnation.py "$d/result"
python3 python/diagnose.py "$d/result"
