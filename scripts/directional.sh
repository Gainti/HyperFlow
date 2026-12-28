#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1
d=${1:-runs/directional}
for grid in 24x16 12x32; do
  python3 python/sphere.py "$d/input-$grid" "${grid%x*}" "${grid#*x}"
  sed -i 's/frozen/park93-gdtk/;s/steps: 30/steps: 12000/;s/interval: 10/interval: 500/' "$d/input-$grid/case.yaml"
  echo "scheme: explicit" >> "$d/input-$grid/case.yaml"
  python3 python/hf.py solve "$d/input-$grid/case.yaml" -o "$d/$grid"
  python3 python/stagnation.py "$d/$grid"
  python3 python/diagnose.py "$d/$grid"
done
