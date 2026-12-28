#!/bin/bash
set -eu
export OMP_NUM_THREADS=1
d=${1:-runs/sweep}
for n in 6 24; do
  python3 python/sphere.py "$d/input-$n" "$n" "$((n*4/3))"
  sed -i "s/frozen/${CHEMISTRY:-mutation-reference}/;s/steps: 30/steps: $((500*n))/;s/interval: 10/interval: 500/" "$d/input-$n/case.yaml"
  echo "scheme: explicit" >> "$d/input-$n/case.yaml"
  python3 python/hf.py solve "$d/input-$n/case.yaml" -o "$d/$n"
  python3 python/stagnation.py "$d/$n"
  python3 python/diagnose.py "$d/$n"
done
