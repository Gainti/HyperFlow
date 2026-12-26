#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 CHEMISTRY=park93-gdtk
d=${1:-runs/final}
bash scripts/forebody.sh "$d"
bash scripts/coarse.sh "$d"
sed 's/cfl: 0.25/cfl: 1/' "$d/input-6/case.yaml" >"$d/input-6/implicit.yaml"
echo 'scheme: lu-sgs' >>"$d/input-6/implicit.yaml"
python3 python/hf.py solve "$d/input-6/implicit.yaml" -o "$d/sgs"
python3 python/diagnose.py "$d/sgs"
python3 python/stagnation.py "$d/sgs"
