#!/bin/bash
set -eu
export OMP_NUM_THREADS=1
dest=${1:-runs/sweep}
mkdir -p "$dest"
for name in base cold warm wall; do
  inp="$dest/input-$name"
  python3 python/sphere.py "$inp" 12 16
  python3 - "$inp/case.yaml" "$name" "${CHEMISTRY:-mutation-reference}" <<'PY'
import sys,yaml
from pathlib import Path
f=Path(sys.argv[1])
c=yaml.safe_load(f.read_text())
temp={'cold':273,'warm':313}.get(sys.argv[2],293)
c['initial'][0]*=293/temp
c.update(scheme='explicit',steps=6000,interval=500,chemistry=sys.argv[3],wall_T=500 if sys.argv[2]=='wall' else 300)
f.write_text(yaml.safe_dump(c))
PY
  python3 python/hf.py solve "$inp/case.yaml" -o "$dest/$name"
  python3 python/stagnation.py "$dest/$name"
  python3 python/diagnose.py "$dest/$name"
done
