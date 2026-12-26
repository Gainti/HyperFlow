#!/bin/bash
set -euo pipefail
dest=${1:-runs/gdtk-rates}
mkdir -p "$dest"
base=https://raw.githubusercontent.com/gdtk-uq/gdtk/65ea885bc0a24fb8bc962b739329caa87f5dd922
for path in examples/lmr/3D/cylinder-larc/rm-park-5sp-2T.inp examples/eilmer/2D/fireII/park1993/rr-park-air11-2T.inp COPYING; do
  curl -fsSL --retry 2 "$base/$path" -o "$dest/${path##*/}"
done
GDTK_RATES="$dest" PYTHONPATH=python python3 -c 'import park; print([park.load(n)[1] for n in (5,11)])'
