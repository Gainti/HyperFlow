"""Axisymmetric full sphere, SI. Run with scripts/env.sh sourced."""
from pathlib import Path
import numpy as np
import yaml
from channel import channel
from sphere import radii

here = Path(__file__).resolve().parent
mesh = here / 'sphere.msh'
n, m = 48, 96
channel(mesh, n, m)
header, rest = mesh.read_text().split('2)(\n', 1)
_, rest = rest.split('))\n', 1)
# Scale the 5 mm geometric layer distribution to a 14 mm annulus.
r = .007 + (radii(n, 37.5 / 2.8) - .007) * 2.8
prefix, outer = rest.split('(13 (5 ', 1)
info, rows = outer.split(')(\n', 1)
edges, tail = rows.split('))\n', 1)
edges = edges.splitlines()
start = int(info.split()[0], 16)
with mesh.open('w') as out:
    out.write(header + '2)(\n')
    for j, a in enumerate(np.linspace(0, np.pi, m + 1)):
        for radius in r:
            print(-radius*np.cos(a), radius*np.sin(a) if 0 < j < m else 0., file=out)
    out.write('))\n' + prefix)
    for zone, name, group in [(5, 'inflow', edges[:m//2]), (7, 'exit', edges[m//2:])]:
        print(f'(13 ({zone} {start:x} {start+len(group)-1:x} 3 2)(', file=out)
        print(*group, sep='\n', file=out)
        print(f'))\n(45 ({zone} wall {name})())', file=out)
        start += len(group)
    out.write(tail.split('\n', 1)[1])

cfg = yaml.safe_load((here.parent / 'nonaka/grid48/case.yaml').read_text())
cfg.update(boundaries=dict(bottom='axis', top='axis', inflow='farfield',
                           exit='outlet', right='wall'),
           cfl=5., cfl_ramp_steps=300, cfl_finish_step=3000, steps=4000)
(here / 'case.yaml').write_text(yaml.safe_dump(cfg))
