"""Closed 3-D spherical shell. Fluent face winding points into the owner."""
from pathlib import Path
import numpy as np
import yaml
from sphere import radii

here = Path(__file__).resolve().parent
nr, nt, np3 = 32, 48, 16
radius = .007 + 2.8 * (radii(nr, 56.25 / 2.8)[::-1] - .007)
points = []
ids = np.empty((nr+1, nt+1, np3+1), int)
for i, r in enumerate(radius):
    for j, t in enumerate(np.linspace(0, np.pi, nt+1)):
        if j in (0, nt):
            points.append((-r if j == 0 else r, 0., 0.))
            ids[i, j, :] = len(points)
        else:
            for k in range(np3):
                a = 2*np.pi*k/np3
                points.append((-r*np.cos(t), r*np.sin(t)*np.cos(a), r*np.sin(t)*np.sin(a)))
                ids[i, j, k] = len(points)
            ids[i, j, -1] = ids[i, j, 0]

zones = dict(interior=[], body=[], upstream=[], downstream=[])


def cell(i, j, k):
    return 1 + (i*nt+j)*np3 + k % np3


def face(zone, nodes, owner, other=0):
    ring = list(dict.fromkeys(nodes))
    zones[zone].append([len(ring), *ring, owner, other])


# (r, theta, phi) is left handed since theta starts on the negative x axis.
for i in range(nr):
    for j in range(nt):
        for k in range(np3):
            a, b, c, d = ids[i,j,k], ids[i,j+1,k], ids[i,j+1,k+1], ids[i,j,k+1]
            e, f, g, h = ids[i+1,j,k], ids[i+1,j+1,k], ids[i+1,j+1,k+1], ids[i+1,j,k+1]
            owner = cell(i, j, k)
            if not i:
                face('body', [a,d,c,b], owner)
            if i+1 == nr:
                face('upstream' if j < nt//2 else 'downstream', [e,f,g,h], owner)
            else:
                face('interior', [e,f,g,h], owner, cell(i+1,j,k))
            if j+1 < nt:
                face('interior', [b,c,g,f], owner, cell(i,j+1,k))
            face('interior', [d,h,g,c], owner, cell(i,j,k+1))

with (here/'sphere.msh').open('w') as out:
    print(f'(2 3)\n(10 (1 1 {len(points):x} 1 3)(', file=out)
    np.savetxt(out, points, fmt='%.17g')
    print(f'))\n(12 (1 1 {nr*nt*np3:x} 1 7))', file=out)
    start = 1
    for z, (name, rows) in enumerate(zones.items(), 2):
        print(f'(13 ({z} {start:x} {start+len(rows)-1:x} {2 if z==2 else 3} 0)(', file=out)
        for row in rows:
            print(*(f'{v:x}' for v in row), file=out)
        print(f'))\n(45 ({z} {"interior" if z==2 else "wall"} {name})())', file=out)
        start += len(rows)

cfg = yaml.safe_load((here.parent/'nonaka/grid48/case.yaml').read_text())
cfg.update(geometry='3d', boundaries=dict(body='wall', upstream='farfield', downstream='outlet'),
           steps=1600, cfl=5., cfl_ramp_steps=300, cfl_finish_step=1200)
(here/'case.yaml').write_text(yaml.safe_dump(cfg))
