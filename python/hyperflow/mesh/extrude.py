"""Extrude a generated planar Fluent channel to prisms or a small wedge."""
from hyperflow.mesh.grid import ascii_mesh
import numpy as np


def extrude(source,dest,width,sector=False):
    nodes,cells,faces,names=ascii_mesh(source.read_bytes())
    n=len(nodes)
    def top(i):
        return i if sector and nodes[i][1]==0 else n+i
    coords={}
    for i,(x,y) in nodes.items():
        coords[i]=(x,y,0.)
        if sector:
            coords[top(i)]=(x,y*np.cos(width),y*np.sin(width))
        else:
            coords[top(i)]=(x,y,width)
    rings={k:{} for k in cells}
    zones={}
    for z,(i,j),a,b in faces.values():
        rings[a][j]=i
        if b:
            rings[b][i]=j
        ring=list(dict.fromkeys([i,j,top(j),top(i)]))
        if len(ring)>2:
            zones.setdefault(z,[]).append((ring,a,b))
    z=max(zones)+1
    names[z]='ends'
    zones[z]=[]
    for k,nxt in rings.items():
        r=[next(iter(nxt))]
        while len(r)<len(nxt):
            r.append(nxt[r[-1]])
        zones[z].extend([(r,k,0),([top(i) for i in reversed(r)],k,0)])
    with dest.open('w') as out:
        print('(2 3)',file=out)
        for k,p in coords.items():
            print(f'(10 (1 {k:x} {k:x} 1 3)(',*p,'))',file=out)
        print(f'(12 (1 1 {len(cells):x} 1 7))',file=out)
        start=1
        for zone,rows in zones.items():
            print(f'(13 ({zone:x} {start:x} {start+len(rows)-1:x} {2 if zone==2 else 3} 0)(',file=out)
            for r,a,b in rows:
                print(*(f'{x:x}' for x in [len(r),*r,a,b]),file=out)
            print(f'))\n(45 ({zone} wall {names[zone]})())',file=out)
            start+=len(rows)
