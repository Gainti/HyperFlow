"""Generate an axisymmetric spherical forebody smoke case. SI."""
from pathlib import Path
import numpy as np
import yaml
from hyperflow.mesh.channel import channel


def radii(n, wall_um=None):
    """Geometric radial layers, with prescribed first full thickness in microns."""
    if n < 2:
        raise ValueError('need at least two radial layers')
    if wall_um is None or wall_um == 5000/n:
        return np.linspace(.012,.007,n+1)
    if not 0 < wall_um < 5000/n:
        raise ValueError('first layer must be positive and no thicker than uniform')
    lo, hi = 0., np.log(5000/wall_um)
    for _ in range(60):
        mid = (lo+hi)/2
        if wall_um*np.exp(mid*np.arange(n)/(n-1)).sum() < 5000:
            lo = mid
        else:
            hi = mid
    layers = wall_um*1e-6*np.exp(mid*np.arange(n)/(n-1))
    nodes = .007 + np.r_[0.,np.cumsum(layers)]
    nodes[-1] = .012
    if not np.all(np.diff(nodes)>0):
        raise ValueError('degenerate radial spacing')
    return nodes[::-1]


def sphere(dest,n=12,m=16,wall_um=None):
    nodes = radii(n,wall_um)
    dest=Path(dest)
    dest.mkdir(parents=True)
    mesh=dest/'sphere.msh'
    channel(mesh,n,m)
    header,rest=mesh.read_text().split('2)(\n',1)
    _,rest=rest.split('))\n',1)
    with mesh.open('w') as out:
        out.write(header+'2)(\n')
        for a in np.linspace(0,np.pi/2,m+1):
            for r in nodes:
                print(-r*np.cos(a),r*np.sin(a),file=out)
        out.write('))\n'+rest)
    cfg=dict(geometry='axisymmetric',mesh=mesh.name,scale=1.,
        boundaries=dict(bottom='axis',top='outlet',left='farfield',right='wall'),
        model='air5-2T',chemistry='frozen',heavy_mass_fractions={'N2':.767,'O2':.233},
        transport='mutation',wall_T=300,initial=[4850/(288.190199*293),3490,0,0,4850],
        steps=30,interval=10,cfl=.25)
    (dest/'case.yaml').write_text(yaml.safe_dump(cfg))


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('dest')
    parser.add_argument('n',type=int,nargs='?',default=12)
    parser.add_argument('m',type=int,nargs='?',default=16)
    parser.add_argument('--wall-um',type=float)
    sphere(**vars(parser.parse_args()))
