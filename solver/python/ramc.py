"""RAM C-II nominal 71 km, SI. Run from solver after sourcing scripts/env.sh."""
import argparse
from pathlib import Path
import numpy as np
import yaml
from channel import channel

R = .1524
angle = np.deg2rad(9)
xt = R*(1-np.sin(angle))
length = 1.2954

def trajectory(ft):
    # NASA table I, RAM C-II correction to RAM C-I telemetry.
    z = ft*.3048 + 365.8
    v = {225000:7665,230000:7662,235000:7660}[ft]+18
    H = z*6356766/(6356766+z)
    T = 270.65-.0028*(H-51000)
    P = 66.93887*(T/270.65)**(9.80665/(287.05287*.0028))
    if H > 71000:
        T = 214.65-.002*(H-71000)
        P = 3.95642*(T/214.65)**(9.80665/(287.05287*.002))
    return [P/(288.190199*T),v,0,0,P]


def grid(n, m, stretch=False,rake=False):
    a = np.linspace(0,np.pi/2-angle,m+1)
    x = np.linspace(xt,length,3*m+1)[1:]
    t = np.r_[a,np.full_like(x,a[-1])]
    X = np.r_[R*(1-np.cos(a)),x]
    Y = np.r_[R*np.sin(a),R*np.cos(angle)+(x-xt)*np.tan(angle)]
    h = np.r_[.07+.05*(1-np.cos(a)),.12-.05*np.sin(angle)+.27*(x-xt)]
    u = np.linspace(1,0,n+1)
    d = h[:,None]*u
    if rake:
        if n < 16:
            raise ValueError('rake mesh requires at least 16 layers')
        # Resolve all standoffs with separate cells at the rake.
        w = np.clip((X-xt)/(1.-xt),0,1)[:,None]
        near = np.array([0,.014,.023,.0314,.0402,.049,.0577,.0664,.075])
        far = np.geomspace(.075,h,n-7,axis=1)[:,1:]
        target = np.column_stack([np.broadcast_to(near,(len(X),9)),far])
        d = (1-w)*d+w*target[:,::-1]
    elif stretch:
        # Blend toward quadratic spacing on the cone, keep nose CFL.
        w = np.clip((X-xt)/(1.-xt),0,1)[:,None]
        d *= 1-.82*w*(1-u)
    return X[:,None]-d*np.cos(t[:,None]),Y[:,None]+d*np.sin(t[:,None])

def generate(dest,n=8,m=6,steps=3000,cfl=.3,ft=None,stretch=False,rake=False):
    dest.mkdir(parents=True)
    mesh=dest/'ram.msh'
    channel(mesh,n,4*m)
    header,rest=mesh.read_text().split('2)(\n',1)
    _,rest=rest.split('))\n',1)
    with mesh.open('w') as out:
        out.write(header+'2)(\n')
        np.savetxt(out,np.column_stack([v.ravel() for v in grid(n,m,stretch,rake)]))
        out.write('))\n'+rest)
    cfg=dict(geometry='axisymmetric',mesh=mesh.name,scale=1.,
        boundaries=dict(bottom='axis',top='outlet',left='farfield',right='wall'),
        model='air11-2T',chemistry='park93-gdtk',heavy_mass_fractions={'N2':.767,'O2':.233},
        transport='mutation',wall_T=1500,initial=trajectory(ft) if ft else [4.737/(288.190199*217.35),7650,0,0,4.737],
        ne_threshold=1.e16,steps=steps,interval=100,cfl=cfl)
    (dest/'case.yaml').write_text(yaml.safe_dump(cfg))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('dest',type=Path)
    p.add_argument('--ft',type=int,choices=[225000,230000,235000])
    p.add_argument('--stretch',action='store_true')
    p.add_argument('--rake',action='store_true')
    for key,val in [('n',8),('m',6),('steps',3000),('cfl',.3)]:
        p.add_argument('--'+key,type=type(val),default=val)
    generate(**vars(p.parse_args()))
