"""Compare the two Park93 implicit blocks with identical steady channel inputs."""
from pathlib import Path
import sys
import subprocess
import h5py
import numpy as np
import yaml

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'python'))
from hyperflow.runtime.runner import binary, run
from hyperflow.mesh.channel import channel
from hyperflow.post.diagnose import evaluate


def compare(base):
    base.mkdir(parents=True)
    channel(base/'grid.msh',24,8,length=.0024,height=.0008)
    cfg=dict(mesh='grid.msh',geometry='axisymmetric',scale=1,model='air5-2T',
             boundaries=dict(top='wall',bottom='axis',left='inlet',right='outlet'),
             initial=[.1,3200,0,0,130000],right=[.09,3100,0,0,110000],split=.0012,
             steps=10000,cfl=1.,order=2,chemistry='park93-gdtk',transport='mutation',
             scheme='lu-sgs',heavy_mass_fractions={'N2':.767,'O2':.233},Tv_T=.8,
             wall_T=1500,steady_window=100,residual_tolerance=1e-6,sgs_flux_jacobian=True)
    methods=['analytic','finite-difference']
    for rep in range(3):
        for method in (methods if rep!=1 else methods[::-1]):
            d=base/f'{method}-{rep}'
            f=base/f'{method}.yaml'
            f.write_text(yaml.safe_dump(dict(cfg,chemistry_jacobian=method)))
            run('mesh',f,d)
            log=subprocess.check_output([binary,'input.h5'],cwd=d,text=True)
            (d/'solve.log').write_text(log)
            result=evaluate(d)
            print(d.name,log.strip(),max(result['residual'].values()),flush=True)
            if not result['debug_pass'] or 'steady criteria met' not in log:
                raise RuntimeError(f'{d} failed steady gates')
        a,b=[base/f'{method}-{rep}' for method in methods]
        with h5py.File(a/'latest.h5') as x,h5py.File(b/'latest.h5') as y:
            np.testing.assert_array_equal(x['cell_id'][:],y['cell_id'][:])
            for key in ('U','partial','properties'):
                left,right=x[key][:],y[key][:]
                error=np.max(abs(left-right).sum(axis=0)/np.maximum(abs(right).sum(axis=0),1e-30))
                print(key,'max relative column L1',error)
        w,z=[np.genfromtxt(d/'wall.csv',names=True,delimiter=',') for d in (a,b)]
        np.testing.assert_array_equal(w['face'],z['face'])
        q='q_total_W_m2'
        print('heat flux relative Linf',abs(w[q]-z[q]).max()/abs(z[q]).max())


if __name__=='__main__':
    compare(Path(sys.argv[1]).resolve())
