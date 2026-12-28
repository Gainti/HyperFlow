"""Run from the repository root with the output root from dense.sh."""
import csv
import json
import re
import sys
from pathlib import Path
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(sys.argv[1])
out = Path('cases/engineering/nonaka/results')
fig, axes = plt.subplots(2, 3, figsize=(15, 9), layout='constrained')
records = []
fields = []
# Use the same digitized points as the coarse study.
ref = np.genfromtxt(out.parent/'reference/shock.csv', delimiter=',', names=True)
angles = ref['angle_deg'][1:]
target = ref['graph_delta_R'][1:]
shock, wall, residual = axes[1]
shock.scatter(angles, target, edgecolors='black', facecolors='none',
              label='Experiment (graph)', zorder=5)
for key in ['24x24','24x48','48x24','48x24-low','48x48','48x96','96x96','192x192']:
    label = key.split('-')[0]
    n, m = map(int, label.split('x'))
    d = root/key/'result'
    diag = json.loads((d/'diagnostic.json').read_text())
    summary = json.loads((d/'summary.json').read_text())
    log = (root/(key+'.log')).read_text()
    steps, seconds = re.search(r'(\d+) steps ([\d.e+-]+) s', log).groups()
    with h5py.File(d/'input.h5') as mesh, h5py.File(d/'latest.h5') as ck:
        assert int(steps) == diag['steps'] == ck['state'][0,0]
        np.testing.assert_array_equal(mesh['digest'][:], ck['digest'][:].ravel())
        cfl = mesh['params'][1]
        xy = mesh['nodes'][:,:2].reshape(m+1,n+1,2)*1000
        first = (xy[0,-1,0]-xy[0,-2,0])*1000
        p = ck['properties'][:].reshape(m,n,5)
        u = ck['U'][:]
        partial = ck['partial'][:]
        assert np.isfinite(p).all() and np.isfinite(u).all() and partial.min() >= 0
        np.testing.assert_allclose(u[:,0], partial[:,:5].sum(1), rtol=1e-12)
        assert p[:,:,:3].min()>0
    record = dict(grid=key, cfl=cfl, cells=m*n, first_um=round(first,3), steps=steps,
                  seconds=seconds, ms_step=1000*float(seconds)/int(steps),
                  passed=diag['debug_pass'], max_R=max(diag['residual'].values()),
                  max_budget=max(diag['budget'].values()), max_drift=max(diag['drift'].values()),
                  retries=diag['retries'])
    records.append(record)
    if not diag['debug_pass']:
        continue
    x,r,half,edge = np.loadtxt(d/'shock.csv',delimiter=',',skiprows=1).T
    theta = np.degrees(np.arctan2(r,-x))
    delta = np.hypot(x,r)/.007-1
    pred = np.interp(angles,theta,delta,left=np.nan,right=np.nan)
    assert np.isfinite(pred).all() and not np.interp(angles,theta,edge).any()
    w = np.loadtxt(d/'wall.csv',delimiter=',',skiprows=1)
    a = np.degrees(np.arctan2(w[:,9],-w[:,8]))
    assert (np.diff(a)>0).all()
    q = w[:,2]/1e6
    record.update(heat_W=summary['heat_W'], peak_MW_m2=q.max(), peak_angle=a[q.argmax()],
                  q5_MW_m2=np.interp(5,a,q), q30_MW_m2=np.interp(30,a,q),
                  first_angle=theta[0], first_delta_R=delta[0], half_spacing_R=half[0]/.007,
                  MAE17=np.mean(abs(pred-target)), first_T_K=p[0,-1,0])
    fields.append((key,xy,p,u,x,r))
    shock.plot(theta,delta,label=label)
    wall.plot(a,q,label=label)
    hist = np.genfromtxt(d/'history.csv',delimiter=',',names=True)
    residual.semilogy(hist['step'], abs(hist['rho'])/max(abs(hist['rho'])),label=label)
with (out/'dense.csv').open('w') as f:
    writer = csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for rec in records for k in rec)))
    writer.writeheader()
    writer.writerows(records)
key,xy,p,u,x,r = fields[-1]
speed = (np.linalg.norm(u[:,1:3],axis=1)/u[:,0]).reshape(p.shape[:2])
X,Y = xy.transpose(2,0,1)
for ax,v,title,cmap in zip(axes[0], [p[:,:,2]/1e3,speed,p[:,:,0]],
                          ['Pressure (kPa)','Speed (m/s)','Translational temperature (K)'],
                          ['viridis','cividis','inferno']):
    ax.fill_between(X[:,-1],0,Y[:,-1],color='#e6ebf1')
    fig.colorbar(ax.pcolormesh(X,Y,v,cmap=cmap),ax=ax,shrink=.76)
    ax.plot(x*1000,r*1000,'w--',lw=.9)
    ax.set(aspect='equal',xlim=(-12,0),ylim=(0,12),xlabel='x (mm)',ylabel='r (mm)',title=title)
for ax,title,xlabel in zip(axes[1],['Shock distance Δ/R','Wall heat flux (MW/m²)','Normalized density residual'],
                          ['Angle (deg)','Angle (deg)','Iteration']):
    ax.set(title=title,xlabel=xlabel)
    ax.grid(alpha=.2)
    ax.legend(fontsize=8)
fig.suptitle(f'Nonaka sphere   /   Air-5, two temperatures   /   {key} cell averages   /   3490 m/s, wall 300 K',fontsize=15)
fig.savefig(out/'dense.png',dpi=175)
