"""RAM-C II point comparisons and collisionless plasma cutoffs. Run from solver/."""
import csv
import sys
from pathlib import Path
import numpy as np
import h5py
from scipy.constants import epsilon_0,m_e,e
from matplotlib import pyplot as plt
from ramc import R, angle, xt, grid
from mixtures import intervals
from ramc_report import diagnostics as evaluate

# Axial centers from NASA Table II. The antenna azimuth drops out for zero incidence.
ANTENNA = [(1.148,225.7),(.975,259.7),(1.062,1116),(1.062,3344),
           (1.067,5800),(.805,9210),(1.062,10044),(1.062,35000)]
def critical(mhz):
    return epsilon_0*m_e*(2*np.pi*1e6*mhz/e)**2

def station(X,Y,ne,x):
    # Intersect constant cone-normal ray with actual straight grid edges.
    r=R*np.cos(angle)+(x-xt)*np.tan(angle)
    along=(X-x)*np.cos(angle)+(Y-r)*np.sin(angle)
    normal=-(X-x)*np.sin(angle)+(Y-r)*np.cos(angle)
    j=np.searchsorted(along[:,-1],0)-1
    if j<0 or j>=len(ne) or not (np.all(along[j]<=0) and np.all(along[j+1]>=0)):
        raise ValueError('ray is outside one conical row')
    t=-along[j]/(along[j+1]-along[j])
    edges=(normal[j]*(1-t)+normal[j+1]*t)[::-1]
    assert abs(edges[0])<1e-12 and np.all(np.diff(edges)>0)
    edges[0]=0
    return edges,ne[j,::-1],j

def cutoff(edges,values,level):
    # Linear crossings between mid-layer values, constant on outer half cells.
    return intervals(np.r_[edges[0],(edges[1:]+edges[:-1])/2,edges[-1]],
                     np.r_[values[0],values,values[-1]],level)

def save(path,rows):
    with path.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

def report(root,names,out):
    out.mkdir(exist_ok=True)
    refs=np.genfromtxt('references/ramc21.csv',delimiter=',',names=True)
    adj=np.genfromtxt('references/ramc21_adjacent.csv',delimiter=',',names=True)
    distances=refs['d_cm']
    summary,probes,layers,profiles=[],[],[],[]
    fig,axs=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for name in names:
        folder=root/name/'out'
        while (folder/'continued.txt').exists():
            folder=Path((folder/'continued.txt').read_text())
        rake=name.startswith('r-')
        name=name.removeprefix('r-')
        n,m,ft=12,8,dict(low=225,high=235).get(name,230)
        if name.startswith('grid'):
            n=int(name[4:])
            m=n//2
        if rake:
            n=16
        X,Y=grid(n,m,stretch=not rake,rake=rake)
        with h5py.File(folder/'latest.h5') as h, h5py.File(folder/'input.h5') as inp:
            assert inp['params'][6]==1
            assert np.array_equal(h['digest'][:].ravel(),inp['digest'][:].ravel())
            assert np.array_equal(h['cell_id'][:].ravel(),np.arange(1,4*m*n+1))
            prop=h['properties'][:]
            ne=prop[:,3].reshape(4*m,n)
            step=int(h['state'][0,0])
        diag=evaluate(folder)
        assert step==diag['steps'] and np.min(ne)>=0
        ed,v,j=station(X,Y,ne,1.234)
        k=np.searchsorted(ed,distances/100)-1
        if rake: assert len(set(k))==8
        assert (k>=0).all() and k.max()<n
        pred=np.log10(v[k])
        curve=refs['y_curve_at_230k'] if ft==230 else adj[f'y_curve_at_{ft}k']
        obs=17+(refs['y11']-curve)/64.5
        for i,d in enumerate(distances):
            probes.append(dict(case=name,probe=i+1,d_cm=d,cell_id=(j+1)*n-k[i],ne=v[k[i]],
                               log10_ne=pred[i],fig21_log10_ne=obs[i],delta_dex=pred[i]-obs[i]))
        for x,f in ANTENNA+[(1.234,f) for _,f in ANTENNA]:
            bounds,values,_=station(X,Y,ne,x)
            level=critical(f)
            spans=cutoff(bounds,values,level)
            layers.append(dict(case=name,x_m=x,MHz=f,critical_m3=level,
                               thickness_mm=spans['thickness']*1000,
                               wall_contact=spans['left_open'],truncated=spans['right_open'],
                               intervals_mm=str((np.array(spans['segments'])*1000).round(4).tolist())))
        for a,b,c in zip(ed[:-1],ed[1:],v):
            profiles.append(dict(case=name,inner_m=a,outer_m=b,ne=c))
        mon=np.genfromtxt(folder/'monitor.csv',delimiter=',',names=True)[-1]
        summary.append(dict(case=name,cells=n*m*4,steps=step,passed=diag['debug_pass'],
            residual=max(diag['residual'].values()),**diag['budget'],peak_drift=diag['drift']['peak_ne'],
            Tmax=prop[:,0].max(),Tvmax=prop[:,1].max(),ne_peak=ne.max(),peak_W_m2=mon['peak_W_m2'],
            ne_1=v[k[0]],ne_8=v[k[-1]],distinct=len(set(k)),mean_abs_dex=np.nanmean(abs(pred-obs))))
        label=name+('' if diag['debug_pass'] else '*')
        if name in ['low','mid','high']:
            line,=axs[0,0].plot(distances,pred,'o-',ms=4,label=f'{ft} kft '+label)
            axs[0,0].plot(distances,obs,'x',color=line.get_color())
        if name=='mid' or name.startswith('grid'):
            axs[0,1].plot(distances,pred,'o-',ms=4,label=label)
            if name=='mid': axs[0,1].plot(distances,obs,'kx',label='Fig. 21')
            axs[1,1].plot([f for _,f in ANTENNA],[r['thickness_mm'] for r in layers[-8:]],'o-',label=label)
        if name in ('mid','cold','hot','cat','nodiff'):
            axs[1,0].plot(distances,pred,'o-',ms=4,label=label)
    for key,rows in [('summary',summary),('probes',probes),('cutoff',layers),('profiles',profiles)]:
        save(out/(key+'.csv'),rows)
    for ax,title in zip(axs.flat,['Altitude  /  crosses: Fig. 21 estimates','Grid sensitivity at 70.47 km',
                                 'Wall and diffusion sensitivity','Above cutoff at x = 1.234 m']):
        ax.set_title(title)
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
        ax.set(xlabel='Wall distance (cm)',ylabel='log10 ne (1/m³)')
    axs[1,1].set(xscale='log',xlabel='Frequency (MHz)',ylabel='Thickness (mm)')
    fig.suptitle('RAM C-II   /   Air-11   /   second order     (* steady check failed)')
    fig.savefig(out/'comparison.png',dpi=160)
    plt.close(fig)

if __name__=='__main__':
    report(Path('runs/r3'),sys.argv[1:],Path('reports/ram2' if any(v.startswith('r-') for v in sys.argv) else 'reports/ram2_coarse'))
