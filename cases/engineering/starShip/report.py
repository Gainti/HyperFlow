"""Postprocess a completed StarShip run. Join matching rank outputs first."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import PowerNorm
import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'python'))
from distributed import diagnostics, join


def section(h):
    """Intersect boundary edges with X=0 and order cut vertices per cell."""
    p=h['nodes'][:]
    ring=h['ring'][:]
    off=h['offset'][:]
    f=h['faces'][:]
    x=p[ring,0]
    positive=x>0
    end=np.roll(positive,-1)
    end[off[1:]-1]=positive[off[:-1]]
    k=np.flatnonzero(positive!=end)
    face=np.searchsorted(off,k,side='right')-1
    a=p[ring[k]]
    b=p[ring[np.where(k+1==off[face+1],off[face],k+1)]]
    yz=(a+(b-a)*(a[:,0]/(a[:,0]-b[:,0]))[:,None])[:,1:]
    cuts={}
    for pair,point in zip(f[face,:2].astype(int),yz):
        for i in pair:
            if i>=0:
                cuts.setdefault(i,[]).append(point)
    polygons=[]
    ids=[]
    for cell,pts in cuts.items():
        q=np.array(pts)
        if len(q)<6 or q[:,0].max()<-16 or q[:,0].min()>68 or q[:,1].max()<-25 or q[:,1].min()>48:
            continue
        dy,dz=(q-q.mean(0)).T
        polygons.append(q[np.argsort(np.arctan2(dz,dy))])
        ids.append(cell)
    return polygons,np.array(ids),p,ring,off,f


def report(d,ranks):
    if ranks:
        join(d,ranks)
        diagnostics(d,ranks)
    with h5py.File(d/'input.h5') as h,h5py.File(d/'latest.h5') as ck:
        assert np.array_equal(h['digest'][:],ck['digest'][:].ravel())
        step=int(ck['state'][0,0])
        polygons,ids,nodes,ring,off,f=section(h)
        centers=h['cells'][:,:3]
        u=ck['U'][:]
        v=u[:,1:4]/u[:,0,None]
        mach=np.linalg.norm(v,axis=1)/ck['frozen_sound'][:,0]
        t,tv,pressure=ck['properties'][:,:3].T
        fractions=ck['partial'][:,:5]/u[:,0,None]
        far=h['far'][0]
        startup=int(h['first_order_steps'][0])
    def table(name):
        return np.genfromtxt(d/(name+'.csv'),delimiter=',',names=True,ndmin=1)
    wall=table('wall')
    hist=table('history')
    mon=table('monitor')
    assert hist['step'][-1]==mon['step'][-1]==step
    wi=wall['face'].astype(int)
    assert np.array_equal(wi,np.flatnonzero(f[:,2]==4))
    force=np.array([wall['area']@wall['traction_'+key+'_Pa'] for key in 'xyz'])
    speed=np.linalg.norm(far[1:4])
    drag=far[1:4]/speed
    lift=np.cross(drag,[1,0,0])
    qA=.5*far[0]*speed**2*np.pi*4.5**2
    summary=dict(step=step,wall_state_step=step-1,force_N=force.tolist(),
                 drag_N=force@drag,lift_N=force@lift,CD=force@drag/qA,CL=force@lift/qA,
                 peak_T_K=t.max(),peak_Tv_K=tv.max(),peak_pressure_Pa=pressure.max(),
                 heat_W=wall['area']@wall['q_total_W_m2'],peak_abs_heat_W_m2=abs(wall['q_total_W_m2']).max(),
                 peak_mass_fractions=dict(zip(['N','O','NO','N2','O2'],fractions.max(0))),
                 max_species_sum_error=abs(fractions.sum(1)-1).max(),
                 retries=int(hist['retries'].sum()),cfl=hist['cfl'][-1])
    out=d/f'results-{step}'
    out.mkdir(exist_ok=True)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    desc=f'Air-5   /   70 km   /   60°   /   iteration {step}   /   '+('first-order startup' if step<=startup else 'second order')
    def save(fig,name):
        fig.suptitle(desc,fontsize=13)
        fig.savefig(out/(name+'.png'),dpi=160,bbox_inches='tight')
        plt.close(fig)
    def draw(ax,key,values,cmap='inferno',mesh=False):
        art=PolyCollection(polygons,edgecolors='#40596b' if mesh else 'none',
                           facecolors='white',linewidths=.22,antialiaseds=False,cmap=cmap)
        if not mesh:
            art.set_array(values[ids])
            art.set_norm(PowerNorm(.45))
            ax.figure.colorbar(art,ax=ax,shrink=.82)
        ax.add_collection(art)
        ax.set(xlim=(-8,60),ylim=(-14,25),aspect='equal',title=key,xlabel='Y [m]',ylabel='Z [m]')
        ax.set_facecolor('#a1afbd')
    fig,axes=plt.subplots(3,2,figsize=(14,13),layout='constrained')
    draw(axes[0,0],'X = 0 m   /   mesh',None,mesh=True)
    draw(axes[0,1],'Frozen Mach',mach,'viridis')
    for ax,(key,val) in zip(axes[1:].flat,[('T [K]',t),('Tv [K]',tv),('Pressure [Pa]',pressure),('Density [kg/m³]',u[:,0])]):
        draw(ax,key,val)
    save(fig,'fields')
    fig,axes=plt.subplots(2,2,figsize=(13,7),layout='constrained')
    for ax,key,val in zip(axes.flat,['Near wall mesh','T [K]','Pressure [Pa]','O mass fraction'],[None,t,pressure,fractions[:,1]]):
        draw(ax,key,val,mesh=val is None)
        ax.set(xlim=(22,23),ylim=(-4.85,-4.4))
    save(fig,'windward')
    fig,axes=plt.subplots(3,2,figsize=(14,13),layout='constrained')
    for ax,key,val in zip(axes.flat,['N','O','NO','N₂','O₂'],fractions.T):
        draw(ax,key+' mass fraction',val,'viridis')
    ax=axes[-1,-1]
    draw(ax,'Wake   /   projected velocity [m/s]',v@drag,'coolwarm')
    # Mask solid cells in the streamline interpolation using the cut polygons.
    from matplotlib.path import Path as MplPath
    y=np.linspace(-8,60,320)
    z=np.linspace(-14,25,186)
    yz=np.column_stack([a.ravel() for a in np.meshgrid(y,z)])
    tree=cKDTree(yz)
    solid=np.ones(len(yz),bool)
    for poly in polygons:
        center=poly.mean(0)
        ix=tree.query_ball_point(center,np.linalg.norm(poly-center,axis=1).max())
        if ix:
            solid[np.array(ix)[MplPath(poly).contains_points(yz[ix])]]=False
    vel=v[ids[cKDTree(centers[ids,1:]).query(yz)[1]],1:]
    vel[solid]=np.nan
    ax.streamplot(y,z,*vel.T.reshape(2,len(z),len(y)),color='k',linewidth=.45,density=1.2)
    save(fig,'species')
    fig,axes=plt.subplots(2,2,figsize=(13,9),layout='constrained')
    for row,(title,name) in enumerate([('Cell pressure [Pa]','p_cell_Pa'),('Wall heat flux [W/m²]','q_total_W_m2')]):
        for ax,sign in zip(axes[row],[-1,1]):
            sel=np.flatnonzero(sign*f[wi,8]>0)
            patches=[nodes[ring[off[i]:off[i+1]],:2][:,::-1] for i in wi[sel]]
            art=PolyCollection(patches,array=wall[name][sel],cmap='inferno',edgecolors='none')
            if row==1:
                art.set_norm(PowerNorm(.35))
            art.set_clim(wall[name].min(),wall[name].max())
            ax.add_collection(art)
            ax.set(xlim=(-1,53),ylim=(-10,10),aspect='equal',xlabel='Y [m]',ylabel='X [m]',
                   title=title+('   /   +Z side' if sign<0 else '   /   −Z side'))
            fig.colorbar(art,ax=ax,shrink=.72)
    save(fig,'wall')
    fig,axes=plt.subplots(2,2,figsize=(12,7),layout='constrained')
    for ax,data,keys in [(axes[0,0],hist,['rho','mx','my','mz','E']),
                          (axes[0,1],mon,['extra_R'+str(i) for i in (0,1,2,3,4,10)])]:
        for key in keys:
            r=data[key]
            if r.max()>0:
                ax.semilogy(hist['step'],r/r.max(),label=key)
        ax.set_ylabel('L1 / maximum')
        ax.legend(ncol=3,fontsize=8)
    for ax,key in zip(axes[1],['heat_W','peak_W_m2']):
        ax.plot(hist['step'],mon[key])
        ax.set_ylabel(key)
    for ax in axes.flat:
        ax.grid(alpha=.2)
        ax.set_xlabel('Iteration')
    save(fig,'history')
    print(out,summary)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('--join',type=int,default=0)
    args=parser.parse_args()
    report(args.directory,args.join)
