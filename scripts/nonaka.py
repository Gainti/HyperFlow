"""Compare sphere.py runs with manually read GDTk Figure 8.1 markers."""
import csv
import json
from pathlib import Path
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Source and calibration in cases/engineering/nonaka/README.md. Approximate midpoint of the
# upper/lower experimental markers, excluding the solid Eilmer curve.
degrees, measured = np.loadtxt('cases/engineering/nonaka/reference/shock.csv',
                               delimiter=',', skiprows=1, usecols=(0, 2), unpack=True)
fig, axes = plt.subplots(2,3,figsize=(15,9),layout='constrained')
mesh_ax, pressure, temp, shock_ax, heat_ax, residual_ax = axes.flat
fig.suptitle('Nonaka sphere   /   Air-5, two temperatures   /   3490 m/s, 4850 Pa, 293 K   /   Wall 300 K',fontsize=15)
shock_ax.scatter(degrees,measured,marker='o',facecolors='none',edgecolors='k',
                 label='Experiment (graph)',zorder=5)
rows=[]
compare=[degrees,measured]
labels=['angle_deg','graph_delta_R']
for key in 'cabed':
    d=Path('runs/refine')/key/'result'
    summary=json.loads((d/'summary.json').read_text())
    diag=json.loads((d/'diagnostic.json').read_text())
    x,r,half,edge=np.loadtxt(d/'shock.csv',delimiter=',',skiprows=1).T
    theta=np.degrees(np.arctan2(r,-x))
    delta=np.hypot(x,r)/.007-1
    assert np.all(np.diff(theta)>0)
    with h5py.File(d/'input.h5') as h:
        m=len(theta)
        nodes=h['nodes'][:,:2].reshape(m+1,-1,2)*1000
        n=nodes.shape[1]-1
        width=round((nodes[0,-1,0]-nodes[0,-2,0])*1000,1)
        order=int(h['params'][:].ravel()[6])+1
    label=f'{n}×{m}, {width:g} μm, O{order}'
    if not diag['debug_pass']:
        label+=' *'
    # Exclude extrapolated points and any bracket touching an edge maximum.
    pred=np.interp(degrees,theta,delta,left=np.nan,right=np.nan)
    pred[np.interp(degrees,theta,edge)>0]=np.nan
    compare.append(pred)
    labels.append(key+'_delta_R')
    shock_ax.plot(theta,delta,label=label)
    wall=np.loadtxt(d/'wall.csv',delimiter=',',skiprows=1)
    heat_ax.plot(np.degrees(np.arctan2(wall[:,9],-wall[:,8])),wall[:,2]/1e6,label=label)
    history=np.genfromtxt(d/'history.csv',delimiter=',',names=True)
    residual_ax.semilogy(history['step'],np.maximum(1e-16,abs(history['rho'])/max(abs(history['rho']))),label=label)
    rows.append([key,n,m,width,order,diag['steps'],diag['debug_pass'],
                 max(diag['residual'].values()),max(diag['budget'].values()),
                 max(diag['drift'].values()),summary['heat_W'],summary['peak_W_m2']/1e6,
                 theta[0],delta[0],half[0]/.007])
    if key=='d':
        X,Y=nodes.transpose(2,0,1)
        with h5py.File(d/'latest.h5') as h:
            props=h['properties'][:].reshape(m,n,5)
        for ax in (mesh_ax,pressure,temp):
            ax.set(aspect='equal',xlim=(-12,0),ylim=(0,12),xlabel='x (mm)',ylabel='r (mm)')
            ax.fill_between(X[:,-1],0,Y[:,-1],color='#e8edf1')
        mesh_ax.plot(X,Y,color='#27496b',lw=.55)
        mesh_ax.plot(X.T,Y.T,color='#27496b',lw=.55)
        mesh_ax.set_title('Radial grading  •  '+label)
        for ax,v,title,cmap in [(pressure,props[:,:,2]/1000,'Pressure (kPa)','viridis'),
                                (temp,props[:,:,0],'Translational temperature (K)','inferno')]:
            fig.colorbar(ax.pcolormesh(X,Y,v,cmap=cmap),ax=ax,shrink=.75)
            ax.set_title(title)
            ax.plot(1000*x,1000*r,'w--',lw=1)
for ax,title,xlabel in [(shock_ax,'Shock distance Δ/R','Angle (deg)'),
                        (heat_ax,'Heat flux (MW/m²)','Angle (deg)'),
                        (residual_ax,'Normalized mass residual','Iteration')]:
    ax.set(title=title,xlabel=xlabel)
    ax.grid(alpha=.2)
shock_ax.legend(fontsize=8)
residual_ax.legend(fontsize=8)
data=np.column_stack(compare)
mask=np.isfinite(data).all(axis=1)
assert mask.any()
for row,col in zip(rows,data.T[2:]):
    err=col[mask]-measured[mask]
    row.extend([mask.sum(),np.mean(abs(err)),np.sqrt(np.mean(err**2)),max(abs(err))])
np.savetxt('cases/engineering/nonaka/results/nonaka-points.csv',data,delimiter=',',header=','.join(labels),comments='')
with open('cases/engineering/nonaka/results/refine.csv','w') as stream:
    writer=csv.writer(stream)
    writer.writerow('case n m first_um order steps debug_pass max_R max_budget max_drift heat_W peak_MW_m2 first_angle first_delta_R half_spacing_R count MAE RMSE max_abs'.split())
    writer.writerows(rows)
fig.savefig('cases/engineering/nonaka/results/nonaka.png',dpi=170)
