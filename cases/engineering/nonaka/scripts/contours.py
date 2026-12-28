"""Run from the repository root after study.sh and directional.sh."""
import csv
import json
from pathlib import Path
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path('runs')
fine = root/'final/24'
with h5py.File(fine/'latest.h5') as f:
    u = f['U'][:]
    T, Tv, p = f['properties'][:, :3].T
    speed = np.linalg.norm(u[:, 1:3], axis=1)/u[:, 0]
# Match sphere.py vertex order. Preserve the original cell averages.
a, s = np.meshgrid(np.linspace(0, np.pi/2, 33), np.linspace(12, 7, 25), indexing='ij')
x, r = -s*np.cos(a), s*np.sin(a)
with h5py.File(fine/'input.h5') as f:
    centers = f['cells'][:, :2]*1000
    np.testing.assert_allclose(np.linalg.norm(centers,axis=1).reshape(32,24),
                               (s[1:,1:]+s[1:,:-1])/2, atol=.02)
    assert np.all(np.diff(np.arctan2(centers[::24,1],-centers[::24,0]))>0)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig, axes = plt.subplots(2,3,figsize=(14,8),layout='constrained')
fig.suptitle('Air-5   /   Spherical forebody     •     3490 m/s     •     4.85 kPa     •     293 K     •     Wall 300 K\n'
             'Cell averages on 24 × 32 grid   |   First-order HLLE   |   Grid sensitivity study',fontsize=15)
for ax, (v,title,cmap) in zip(axes[:,:2].flat, [
    (p/1000,'Pressure (kPa)','viridis'),(speed,'Speed (m/s)','cividis'),
    (T,'Translational temperature (K)','inferno'),(Tv,'Vibrational temperature (K)','magma')]):
    im = ax.pcolormesh(x,r,v.reshape(32,24),cmap=cmap,shading='flat')
    ax.fill_between(x[:,-1],0,r[:,-1],color='#e4e9ed')
    ax.plot(x[:,-1],r[:,-1],color='#526579',lw=1)
    ax.set(aspect='equal',xlabel='x (mm)',ylabel='r (mm)',title=title,xlim=(-12,0),ylim=(0,12))
    fig.colorbar(im,ax=ax,shrink=.8)
rows = []
for label, path, style in [('12x16','final/base','o-'),('12x32','directional/12x32','.--'),
                           ('24x16','directional/24x16','s-'),('24x32','final/24','.--')]:
    d = root/path
    w = np.loadtxt(d/'wall.csv',delimiter=',',skiprows=1)
    theta = np.degrees(np.arctan2(w[:,9],-w[:,8]))
    idx = theta.argsort()
    for ax, val in zip(axes[:,2], [w[:,2]/1e6,w[:,3]/1000]):
        ax.plot(theta[idx],val[idx],style,label=label,ms=4,lw=1.5)
    diag = json.loads((d/'diagnostic.json').read_text())
    q = json.loads((d/'summary.json').read_text())
    n = int(label.split('x')[0])
    with h5py.File(d/'input.h5') as mesh, h5py.File(d/'latest.h5') as state:
        xy = mesh['cells'][n-1, :2]
        face = w[idx[0], 8:10]
        distance = (xy-face) @ face / np.linalg.norm(face)
        cell_T = state['properties'][n-1, 0]
    rows.append([label,diag['steps'],max(diag['residual'].values()),diag['debug_pass'],
                 q['heat_W'],q['peak_W_m2']/1e6,theta[w[:,2].argmax()],w[idx[0],2]/1e6,q['standoff_over_radius'],
                 distance*1e6,cell_T,(cell_T-300)/distance])
for ax,title in zip(axes[:,2], ['Wall heat flux (MW/m²)','Wall normal momentum flux (kPa)']):
    ax.set(xlim=(0,90),xlabel='Angle from nose (deg)',title=title)
    ax.grid(alpha=.22)
    ax.legend(title='Radial × angular',fontsize=8)
fig.savefig('cases/engineering/nonaka/results/forebody.png',dpi=180)
with open('cases/engineering/nonaka/results/directional.csv','w') as f:
    writer = csv.writer(f)
    writer.writerow('grid steps max_R debug_pass heat_W peak_MW_m2 peak_deg first_face_MW_m2 delta_R first_center_um first_T_K first_gradient_K_m'.split())
    writer.writerows(rows)
