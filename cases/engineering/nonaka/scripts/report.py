"""Collect small, reviewable numerical evidence without copying mechanism data."""
import csv
import hashlib
import json
from pathlib import Path
import sys
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

source=Path(sys.argv[1])
out=Path(sys.argv[2])
out.mkdir(parents=True,exist_ok=True)
fig,axes=plt.subplots(2,2,figsize=(11.4,7.8),layout='constrained')
colors=['#236482','#d85c36','#318163']
with (out/'sphere.csv').open('w') as stream:
    w=csv.writer(stream)
    w.writerow('case cells steps T_inf T_wall heat_W peak_W_m2 delta_R edge mass energy max_R max_drift retries fallback_cells reduced_faces debug_pass input_sha256'.split())
    for name in ['6','base','24','cold','warm','wall','sgs']:
        d=source/name
        diag=json.loads((d/'diagnostic.json').read_text())
        s=json.loads((d/'summary.json').read_text())
        history=np.genfromtxt(d/'history.csv',names=True,delimiter=',')
        line=np.genfromtxt(d/'stagnation.csv',names=True,delimiter=',')
        wall=np.genfromtxt(d/'wall.csv',names=True,delimiter=',')
        with h5py.File(d/'input.h5') as h:
            assert h['air'][2]==2
            n=len(h['cells'])
            tw=h['params'][10]
        w.writerow([name,n,diag['steps'],line['T'][0],tw,s['heat_W'],s['peak_W_m2'],
                    s['standoff_over_radius'],s['edge'],*diag['budget'].values(),
                    max(diag['residual'].values()),max(diag['drift'].values()),diag['retries'],
                    int(history['block_fallback_cells'].sum()),int(history['reduced_faces'].sum()),
                    diag['debug_pass'],hashlib.sha256((d/'input.h5').read_bytes()).hexdigest()])
        if name in ['6','base','24']:
            c=colors[['6','base','24'].index(name)]
            angle=np.degrees(np.arctan2(wall['y'],-wall['x']))
            axes[0,0].plot(angle,wall['q_total_W_m2']/1e6,'.-',label=f'{n} cells',color=c)
            axes[0,1].plot(-line['x']*1e3-7,line['T'],'.-',color=c,label=f'{n} cells')
            axes[0,1].plot(-line['x']*1e3-7,line['Tv'],'--',color=c)
            axes[1,0].semilogy(history['step'],history['E']/max(history['E']),label=f'{n} cells',color=c)
        if name in ['base','cold','warm','wall']:
            axes[1,1].bar(name,s['peak_W_m2']/1e6,color='#236482')
with h5py.File(source/'6/latest.h5') as a,h5py.File(source/'sgs/latest.h5') as b:
    comparison={k:float(np.linalg.norm(a[k][:]-b[k][:])/np.linalg.norm(a[k][:]))
                for k in ['U','partial','properties']}
(out/'implicit.json').write_text(json.dumps(comparison,indent=2))
for ax,(title,x,y) in zip(axes.flat,[
        ('Wall heat flux remains grid dependent','Polar angle (degrees)','Heat flux (MW/m²)'),
        ('Near-axis T (solid) and Tv (dashed)','Axial distance from nose (mm)','Temperature (K)'),
        ('Total-energy residual','Step','L1 / maximum L1'),
        ('Sensitivity at 192 cells','Case','Peak heat flux (MW/m²)')]):
    ax.set_title(title,loc='left',fontsize=12,fontweight='bold')
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(axis='y',alpha=.22)
    ax.spines[['top','right']].set_visible(False)
    if ax!=axes[1,1]:
        ax.legend(frameon=False)
fig.suptitle('Air-5  |  Park 1993 (GDTk inputs)  |  Coarse-grid diagnostics only',fontsize=15)
fig.savefig(out/'sphere.png',dpi=150)
