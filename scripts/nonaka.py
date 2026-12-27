"""Report complete fresh-start Nonaka runs, including failed steady checks."""
import argparse
import csv
import json
import shutil
from pathlib import Path

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

case = Path(__file__).resolve().parents[1]/'cases/engineering/nonaka'
radius = .007


def read(path):
    return np.genfromtxt(path,delimiter=',',names=True,ndmin=1)


def reference():
    ref = {}
    with (case/'reference/tutorial.csv').open() as f:
        for name,x,y in list(csv.reader(f))[1:]:
            ref.setdefault(name,[]).append((float(x),float(y)))
    return {key:np.array(rows).T for key,rows in ref.items()}


def write(path,rows):
    with path.open('w') as f:
        writer = csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def performance(d):
    stats = json.loads((d/'timing.json').read_text())
    row = dict(run=d.name,**stats)
    row.setdefault('flux',False)
    row.setdefault('mode',False)
    row.setdefault('relax',1.)
    row.setdefault('cold',None)
    step,cfl = row.pop('finish',None) or (None,None)
    row.update(finish_step=step,finish_cfl=cfl)
    if stats['exit']:
        # A rejected sweep is not a solution. Keep its last complete record.
        lines = (d/'history.csv').read_text().splitlines(keepends=True)
        data = [r for r in lines[1:] if r.endswith('\n')]
        if data:
            h = np.genfromtxt([lines[0],*data],names=True,delimiter=',',ndmin=1)
            row.update(steps=len(h),max_cfl=max(h['cfl']),final_cfl=h['cfl'][-1],
                       mean_damping=h['dt'].mean(),retries=int(h['retries'].sum()),
                       fallback_fraction=h['block_fallback_cells'].mean()/stats['grid']**2)
        row.update(failure=(d/'solve.log').read_text().strip().split('\n')[-1])
        return row
    check = json.loads((d/'diagnostic.json').read_text())
    h = read(d/'history.csv')
    if 'peak_sgs_cfl' in h.dtype.names:
        row['min_local_end'] = h['min_sgs_cfl'][-1]
        row['max_local_end'] = h['peak_sgs_cfl'][-1]
    fb = h['block_fallback_cells']
    trace = h['trace_fallback_cells'] if 'trace_fallback_cells' in h.dtype.names else None
    row.update(steps=len(h),passed=check['debug_pass'],max_cfl=max(h['cfl']),
               final_cfl=h['cfl'][-1],mean_damping=h['dt'].mean(),
               retries=check['retries'],fallback_fraction=fb.mean()/stats['grid']**2,
               trace_share=trace.sum()/fb.sum() if trace is not None and fb.sum() else None,
               max_residual=max(check['residual'].values()),budget=max(check['budget'].values()),
               drift=max(check['drift'].values()),speedup=None)
    info = json.loads((d/'summary.json').read_text())
    profile = read(d/'stagnation.csv')
    row.update(heat_W=info['heat_W'],peak_W_m2=info['peak_W_m2'],
               near_axis=info['standoff_over_radius'],peak_T=profile['T'].max(),
               peak_Tv=profile['Tv'].max(),limiting=max(check['residual'],key=check['residual'].get))
    return row


def compare(d,ref,out):
    s = read(d/'shock.csv')
    valid = s['edge']==0
    angle = np.degrees(np.arctan2(s['r'], -s['x']))
    distance = np.hypot(s['x'],s['r'])/radius-1
    axis = read(d/'stagnation.csv')[::-1]
    x = np.hypot(axis['x'],axis['r'])/radius-1
    np.testing.assert_allclose(sum(axis['Y_'+k] for k in ['N','O','NO','N2','O2']),1)
    if not valid[0] or not np.all(np.diff(angle)>0) or not np.all(np.diff(x)>0):
        raise ValueError('Invalid shock or profile geometry')
    fig,axes = plt.subplots(1,3,figsize=(14,4.6),layout='constrained')
    ax = axes[0]
    ax.plot(angle[valid],distance[valid],label='HyperFlow',color='k')
    errors,points = [],[]
    for name,style in zip(['Eilmer','upper','lower'],['--','o','s']):
        a,b = ref[name]
        ax.plot(a,b,style,ms=4,label=name)
        predicted = np.interp(a,angle,distance,left=np.nan,right=np.nan)
        ok = np.interp(a,angle,valid.astype(float))==1
        delta = predicted-b
        good = ok & np.isfinite(predicted)
        for i in np.flatnonzero(good):
            points.append(dict(reference=name,deg=a[i],reference_ratio=b[i],
                               calculated=predicted[i],error=delta[i]))
        z = delta[good]
        if z.size:
            errors.append(dict(reference=name,count=z.size,mae=np.abs(z).mean(),
                               rmse=np.sqrt((z*z).mean()),max_abs=np.abs(z).max()))
    ax.set(xlim=(0,90),ylim=(0,.6),xlabel='Angle (deg)',ylabel='Δ/R',title='Shock shape')
    ax.legend()
    write(out/'shock-errors.csv',errors)
    write(out/'shock-points.csv',points)
    profiles = []
    for j,names in enumerate([['T','Tv'],['N2','O2','N','O','NO']],1):
        ax = axes[j]
        for i,name in enumerate(names):
            r,v = ref[name]
            y = axis[name if j==1 else 'Y_'+name]
            ax.plot(x,y,'.-',color=f'C{i}',ms=4,label=name)
            ax.plot(r,v,'--',color=f'C{i}')
            for align in [False,True]:
                # Compare at computed cell centres, never extrapolate the PDF.
                u = x-(distance[0]-ref['Eilmer'][1,0] if align else 0)
                mask = (u>=r.min()) & (u<=r.max()) & (x<=distance[0])
                if j==2:
                    mask &= y>0
                a,b = y[mask],np.interp(u[mask],r,v)
                err = a-b if j==1 else np.log10(a)-np.log10(b)
                profiles.append(dict(field=name,aligned=align,count=len(a),
                    units='K' if j==1 else 'decades',mae=np.mean(abs(err)) if len(err) else None,
                    peak=y.max(),ref_peak=v.max()))
        ax.set(xlim=(0,.12),xlabel='Distance from nose / R')
        ax.legend(ncol=2)
    axes[1].set(title='Temperatures',ylabel='K',ylim=(0,6500))
    axes[2].set(title='Mass fractions',yscale='log',ylim=(1e-11,1))
    fig.suptitle(f'{d.name}   •   {out.name}   •   solid HyperFlow   /   dashed Eilmer')
    fig.savefig(out/'comparison.png',dpi=165)
    plt.close(fig)
    write(out/'profile-errors.csv',profiles)
    write(out/'nose.csv',[dict(deg=angle[0],near_axis=distance[0],
        half_spacing_R=s['half_spacing'][0]/radius,Eilmer_axis=ref['Eilmer'][1,0],
        peak_T=axis['T'].max(),peak_Tv=axis['Tv'].max(),
        max_T_minus_Tv=max(axis['T']-axis['Tv']))])


def fields(d,out,n):
    with h5py.File(d/'input.h5') as h,h5py.File(d/'latest.h5') as ck:
        nodes = h['nodes'][:,:2].reshape(n+1,n+1,2)*1000
        p = ck['properties'][:]
        u = ck['U'][:]
        values = {'T (K)':p[:,0],'Tv (K)':p[:,1],'p (kPa)':p[:,2]/1000}
        if 'frozen_sound' in ck:
            values['Frozen Mach'] = np.linalg.norm(u[:,1:4],axis=1)/u[:,0]/ck['frozen_sound'][:,0]
        for i,key in enumerate(['N','O','NO','N2','O2']):
            values['Y '+key] = ck['partial'][:,i]/u[:,0]
        step = int(ck['state'][0,0])
    x,r = nodes.transpose(2,0,1)
    fig,axes = plt.subplots(3,4,figsize=(14,10),layout='constrained')
    for ax in axes.flat:
        ax.set(aspect='equal',xlabel='x (mm)',ylabel='r (mm)')
    for ax,title in zip(axes.flat,['Mesh','Nose detail']):
        ax.plot(x,r,color='#31566a',lw=.25)
        ax.plot(x.T,r.T,color='#31566a',lw=.25)
        ax.set_title(title)
    axes[0,1].set(xlim=(-8.4,-6.8),ylim=(0,1.6))
    for ax,(name,z) in zip(axes.flat[2:],values.items()):
        im = ax.pcolormesh(x,r,z.reshape(n,n),shading='flat',cmap='inferno')
        fig.colorbar(im,ax=ax,shrink=.72)
        ax.set_title(name)
    for ax in axes.flat[2+len(values):]:
        ax.axis('off')
    fig.suptitle(f'{d.name}   •   {out.name}   •   step {step}   •   meridional plane')
    fig.savefig(out/'fields.png',dpi=135)
    plt.close(fig)


def convergence(d,out):
    h,m = read(d/'history.csv'),read(d/'monitor.csv')
    fig,axes = plt.subplots(2,2,figsize=(11,7),layout='constrained')
    for data,names in [(h,['rho','mx','my','mz','E']),(m,[f'extra_R{i}' for i in range(11)])]:
        for name in names:
            z = abs(data[name])
            if z.max():
                axes[0,0].semilogy(h['step'],z/(z.max() if z.max()>1e-14 else 1),label=name)
    axes[0,0].set_title('Normalized L1 residuals (zero series omitted)')
    axes[0,0].legend(ncol=3,fontsize=7)
    axes[0,1].semilogy(h['step'],h['cfl'],label='SGS CFL')
    axes[0,1].semilogy(h['step'],h['dt'],label='Step damping')
    axes[0,1].legend()
    for ax,k in zip(axes[1],['heat_W','force_x_N']):
        ax.plot(h['step'],m[k])
        ax.set_title(k)
    for ax in axes.flat:
        ax.grid(alpha=.2)
        ax.set_xlabel('Iteration')
    fig.suptitle(f'{d.name}   •   {out.name}')
    fig.savefig(out/'convergence.png',dpi=140)
    plt.close(fig)


def report(root,out):
    out.mkdir(exist_ok=True,parents=True)
    runs = sorted(p.parent for p in root.rglob('timing.json'))
    if not runs:
        raise ValueError('No completed runs')
    rows = [performance(d) for d in runs]
    if len({r['run'] for r in rows})!=len(rows):
        raise ValueError('Duplicate run labels, report separate batches')
    good = [z for z in rows if not z['exit']]
    for z in good:
        base = next((b for b in good if b['grid']==z['grid'] and b['target']==1
                     and not b['adaptive'] and b['passed'] and b['flux']==z['flux']
                     and b['mode']==z['mode'] and b['relax']==z['relax'] and b['cold']==z['cold']),None)
        if base and z['passed']:
            z['speedup'] = base['seconds']/z['seconds']
            z['step_ratio'] = base['steps']/z['steps']
            for k in ['heat_W','peak_W_m2','near_axis','peak_T','peak_Tv']:
                z[k+'_rel_change'] = z[k]/base[k]-1
    write(out/'summary.csv',sorted(rows,key=len,reverse=True))
    if good:
        fig,axes = plt.subplots(1,3,figsize=(14,4.5),layout='constrained')
        for d,z in zip(runs,rows):
            if z['exit']:
                continue
            h = read(d/'history.csv')
            label = z['run'].replace('g48-','')
            axes[0].plot(h['step'],h['cfl'],label=label)
            axes[1].semilogy(h['step'],h['rho']/h['rho'].max())
            axes[2].plot(h['step'],np.cumsum(h['retries']))
        for ax,title in zip(axes,['Actual SGS CFL','Normalized density residual','Cumulative halvings']):
            ax.set(title=title,xlabel='Iteration')
            ax.grid(alpha=.25)
        axes[0].legend(fontsize=7)
        fig.savefig(out/'scan.png',dpi=150)
        plt.close(fig)
    ref = reference()
    for d,z in zip(runs,rows):
        if z['exit']:
            continue
        label = 'steady' if z['passed'] else 'unconverged'
        folder = out/z['run']/label
        folder.mkdir(parents=True,exist_ok=True)
        for key in ['diagnostic.json','shock.csv','stagnation.csv','wall.csv','summary.json']:
            shutil.copyfile(d/key,folder/key)
        convergence(d,folder)
        fields(d,folder,z['grid'])
        compare(d,ref,folder)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--output',type=Path,default=case/'results')
    args = parser.parse_args()
    report(args.root,args.output)
