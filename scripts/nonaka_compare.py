"""Compare complete steady trials on the same physical input and mesh."""
import argparse
from pathlib import Path

import h5py
import numpy as np
import yaml

from nonaka import performance, read, write, plt

# Only solver controls may vary between runs.
controls = {'mesh','steps','interval','cfl','cfl_start','cfl_ramp_steps','cfl_finish',
            'cfl_finish_step','cfl_backoff','cfl_adaptive','sgs_flux_jacobian',
            'sgs_mode_diffusion','sgs_relaxation','sgs_cold_cfl'}


def data(d):
    with h5py.File(d/'input.h5') as h,h5py.File(d/'latest.h5') as ck:
        cfg = yaml.safe_load(h.attrs['config'])
        physical = {k:v for k,v in cfg.items() if k not in controls}
        physical.update(mesh=h.attrs['source_sha256'],park=h.attrs['park_hash'])
        p = ck['properties'][:]
        y = ck['partial'][:,:5]/ck['U'][:,0][:,None]
        return physical,p,y


def compare(paths,out):
    out.mkdir(parents=True,exist_ok=True)
    rows = []
    fig,axes = plt.subplots(1,3,figsize=(14,4.6),layout='constrained')
    for d in paths:
        row = performance(d)
        if not row.get('passed'):
            raise ValueError(f'{d} has no steady solution')
        physical,p,y = data(d)
        if not rows:
            base,p0,y0 = physical,p,y
            rows0 = row.copy()
        if base!=physical:
            raise ValueError(f'Physical inputs differ at {d}')
        row.update(speedup=rows0['seconds']/row['seconds'],step_ratio=rows0['steps']/row['steps'],
                   max_abs_T_K=np.max(abs(p[:,0]-p0[:,0])),max_abs_Tv_K=np.max(abs(p[:,1]-p0[:,1])),
                   max_abs_p_Pa=np.max(abs(p[:,2]-p0[:,2])),max_abs_Y=np.max(abs(y-y0)))
        for key in ['heat_W','peak_W_m2','near_axis']:
            row[key+'_relative'] = row[key]/rows0[key]-1
        rows.append(row)
        h,m = read(d/'history.csv'),read(d/'monitor.csv')
        label = f"{row['target']:g}"
        if row['finish_step']:
            label += f" → {row['finish_cfl']:g} at {row['finish_step']:g}"
        axes[0].semilogy(h['step'],h['cfl'],label=label)
        residuals = np.column_stack([h[k] for k in ['rho','mx','my','mz','E']]+
                                    [m[f'extra_R{i}'] for i in range(11)])
        peaks = abs(residuals).max(0)
        norm = abs(residuals)/np.where(peaks>1e-14,peaks,1.)
        axes[1].semilogy(h['step'],norm.max(1))
        axes[2].semilogy(h['step'],norm[:,-1])
    axes[0].legend(fontsize=7)
    for ax,title in zip(axes,['SGS CFL before damping','Largest normalized residual','Mode energy residual']):
        ax.set(title=title,xlabel='Iteration')
        ax.grid(alpha=.25)
        if ax!=axes[0]:
            ax.axhline(1.e-6,color='k',linestyle=':',lw=.9)
    fig.savefig(out/'steady.png',dpi=160)
    plt.close(fig)
    write(out/'steady.csv',rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs',type=Path,nargs='+',help='baseline first')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    compare(args.runs,args.output)
