"""Read complete, common history rows even while a solver is writing."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np


def samples(f):
    lines = f.read_text().splitlines(keepends=True)
    lines = [line for line in lines if line.endswith('\n')]
    if len(lines)<2:
        return None
    return np.genfromtxt(lines,names=True,delimiter=',',ndmin=1)


def progress(d):
    h,m = (samples(d/k) for k in ('history.csv','monitor.csv'))
    if h is None or m is None:
        return
    n = min(len(h),len(m))
    if not np.array_equal(h['step'][:n],m['step'][:n]):
        raise ValueError(f'unmatched histories in {d}')
    residuals = {}
    for data,keys in [(h,['rho','mx','my','mz','E']),(m,[f'extra_R{i}' for i in range(11)])]:
        for k in keys:
            z = np.abs(data[k][:n])
            residuals[k] = z[-1]/(z.max() if z.max()>1e-14 else 1.)
    budget = max(m[k][n-1] for k in ['mass_relative','energy_relative'])
    window = slice(max(n-200,0),n)
    drift = max(np.ptp(m[k][window])/max(abs(m[k][window]).max(),1.e-14)
                for k in ['heat_W','peak_W_m2','force_x_N','peak_ne'])
    key = max(residuals,key=residuals.get)
    status = 'partial'
    if (d/'diagnostic.json').exists():
        status = 'steady' if json.loads((d/'diagnostic.json').read_text())['debug_pass'] else 'unconverged'
    elif (d/'timing.json').exists() and json.loads((d/'timing.json').read_text())['exit']:
        status = 'failed'
    local = 'peak_sgs_cfl' in h.dtype.names
    return dict(run=d.name,status=status,step=int(h['step'][n-1]),cfl=h['cfl'][n-1],
                minimum=h['min_sgs_cfl'][n-1] if local else h['cfl'][n-1],
                maximum=h['peak_sgs_cfl'][n-1] if local else h['cfl'][n-1],
                damping=h['dt'][window].mean(),retries=int(h['retries'][:n].sum()),
                limiting=key,max_residual=residuals[key],budget=budget,drift=drift,**residuals)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots',nargs='+',type=Path)
    args = parser.parse_args()
    writer = None
    for root in args.roots:
        for path in sorted(root.rglob('history.csv')):
            row = progress(path.parent)
            if row:
                if writer is None:
                    writer = csv.DictWriter(sys.stdout,fieldnames=list(row),lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)
