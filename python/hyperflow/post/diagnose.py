"""Offline debug thresholds only. Requires one continuous run with global histories."""
import h5py
import numpy as np
import json
from pathlib import Path


def evaluate(d,window=None):
    # Old HDF5 inputs used a fixed solver threshold.
    tolerance = 1e-6
    if (d/'input.h5').exists():
        with h5py.File(d/'input.h5') as h:
            if 'residual_tolerance' in h:
                tolerance = float(h['residual_tolerance'][0])
            if window is None and len(h['params'])>=14:
                window = int(h['params'][13])
    window = window or 200
    hist=np.genfromtxt(d/'history.csv',delimiter=',',names=True,ndmin=1)
    m=np.genfromtxt(d/'monitor.csv',delimiter=',',names=True,ndmin=1)
    if len(hist)!=len(m) or not np.array_equal(hist['step'],m['step']):
        raise ValueError('incomplete history')
    def relative(x):
        peak=np.max(np.abs(x))
        return float(abs(x[-1])/peak) if peak>1e-14 else float(abs(x[-1]))
    residual={k:relative(hist[k]) for k in ('rho','mx','my','mz','E')}
    residual.update({k:relative(m[k]) for k in m.dtype.names if k.startswith('extra')})
    drift={}
    for k in ('heat_W','peak_W_m2','force_x_N','peak_ne'):
        last=m[k][-window:]
        drift[k]=float(np.ptp(last)/max(np.max(abs(last)),1e-14))
    budgets={k:float(m[k][-1]) for k in ('mass_relative','energy_relative')}
    passed=bool(len(m)>=window and max(drift.values())<=1e-4 and max(residual.values())<=tolerance
                and max(budgets.values())<=1e-5)
    result=dict(steps=int(hist['step'][-1]),window=window,residual_tolerance=tolerance,drift=drift,budget=budgets,
                residual=residual,retries=int(hist['retries'].sum()),debug_pass=passed)
    (d/'diagnostic.json').write_text(json.dumps(result,indent=2))
    return result


if __name__=='__main__':
    import sys
    print(evaluate(Path(sys.argv[1])))
