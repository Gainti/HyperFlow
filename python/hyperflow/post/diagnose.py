"""Offline debug thresholds only. Requires one continuous run with global histories."""
import h5py
import numpy as np
import json
from pathlib import Path


def evaluate(d,window=None):
    # Old HDF5 inputs used a fixed solver threshold.
    heavy, two, scheme = 0, False, None
    tolerance = 1e-6
    if (d/'input.h5').exists():
        with h5py.File(d/'input.h5') as h:
            scheme=int(h['params'][7])
            if 'air' in h:
                heavy,two=int(h['air'][0]),bool(h['air'][1])
            if 'residual_tolerance' in h:
                tolerance = float(h['residual_tolerance'][0])
            if window is None and len(h['params'])>=14:
                window = int(h['params'][13])
    window = window or 200
    hist=np.genfromtxt(d/'history.csv',delimiter=',',names=True,ndmin=1)
    m=np.genfromtxt(d/'monitor.csv',delimiter=',',names=True,ndmin=1)
    if len(hist)!=len(m) or not np.array_equal(hist['step'],m['step']):
        raise ValueError('incomplete history')
    def validate(data):
        if any(not np.isfinite(data[k]).all() for k in data.dtype.names):
            raise ValueError('nonfinite monitor data')
    validate(hist)
    validate(m)
    if not len(hist) or np.any(np.diff(hist['step'])!=1) or window<1:
        raise ValueError('empty or discontinuous history')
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
    labels=['N','O','NO','N2','O2']
    if heavy==10:
        labels=[k+'+' for k in labels]+labels
    equations={k:residual[k] for k in ('rho','mx','my','mz','E')}
    equations.update({k:residual['extra_R'+str(i)] for i,k in enumerate(labels[:heavy])})
    if two:
        equations['Ev']=residual['extra_R10']
    goals={k:float(m[k][-1]) for k in drift}
    series={'step':hist['step']}
    for i,k in enumerate(equations):
        x=hist[k] if i<5 else m['extra_R'+str(10 if k=='Ev' else i-5)]
        scale=np.maximum.accumulate(abs(x))
        series['R_'+k]=abs(x)/np.where(scale>1e-14,scale,1.)
    series.update({k:m[k] for k in (*budgets,*goals)})
    series.update({k:hist[k] for k in ('cfl','retries','reduced_faces')})
    stop=d/'stop.txt'
    if not stop.exists():
        stop=d/'rank0/stop.txt'
    result['stop_reason']=stop.read_text().strip() if stop.exists() else 'unknown'
    health={k:float(func(hist[k])) for k,func in (
        ('cfl',np.max),('min_sgs_cfl',np.min),('peak_sgs_cfl',np.max),
        ('reduced_faces',np.max),('block_fallback_cells',np.sum))}
    for k in ('min_rho','min_pressure'):
        health[k]=float(m[k].min())
    issues=[]
    if len(hist)<window:
        issues.append('insufficient_window')
    if scheme in (0,3):
        issues.append('steady_checks_only')
    if (d/'engineering.csv').exists():
        e=np.genfromtxt(d/'engineering.csv',delimiter=',',names=True,ndmin=1)
        validate(e)
        if not np.array_equal(e['step'],hist['step']):
            raise ValueError('incomplete engineering history')
        if heavy:
            for k in ('N','O'):
                flux,scale=abs(e[k+'_out']),e[k+'_abs']
                series[k+'_relative']=np.divide(2*flux,scale,out=np.zeros_like(scale),where=scale>0)
                budgets[k+'_relative']=float(series[k+'_relative'][-1])
        if heavy==10:
            series['quasineutrality']=e['peak_charge_relative']
            budgets['quasineutrality']=float(e['peak_charge_relative'][-1])
        if e['min_wall_r'][-1]<1e300:
            distance=e['nose_x']-e['shock_x']
            for k,x in [('stagnation_W_m2',e['stagnation_W_m2']),
                        ('shock_distance_m',np.where((distance>0)&(e['peak_dp_dx']>0),distance,np.nan))]:
                series[k]=x
                goals[k]=float(x[-1]) if np.isfinite(x[-1]) else None
                last=x[-window:]
                if np.isfinite(last).all():
                    drift[k]=float(np.ptp(last)/max(np.max(abs(last)),1e-14))
                else:
                    issues.append('missing:'+k)
        for k in ('negative_cells','peak_limiter_strength','peak_condition','peak_stiffness',
                  'peak_iterations','peak_charge_relative','min_alpha','min_partial'):
            health[k]=float(e[k].min() if k.startswith('min_') else e[k].max())
        health['peak_limited_fraction']=float(max(e['limited_cells']/e['cells']))
        series['limited_fraction']=e['limited_cells']/e['cells']
        series.update({k:e[k] for k in ('negative_cells','min_alpha','peak_condition','peak_stiffness','peak_iterations')})
        sweeps=e['sweeps'][-1]
        if sweeps:
            attempts=np.diff(e['sweeps'],prepend=0.)
            series['fallback_fraction']=np.divide(hist['block_fallback_cells'],attempts,
                out=np.zeros_like(attempts),where=attempts>0)
            health['fallback_fraction']=float(hist['block_fallback_cells'].sum()/sweeps)
            health['trace_fraction']=float(e['trace_count'][-1]/sweeps)
        if health['negative_cells']:
            issues.append('negative_state')
        if health['min_alpha']<1:
            issues.append('damping')
        if health['peak_condition']*np.finfo(float).eps>=1:
            issues.append('ill_conditioned_block')
    if result['retries']:
        issues.append('positivity_retry')
    if health['block_fallback_cells']:
        issues.append('local_fallback')
    for category,data,limit in [('residual',equations,tolerance),('budget',budgets,1e-5),('drift',drift,1e-4)]:
        issues.extend(category+':'+k for k,v in data.items() if v>limit)
    np.savetxt(d/'convergence.csv',np.column_stack(list(series.values())),delimiter=',',
               header=','.join(series),comments='',fmt='%.17g')
    result.update(equations=equations,targets=goals,health=health,issues=issues)
    (d/'diagnostic.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    return result


if __name__=='__main__':
    import sys
    print(evaluate(Path(sys.argv[1])))
