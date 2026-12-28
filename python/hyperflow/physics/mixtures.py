import numpy as np
from hyperflow.mesh.grid import require

neutral=['N','O','NO','N2','O2']
ions=[s+'+' for s in neutral]


def params(c):
    require(c['model'] in ['air5-1T','air5-2T','air11-1T','air11-2T'],'model')
    require(c['chemistry'] in ['frozen','mutation-reference','park93-gdtk'],'unaudited chemistry')
    species=(ions if c['model'].startswith('air11') else [])+neutral
    two=c['model'].endswith('2T')
    ratio=c.get('Tv_T',1)
    require(ratio>0 and (two or ratio==1),'Tv/T')
    fractions=c['heavy_mass_fractions']
    require(fractions.keys()<=set(species) and min(fractions.values())>=0
            and abs(sum(fractions.values())-1)<1e-12,'heavy mass fractions')
    if len(species)==10:
        require(c.get('ne_threshold',0)>0,'explicit ne_threshold required')
    y=np.zeros(10)
    for s,x in fractions.items():
        y[species.index(s)]=x
    transport=['none','mutation'].index(c.get('transport','none'))
    require(transport or not set(c['boundaries'].values()) & {'wall','adiabatic'},'viscous walls need transport')
    return [len(species),two,['frozen','mutation-reference','park93-gdtk'].index(c['chemistry']),ratio,*y,transport]


def intervals(x,y,threshold):
    """Connected closed superlevel intervals on the measured domain."""
    x,y=np.asarray(x,float),np.asarray(y,float)
    require(x.ndim==1 and len(x)==len(y)>1 and np.all(np.diff(x)>0)
            and np.isfinite(x).all() and np.isfinite(y).all() and y.min()>=0 and threshold>0,'profile')
    parts=[]
    start=x[0] if y[0]>=threshold else None
    for i in range(1,len(x)):
        if (y[i]>=threshold)!=(y[i-1]>=threshold):
            z=x[i-1]+(threshold-y[i-1])*(x[i]-x[i-1])/(y[i]-y[i-1])
            if start is None:
                start=z
            else:
                parts.append([start,z])
                start=None
    if start is not None:
        parts.append([start,x[-1]])
    return dict(threshold=threshold,segments=parts,thickness=sum(b-a for a,b in parts),
                peak=y.max(),peak_distance=x[y.argmax()],left_open=bool(y[0]>=threshold),
                right_open=bool(y[-1]>=threshold))
