"""Read two pinned GDTk data files as text. Never execute input Lua."""
import hashlib
from pathlib import Path
import re
import os
import numpy as np
from hyperflow.mesh.grid import require
from hyperflow.physics.mixtures import neutral,ions

files={
    5:('rm-park-5sp-2T.inp','1c153cacb9e6a29d4c3935844651c89b8a3559ebe91ec9002424d783aa9e3aa4'),
    11:('rr-park-air11-2T.inp','b689d4c71f11d03d8c3bae74c92100ddedef215139626893eb26585673412a68')}


def load(n):
    name,sha=files[n]
    raw=(Path(os.environ['GDTK_RATES'])/name).read_bytes()
    require(hashlib.sha256(raw).hexdigest()==sha,'unrecognized Park table')
    text=re.sub(r'--[^\n]*','',raw.decode())
    species=(['e-']+ions if n==11 else [])+neutral
    atoms=np.array([[x.count('N')*(2 if 'N2' in x else 1),
                     x.count('O')*(2 if 'O2' in x else 1),
                     int(x.endswith('+'))-int(x=='e-')] for x in species])
    rows=[]
    for reaction in re.split(r'\bReaction\s*\{',text)[1:]:
        eq=re.search("'([^']+)'",reaction)[1]
        left,right=[a.split(' + ') for a in eq.split(' <=> ')]
        require(len(left)==2 and left.count('M')==right.count('M'),'order')
        weights={k:float(v) for k,v in re.findall(r"\['([^']+)'\]\s*=\s*([0-9.eE+-]+)",reaction)}
        data={k:float(v) for k,v in re.findall(r'\b([AnCs])\s*=\s*([0-9.eE+-]+)',reaction)}
        require(('M' not in left and not weights) or weights.keys()==set(species),'efficiencies')
        r=np.zeros((3,11))
        for i,side in enumerate((left,right)):
            for sp in side:
                if sp!='M':
                    r[i,species.index(sp)]+=1
        require(np.all((r[1,:n]-r[0,:n])@atoms==0),'unbalanced reaction')
        r[2,:n]=[weights.get(s,0) for s in species]
        rows.append([data['A']*1e-6,data['n'],data['C'],data.get('s',1),*r.ravel()])
    require(len(rows)==(5 if n==5 else 21),'reaction count')
    return np.array(rows),sha
