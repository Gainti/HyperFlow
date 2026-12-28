"""Sample a prescribed wall normal using cell averages, with no extrapolation."""
import argparse
import json
from pathlib import Path
import numpy as np
import h5py
import yaml
import vtk
from hyperflow.mesh.grid import require
from hyperflow.physics.mixtures import intervals


def profile(dest,point,direction,length,count):
    n=np.asarray(direction,float)
    require(np.linalg.norm(n)>0 and length>0 and count>=2,'sampling geometry')
    n/=np.linalg.norm(n)
    with h5py.File(dest/'input.h5') as h:
        cfg=yaml.safe_load(h.attrs['config'])
        level=cfg['ne_threshold']
    reader=vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(dest/'field.vtu'))
    reader.Update()
    grid=reader.GetOutput()
    data=grid.GetCellData().GetArray('ne')
    require(data is not None,'Air-11 required')
    loc=vtk.vtkCellLocator()
    loc.SetDataSet(grid)
    loc.BuildLocator()
    x=np.linspace(0,length,count)
    rows=[]
    for d in x:
        p=point+n*d
        cell=loc.FindCell(p)
        require(cell>=0,'line leaves grid')
        rows.append([d,*p,data.GetTuple1(cell),grid.GetCellData().GetArray('cell_id').GetTuple1(cell)])
    a=np.array(rows)
    np.savetxt(dest/'profile.csv',a,delimiter=',',header='distance,x,y,z,ne,cell_id',comments='')
    results=[intervals(x,a[:,4],v*level) for v in [.5,1,2]]
    report=dict(origin=list(point),direction=n.tolist(),sampling='cell average, linear crossings between samples',
                units=['m','m^-3'],profiles=results)
    (dest/'profile.json').write_text(json.dumps(report,indent=2))
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('dest',type=Path)
    p.add_argument('--origin',nargs=3,type=float,required=True)
    p.add_argument('--normal',nargs=3,type=float,required=True)
    p.add_argument('--length',type=float,required=True)
    p.add_argument('--count',type=int,default=201)
    a=p.parse_args()
    profile(a.dest,a.origin,a.normal,a.length,a.count)
