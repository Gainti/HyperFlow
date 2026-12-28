"""Run with PYTHONPATH=python python3 tests/mpi/mpi_visualization.py runs/new-dir."""
from pathlib import Path
import sys
import h5py
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy
import yaml
from hyperflow.mesh.channel import channel
from hyperflow.runtime.runner import run


def read(path):
    reader=(vtk.vtkXMLPolyDataReader() if path.suffix=='.vtp'
            else vtk.vtkXMLUnstructuredGridReader())
    reader.SetFileName(str(path))
    reader.Update()
    data=reader.GetOutput().GetCellData()
    return {data.GetArrayName(i):vtk_to_numpy(data.GetArray(i)).copy()
            for i in range(data.GetNumberOfArrays())}


def compare(base):
    base.mkdir()
    channel(base/'grid.msh',24,8,length=.0024,height=.0008)
    cfg=dict(mesh='grid.msh',geometry='axisymmetric',scale=1,model='air5-2T',
             boundaries=dict(top='wall',bottom='axis',left='inlet',right='outlet'),
             initial=[.1,3200,0,0,130000],right=[.09,3100,0,0,110000],split=.0012,
             steps=6,cfl=.2,order=2,interval=3,output_interval=2,scheme='explicit',
             chemistry='park93-gdtk',transport='mutation',wall_T=1500,
             heavy_mass_fractions={'N2':.767,'O2':.233},Tv_T=.8)
    case=base/'case.yaml'
    case.write_text(yaml.safe_dump(cfg))
    for ranks in (1,2):
        d=base/str(ranks)
        run('solve',case,d,ranks=ranks)
        wall=np.genfromtxt(d/'wall.csv',delimiter=',',names=True)
        with h5py.File(d/'input.h5') as h,h5py.File(d/'latest.h5') as ck:
            owners=h['faces'][:][wall['face'].astype(int),0].astype(int)
            np.testing.assert_array_equal(wall['p_cell_Pa'],ck['properties'][:][owners,2])
        assert not list(d.rglob('*.pvtu')) and not list(d.rglob('rank*.vtu'))
        assert not list(d.rglob('hf_snapshot_*'))
        assert len(list((d/'volume').glob('*.vtu')))==3
    for step in (2,4,6):
        for name in (f'volume/field_{step:06}.vtu',f'surface/wall_{step:06}.vtp'):
            left,right=[read(base/r/name) for r in ('1','2')]
            assert left.keys()==right.keys()
            if 'density' in left:
                assert 'U' not in left and len(left['density'])==192
                assert np.all(left['viscosity']>0)
                np.testing.assert_allclose(sum(v for k,v in left.items() if k.startswith('Y_')),1)
                np.testing.assert_allclose(left['Mach'],left['speed']/left['sound_speed'])
            else:
                assert len(left['q_total_W_m2'])==24
            for key in left:
                np.testing.assert_array_equal(left[key],right[key],err_msg=key)
            print(name,len(left),'arrays identical')


if __name__=='__main__':
    compare(Path(sys.argv[1]).resolve())
