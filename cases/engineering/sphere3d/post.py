"""Reduce the full 3D solution and draw section faces without revolving a profile."""
from pathlib import Path
import xml.etree.ElementTree as ET
import sys
import shutil
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
import distributed
import hf
import diagnose

run = Path(sys.argv[1])
out = run/'results'
out.mkdir(exist_ok=True)
distributed.join(run, 8)
distributed.diagnostics(run, 8)
hf.post(run)
# Local VTK cannot read its default appended XML for these pieces.
# Write inline binary and let VTK describe the cell arrays in the PVTU.
reader = vtk.vtkXMLUnstructuredGridReader()
reader.SetFileName(str(run/'field.vtu'))
reader.Update()
mesh = reader.GetOutput()
assert mesh.GetNumberOfCells() == 24576
lookup = {int(k): i for i,k in enumerate(vtk_to_numpy(mesh.GetCellData().GetArray('cell_id')))}

for rank in range(8):
    with h5py.File(run/f'rank{rank}/input.h5') as part:
        chosen = vtk.vtkIdList()
        for k in part['cell_id'][:int(part['owned'][0])]:
            chosen.InsertNextId(lookup[int(k)])
    extract = vtk.vtkExtractCells()
    extract.SetInputData(mesh)
    extract.SetCellList(chosen)
    extract.Update()
    piece = vtk.vtkXMLUnstructuredGridWriter()
    piece.SetInputData(extract.GetOutput())
    piece.SetFileName(str(run/f'rank{rank}.vtu'))
    piece.SetDataModeToBinary()
    if piece.Write() != 1:
        raise RuntimeError('piece write failed')

root = ET.parse(run/'field.vtu')
data = ET.Element('VTKFile', type='PUnstructuredGrid', version='0.1', byte_order='LittleEndian')
pgrid = ET.SubElement(data, 'PUnstructuredGrid', GhostLevel='0')
for section in ('CellData', 'Points'):
    group = ET.SubElement(pgrid, 'P'+section)
    for array in root.findall('.//'+section+'/DataArray'):
        ET.SubElement(group, 'PDataArray', {k:v for k,v in array.attrib.items()
                                          if k in ('type','Name','NumberOfComponents')})
for rank in range(8):
    ET.SubElement(pgrid, 'Piece', Source=f'rank{rank}.vtu')
ET.ElementTree(data).write(run/'field.pvtu')
parallel = vtk.vtkXMLPUnstructuredGridReader()
parallel.SetFileName(str(run/'field.pvtu'))
parallel.Update()
joined = parallel.GetOutput().GetCellData()
order = np.argsort(vtk_to_numpy(joined.GetArray('cell_id')))
original = np.argsort(vtk_to_numpy(mesh.GetCellData().GetArray('cell_id')))
for key in ('U', 'T', 'Tv', 'pressure', 'cell_id'):
    assert np.array_equal(vtk_to_numpy(joined.GetArray(key))[order],
                          vtk_to_numpy(mesh.GetCellData().GetArray(key))[original])
summary = diagnose.evaluate(run)
print(summary)
step = summary['steps']
for name in ('diagnostic.json', 'wall.csv', 'timing.txt', 'solver.log'):
    shutil.copy(run/name, out/('solver.txt' if name == 'solver.log' else name))

def read(name):
    return np.genfromtxt(run/name, names=True, delimiter=',')

w, h, m = map(read, ('wall.csv', 'history.csv', 'monitor.csv'))
with h5py.File(run/'input.h5') as grid, h5py.File(run/'latest.h5') as ck:
    assert step == ck['state'][0, 0]
    f, nodes = grid['faces'][:], grid['nodes'][:]
    ring, off = grid['ring'][:], grid['offset'][:]
    U = ck['U'][:]
    v = U[:,1:4]/U[:,0,None]
    T, Tv, p = ck['properties'][:, :3].T
    mach = np.linalg.norm(v, axis=1)/ck['frozen_sound'][:,0]
    assert np.all(np.isfinite(mach)) and min(p.min(), T.min(), Tv.min()) > 0
    print('T Tv p Mach ux uy uz ranges', [(a.min(), a.max()) for a in (T,Tv,p,mach,*v.T)])

wall = w['face'].astype(int)
q = w['q_total_W_m2']
assert np.array_equal(wall, np.flatnonzero(f[:,2]==4))
assert np.allclose(f[wall,3:6], np.column_stack([w[k] for k in 'xyz']))
assert np.isclose(w['area'] @ q, m['heat_W'][-1])
print('heat W, peak W/m2, Fx N, Cd', w['area'] @ q, q.max(), m['force_x_N'][-1],
      m['force_x_N'][-1]/(.5*.057437418348466406*3490**2*np.pi*.007**2))
print('peak face xyz m', f[wall[q.argmax()],3:6])
print('max ring spread / global peak', np.ptp(q.reshape(48,16),axis=1).max()/q.max())

def indices(i):
    return ring[off[i]:off[i+1]]

# Use the same vertex connectivity and SI coordinates as the volume file.
body = vtk.vtkPolyData()
points = vtk.vtkPoints()
wall_nodes = np.unique(np.concatenate([indices(i) for i in wall]))
points.SetData(numpy_to_vtk(nodes[wall_nodes], deep=True))
body.SetPoints(points)
polys = vtk.vtkCellArray()
for i in wall:
    ids = np.searchsorted(wall_nodes, indices(i)).tolist()
    polys.InsertNextCell(len(ids), ids)
body.SetPolys(polys)
for key in ('q_total_W_m2','p_cell_Pa','normal_momentum_Pa','area'):
    arr = numpy_to_vtk(w[key].copy(), deep=True)
    arr.SetName(key)
    body.GetCellData().AddArray(arr)
writer = vtk.vtkXMLPolyDataWriter()
writer.SetInputData(body)
writer.SetFileName(str(run/'body.vtp'))
writer.SetDataModeToBinary()
if writer.Write() != 1:
    raise RuntimeError('body write failed')
surface_reader = vtk.vtkXMLPolyDataReader()
surface_reader.SetFileName(str(run/'body.vtp'))
surface_reader.Update()
assert np.allclose(surface_reader.GetOutput().GetBounds(), [-.007,.007]*3)
assert np.array_equal(vtk_to_numpy(surface_reader.GetOutput().GetCellData().GetArray('q_total_W_m2')), q)

def section(ax, normal, values=None, zoom=False):
    # On the coordinate planes the two cells share a face. Average their values.
    ids = np.where((abs(f[:,3+normal])<1e-12) & (abs(f[:,6+normal])>.99999))[0]
    assert len(ids)==(512 if normal==0 else 3072)
    axes = [i for i in range(3) if i!=normal]
    verts = [nodes[indices(i)][:,axes]*1000 for i in ids]
    if values is None:
        pc = PolyCollection(verts, facecolor='none', edgecolor='#18486d', linewidth=.45)
    else:
        data = values[f[ids,:2].astype(int)].mean(axis=1)
        pc = PolyCollection(verts, array=data, cmap='inferno', edgecolor='face', linewidth=.1)
    ax.add_collection(pc)
    ax.set(aspect='equal', xlim=(-21,21), ylim=(-21,21),
           xlabel='xyz'[axes[0]]+' (mm)', ylabel='xyz'[axes[1]]+' (mm)')
    if zoom:
        ax.set(xlim=(-9,-6),ylim=(-1.5,1.5))
    return pc

fig = plt.figure(figsize=(12,8), layout='constrained')
for i, (angle, label) in enumerate(((-145,'Upstream'),(-35,'Downstream'))):
    ax = fig.add_subplot(2,3,1+3*i, projection='3d')
    surface = Poly3DCollection([nodes[indices(j)]*1000 for j in wall],
                               facecolors=plt.cm.inferno(q/q.max()), edgecolors='#555', linewidths=.22)
    ax.add_collection3d(surface)
    ax.set(xlim=(-7,7),ylim=(-7,7),zlim=(-7,7), title=label, xlabel='x',ylabel='y',zlabel='z')
    ax.set_box_aspect((1,1,1))
    ax.view_init(20,angle)
    scale = plt.cm.ScalarMappable(norm=plt.Normalize(0,q.max()/1e6),cmap='inferno')
    fig.colorbar(scale, ax=ax, orientation='horizontal', shrink=.68, label='Wall heat flux (MW/m²)')
for i, (normal, z, title) in enumerate(((2,mach,'Frozen Mach  |  z = 0'),(0,p/1000,'p (kPa)  |  x = 0'),
                                        (1,T,'T (K)  |  y = 0'),(2,Tv,'Tv (K)  |  z = 0'))):
    ax = fig.add_subplot(2,3,[2,3,5,6][i])
    fig.colorbar(section(ax, normal, z), ax=ax, shrink=.75)
    ax.set_title(title)
fig.suptitle(f'3D sphere   /   iteration {step}   /   coordinates in mm   /   flow along +x')
fig.savefig(out/'fields.png',dpi=165)
fig, axes = plt.subplots(1,3,figsize=(12,4.3),layout='constrained')
for ax, normal, zoom, title in zip(axes,(2,0,2),(False,False,True),
                                    ('z = 0','x = 0','Nose  |  first layer 56.25 µm')):
    section(ax,normal,zoom=zoom)
    ax.set_title(title)
fig.savefig(out/'mesh.png',dpi=160)
fig, axes = plt.subplots(3, 2, figsize=(12, 10), layout='constrained')
for ax in axes.flat:
    ax.grid(alpha=.22)
    ax.set_xlabel('Iteration')
for key in summary['residual']:
    a = abs((h if key in h.dtype.names else m)[key])
    if a.max() > 0:
        axes[0, 0].semilogy(h['step'], a/(a.max() if a.max()>1e-14 else 1), label=key)
axes[0, 0].set_ylim(1e-9, 2)
axes[0, 0].axhline(1e-6, color='black', ls=':', lw=.8)
axes[0, 1].set_ylim(1e-8, 2)
axes[0, 1].axhline(1e-5, color='black', ls=':', lw=.8)
axes[0, 0].set_title('Normalized residuals')
axes[0, 0].legend(ncol=3, fontsize=7)
for key in ('mass_relative', 'energy_relative'):
    axes[0, 1].semilogy(m['step'], m[key], label=key)
axes[0, 1].legend()
for ax, key, label in zip(axes[1], ('heat_W', 'force_x_N'), ('Heat (W)', 'Axial force (N)')):
    ax.plot(m['step'], m[key])
    ax.set_ylabel(label)
for ax, z, label in zip(axes[2], (q/1e6, w['p_cell_Pa']/1000),
                        ('Wall heat flux (MW/m²)', 'Adjacent pressure (kPa)')):
    angle = np.degrees(np.arctan2(np.hypot(w["y"], w["z"]), -w["x"]))
    ax.scatter(angle, z, s=4, alpha=.5)
    ax.set(xlabel='Angle from nose (deg)', ylabel=label, xlim=(0, 180))
fig.suptitle(f'Iteration history and surface profiles at step {step}')
fig.savefig(out / 'history.png', dpi=155)
