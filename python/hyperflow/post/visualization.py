"""Global cell and wall data for ParaView, independent of domain partition."""
from pathlib import Path
import xml.etree.ElementTree as ET
import json
import h5py
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk
from hyperflow.mesh.grid import require


def geometry(h):
    loops=[[] for _ in range(len(h["cell_id"]))]
    grid=vtk.vtkUnstructuredGrid()
    wall=vtk.vtkPolyData()
    pts=vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(h['nodes'][:],deep=True))
    grid.SetPoints(pts)
    boundary=vtk.vtkPolyData()
    boundary.SetPoints(pts)
    boundary_cells=vtk.vtkCellArray()
    zones=[]
    wall_nodes={}
    rings,off=h['ring'][:],h['offset'][:]
    polys=vtk.vtkCellArray()
    tags=[]
    wall_ids=[]
    for k,row in enumerate(h['faces'][:]):
        i,j=map(int,row[:2])
        r=rings[off[k]:off[k+1]].tolist()
        loops[i].append(r)
        if j>=0:
            loops[j].append(r[::-1])
        else:
            boundary_cells.InsertNextCell(len(r),r)
            zones.append(row[-1])
            if row[2] not in (4,5):
                continue
            wall_ids.append(k)
            # A wall time series only needs the points incident to wall faces.
            polys.InsertNextCell(len(r),[wall_nodes.setdefault(i,len(wall_nodes)) for i in r])
            tags.append(row[-1])
    add(boundary,'zone',zones)
    if wall_nodes:
        points=vtk.vtkPoints()
        points.SetData(numpy_to_vtk(h['nodes'][:][list(wall_nodes)],deep=True))
        wall.SetPoints(points)
    if len(loops[0][0])==2:
        boundary.SetLines(boundary_cells)
        wall.SetLines(polys)
    else:
        boundary.SetPolys(boundary_cells)
        wall.SetPolys(polys)
    for faces in loops:
        ids=vtk.vtkIdList()
        if len(faces[0])==2:
            nxt=dict(faces)
            k=faces[0][0]
            for _ in faces:
                ids.InsertNextId(k)
                k=nxt[k]
            grid.InsertNextCell(vtk.VTK_POLYGON,ids)
        else:
            ids.InsertNextId(len(faces))
            for f in faces:
                ids.InsertNextId(len(f))
                for k in f:
                    ids.InsertNextId(k)
            grid.InsertNextCell(vtk.VTK_POLYHEDRON,ids)
    return grid,wall,boundary,np.asarray(wall_ids,dtype=int),tags


def add(obj,key,a):
    arr=numpy_to_vtk(np.ascontiguousarray(a),deep=True)
    arr.SetName(key)
    obj.GetCellData().AddArray(arr)


def volume(grid,h,ck):
    require(np.array_equal(h['digest'][:],ck['digest'][:].ravel()),'wrong checkpoint')
    require(np.array_equal(h['cell_id'][:],ck['cell_id'][:].ravel()),'cell order mismatch')
    u=ck['U'][:]
    rho=u[:,0]
    require(np.all(rho>0),'invalid density')
    v=u[:,1:4]/rho[:,None]
    speed=np.linalg.norm(v,axis=1)
    grid.GetCellData().Initialize()
    add(grid,'cell_id',h['cell_id'][:])
    add(grid,'volume',h['cells'][:,3])
    add(grid,'density',rho)
    add(grid,'velocity',v)
    grid.GetCellData().SetActiveVectors('velocity')
    add(grid,'speed',speed)
    if 'air' in h:
        from hyperflow.physics.mixtures import ions,neutral
        charged=h['air'][0]==10
        t,tv,p,ne,alpha=ck['properties'][:].T
        add(grid,'Tv',tv)
        partial=ck['partial'][:]
        for i,key in enumerate((ions if charged else [])+neutral):
            add(grid,'rho_'+key,partial[:,i])
            add(grid,'Y_'+key,partial[:,i]/rho)
        if charged:
            add(grid,'ne',ne)
            add(grid,'ion_fraction',alpha)
            add(grid,'electron_pressure',ne*1.380649e-23*tv)
            # Electron mass is included in total density, not in heavy species.
            electrons=ne*9.1093837015e-31
            add(grid,'rho_e',electrons)
            add(grid,'Y_e',electrons/rho)
        sound=ck['frozen_sound'][:].ravel() if 'frozen_sound' in ck else None
        if 'transport_coeff' in ck:
            mu,k,kv=ck['transport_coeff'][:].T
            add(grid,'viscosity',mu)
            add(grid,'conductivity_tr',k)
            add(grid,'conductivity_v',kv)
    else:
        p=.4*(u[:,4]-.5*rho*speed**2)
        t=p/(287.05*rho)
        sound=np.sqrt(1.4*p/rho)
        for key,value in zip(('viscosity','conductivity_tr'),h['params'][8:10]):
            add(grid,key,np.full(len(rho),value))
    add(grid,'pressure',p)
    add(grid,'T',t)
    add(grid,'specific_internal_energy',u[:,4]/rho-.5*speed**2)
    add(grid,'specific_enthalpy',(u[:,4]+p)/rho-.5*speed**2)
    if sound is not None:
        require(np.all(sound>0),'invalid sound speed')
        add(grid,'sound_speed',sound)
        add(grid,'Mach',speed/sound)
        add(grid,'gamma_frozen',rho*sound**2/p)
    grid.GetCellData().SetActiveScalars('pressure')


def surface(wall,h,ids,tags,path):
    rows=np.genfromtxt(path,delimiter=',',names=True,ndmin=1)
    rows.sort(order='face')
    require(np.array_equal(rows['face'],ids),'wall face mismatch')
    wall.GetCellData().Initialize()
    add(wall,'zone',tags)
    add(wall,'face_id',h['face_id'][:][ids])
    faces=h['faces'][:][ids]
    n=faces[:,6:9]
    add(wall,'normal',n)
    for key in ('area','q_total_W_m2','normal_momentum_Pa','q_tr','q_v','q_diff','p_cell_Pa'):
        add(wall,key,rows[key])
    wall.GetCellData().SetActiveScalars('q_total_W_m2')
    if 'traction_x_Pa' in rows.dtype.names:
        force=np.column_stack([rows['traction_'+k+'_Pa'] for k in 'xyz'])
        shear=force-rows['normal_momentum_Pa'][:,None]*n
        add(wall,'traction_Pa',force)
        add(wall,'shear_Pa',shear)
        rho,*velocity,p=h['far'][0]
        dynamic=.5*rho*np.dot(velocity,velocity)
        if dynamic>0:
            add(wall,'Cp',(rows['p_cell_Pa']-p)/dynamic)
            add(wall,'Cf',np.linalg.norm(shear,axis=1)/dynamic)


def write(obj,path):
    writer=(vtk.vtkXMLPolyDataWriter() if path.suffix=='.vtp'
            else vtk.vtkXMLUnstructuredGridWriter())
    writer.SetInputData(obj)
    tmp=path.with_suffix('.tmp')
    writer.SetFileName(str(tmp))
    writer.SetDataModeToBinary()
    require(writer.Write()==1 and not writer.GetErrorCode(),'VTK write '+str(path))
    tmp.replace(path)


def index(folder,prefix,time,path):
    target=folder/(prefix+'.pvd')
    root=ET.parse(target).getroot() if target.exists() else ET.Element('VTKFile',type='Collection',version='0.1')
    collection=root.find('Collection')
    if collection is None:
        collection=ET.SubElement(root,'Collection')
    for item in list(collection):
        if item.get('file')==path.name:
            collection.remove(item)
    ET.SubElement(collection,'DataSet',timestep=str(time),file=path.name,part='0')
    collection[:]=sorted(collection,key=lambda x:float(x.get('timestep')))
    temp=target.with_suffix('.tmp')
    ET.ElementTree(root).write(temp)
    temp.replace(target)


def report(dest,grid,last,step):
    lines=['# HyperFlow 计算结果','',f'第 {step} 步，{grid.GetNumberOfCells()} 个单元。','',
           f'[末步体场](../volume/{last.name}) · [体场序列](../volume/field.pvd) · [边界分区](../surface/boundary.vtp)']
    for path,label in [('surface/wall.pvd','壁面序列'),('history/history.csv','迭代历史'),
                       ('history/monitor.csv','守恒及目标量'),('history/wall.csv','末步壁面数据')]:
        if (dest/path).exists():
            lines.append(f'· [{label}](../{path})')
    if (dest/'diagnostic.json').exists() and (dest/'convergence.csv').exists():
        data=json.loads((dest/'diagnostic.json').read_text())
        lines.extend(['','## 工程收敛监控','',
                      '[逐步数据](../convergence.csv) · [诊断摘要](../diagnostic.json)','',
                      f"停止原因 `{data['stop_reason']}`，诊断窗口 {data['window']} 步。",
                      '稳态调试判据'+('满足' if data['debug_pass'] else '未满足')+'。此判据不评价网格和实验误差。',''])
        if data['issues']:
            lines.append('需关注 ' + '、'.join(f'`{v}`' for v in data['issues']))
        lines.extend(['','| 类别 | 指标 | 数值 |','|---|---|---:|'])
        for key,title in [('equations','方程残差'),('budget','守恒误差'),('targets','目标量'),
                          ('drift','窗口漂移'),('health','数值健康')]:
            for label,value in data[key].items():
                shown='缺测' if value is None else f'{value:.7g}'
                lines.append(f'| {title} | {label} | {shown} |')
    lines.extend(['','## 末步单元值范围','','| 变量 | 最小值 | 最大值 |','|---|---:|---:|'])
    for key,unit in [('density','kg/m³'),('speed','m/s'),('Mach','1'),('pressure','Pa'),
                     ('T','K'),('Tv','K'),('ne','1/m³')]:
        array=grid.GetCellData().GetArray(key)
        if array is not None:
            low,high=array.GetRange()
            lines.append(f'| {key} ({unit}) | {low:.7g} | {high:.7g} |')
    lines.extend(['','壁面文件对应接受状态，稳态目标量对应更新前的残差评估，热流正值表示流入固体。变量范围不能用于判定收敛。',''])
    (dest/'report/README.md').write_text('\n'.join(lines))


def export(dest,cleanup=False):
    for folder in ('volume','surface','history','checkpoints','report'):
        (dest/folder).mkdir(exist_ok=True)
    for folder,names in [('history',('history.csv','monitor.csv','inner.csv','wall.csv','engineering.csv','cell_health.csv','convergence.csv','diagnostic.json')),
                         ('checkpoints',('latest.h5','previous.h5','input.h5'))]:
        for name in names:
            link=dest/folder/name
            if (dest/name).exists() and not link.exists():
                link.symlink_to(Path('..')/name)
    with h5py.File(dest/'input.h5') as h:
        grid,wall,boundary,ids,tags=geometry(h)
        write(boundary,dest/'surface/boundary.vtp')
        def frame(checkpoint,csv):
            with h5py.File(checkpoint) as ck:
                step=int(ck['state'][0,0])
                time=float(ck['state'][1,0]) if h['params'][7] in (0,3) else step
                volume(grid,h,ck)
                if checkpoint.name=='latest.h5' and (dest/'cell_health.csv').exists():
                    cells=np.genfromtxt(dest/'cell_health.csv',names=True,delimiter=',',ndmin=1)
                    ids_sorted=np.argsort(cells['cell_id'])
                    target=h['cell_id'][:].ravel()
                    order=np.argsort(np.argsort(target))
                    rows=ids_sorted[order]
                    require(np.array_equal(cells['cell_id'][rows],target),'health cell IDs')
                    for key in cells.dtype.names[4:]:
                        add(grid,key,cells[key][rows])
                field=dest/'volume'/f'field_{step:06}.vtu'
                write(grid,field)
                index(field.parent,'field',time,field)
                if len(ids) and csv.exists():
                    surface(wall,h,ids,tags,csv)
                    path=dest/'surface'/f'wall_{step:06}.vtp'
                    write(wall,path)
                    index(path.parent,'wall',time,path)
                return field

        # Only one merged intermediate snapshot is resident on disk at a time.
        ranks=list(dest.glob('rank[0-9]*/input.h5'))
        source=dest/'rank0' if ranks else dest
        with h5py.File(dest/'latest.h5') as latest:
            final=int(latest['state'][0,0])
        snapshots=source.glob('hf_snapshot_*.h5') if 'output_interval' in h else ()
        for snapshot in sorted(snapshots):
            name=snapshot.name
            csv=snapshot.with_suffix('.csv').name
            suffix=snapshot.stem.removeprefix('hf_snapshot_')
            if not suffix.isdecimal() or int(suffix)>final:
                continue
            if int(suffix)!=final:
                if ranks:
                    from hyperflow.runtime.distributed import join,join_wall
                    join(dest,len(ranks),name)
                    join_wall(dest,len(ranks),csv)
                frame(dest/name,dest/csv)
            if not cleanup:
                continue
            for folder in [dest]+[r.parent for r in ranks]:
                for filename in (name,csv):
                    (folder/filename).unlink(missing_ok=True)
        last=frame(dest/'latest.h5',dest/'wall.csv')
        report(dest,grid,last,final)
        # Legacy readers follow this pointer without duplicating the field.
        link=dest/'field.vtu'
        if link.is_symlink():
            link.unlink()
        if not link.exists():
            link.symlink_to(last.relative_to(dest))
