import subprocess
import h5py
import numpy as np
from grid import require


def split(dest,binary,p):
    with h5py.File(dest/'input.h5') as h:
        f=h['faces'][:]
        n=len(h['cells'])
        adj=[[] for _ in range(n)]
        for i,j in f[:,:2].astype(int):
            if j>=0:
                adj[i].append(j)
                adj[j].append(i)
        offsets=np.cumsum([0]+list(map(len,adj)))
        graph=' '.join(map(str,[n,p,offsets[-1],*offsets,*[i for a in adj for i in a]]))
        labels=np.fromstring(subprocess.check_output([binary.parent/'partition'],input=graph,text=True),int,sep=' ')
        require(set(labels)==set(range(p)),'empty METIS partition')
        a,b=f[:,:2].astype(int).T
        cell_data={key:h[key][:] for key in ('cells','cell_id','initial')}
        face_id=h['face_id'][:]
        for rank in range(p):
            d=dest/f'rank{rank}'
            d.mkdir()
            own=np.where(labels==rank)[0]
            face_ids=np.where((labels[a]==rank)|((b>=0)&(labels[b]==rank)))[0]
            faces=f[face_ids]
            links=faces[:,:2].astype(int)
            ghost=np.setdiff1d(links[links>=0],own)
            cells=np.r_[own,ghost]
            local=np.full(n+1,-1)
            local[cells]=np.arange(len(cells))
            peers=np.full(len(faces),-1)
            for k,(i,j) in enumerate(links):
                if j>=0 and labels[i]!=labels[j]:
                    peers[k]=labels[j] if labels[i]==rank else labels[i]
            faces[:,:2]=local[links]
            with h5py.File(d/'input.h5','w') as part:
                for key in ['schema','params','digest','far']:
                    part[key]=h[key][:]
                for key in ('air5_inversion_max_K','first_order_steps','air','park93','sgs_flux_jacobian','sgs_relaxation','sgs_mode_diffusion','sgs_cold_cfl','cfl_finish'):
                    if key in h:
                        part[key]=h[key][:]
                for key,data in cell_data.items():
                    part[key]=data[cells]
                part['faces']=faces
                part['face_id']=face_id[face_ids]
                part['global_face']=face_ids
                part['peers']=peers
                part['owned']=[len(own)]
            if (dest/'start.h5').exists():
                with h5py.File(dest/'start.h5') as src,h5py.File(d/'start.h5','w') as ck:
                    for key in ['digest','state']+(['cfl_cap'] if len(h['params'])>=15 and h['params'][14] else []):
                        ck[key]=src[key][:]
                    for key in ['U','cell_id']+(['partial'] if 'air' in h else []):
                        ck[key]=src[key][:][cells]


def join(dest,p,name='latest.h5'):
    with h5py.File(dest/'input.h5') as h:
        ids=h['cell_id'][:]
        lookup=dict(zip(ids,range(len(ids))))
        fields={'U':5}
        if 'air' in h:
            fields.update(partial=11,properties=5,frozen_sound=1)
        values={k:np.full((len(ids),m),np.nan) for k,m in fields.items()}
        state=None
        for rank in range(p):
            d=dest/f'rank{rank}'
            with h5py.File(d/'input.h5') as part,h5py.File(d/name) as ck:
                n=int(part['owned'][0])
                require(np.array_equal(ck['digest'][:].ravel(),h['digest'][:]),'model mismatch')
                if state is None:
                    state=ck['state'][:]
                    cap=ck['cfl_cap'][:] if len(h['params'])>=15 and h['params'][14] else None
                if cap is not None:
                    require(np.array_equal(cap,ck['cfl_cap'][:]),'CFL limits differ')
                require(np.array_equal(ck['state'][:],state),'checkpoint steps differ')
                rows=[lookup[k] for k in ck['cell_id'][:n,0]]
                for key,data in values.items():
                    data[rows]=ck[key][:n]
        require(all(np.isfinite(x).all() for x in values.values()),'missing field')
        with h5py.File(dest/'merge.h5','w') as out:
            out['cell_id']=ids[:,None]
            out['state']=state
            if cap is not None:
                out['cfl_cap']=cap
            out['digest']=h['digest'][:][:,None]
            for key,data in values.items():
                out[key]=data
        (dest/'merge.h5').replace(dest/name)


def diagnostics(dest,p):
    """Reduce rank-local logs after the solve to avoid per-step MPI reductions."""
    with h5py.File(dest/'input.h5') as h:
        local=h['params'][7]==2
    def read(d,name):
        with (d/name).open() as stream:
            keys=stream.readline().strip().split(',')
            if stream.tell()==(d/name).stat().st_size:
                return {key:np.empty(0) for key in keys}
            rows=np.loadtxt(stream,delimiter=',',ndmin=2)
            require(rows.shape[1]==len(keys),'incomplete rank log')
        return dict(zip(keys,rows.T))
    def write(name,data):
        np.savetxt(dest/name,np.column_stack(list(data.values())),delimiter=',',
                   header=','.join(data),comments='',fmt='%.17g')
    hist,monitor={},{}
    wall=[]
    for rank in range(p):
        d=dest/f'rank{rank}'
        for name,result in [('history.csv',hist),('monitor.csv',monitor)]:
            for key,x in read(d,name).items():
                if key not in result:
                    result[key]=x
                elif key in ('step','time','dt','cfl') or (key=='retries' and not local):
                    require(np.array_equal(result[key],x),'inconsistent MPI '+key)
                elif key.startswith('peak_'):
                    result[key]=np.maximum(result[key],x)
                elif key.startswith('min_'):
                    result[key]=np.minimum(result[key],x)
                else:
                    result[key]+=x
        with h5py.File(d/'input.h5') as part,(d/'wall.csv').open() as stream:
            indices=part['global_face'][:]
            header=stream.readline()
            for row in stream:
                i,tail=row.split(',',1)
                wall.append((indices[int(i)],tail))
    for key in ('mass','energy'):
        throughput=monitor.pop(key+'_throughput')
        monitor[key+'_relative']=np.divide(2*abs(hist[key+'_out']),throughput,
                                           out=np.zeros_like(throughput),where=throughput>0)
    write('history.csv',hist)
    write('monitor.csv',monitor)
    with (dest/'wall.csv').open('w') as stream:
        stream.write(header)
        for face,tail in sorted(wall):
            stream.write(f'{face},{tail}')


def distributed(dest,binary,p):
    split(dest,binary,p)
    subprocess.run(['mpirun','-np',str(p),binary.parent/'flow_mpi','input.h5'],cwd=dest,check=True)
    join(dest,p)
    diagnostics(dest,p)
    if all((dest/f'rank{k}/previous.h5').exists() for k in range(p)):
        join(dest,p,'previous.h5')


def parallel_vtk(dest,p):
    """Split the final visualization by global IDs after the MPI solve."""
    import vtk
    reader=vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(dest/'field.vtu'))
    reader.Update()
    mesh=reader.GetOutput()
    ids=mesh.GetCellData().GetArray('cell_id')
    index={int(ids.GetValue(i)):i for i in range(mesh.GetNumberOfCells())}
    files=[]
    for rank in range(p):
        with h5py.File(dest/f'rank{rank}/input.h5') as h:
            own=h['cell_id'][:int(h['owned'][0])]
        chosen=vtk.vtkIdList()
        for key in own:
            chosen.InsertNextId(index[key])
        select=vtk.vtkExtractCells()
        select.SetInputData(mesh)
        select.SetCellList(chosen)
        select.Update()
        out=vtk.vtkXMLUnstructuredGridWriter()
        out.SetFileName(str(dest/f'rank{rank}.vtu'))
        out.SetInputData(select.GetOutput())
        require(out.Write()==1,'piece')
        files.append(f'<Piece Source="rank{rank}.vtu"/>')
    xml="""<VTKFile type="PUnstructuredGrid" version="0.1" byte_order="LittleEndian">
<PUnstructuredGrid GhostLevel="0"><PCellData>
<PDataArray type="Int64" Name="cell_id"/>
<PDataArray type="Float64" Name="volume"/>
<PDataArray type="Float64" Name="pressure"/>
<PDataArray type="Float64" Name="U" NumberOfComponents="5"/>
</PCellData><PPoints><PDataArray type="Float64" NumberOfComponents="3"/></PPoints>"""
    extra=''.join(f'<PDataArray type="Float64" Name="{mesh.GetCellData().GetArrayName(i)}"/>'
                  for i in range(mesh.GetCellData().GetNumberOfArrays())
                  if mesh.GetCellData().GetArrayName(i) not in ('cell_id','volume','pressure','U'))
    xml=xml.replace('</PCellData>',extra+'</PCellData>')
    (dest/'field.pvtu').write_text(xml+''.join(files)+'</PUnstructuredGrid></VTKFile>')
