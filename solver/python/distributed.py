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
        for rank in range(p):
            d=dest/f'rank{rank}'
            d.mkdir()
            own=np.where(labels==rank)[0]
            a,b=f[:,:2].astype(int).T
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
                for key in ['cells','cell_id','initial']:
                    part[key]=h[key][:][cells]
                part['faces']=faces
                part['face_id']=h['face_id'][:][face_ids]
                part['peers']=peers
                part['owned']=[len(own)]
            if (dest/'start.h5').exists():
                with h5py.File(dest/'start.h5') as src,h5py.File(d/'start.h5','w') as ck:
                    for key in ['digest','state']:
                        ck[key]=src[key][:]
                    for key in ['U','cell_id']:
                        ck[key]=src[key][:][cells]


def join(dest,p,name='latest.h5'):
    with h5py.File(dest/'input.h5') as h:
        ids=h['cell_id'][:]
        lookup=dict(zip(ids,range(len(ids))))
        values=np.full((len(ids),5),np.nan)
        state=None
        for rank in range(p):
            d=dest/f'rank{rank}'
            with h5py.File(d/'input.h5') as part,h5py.File(d/name) as ck:
                n=int(part['owned'][0])
                require(np.array_equal(ck['digest'][:].ravel(),h['digest'][:]),'model mismatch')
                if state is None:
                    state=ck['state'][:]
                require(np.array_equal(ck['state'][:],state),'checkpoint steps differ')
                values[[lookup[k] for k in ck['cell_id'][:n,0]]]=ck['U'][:n]
        require(np.isfinite(values).all(),'missing field')
        with h5py.File(dest/'merge.h5','w') as out:
            out['cell_id']=ids[:,None]
            out['state']=state
            out['digest']=h['digest'][:][:,None]
            out['U']=values
        (dest/'merge.h5').replace(dest/name)


def distributed(dest,binary,p):
    split(dest,binary,p)
    subprocess.run(['mpirun','-np',str(p),binary.parent/'flow_mpi','input.h5'],cwd=dest,check=True)
    join(dest,p)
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
    (dest/'field.pvtu').write_text(xml+''.join(files)+'</PUnstructuredGrid></VTKFile>')
