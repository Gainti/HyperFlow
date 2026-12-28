"""Contiguous 3D Fluent CFF blocks. Integrate warped faces with a shared fan."""
import h5py
import numpy as np
from hyperflow.mesh.grid import require


def blocks(group):
    return sorted(group.values(), key=lambda d: int(d.attrs['minId'].item()))


def span(d, start, count):
    require(d.attrs['minId'].item() == start+1 and
            d.attrs['maxId'].item() == start+count, 'noncontiguous CFF block')


def check_edges(ring,off,a,b,n,npnt):
    # Pack (cell, low node, high node, direction) without hash collisions.
    # Every undirected edge must have one occurrence in each direction.
    require(2*n*npnt**2 <= 2**63, 'CFF edge index range')
    nxt=np.roll(ring,-1)
    nxt[off[1:]-1]=ring[off[:-1]]
    require((ring!=nxt).all(),'collapsed edge')
    edge=np.minimum(ring,nxt)*npnt+np.maximum(ring,nxt)
    orient=ring<nxt
    owner=np.repeat(a,np.diff(off))
    other=np.repeat(b,np.diff(off))
    mask=other>=0
    keys=np.concatenate([2*(owner*npnt**2+edge)+orient,
                         2*(other[mask]*npnt**2+edge[mask])+(~orient[mask])])
    keys.sort()
    require(len(keys)%2==0 and (keys[::2]%2==0).all() and
            (keys[1::2]==keys[::2]+1).all() and (keys[2::2]>keys[1:-1:2]).all(),
            'nonmanifold or open cell edges')


def convert_poly(cfg, path, h):
    require(cfg['geometry']=='3d' and cfg['scale']>0 and cfg['cff_polyhedra'] is True,
            'cff_polyhedra requires 3d')
    with h5py.File(path) as src:
        require(list(src['meshes'])==['1'], 'single mesh required')
        m=src['meshes/1']
        require(not set(m['faces']) & {'tree','periodic','interface','nonconformal'},'unsupported topology')
        nodes=[]
        for d in blocks(m['nodes/coords']):
            span(d,sum(map(len,nodes)),len(d))
            nodes.append(d[:])
        p=np.concatenate(nodes).astype(float)*cfg['scale']
        require(p.shape[1]==3 and np.isfinite(p).all(),'coordinates')
        cells=m['cells/zoneTopology']
        require(list(cells['minId'][:])==[1],'single fluid zone required')
        n=int(cells['maxId'][0])
        t=m['faces/zoneTopology']
        names=t['name'][0].decode().rstrip(';').split(';')
        nf=int(t['maxId'][:].max())
        f=np.zeros((nf,11))
        counts=np.zeros(nf,int)
        rings=[]
        start=0
        for d in blocks(m['faces/nodes']):
            sizes=d['nnodes'][:].astype(int)
            span(d,start,len(sizes))
            counts[start:start+len(sizes)]=sizes
            ring=d['nodes'][:].astype(int)-1
            require(sizes.sum()==len(ring),'ring length')
            rings.append(ring)
            start+=len(sizes)
        ring=np.concatenate(rings)
        require(start==nf and counts.min()>=3 and ring.min()>=0 and ring.max()<len(p),'ring')
        off=np.r_[0,counts.cumsum()]
        for col in (0,1):
            start=0
            for d in blocks(m['faces/c'+str(col)]):
                span(d,start,len(d))
                f[start:start+len(d),col]=d[:].astype(int)-1
                start+=len(d)
            require(start==nf,'missing cell links')
        a,b=f[:,:2].astype(int).T
        require(a.min()>=0 and b.min()>=-1 and max(a.max(),b.max())<n and (a!=b).all(),'cell links')
        used=set()
        codes=['internal','farfield','outlet','slip','wall','adiabatic']
        start=0
        for name,z,lo,hi in zip(names,t['id'][:],t['minId'][:],t['maxId'][:],strict=True):
            require(int(lo)==start+1,'zone ordering')
            s=slice(start,int(hi))
            f[s,10]=z
            if b[start]<0:
                used.add(name)
                f[s,2]=codes.index(cfg['boundaries'][name])
            start=int(hi)
        require(used==cfg['boundaries'].keys() and np.array_equal(b<0,f[:,2]>0),'boundary map')

    check_edges(ring,off,a,b,n,len(p))
    # A single vector area per face gives exactly opposite owner/neighbour fluxes.
    # Integrate volumes separately using the same fan on both sides.
    def fans():
        for i in range(0,nf,40000):
            s=slice(i,min(i+40000,nf))
            r=slice(off[i],off[s.stop])
            idx=off[s]-off[i]
            ids=np.repeat(np.arange(len(idx)),counts[s])
            q=p[ring[r]]
            c=np.add.reduceat(q,idx)/counts[s,None]
            nxt=np.roll(q,-1,axis=0)
            nxt[idx+counts[s]-1]=q[idx]
            # Fluent rings point into c0.
            area=np.cross(nxt-c[ids],q-c[ids])*.5
            yield s,idx,ids,c,area,(q+nxt+c[ids])/3

    for s,idx,ids,c,area,x in fans():
        normal=np.add.reduceat(area,idx)
        length=np.linalg.norm(normal,axis=1)
        require(length.min()>0,'zero area')
        unit=normal/length[:,None]
        w=(area*unit[ids]).sum(1)
        # Signed projected moments include concave corners without double counting.
        if w.min()<=0:
            print('concave fan triangles',sum(w<=0),'min area ratio',min(w/length[ids]))
        f[s,3:6]=np.add.reduceat(x*w[:,None],idx)/length[:,None]
        f[s,6:9]=unit
        f[s,9]=length

    def accumulate(i,j,values):
        mask=j>=0
        return np.bincount(i,values,minlength=n)-np.bincount(j[mask],values[mask],minlength=n)

    inside=b>=0
    def total(v):
        return np.bincount(a,v,minlength=n)+np.bincount(b[inside],v[inside],minlength=n)
    ref=np.column_stack([total(x)/total(np.ones(nf)) for x in f[:,3:6].T])
    closure=np.column_stack([accumulate(a,b,x*f[:,9]) for x in f[:,6:9].T])
    err=np.linalg.norm(closure,axis=1)/total(f[:,9])
    print('max relative closure',err.max(),flush=True)
    require(err.max()<1e-10,f'open cell {err.argmax()+1}')
    volumes=np.zeros((n,5))
    for s,idx,ids,c,area,x in fans():
        for sign,links in ((1,a[s]),(-1,b[s])):
            mask=links[ids]>=0
            k=links[ids][mask]
            delta=x[mask]-ref[k]
            vol=sign*(area[mask]*delta).sum(1)/3
            np.add.at(volumes[:,3],k,vol)
            np.add.at(volumes[:,:3],k,vol[:,None]*delta*.75)
    v=volumes[:,3]
    require(v.min()>0,f'nonpositive volume {v.argmin()+1}')
    volumes[:,:3]=ref+volumes[:,:3]/v[:,None]
    for sign,k in ((1,a),(-1,b)):
        dist=sign*((f[:,3:6]-volumes[k,:3])*f[:,6:9]).sum(1)
        dist[k<0]=np.inf
        require(dist.min()>0,f'bad centroid distance face {dist.argmin()+1}')
        if sign==1 and (f[:,2]==4).any():
            print('wall normal centroid distance m',np.percentile(dist[f[:,2]==4],[0,50,100]))
    print('volume range',v.min(),v.max(),'total',v.sum(),flush=True)
    # Store outward rings for the existing VTK exporter.
    rev=np.repeat(off[:-1]+off[1:]-1,counts)-np.arange(len(ring))
    for key,val in dict(schema=[1],nodes=p,node_id=np.arange(1,len(p)+1),
                        cell_id=np.arange(1,n+1),face_id=np.arange(1,nf+1),
                        faces=f,offset=off,ring=ring[rev],cells=volumes).items():
        h[key]=val
