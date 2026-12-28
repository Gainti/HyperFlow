import re
import numpy as np
import h5py


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sections(raw):
    require(b'$MeshFormat' not in raw, 'Gmsh unsupported, export Fluent ASCII')
    require(b'\0' not in raw, 'binary unsupported, export Fluent ASCII')
    stack = [[]]
    for t in re.findall(r'"[^"]*"|[()]|[^\s()]+', raw.decode('ascii')):
        if t == '(':
            stack.append([])
        elif t == ')':
            row = stack.pop()
            stack[-1].append(row)
        else:
            stack[-1].append(t.strip('"'))
    require(len(stack) == 1, 'unbalanced mesh')
    return stack[0]


def ascii_mesh(raw):
    points, cells, faces, names = {}, {}, {}, {}
    for tag, *args in sections(raw):
        if tag in ('0','1','2','4'):
            continue
        if tag in ('39','45'):
            zone, kind, name, *_ = args[0]
            require(kind not in ('interface','periodic','periodic-shadow'), kind)
            names[int(zone)] = name
            continue
        require(tag in ('10','12','13'), 'unsupported Fluent section '+tag)
        zone, first, last, kind, *extra = [int(t,16) for t in args[0]]
        if not zone:
            continue
        ids = range(first,last+1)
        if tag == '12':
            require(kind == 1 and not cells.keys() & set(ids), 'invalid cells')
            cells.update(dict.fromkeys(ids,zone))
        elif tag == '10':
            xyz = np.array(args[1],float).reshape(len(ids),extra[0])
            require(not points.keys() & set(ids), 'duplicate nodes')
            points.update(zip(ids,xyz))
        else:
            require(kind < 1000 and kind not in (8,12,24) and not faces.keys() & set(ids),'interface or duplicate')
            data = iter(int(t,16) for t in args[1])
            for i in ids:
                n = next(data) if extra[0] in (0,5) else extra[0]
                ring = [next(data) for _ in range(n)]
                faces[i] = zone,ring,next(data),next(data)
            require(next(data,None) is None,'extra connectivity')
    return points,cells,faces,names


def convert(cfg, path, h):
    require(not path.name.endswith('.cas.h5'),'export mesh only')
    points,cells,faces,names = (hdf_mesh(path) if h5py.is_hdf5(path)
                                else ascii_mesh(path.read_bytes()))
    geom = cfg['geometry']
    axis = geom == 'axisymmetric'
    dim = 3 if geom == '3d' else 2
    require(geom in ('planar','axisymmetric','3d') and cfg['scale']>0,'geometry/units')
    p = np.array(list(points.values()),float)*cfg['scale']
    require(p.shape==(len(points),dim) and np.isfinite(p).all(),'coordinates')
    if dim==2:
        p = np.column_stack((p,np.zeros(len(p))))
    require(not axis or p[:,1].min()>=0,'negative radius')
    idx = dict(zip(points,range(len(points))))
    local = dict(zip(cells,range(len(cells))))
    loops = [[] for _ in cells]
    rows, flat, offsets, seen, used = [],[],[0],set(),set()
    codes = ['internal','farfield','outlet','slip','wall','adiabatic','axis','inlet']
    for zone,ring,a,b in faces.values():
        key = tuple(sorted(ring))
        require(key not in seen and len(set(ring))==len(ring),'duplicate face')
        seen.add(key)
        require(a!=b and a in local and (not b or b in local),'cell id')
        i,j = local[a],local[b] if b else -1
        r = [idx[k] for k in reversed(ring)]
        loops[i].append(r)
        if b:
            loops[j].append(r[::-1])
        flat.extend(r)
        offsets.append(len(flat))
        q = p[r]
        c = q.mean(0)
        if dim==2:
            require(len(r)==2,'edge')
            dx,dy,_ = q[1]-q[0]
            normal = np.array([dy,-dx,0.])
        else:
            require(len(r)>=3,'polygon')
            parts = np.cross(q-c,np.roll(q,-1,0)-c)/2
            normal = parts.sum(0)
            require((parts@normal>0).all() and np.allclose((q-c)@normal,0,atol=1e-10*np.linalg.norm(normal)**1.5),'warped or concave face')
            c = np.average((q+np.roll(q,-1,0)+c)/3,axis=0,weights=parts@normal)
        area = np.linalg.norm(normal)
        require(area>0,'zero area')
        bc = 0
        if not b:
            name = names.get(zone,str(zone))
            used.add(name)
            bc = codes.index(cfg['boundaries'][name])
            require(bc and (bc==6)==(axis and c[1]==0),'axis mapping')
        rows.append([i,j,bc,*c,*(normal/area),area*(2*np.pi*c[1] if axis else 1),zone])
    require(used==cfg['boundaries'].keys(),'boundary map')
    volumes = []
    for rings in loops:
        require(len(rings)>=dim+1,'open cell')
        if dim==2:
            nxt=dict(rings)
            require(len(nxt)==len(rings) and set(nxt)==set(nxt.values()),'edge incidence')
            first=k=rings[0][0]
            for _ in rings:
                require(k in nxt,'disconnected boundary')
                k=nxt.pop(k)
            require(k==first,'closure')
        else:
            edges=[(x,y) for r in rings for x,y in zip(r,r[1:]+r[:1])]
            require(len(set(edges))==len(edges) and set(edges)=={(y,x) for x,y in edges},'polyhedron edge incidence')
        center = p[sorted({k for r in rings for k in r})].mean(0)
        simplices = []
        for r in rings:
            q = p[r]
            if dim==2:
                simplices.append([center,*q])
            else:
                for k in range(1,len(q)-1):
                    simplices.append([center,q[0],q[k],q[k+1]])
        s = np.array(simplices)
        v = np.linalg.det((s[:,1:]-center)[:,:,:dim])/(2 if dim==2 else 6)
        require(np.all(v>0),'face orientation or nonconvex cell')
        centroid = s.mean(1)
        base = v.sum()
        if axis:
            radius = centroid[:,1].copy()
            centroid = (3*centroid+(s*s[:,:,1,None]).mean(1)/radius[:,None])/4
            v *= 2*np.pi*radius
        volumes.append([*np.average(centroid,axis=0,weights=v),v.sum(),2*np.pi*base if axis else 0])
    for key,val in dict(schema=[1],nodes=p,node_id=list(points),cell_id=list(cells),
                        face_id=list(faces),faces=rows,offset=offsets,ring=flat,cells=volumes).items():
        h[key]=val


def hdf_mesh(path):
    """Fluent CFF single mesh, contiguous topology blocks."""
    points,cells,faces,names={},{},{},{}
    with h5py.File(path) as h:
        require(list(h['meshes'])==['1'],'single mesh required')
        m=h['meshes/1']
        require(not set(m['faces']) & {'tree','periodic','interface','nonconformal'},'unsupported topology')
        for d in m['nodes/coords'].values():
            start=int(np.asarray(d.attrs['minId']).item())
            for i,x in enumerate(d[:],start):
                require(i not in points,'duplicate node')
                points[i]=x
        def zones(kind):
            t=m[kind+'/zoneTopology']
            return list(zip(*(t[k][:].ravel().astype(int) for k in ('id','minId','maxId')),strict=True))
        for z,a,b in zones('cells'):
            for i in range(a,b+1):
                require(i not in cells,'duplicate cell')
                cells[i]=z
        zone_ids=zones('faces')
        t=m['faces/zoneTopology']
        if 'name' in t:
            labels=';'.join(x.decode() for x in t['name'][:].ravel()).rstrip(';').split(';')
            for (z,_,_),name in zip(zone_ids,labels,strict=True):
                names[z]=name
        lookup={}
        for z,a,b in zone_ids:
            for k in range(a,b+1):
                require(k not in lookup,'duplicate zone')
                lookup[k]=z
        def side(key):
            result={}
            if key in m:
                for d in m[key].values():
                    first=int(np.asarray(d.attrs['minId']).item())
                    for i,v in enumerate(d[:].ravel(),first):
                        require(i not in result,'duplicate side')
                        result[i]=int(v)
            return result
        a,b=side('faces/c0'),side('faces/c1')
        for group in m['faces/nodes'].values():
            nodes=group['nodes'][:].ravel()
            start=int(np.asarray(group.attrs['minId']).item())
            pos=0
            for k,n in enumerate(group['nnodes'][:].ravel().astype(int),start):
                require(k not in faces,'duplicate face')
                faces[k]=(lookup[k],nodes[pos:pos+n].tolist(),a[k],b.get(k,0))
                pos+=n
            require(pos==len(nodes),'connectivity')
        require(faces.keys()==lookup.keys(),'incomplete topology')
    return points,cells,faces,names
