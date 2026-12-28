import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import yaml
import h5py
import numpy as np
from grid import convert, require

root = Path(__file__).resolve().parents[1]
binary = Path(os.getenv('FLOW',root/'build-release/flow')).resolve()


def prepare(file, dest, cmd, source=None):
    c = yaml.safe_load(file.read_text())
    mandatory = {'model','geometry','mesh','scale','boundaries','steps','cfl','initial'}
    extra = {'cff_polyhedra','first_order_steps','warmup_steps','right','split','flux','end_time','interval','order','scheme','cfl_ramp_steps','sgs_flux_jacobian','sgs_mode_diffusion','sgs_cold_cfl','sgs_relaxation','cfl_finish_step','cfl_finish','cfl_start','cfl_adaptive','cfl_backoff','steady_window','mu','k','wall_T','lid'}
    if c.get('model')!='perfect':
        extra.update(['air5_inversion_max_K','wall_gamma','species_diffusion','chemistry','heavy_mass_fractions','Tv_T','ne_threshold','transport'])
    require(mandatory<=c.keys()<=mandatory|extra,'unknown or missing option')
    require(('right' in c)==('split' in c),'right and split must be paired')
    # A positive end_time requests physical time. Keep legacy Air-11 explicit.
    default = 'explicit' if c.get('end_time') or c['model'] in ('air11-1T','air11-2T') else 'lu-sgs'
    if cmd=='resume' and source and (source/'input.h5').exists() and 'scheme' not in c:
        with h5py.File(source/'input.h5') as old:
            default = ['explicit','lu-sgs','local','bdf2'][int(old['params'][7])]
    scheme = c.get('scheme',default)
    require(scheme in ('explicit','lu-sgs','local','bdf2'), 'scheme')
    first_order = c.get('first_order_steps',0)
    require(type(first_order)==int and 0<=first_order<2**31 and
            (not first_order or (scheme=='lu-sgs' and c.get('order')==2)),
            'first_order_steps requires second-order LU-SGS')
    warmup = c.get('warmup_steps',0)
    require(type(warmup)==int and 0<=warmup<2**31 and (not warmup or scheme=='bdf2'),
            'warmup_steps requires bdf2')
    if scheme=='bdf2':
        require(c.get('end_time',0)>0 and cmd!='resume', 'BDF2 needs end_time and a fresh start')
        require(c['model'] in ('perfect','air5-2T'), 'BDF2 supports perfect and air5-2T')
    require(scheme in ('explicit','bdf2') or not c.get('end_time'),'pseudo-time cannot set end_time')
    backoff = c.get('cfl_backoff',False)
    require(type(backoff)==bool and (not backoff or scheme=='lu-sgs'),'cfl_backoff requires lu-sgs')
    window = c.get('steady_window',0)
    require(type(window)==int and (window==0 or (2<=window<=2**31-1 and scheme in ('local','lu-sgs'))),
            'steady_window requires pseudo-time and at least two samples')
    ramp = c.get('cfl_ramp_steps',0)
    require(type(ramp)==int and 0<=ramp<=2**31-1 and (not ramp or scheme=='lu-sgs'),'cfl_ramp_steps')
    start = c.get('cfl_start',c['cfl']*.1)
    finish_step = c.get('cfl_finish_step')
    finish = c.get('cfl_finish')
    if 'cfl_finish' in c or 'cfl_finish_step' in c:
        require(scheme=='lu-sgs' and type(finish_step)==int and ramp<finish_step<=2**31-1
                and type(finish) in (float,int) and 0<finish<c['cfl'],
                'provide a smaller cfl_finish and cfl_finish_step after the ramp')
    adaptive = c.get('cfl_adaptive',False)
    require(type(adaptive)==bool and (not adaptive or backoff),'adaptive CFL requires backoff')
    require('cfl_start' not in c or (ramp and type(start) in (float,int) and 0<start<=c['cfl']),
            'cfl_start requires a ramp and must not exceed cfl')
    require(isinstance(c['boundaries'],dict) and len(c['initial'])==5,'boundaries or initial')
    if c['model']!='perfect':
        require(not any(c.get(k) for k in ['lid','mu','k'])
                and c.get('flux','hlle')=='hlle','air requires HLLE and model transport')
    flux_jac = c.get('sgs_flux_jacobian',False)
    require(type(flux_jac)==bool and (not flux_jac or
            (scheme=='lu-sgs' and c['model']=='air5-2T' and c['chemistry']=='park93-gdtk')),
            'flux Jacobian requires LU-SGS and Park93 Air-5 2T')
    mode_diff = c.get('sgs_mode_diffusion',False)
    require(type(mode_diff)==bool and (not mode_diff or
            (flux_jac and c.get('transport')=='mutation')),
            'mode diffusion preconditioner requires flux Jacobian and Mutation++ transport')
    cold = c.get('sgs_cold_cfl')
    require('sgs_cold_cfl' not in c or (mode_diff and type(cold) in (int,float) and
            0<cold<=c['cfl']), 'sgs_cold_cfl requires mode diffusion and 0 < value <= cfl')
    relax = c.get('sgs_relaxation',1.)
    require('sgs_relaxation' not in c or
            (scheme=='lu-sgs' and type(relax) in (int,float) and 0<relax<=1),
            'sgs_relaxation requires LU-SGS and a factor in (0,1]')
    air=None
    if c['model']!='perfect':
        from mixtures import params
        air=params(c)
        if 'wall_gamma' in c or 'species_diffusion' in c:
            require(air[0]==10 and air[14]==1, 'Air-11 transport required')
            require(type(c.get('species_diffusion',True)) is bool, 'species_diffusion boolean')
            require(0<=c.get('wall_gamma',0)<=1 and
                    (not c.get('wall_gamma') or ('wall' in c['boundaries'].values() and
                     c.get('species_diffusion',True))), 'wall recombination requires diffusion and wall')
    require(type(c['steps'])==int and c['steps']>0 and 0<c['cfl']<=(10000 if scheme=='lu-sgs' else 10 if scheme=='bdf2' else 1),'steps/cfl')
    interval = c.get('interval',0)
    require(type(interval)==int and interval>=0 and c.get('end_time',0)>=0,'interval/time')
    require(c.get('order',1) in (1,2) and min(c.get('mu',0),c.get('k',0))>=0,'order/transport')
    if 'wall' in c['boundaries'].values():
        require(c.get('wall_T',0)>0,'wall temperature')
    mesh = file.parent/c['mesh']
    digest = hashlib.sha256(mesh.read_bytes())
    config = {k:v for k,v in c.items() if k not in ('steps','interval','end_time')}
    # Distinguish implicit and legacy explicit inputs even when scheme is omitted.
    if scheme != 'explicit':
        config['scheme'] = scheme
    digest.update(json.dumps(config,sort_keys=True).encode())
    with h5py.File(dest/'input.h5','w') as h:
        h.attrs['config']=file.read_text()
        h.attrs['scheme']=scheme
        if 'air5_inversion_max_K' in c:
            limit=c['air5_inversion_max_K']
            require(c['model']=='air5-2T' and 20000<=limit<=50000,'Air-5 inversion range')
            h['air5_inversion_max_K']=np.array([limit],float)
        if first_order:
            h['first_order_steps']=np.array([first_order],float)
        if warmup:
            h['warmup_steps']=np.array([warmup],float)
        h.attrs['source_sha256']=hashlib.sha256(mesh.read_bytes()).hexdigest()
        if c.get('cff_polyhedra'):
            from cff_poly import convert_poly
            convert_poly(c,mesh,h)
        else:
            convert(c,mesh,h)
        if air is not None and air[2]==2:
            import park
            table,sha=park.load(5 if air[0]==5 else 11)
            h['park93']=table
            h.attrs['park_hash']=sha
            digest.update(sha.encode())
        h['digest']=np.frombuffer(digest.digest(),np.uint8)
        w = np.tile(np.asarray(c['initial'],float),(len(h['cells']),1))
        if 'right' in c:
            w[h['cells'][:,0]>=c['split']]=c['right']
        require(w.shape[1]==5 and (c['geometry']=='3d' or not w[:,3].any()),'state')
        if air is not None:
            h['air']=air
            if 'wall_gamma' in c or 'species_diffusion' in c:
                h['air_options']=np.array([c.get('wall_gamma',0),c.get('species_diffusion',True)],float)
        if finish is not None:
            h['cfl_finish']=np.array([finish_step,finish],float)
        if relax!=1:
            h['sgs_relaxation']=np.array([relax])
        if cold is not None:
            h['sgs_cold_cfl']=np.array([cold])
        if mode_diff:
            h['sgs_mode_diffusion']=np.array([1.])
        if flux_jac:
            h['sgs_flux_jacobian']=np.array([1.])
        h['initial']=w
        h['far']=np.array([c['initial']],float)
        h['params']=np.array([-1 if cmd=='check' else c['steps'],c['cfl'],
                              ['hlle','hllc'].index(c.get('flux','hlle')),cmd=='resume',
                              c.get('end_time',0),interval,c.get('order',1)-1,
                              ['explicit','lu-sgs','local','bdf2'].index(scheme),
                              c.get('mu',0),c.get('k',0),c.get('wall_T',0),c.get('lid',0)] + ([ramp,window,int(backoff),start,int(adaptive)]
                              if adaptive or 'cfl_start' in c else [ramp,window,1] if backoff else [ramp,window] if window else [ramp] if ramp else []),float)


def post(dest):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    with h5py.File(dest/'input.h5') as h, h5py.File(dest/'latest.h5') as ck:
        require(np.array_equal(h['digest'][:],ck['digest'][:].ravel()),'wrong checkpoint')
        u=ck['U'][:]
        loops=[[] for _ in u]
        grid=vtk.vtkUnstructuredGrid()
        wall=vtk.vtkPolyData()
        pts=vtk.vtkPoints()
        pts.SetData(numpy_to_vtk(h['nodes'][:],deep=True))
        grid.SetPoints(pts)
        wall.SetPoints(pts)
        rings,off=h['ring'][:],h['offset'][:]
        polys=vtk.vtkCellArray()
        tags=[]
        for k,row in enumerate(h['faces'][:]):
            i,j=map(int,row[:2])
            r=rings[off[k]:off[k+1]].tolist()
            loops[i].append(r)
            if j>=0:
                loops[j].append(r[::-1])
            else:
                polys.InsertNextCell(len(r),r)
                tags.append(row[-1])
        if len(loops[0][0])==2:
            wall.SetLines(polys)
        else:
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
        def add(obj,key,a):
            arr=numpy_to_vtk(np.ascontiguousarray(a),deep=True)
            arr.SetName(key)
            obj.GetCellData().AddArray(arr)
        add(wall,'zone',tags)
        add(grid,'cell_id',h['cell_id'][:])
        add(grid,'volume',h['cells'][:,3])
        add(grid,'U',u)
        if 'air' in h:
            from mixtures import ions,neutral
            a=ck['properties'][:]
            for i,key in enumerate(['T','Tv','pressure','ne','ion_fraction']):
                if i<3 or h['air'][0]==10:
                    add(grid,key,a[:,i])
            for i,key in enumerate((ions if h['air'][0]==10 else [])+neutral):
                add(grid,'rho_'+key,ck['partial'][:,i])
        else:
            add(grid,'pressure',.4*(u[:,4]-.5*(u[:,1:4]**2).sum(1)/u[:,0]))
        for obj,name,writer in [(grid,'field.vtu',vtk.vtkXMLUnstructuredGridWriter()),
                                (wall,'boundary.vtp',vtk.vtkXMLPolyDataWriter())]:
            writer.SetInputData(obj)
            writer.SetFileName(str(dest/name))
            writer.SetDataModeToBinary()
            require(writer.Write()==1,'VTK write')
        (dest/'field.pvd').write_text(f'<VTKFile type="Collection"><Collection><DataSet timestep="{ck["state"][0,0]}" file="field.vtu"/></Collection></VTKFile>')


def run(cmd,file,dest,source=None,ranks=1):
    require(ranks>=1,'rank count')
    if cmd=='post':
        return post(dest)
    dest.mkdir(parents=True,exist_ok=False)
    prepare(file,dest,cmd,source)
    if ranks>1:
        with h5py.File(dest/'input.h5') as h:
            require(h['params'][7]!=3, 'BDF2 is serial only')
            require('air' not in h or h['air'][0] == 5,'MPI supports perfect gas and Air-5')
    if cmd=='mesh':
        return
    if cmd=='resume':
        for name in ['latest.h5','previous.h5']:
            try:
                with h5py.File(source/name) as ck:
                    require(np.isfinite(ck['U'][:]).all(),'bad restart')
                    ck['state'][:],ck['cell_id'][:],ck['digest'][:]
                    with h5py.File(dest/'input.h5') as inp:
                        if len(inp['params'])>=15 and inp['params'][14]:
                            cap = ck['cfl_cap'][:]
                            size = 2 if len(inp['params'])==17 and inp['params'][16] else 1
                            require(cap.shape==(size,1) and np.isfinite(cap).all() and 0<cap[0,0]<=inp['params'][1],'bad CFL checkpoint')
                        if 'air' in inp:
                            require(np.isfinite(ck['partial'][:]).all(),'bad partial')
                    require(ck['state'].shape==(2,1) and ck['U'].shape==(len(ck['cell_id']),5),'bad shape')
                shutil.copyfile(source/name,dest/'start.h5')
                (dest/'restart.txt').write_text(str(source/name))
                break
            except (OSError,KeyError,ValueError):
                continue
        else:
            raise ValueError('no readable checkpoint')
    if ranks>1 and cmd!='check':
        from distributed import distributed
        distributed(dest,binary,ranks)
    else:
        subprocess.run([binary,'input.h5'],cwd=dest,check=True)
    if cmd!='check':
        post(dest)
        if ranks>1:
            from distributed import parallel_vtk
            parallel_vtk(dest,ranks)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('cmd',choices='mesh check solve resume post verify bench'.split())
    parser.add_argument('case',type=Path,nargs='?',default=root/'cases/basic/two/case.yaml')
    parser.add_argument('-o',type=Path,default=Path('runs/example'))
    parser.add_argument('--source',type=Path)
    parser.add_argument('--ranks',type=int,default=1)
    a=parser.parse_args()
    if a.cmd=='verify':
        sys.exit(subprocess.call([sys.executable,'-m','pytest','-q','tests'],cwd=root))
    if a.cmd=='bench':
        prepare_dir=a.o
        prepare_dir.mkdir(parents=True)
        prepare(a.case,prepare_dir,'solve')
        for _ in range(3):
            subprocess.run([binary,'input.h5'],cwd=a.o,check=True)
    else:
        run(a.cmd,a.case,a.o,a.source,a.ranks)
