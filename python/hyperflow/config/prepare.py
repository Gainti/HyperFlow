"""Validate a YAML case and serialize the solver input."""
import hashlib
import json
import yaml
import h5py
import numpy as np
from hyperflow.mesh.grid import convert, require


def prepare(file, dest, cmd, source=None):
    c = yaml.safe_load(file.read_text())
    c.setdefault('steps',10000)
    mandatory = {'model','geometry','mesh','scale','boundaries','steps','cfl','initial'}
    extra = {'chemistry_jacobian','residual_tolerance','output_interval','cff_polyhedra','first_order_steps','warmup_steps','right','split','flux','end_time','interval','order','scheme','cfl_ramp_steps','sgs_flux_jacobian','sgs_mode_diffusion','sgs_cold_cfl','sgs_relaxation','cfl_finish_step','cfl_finish','cfl_start','cfl_adaptive','cfl_backoff','steady_window','mu','k','wall_T','lid'}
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
    # PyYAML also parses unadorned scientific notation such as 1e-4 as text.
    tolerance = c.get('residual_tolerance',1e-4)
    require(type(tolerance) in (str,float,int),'residual_tolerance')
    tolerance = float(tolerance)
    require(0 < tolerance < 1,'residual_tolerance must be between zero and one')
    window = c.get('steady_window',200 if 'residual_tolerance' in c else 0)
    require('residual_tolerance' not in c or window!=0,'residual_tolerance requires steady checking')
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
    jac = c.get('chemistry_jacobian','finite-difference')
    require(jac in ('finite-difference','analytic') and
            (jac!='analytic' or (scheme=='lu-sgs' and c['model']=='air5-2T'
                                 and c.get('chemistry')=='park93-gdtk')),
            'analytic chemistry_jacobian requires LU-SGS and Park93 Air-5 2T')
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
        from hyperflow.physics.mixtures import params
        air=params(c)
        if 'wall_gamma' in c or 'species_diffusion' in c:
            require(air[0]==10 and air[14]==1, 'Air-11 transport required')
            require(type(c.get('species_diffusion',True)) is bool, 'species_diffusion boolean')
            require(0<=c.get('wall_gamma',0)<=1 and
                    (not c.get('wall_gamma') or ('wall' in c['boundaries'].values() and
                     c.get('species_diffusion',True))), 'wall recombination requires diffusion and wall')
    require(type(c['steps'])==int and 0<c['steps']<2**31 and 0<c['cfl']<=(10000 if scheme=='lu-sgs' else 10 if scheme=='bdf2' else 1),'steps/cfl')
    output = c.get('output_interval',0)
    require(type(output)==int and 0<=output<2**31,'output_interval')
    interval = c.get('interval',0)
    require(type(interval)==int and interval>=0 and c.get('end_time',0)>=0,'interval/time')
    require(c.get('order',1) in (1,2) and min(c.get('mu',0),c.get('k',0))>=0,'order/transport')
    if 'wall' in c['boundaries'].values():
        require(c.get('wall_T',0)>0,'wall temperature')
    mesh = file.parent/c['mesh']
    digest = hashlib.sha256(mesh.read_bytes())
    config = {k:v for k,v in c.items() if k not in ('steps','residual_tolerance','interval','output_interval','end_time')}
    # Distinguish implicit and legacy explicit inputs even when scheme is omitted.
    if scheme != 'explicit':
        config['scheme'] = scheme
    if jac=='finite-difference':
        config.pop('chemistry_jacobian',None)
    digest.update(json.dumps(config,sort_keys=True).encode())
    with h5py.File(dest/'input.h5','w') as h:
        if output:
            h['output_interval']=np.array([output],float)
        h.attrs['config']=file.read_text()
        h.attrs['scheme']=scheme
        if scheme in ('local','lu-sgs'):
            h['residual_tolerance']=np.array([tolerance])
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
            from hyperflow.mesh.cff_poly import convert_poly
            convert_poly(c,mesh,h)
        else:
            convert(c,mesh,h)
        if air is not None and air[2]==2:
            import hyperflow.physics.park as park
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
        if jac=='analytic':
            h['analytic_chemistry']=np.array([1.])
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
