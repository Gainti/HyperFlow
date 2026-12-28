import h5py
import numpy as np
import pytest
from hyperflow.runtime.runner import run
from test_flow import case, state


def test_warped_fan_uniform_restart(tmp_path):
    mesh=tmp_path/'warp.msh.h5'
    with h5py.File(mesh,'w') as h:
        m=h.create_group('meshes/1')
        m['nodes/coords/1']=[[0,0,0],[1,0,0],[1,1,0],[0,1,0],
                             [0,0,1],[1,0,1],[1,1,1.2],[0,1,1]]
        for name,n in [('cells',1),('faces',6)]:
            for k,v in [('id',1),('minId',1),('maxId',n)]:
                m[name+'/zoneTopology/'+k]=[v]
        m['faces/zoneTopology/name']=[b'outside']
        m['faces/nodes/1/nnodes']=[4]*6
        m['faces/nodes/1/nodes']=[1,2,3,4,8,7,6,5,5,6,2,1,
                                  6,7,3,2,7,8,4,3,8,5,1,4]
        m['faces/c0/1']=[1]*6
        m['faces/c1/1']=[0]*6
        for k in ('nodes/coords','faces/nodes','faces/c0','faces/c1'):
            m[k+'/1'].attrs.update(minId=np.array([1]),maxId=np.array([8 if k=='nodes/coords' else 6]))
    opts=dict(mesh=str(mesh),geometry='3d',order=2,first_order_steps=1)
    with pytest.raises(ValueError,match='warped'):
        run('mesh',case(tmp_path,**opts),tmp_path/'strict')
    opts.update(cff_polyhedra=True)
    d=tmp_path/'one'
    run('solve',case(tmp_path,steps=1,**opts),d)
    with h5py.File(d/'input.h5') as h:
        np.testing.assert_allclose(h['cells'][0,3],1.05)
    run('resume',case(tmp_path,steps=3,**opts),tmp_path/'three',source=d)
    np.testing.assert_allclose(state(tmp_path/'three'),[[1,120,0,0,101325/.4+7200]],atol=1e-9)
