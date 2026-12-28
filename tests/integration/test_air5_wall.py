"""A uniform gas sees the same wall-normal temperature jump on sheared cells."""
import numpy as np
import pytest
from hyperflow.mesh.channel import channel
from hyperflow.runtime.runner import binary, run
from test_flow import case


@pytest.mark.skipif(not (binary.parent/'air_probe').exists(),reason='requires Mutation++')
@pytest.mark.parametrize('model',['air5-1T','air5-2T'])
def test_wall_normal_heat(tmp_path,model):
    values = []
    for i,shear in enumerate((0.,.8,-.8)):
        mesh = tmp_path/f'grid{i}.msh'
        channel(mesh,3,2)
        lines = mesh.read_text().splitlines()
        for j in range(2,14):
            x,y = map(float,lines[j].split())
            lines[j] = f'{x+shear*y} {y}'
        mesh.write_text('\n'.join(lines)+'\n')
        path = case(tmp_path,mesh=str(mesh),geometry='planar',model=model,
                    boundaries=dict(bottom='wall',top='slip',left='slip',right='slip'),
                    initial=[.1,0,0,0,50000],heavy_mass_fractions={'N2':.767,'O2':.233},
                    transport='mutation',chemistry='frozen',wall_T=300,
                    steps=1,scheme='explicit',cfl=1e-8)
        dest = tmp_path/f'out{i}'
        run('solve',path,dest)
        w = np.genfromtxt(dest/'wall.csv',names=True,delimiter=',')
        assert np.all(w['q_total_W_m2']>0)
        values.append(np.stack([w['q_tr'],w['q_v']]))
    for v in values[1:]:
        np.testing.assert_allclose(v,values[0],rtol=1e-8,atol=1e-10)
