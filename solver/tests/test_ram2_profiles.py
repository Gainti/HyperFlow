import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
pytest.importorskip('scipy')
pytest.importorskip('matplotlib')
from ram2_report import critical, cutoff, station
from ramc import grid


def test_cutoff():
    assert critical(1000)==pytest.approx(1.24044e16,rel=1e-4)
    assert critical(2000)==pytest.approx(4*critical(1000))
    result=cutoff(np.arange(6.),np.array([2,0,2,0,2]),1)
    assert result['segments']==[[0,1],[2,3],[4,5]]
    assert result['thickness']==3
    assert result['left_open'] and result['right_open']


def test_ram_station():
    X,Y=grid(16,8,rake=True)
    ne=np.arange(512).reshape(32,16)
    edges,v,j=station(X,Y,ne,1.234)
    assert np.allclose(edges[:4],[0,.014,.023,.0314])
    assert j==30 and v[0]==495
