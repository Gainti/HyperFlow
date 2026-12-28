from test_flow import case,state
import subprocess
import numpy as np
import h5py
from hyperflow.config.prepare import prepare
from hyperflow.runtime.runner import binary, run
import pytest
import time
import signal


def test_mismatch(tmp_path):
    run('solve',case(tmp_path),tmp_path/'a')
    with pytest.raises(subprocess.CalledProcessError):
        run('resume',case(tmp_path,cfl=.7),tmp_path/'b',tmp_path/'a')


def test_interrupt(tmp_path):
    f=case(tmp_path,steps=1000000,interval=100)
    prepare(f,tmp_path,'solve')
    proc=subprocess.Popen([binary,'input.h5'],cwd=tmp_path)
    try:
        for _ in range(500):
            if (tmp_path/'latest.h5').exists():
                break
            time.sleep(.01)
        proc.send_signal(signal.SIGTERM)
        assert proc.wait(timeout=10)==0
        with h5py.File(tmp_path/'latest.h5') as h:
            assert 100<=h['state'][0,0]<1000000
        np.testing.assert_allclose(state(tmp_path)[:,0],1.)
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()


def test_strict(tmp_path):
    with pytest.raises(ValueError):
        run('solve',case(tmp_path,typo=1),tmp_path/'invalid')
