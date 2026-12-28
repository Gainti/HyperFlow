from pathlib import Path
import sys
import h5py
import numpy as np
import distributed
import hf

run = Path(sys.argv[1])
run.mkdir(parents=True)
hf.prepare(Path(__file__).with_name('case.yaml'), run, 'solve', None)
with h5py.File(run/'input.h5') as h:
    c, f = h['cells'][:], h['faces'][:]
    print('cells, xyz spans, volume ratio', len(c), np.ptp(c[:,:3], axis=0),
          c[:,3].sum() / (4*np.pi/3*(.021**3-.007**3)))
    print('face codes', np.unique(f[:,2], return_counts=True), 'far', h['far'][:])
    assert len(c) == 24576 and np.all(c[:,3]>0) and np.all(c[:,4]==0)
    assert np.all(np.ptp(c[:,:3], axis=0)>.039)
    assert set(f[:,2]) == {0,1,2,4} and sum(f[:,2]==4)==768
distributed.split(run, hf.binary, 8)
