"""Read an active job without changing the solver's checkpoints or open logs."""
import argparse
from pathlib import Path
import shutil
import tempfile
import time

import h5py
from report import report


def snapshot(d, ranks, previous):
    paths=[d/f'rank{i}' for i in range(ranks)]
    if not all((p/'latest.h5').exists() and (p/'wall.csv').exists() for p in paths):
        return previous
    with h5py.File(paths[0]/'latest.h5') as h:
        step=int(h['state'][0,0])
    if step<=previous:
        return previous
    target=d/'snapshots'/f'results-{step}'
    if target.exists():
        return step
    with tempfile.TemporaryDirectory(dir=d) as tmp:
        tmp=Path(tmp)
        (tmp/'input.h5').hardlink_to(d/'input.h5')
        for p in paths:
            q=tmp/p.name
            q.mkdir()
            for name in ['input.h5','latest.h5']:
                (q/name).hardlink_to(p/name)
            with h5py.File(q/'latest.h5') as ck:
                if int(ck['state'][0,0])!=step:
                    return previous
            # Wall data is written just after the checkpoint rename.
            if (p/'wall.csv').stat().st_mtime_ns<(q/'latest.h5').stat().st_mtime_ns:
                return previous
            shutil.copyfile(p/'wall.csv',q/'wall.csv')
            for name in ['history.csv','monitor.csv']:
                rows=(p/name).read_bytes().splitlines(keepends=True)
                with (q/name).open('wb') as stream:
                    stream.write(rows[0])
                    stream.writelines(row for row in rows[1:] if int(row.split(b',')[0])<=step)
            if not (p/'latest.h5').samefile(q/'latest.h5'):
                return previous
        report(tmp,ranks)
        output=tmp/target.name
        for name in ['history.csv','monitor.csv','wall.csv']:
            (tmp/name).rename(output/name)
        target.parent.mkdir(exist_ok=True)
        output.rename(target)
    return step


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('--ranks',type=int,default=16)
    parser.add_argument('--watch',action='store_true')
    args=parser.parse_args()
    last=0
    while True:
        done=(args.directory/'exit.code').exists()
        try:
            last=snapshot(args.directory,args.ranks,last)
        except (OSError,ValueError,AssertionError) as exc:
            if done or not args.watch:
                raise
            print('Snapshot deferred',repr(exc),flush=True)
        if done or not args.watch:
            break
        time.sleep(30)
