# Source from the repository root in the current development environment.
export PYTHONPATH="/tmp/hfpy/usr/lib/python3/dist-packages:$PWD/python:${PYTHONPATH:-}"
export LD_LIBRARY_PATH="/tmp/hfpy/usr/lib/x86_64-linux-gnu:${LD_LIBRARY_PATH:-}"
export GDTK_RATES=/tmp/hf-audit
export MPP_DATA_DIRECTORY=/tmp/hf-mutation/data
export OMP_NUM_THREADS=1
export CMAKE_PREFIX_PATH="/tmp/hf-lib:/tmp/hfsun/usr:$HOME/software/lib/petsc:${CMAKE_PREFIX_PATH:-}"
