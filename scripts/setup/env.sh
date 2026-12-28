# Source from the repository root. Keep cluster-provided paths when set.
if [[ -f .venv/bin/activate ]]; then
  source .venv/bin/activate
fi
export PYTHONPATH="$PWD/python${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
if [[ -d runs/deps/install ]]; then
  export CMAKE_PREFIX_PATH="$PWD/runs/deps/install${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
fi
if [[ -d runs/deps/source/data ]]; then
  export MPP_DATA_DIRECTORY=${MPP_DATA_DIRECTORY:-$PWD/runs/deps/source/data}
elif [[ -d runs/mutation-data ]]; then
  export MPP_DATA_DIRECTORY=${MPP_DATA_DIRECTORY:-$PWD/runs/mutation-data}
fi
if [[ -d runs/rates ]]; then
  export GDTK_RATES=${GDTK_RATES:-$PWD/runs/rates}
fi
