#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
set -eu
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1
python3 python/hf.py solve cases/basic/two/case.yaml -o "runs/job-$SLURM_JOB_ID"
