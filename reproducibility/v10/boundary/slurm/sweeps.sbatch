#!/bin/bash
#SBATCH --partition=workq
#SBATCH --job-name=bd-sweeps
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --nodes=1
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
export TMPDIR="$PWD/../work/${SLURM_JOB_ID}"
mkdir -p "$TMPDIR"
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
.venv/bin/python reproducibility/v10/boundary/sweeps.py --jobs 192
