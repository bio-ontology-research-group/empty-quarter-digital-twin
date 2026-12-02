#!/bin/bash
# The shared partition allows small CPU limit per job (8 CPUs; four worker processes on 8 CPUs; jobs with as many workers as CPUs were killed here). Submit from the root of the repository copy: sbatch reproducibility/v10/boundary/slurm/envelope.sbatch
#SBATCH --account=k10018
#SBATCH --partition=shared
#SBATCH --job-name=bd-envelope
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
.venv/bin/python reproducibility/v10/boundary/envelope.py --jobs 4 --skip-done
