#!/bin/bash
# Rebuild the boundary analysis. Run from the repository root on a cluster with Slurm; jobs one after another
# (jobs run together were killed on the cluster used). Then copy reviews/v10/boundary/ back and run the last two lines.
set -euo pipefail
for j in verify sweeps envelope; do
  id=$(sbatch --parsable --wait reproducibility/v10/boundary/slurm/$j.sbatch)
done
# envelope.sbatch skips contrasts already stored; resubmit it if a job was cancelled before the four contrasts were done
.venv/bin/python reproducibility/v10/boundary/numbers.py
.venv/bin/python reproducibility/v10/boundary/figure.py
