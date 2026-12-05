#!/bin/bash
# Submit dependencies without holding the caller open.
set -euo pipefail
mkdir -p logs
previous=""
for stage in sweeps envelope; do
  args=()
  [ -z "$previous" ] || args+=("--dependency=afterok:$previous")
  previous=$(sbatch --parsable "${args[@]}" reproducibility/v10/boundary/slurm/$stage.sbatch)
  echo "$stage submitted as $previous"
done
echo "After completion: make boundary"
