#!/bin/bash
#SBATCH --partition=workq
#SBATCH --job-name=eq-state
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --nodes=1
#SBATCH --time=02:00:00
#SBATCH --output=logs/state_%j.log
# The analyses of the biological-state module, in order, from a checkout of the repository on the cluster.
# Usage (from the repository root, after `uv sync --locked`): sbatch -A <account> reproducibility/v10/state/run.sbatch [analyses|all]
# (or set SBATCH_ACCOUNT; the log goes to logs/ under the submit directory).
# All resampling uses the fixed seeds in reproducibility/v10/state/common.py (SEEDS).
set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
export TMPDIR="$PWD/../work/${SLURM_JOB_ID}"
mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MPLBACKEND=Agg MPLCONFIGDIR=$PWD/.mpl-cache
PY=$PWD/.venv/bin/python
cd reproducibility/v10/state
for s in holdout reads gates composition contrast variance ablation_quality; do
  echo "== $s $(date +%T)"; $PY $s.py
done
[ "${1:-all}" = analyses ] && exit 0      # first stage only: the analyses
echo "== state_numbers $(date +%T)"; $PY state_numbers.py
echo "== figure $(date +%T)"; $PY figure.py
echo "== legacy macros of the replay $(date +%T)"
cd ../../..; $PY reproducibility/revision_20261124/make_numbers.py reviews/revision-20261124/holdout_remap
echo "== done $(date +%T)"
