#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-sign
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=03:00:00
# Sign-stability replicates: gather the primary weather design from RAW_WEATHER (into WORK, not into the tree), select the
# levels whose majority-sign share lies in [0.90, 0.99), and run REPS (default 5) independent replicates of each.
#   sbatch -A <account> -o <logdir>/sign_%j.out --export=ALL,TREE=<tree>,RAW_WEATHER=<raw>,WORK=<dir>[,REPS=5] shaheen_sign.sbatch
set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
: "${TREE:?set TREE}" "${RAW_WEATHER:?set RAW_WEATHER}" "${WORK:?set WORK}"
export TMPDIR="${TREE}/../work/eqbdt_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"; trap 'rm -rf "$TMPDIR"' EXIT
export MPLCONFIGDIR="$TMPDIR/mpl" PYTHONDONTWRITEBYTECODE=1
cd "$TREE"; PY=.venv/bin/python; mkdir -p "$WORK"
$PY reproducibility/v09/weather_sweep.py gather --raw "$RAW_WEATHER" --out "$WORK/uq" -j 64
$PY reproducibility/v09/sign_stability.py select --primary "$WORK/uq/weather" --out "$WORK/sign_levels.json"
$PY reproducibility/v09/sign_stability.py tasks --levels "$WORK/sign_levels.json" --reps "${REPS:-5}" --out "$WORK/sign_tasks.json"
$PY reproducibility/v09/run_tasks.py --script weather --tasks "$WORK/sign_tasks.json" --out "$WORK/sign_raw" --workers 192 \
  --timing "$WORK/sign.timing.jsonl"
