#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-sweep
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=12:00:00
# One whole node runs shard SLURM_ARRAY_TASK_ID of SHARDS of a sweep task list with a process pool
# (reproducibility/v09/run_tasks.py); finished tasks are skipped, so a resubmission resumes.
# Nothing private is written here: pass the account and log file on the command line and the paths in the environment.
#   sbatch -A <account> -o <logdir>/sweep_%A_%a.out --array=0-$((SHARDS-1)) \
#     --export=ALL,TREE=<tree>,TASKS=<tasks.json>,RAW=<raw dir>,SCRIPT=weather|saltelli,SHARDS=<n>[,WORKERS=192] \
#     reproducibility/v09/slurm/shaheen_sweep.sbatch
set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
: "${TREE:?set TREE}" "${TASKS:?set TASKS}" "${RAW:?set RAW}" "${SCRIPT:?set SCRIPT}"
SHARDS=${SHARDS:-1}; SHARD=${SLURM_ARRAY_TASK_ID:-0}; WORKERS=${WORKERS:-${SLURM_CPUS_ON_NODE:-192}}
[ "$WORKERS" -gt 192 ] && WORKERS=192            # one worker per physical core (384 hardware threads)
export TMPDIR="${TREE}/../work/eqbdt_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"; trap 'rm -rf "$TMPDIR"' EXIT
export MPLCONFIGDIR="$TMPDIR/mpl" PYTHONDONTWRITEBYTECODE=1
cd "$TREE"
echo "node $(hostname) shard $SHARD/$SHARDS workers $WORKERS start $(date -Is) commit $(git rev-parse --short HEAD 2>/dev/null || echo none)"
.venv/bin/python reproducibility/v09/run_tasks.py --script "$SCRIPT" --tasks "$TASKS" --out "$RAW" \
  --shard "$SHARD" --shards "$SHARDS" --workers "$WORKERS" --timing "${RAW%/}.timing.${SHARD}.jsonl"
echo "end $(date -Is)"
