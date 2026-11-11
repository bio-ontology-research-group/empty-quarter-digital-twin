#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-v09-regen
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/logs/regen_%j.out
# Full v0.9 regeneration: v0.6 chain (runs v0.5 and v0.3: evidence, reasoner with justification cache, analyses,
# figures, tables), v0.7, v0.9 (gather RAW, questions, macros, tables, figures), web bundle, manuscript verifier,
# number-change report and results memo. Export RAW=<sweep raw dir>.
set -euo pipefail
BASE=/ibex/scratch/projects/c2014/eq-biodt-v09
export PATH="$HOME/.local/bin:$PATH"
export TMPDIR="${SLURM_TMPDIR:-/dev/shm}/eqbdt_regen_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"   # node-local (km temp files)
export EQ_BIODT_REASONER_WORKDIR="$TMPDIR" EQ_BIODT_KM_CACHE="${BASE}/km-cache" EQ_BIODT_KM_WORKERS="${SLURM_CPUS_PER_TASK}"
export UV_CACHE_DIR="${BASE}/uv-cache"
cd "${BASE}/${TREE:-twin}"
mkdir "${BASE}/locks/reason_${TREE:-twin}" 2>/dev/null || { echo "a reasoner run holds the lock"; exit 1; }
trap 'rmdir "${BASE}/locks/reason_${TREE:-twin}"; rm -rf "$TMPDIR"' EXIT
uv sync --locked
PY=.venv/bin/python
t() { local s=$(date +%s); echo "[$(date -Is)] start $*"; /usr/bin/time -f "%e s wall, %M kB max RSS" "$@"; echo "[$(date -Is)] done $1 $2 ($(( $(date +%s) - s )) s)"; }
echo "node $(hostname) cpus ${SLURM_CPUS_PER_TASK} start $(date -Is)"
if [ -z "${SKIP_CHAIN:-}" ]; then
  t $PY reproducibility/v06/reproduce.py
  t $PY reproducibility/v07/reproduce.py
fi
[ -n "${ONLY_CHAIN:-}" ] && { echo "chain only: end $(date -Is)"; exit 0; }
t $PY reproducibility/v09/reproduce.py ${RAW:+--raw "$RAW"}
t $PY scripts/web/export_web_bundle.py --out "${BASE}/web_bundle"
set +e
$PY reproducibility/v06/verify_manuscript.py > "${BASE}/logs/verify_${SLURM_JOB_ID}.txt" 2>&1
echo "verifier exit $?"
set -e
t $PY reproducibility/v09/number_changes.py --verifier-log "${BASE}/logs/verify_${SLURM_JOB_ID}.txt"
t $PY reproducibility/v09/results_memo.py
echo "end $(date -Is)"
