#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-v09-regen
#SBATCH --partition=debug
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=/home/hohndor/eq-biodt-v09/logs/regen_%j.out
# v0.9 regeneration on unimatrix from the raw sweep files: gather the Saltelli designs (RAW) and the real-weather designs
# (RAW_WEATHER), per-run tables (RUNS), questions, macros, tables, figures, checks (convergence, cross-machine with
# OTHER / OTHER_WEATHER recomputed on a second machine), manuscript verifier, number-change report and memos.
# The v0.6 and v0.7 chains (reasoner) are not rerun here (reproducibility/v09/slurm/regen.sbatch runs them on IBEX).
set -euo pipefail
BASE=$HOME/eq-biodt-v09
export PATH="$HOME/.local/bin:$PATH"
export TMPDIR="${SLURM_TMPDIR:-/dev/shm}/eqbdt_regen_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"
export UV_CACHE_DIR="${BASE}/uv-cache"
trap 'rm -rf "$TMPDIR"' EXIT
cd "${BASE}/${TREE:-twin-wx}"
uv sync --locked
PY=.venv/bin/python
t() { local s=$(date +%s); echo "[$(date -Is)] start $*"; /usr/bin/time -f "%e s wall, %M kB max RSS" "$@"; echo "[$(date -Is)] done $1 $2 ($(( $(date +%s) - s )) s)"; }
echo "node $(hostname) cpus ${SLURM_CPUS_PER_TASK} start $(date -Is)"
t $PY reproducibility/v09/reproduce.py ${RAW:+--raw "$RAW"} ${RAW_WEATHER:+--raw-weather "$RAW_WEATHER"} ${RUNS:+--runs "$RUNS"} ${SKIP_ANALYSES:+--skip-analyses}
t $PY reproducibility/v09/run_checks.py ${OTHER:+--raw "$RAW" --other "$OTHER"} ${OTHER_WEATHER:+--raw-weather "$RAW_WEATHER" --other-weather "$OTHER_WEATHER"} ${OTHER_MACHINE:+--other-machine "$OTHER_MACHINE"}
[ -n "${RAW:-}" ] && t $PY reproducibility/v09/energy_halfn.py --raw "$RAW"
t $PY reproducibility/v09/paper_numbers.py
t $PY reproducibility/v09/weather_exhibits.py
$PY -c "import sys; sys.path[:0]=['src','.']; from reproducibility.v09 import weather_exhibits as w; w.write_memo()"
set +e
$PY reproducibility/v06/verify_manuscript.py > "${BASE}/logs/verify_${SLURM_JOB_ID}.txt" 2>&1
echo "verifier exit $?"
set -e
t $PY reproducibility/v09/number_changes.py --verifier-log "${BASE}/logs/verify_${SLURM_JOB_ID}.txt"
t $PY reproducibility/v09/results_memo.py
echo "end $(date -Is)"
