#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-regen
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=08:00:00
# Regeneration from the raw sweep files: v0.6 and v0.7 chains (reasoner; skipped with SKIP_CHAIN=1), v0.9 package outputs
# (gather RAW and RAW_WEATHER, per-run tables RUNS, questions, macros, tables, figures), checks, refusal and sign-stability
# summaries, web bundle, manuscript verifier and number-change report.
#   sbatch -A <account> -o <logdir>/regen_%j.out --export=ALL,TREE=<tree>,RAW=<raw>,RAW_WEATHER=<raw>,LOGDIR=<dir>[,RUNS=<dir>]
#     [,SIGN_RAW=<raw dir of the sign-stability replicates>][,SKIP_CHAIN=1] shaheen_regen.sbatch
set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
: "${TREE:?set TREE}" "${LOGDIR:?set LOGDIR}"
export SLURM_CPUS_PER_TASK=${JOBS:-64}             # worker count read by reproduce.py
export TMPDIR="${TREE}/../work/eqbdt_regen_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"; trap 'rm -rf "$TMPDIR"' EXIT
export MPLCONFIGDIR="$TMPDIR/mpl" PYTHONDONTWRITEBYTECODE=1
# km writes many temporary files: keep them on node-local memory
export EQ_BIODT_REASONER_WORKDIR="$TMPDIR" EQ_BIODT_KM_CACHE="${KM_CACHE:-$TREE/../km-cache}" EQ_BIODT_KM_WORKERS=32
cd "$TREE"
PY=.venv/bin/python
t() { local s=$(date +%s); echo "[$(date -Is)] start $*"; /usr/bin/time -f "%e s wall, %M kB max RSS" "$@"; echo "[$(date -Is)] done $1 $2 ($(( $(date +%s) - s )) s)"; }
echo "node $(hostname) start $(date -Is) commit $(git rev-parse --short HEAD 2>/dev/null || echo none)"
if [ -z "${SKIP_CHAIN:-}" ]; then
  t $PY reproducibility/v06/reproduce.py
  t $PY reproducibility/v07/reproduce.py
fi
t $PY reproducibility/v09/reproduce.py ${RAW:+--raw "$RAW"} ${RAW_WEATHER:+--raw-weather "$RAW_WEATHER"} ${RUNS:+--runs "$RUNS"} --skip-analyses
t $PY reproducibility/v09/run_checks.py
[ -n "${RAW:-}" ] && t $PY reproducibility/v09/energy_halfn.py --raw "$RAW"
[ -n "${RUNS:-}" ] && t $PY reproducibility/v09/conditions.py --runs "$RUNS"
[ -n "${SIGN_RAW:-}" ] && t $PY reproducibility/v09/sign_stability.py gather --raw "$SIGN_RAW"
t $PY reproducibility/v09/paper_numbers.py
t $PY reproducibility/v09/weather_exhibits.py
$PY -c "import sys; sys.path[:0]=['src','.']; from reproducibility.v09 import weather_exhibits as w; w.write_memo()"
t $PY scripts/web/export_web_bundle.py --out "$TMPDIR/web_bundle" || echo "web bundle export failed"
set +e
$PY reproducibility/v06/verify_manuscript.py > "${LOGDIR}/verify_${SLURM_JOB_ID}.txt" 2>&1
echo "verifier exit $?"
set -e
t $PY reproducibility/v09/number_changes.py --verifier-log "${LOGDIR}/verify_${SLURM_JOB_ID}.txt"
t $PY reproducibility/v09/number_changes_v010.py
set +e
$PY reproducibility/v06/verify_manuscript.py --check-files paper/tables/v09_inputs_numbers.tex \
  paper/tables/v09_refusal_conditional_numbers.tex paper/tables/v09_sign_stability_numbers.tex \
  > "${LOGDIR}/verify_v010_macros_${SLURM_JOB_ID}.txt" 2>&1
echo "v0.10 macro check exit $?"
set -e
echo "end $(date -Is)"
