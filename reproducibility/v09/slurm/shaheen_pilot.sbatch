#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-pilot
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=01:00:00
# Pilot on one node: every level of the real-weather designs at N_WX draws (annual N_ANNUAL) and of the Saltelli designs
# at N_SALTELLI, run with the node pool; prints seconds per evaluation per design (from the timing files).
#   sbatch -A <account> -o <logdir>/pilot_%j.out --export=ALL,TREE=<tree>,WORK=<dir>[,N_WX=256,N_SALTELLI=16,N_ANNUAL=32] shaheen_pilot.sbatch
set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
: "${TREE:?set TREE}" "${WORK:?set WORK}"
N_WX=${N_WX:-256}; N_SALTELLI=${N_SALTELLI:-16}; N_ANNUAL=${N_ANNUAL:-32}
export TMPDIR="${TREE}/../work/eqbdt_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"; trap 'rm -rf "$TMPDIR"' EXIT
export MPLCONFIGDIR="$TMPDIR/mpl" PYTHONDONTWRITEBYTECODE=1
cd "$TREE"; PY=.venv/bin/python; mkdir -p "$WORK"
$PY reproducibility/v09/weather_sweep.py tasks --n "$N_WX" --chunk "$N_WX" --n-annual "$N_ANNUAL" --chunk-annual 16 --out "$WORK/wx_tasks.json"
$PY reproducibility/v09/uq.py tasks --n "$N_SALTELLI" --out "$WORK/sa_tasks.json"
$PY reproducibility/v09/run_tasks.py --script weather --tasks "$WORK/wx_tasks.json" --out "$WORK/wx_raw" --workers 192 --timing "$WORK/wx.timing.jsonl" || true
$PY reproducibility/v09/run_tasks.py --script saltelli --tasks "$WORK/sa_tasks.json" --out "$WORK/sa_raw" --workers 192 --timing "$WORK/sa.timing.jsonl" || true
$PY - "$WORK" <<'PYEOF'
import json, sys, collections
w = sys.argv[1]
for f in ("wx", "sa"):
    agg = collections.defaultdict(lambda: [0.0, 0, 0])
    for line in open(f"{w}/{f}.timing.jsonl"):
        r = json.loads(line); d = r["key"].split("|")[0]
        agg[d][0] += r["s"]; agg[d][1] += r["rows"]; agg[d][2] += bool(r["error"])
    for d, (s, n, e) in sorted(agg.items()):
        print(f"{f} {d}: {n} evaluations, {s:.0f} core-s, {s / max(n, 1) * 1000:.1f} ms per evaluation, {e} failed tasks")
PYEOF
