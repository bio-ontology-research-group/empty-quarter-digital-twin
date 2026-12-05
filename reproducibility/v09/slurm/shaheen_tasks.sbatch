#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-tasks
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=00:20:00
# Task lists of the full v0.10 sweep at the sample sizes of the v0.9 run record: weather 16384 draws (salty-water levels
# 32768), weather_daily 16384, weather_dry 16384, annual 2048; Saltelli process 512, joint12 512, joint 1024, joint_nasa 256.
#   sbatch -A <account> -o <logdir>/tasks_%j.out --export=ALL,TREE=<tree>,WORK=<dir> shaheen_tasks.sbatch
set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
: "${TREE:?set TREE}" "${WORK:?set WORK}"
cd "$TREE"; PY=.venv/bin/python; mkdir -p "$WORK"
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="${TREE}/../work/mpl_${SLURM_JOB_ID}"
$PY reproducibility/v09/weather_sweep.py tasks --n 16384 --n-annual 2048 --out "$WORK/wx_main.json"
$PY reproducibility/v09/weather_sweep.py tasks --designs weather --slugs salty-water --start 16384 --n 32768 --out "$WORK/wx_salty.json"
$PY reproducibility/v09/uq.py tasks --n 1024 --n-process 512 --n-joint12 512 --n-nasa 256 --out "$WORK/sa_tasks.json"
$PY -c "import json,sys; a=json.load(open(sys.argv[1])); b=json.load(open(sys.argv[2])); json.dump(a+b, open(sys.argv[3],'w'), indent=1); print(len(a+b), 'weather tasks')" "$WORK/wx_main.json" "$WORK/wx_salty.json" "$WORK/wx_tasks.json"
