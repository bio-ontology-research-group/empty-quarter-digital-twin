#!/usr/bin/env bash
# Enumerate and submit one v0.9 sweep on IBEX. Usage (login node, no compute):
#   reproducibility/v09/slurm/sweep.sh NAME N [N_NASA] [SLUGS] [TASKS_PER_ELEMENT]
# Writes ${BASE}/sweeps/NAME/{tasks.json,raw/} and submits reproducibility/v09/slurm/uq_array.sbatch.
set -euo pipefail
BASE=/ibex/scratch/projects/c2014/eq-biodt-v09
NAME=$1; N=$2; NN=${3:-$2}; SLUGS=${4:-}; K=${5:-4}
D="${BASE}/sweeps/${NAME}"; mkdir -p "$D/raw"
cd "${BASE}/${TREE:-twin}"
ARGS=(tasks --n "$N" --n-nasa "$NN" --out "$D/tasks.json")
[ -n "$SLUGS" ] && ARGS+=(--slugs "$SLUGS")
srun --account=pi-hohndor --partition=batch --time=00:20:00 --mem=4G -c 1 .venv/bin/python reproducibility/v09/uq.py "${ARGS[@]}"
NT=$(.venv/bin/python -c "import json,sys;print(len(json.load(open(sys.argv[1]))))" "$D/tasks.json")
NE=$(( (NT + K - 1) / K ))
sbatch --parsable --array=0-$((NE - 1))%1000 --export=ALL,UQ_TASKS="$D/tasks.json",UQ_RAW="$D/raw",TASKS_PER_ELEMENT="$K" \
  reproducibility/v09/slurm/uq_array.sbatch
