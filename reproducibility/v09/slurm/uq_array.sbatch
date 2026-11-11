#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-v09-uq
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=04:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/logs/uq_%A_%a.out
# One array element runs TASKS_PER_ELEMENT consecutive tasks of the v0.9 sweep (reproducibility/v09/uq.py).
# Submit: sbatch --array=0-$((ceil(ntasks/TASKS_PER_ELEMENT)-1))%600 --export=ALL,UQ_TASKS=...,UQ_RAW=...,TASKS_PER_ELEMENT=k
set -euo pipefail
BASE=/ibex/scratch/projects/c2014/eq-biodt-v09
export PATH="$HOME/.local/bin:$PATH"
export TMPDIR="${BASE}/tmp"
cd "${BASE}/${TREE:-twin}"
K="${TASKS_PER_ELEMENT:-1}"
N=$(.venv/bin/python -c "import json,sys;print(len(json.load(open(sys.argv[1]))))" "${UQ_TASKS}")
for ((j = 0; j < K; j++)); do
  i=$((SLURM_ARRAY_TASK_ID * K + j))
  [ "$i" -ge "$N" ] && break
  key=$(.venv/bin/python -c "import json,sys;t=json.load(open(sys.argv[1]))[int(sys.argv[2])];print(t['key'].replace('|','__'))" "${UQ_TASKS}" "$i")
  [ -s "${UQ_RAW}/${key}.json" ] && continue          # resumable
  .venv/bin/python reproducibility/v09/uq.py run --tasks "${UQ_TASKS}" --task-index "$i" --out "${UQ_RAW}"
done
