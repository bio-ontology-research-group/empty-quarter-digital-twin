#!/usr/bin/env bash
# unimatrix variant of uq_array.sbatch (MaxArraySize 1001): element i runs tasks UQ_OFFSET + i*K ... + K-1, resumable.
#SBATCH --job-name=eqbdt-v09-uq
#SBATCH --partition=debug
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=/home/hohndor/eq-biodt-v09/logs/uq_%A_%a.out
set -euo pipefail
cd $HOME/eq-biodt-v09/twin
K=${TASKS_PER_ELEMENT:-1}
N=$(.venv/bin/python -c "import json,sys;print(len(json.load(open(sys.argv[1]))))" "$UQ_TASKS")
for ((j=0;j<K;j++)); do i=$((${UQ_OFFSET:-0}+SLURM_ARRAY_TASK_ID*K+j)); [ $i -ge $N ] && break
  key=$(.venv/bin/python -c "import json,sys;print(json.load(open(sys.argv[1]))[int(sys.argv[2])][\"key\"].replace(\"|\",\"__\"))" "$UQ_TASKS" $i); [ -s "$UQ_RAW/$key.json" ] && continue; .venv/bin/python reproducibility/v09/uq.py run --tasks "$UQ_TASKS" --task-index $i --out "$UQ_RAW" >/dev/null; done
