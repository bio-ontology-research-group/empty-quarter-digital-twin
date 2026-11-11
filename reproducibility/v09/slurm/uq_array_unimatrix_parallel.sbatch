#!/usr/bin/env bash
# unimatrix: K tasks per element run P (= cpus-per-task) at a time; skips finished tasks.
#SBATCH --job-name=eqbdt-v09-uq
#SBATCH --partition=debug
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=/home/hohndor/eq-biodt-v09/logs/uqp_%A_%a.out
# Element i runs tasks i*K .. i*K+K-1 of the task list, P at a time; finished tasks are skipped (resumable).
set -euo pipefail
cd $HOME/eq-biodt-v09/twin
K=${TASKS_PER_ELEMENT:-8}; P=${SLURM_CPUS_PER_TASK:-4}
.venv/bin/python -c "
import json,sys,os
t=json.load(open(sys.argv[1])); raw=sys.argv[2]; i=int(sys.argv[3]); k=int(sys.argv[4])
for j in range(i*k, min(len(t), i*k+k)):
    if not os.path.exists(os.path.join(raw, t[j]['key'].replace('|','__')+'.json')): print(j)
" "$UQ_TASKS" "$UQ_RAW" "$SLURM_ARRAY_TASK_ID" "$K" | xargs -r -P "$P" -I{} .venv/bin/python reproducibility/v09/uq.py run --tasks "$UQ_TASKS" --task-index {} --out "$UQ_RAW"
