#!/usr/bin/env bash
# unimatrix: K tasks per array element, P (= cpus-per-task) at a time; finished tasks are skipped (resumable).
# Export UQ_TASKS (task list), UQ_RAW (output directory), optionally TREE (default twin-wx), SWEEP_SCRIPT
# (default reproducibility/v09/weather_sweep.py; reproducibility/v09/uq.py for the Saltelli designs) and TASKS_PER_ELEMENT.
#SBATCH --job-name=eqbdt-v09-wx
#SBATCH --partition=debug
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=/home/hohndor/eq-biodt-v09/logs/wx_%A_%a.out
set -euo pipefail
cd "$HOME/eq-biodt-v09/${TREE:-twin-wx}"
K=${TASKS_PER_ELEMENT:-8}; P=${SLURM_CPUS_PER_TASK:-4}; SCRIPT=${SWEEP_SCRIPT:-reproducibility/v09/weather_sweep.py}
.venv/bin/python -c "
import json,sys,os
t=json.load(open(sys.argv[1])); raw=sys.argv[2]; i=int(sys.argv[3]); k=int(sys.argv[4])
for j in range(i*k, min(len(t), i*k+k)):
    if not os.path.exists(os.path.join(raw, t[j]['key'].replace('|','__')+'.json')): print(j)
" "$UQ_TASKS" "$UQ_RAW" "$SLURM_ARRAY_TASK_ID" "$K" | xargs -r -P "$P" -I{} .venv/bin/python "$SCRIPT" run --tasks "$UQ_TASKS" --task-index {} --out "$UQ_RAW"
