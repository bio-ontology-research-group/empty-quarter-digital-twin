#!/bin/bash
#SBATCH --job-name=s2_fetch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --partition=batch
#SBATCH --array=1-81%10
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2/logs/fetch_%A_%a.out
# One task per site; restartable (fetch_site.py skips sites with a .done marker).
set -euo pipefail
ROOT=/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2
export TMPDIR=$ROOT/tmp; mkdir -p $TMPDIR
module load python/3.11.0
source $ROOT/venv/bin/activate
unset PYTHONPATH
cd $ROOT/code
python fetch_site.py ${SLURM_ARRAY_TASK_ID}
