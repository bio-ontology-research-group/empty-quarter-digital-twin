#!/bin/bash
#SBATCH --job-name=s2_agg
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --partition=batch
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2/logs/aggregate_%j.out
set -euo pipefail
ROOT=/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2
export TMPDIR=$ROOT/tmp; mkdir -p $TMPDIR
module load python/3.11.0
source $ROOT/venv/bin/activate
unset PYTHONPATH
cd $ROOT/code
python aggregate.py $ROOT/products
