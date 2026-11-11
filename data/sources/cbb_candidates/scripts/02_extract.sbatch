#!/bin/bash
#SBATCH --job-name=eq_cbb_extract
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=01:30:00
#SBATCH --output=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111/logs/extract_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111/logs/extract_%j.err
set -euo pipefail
W=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111
source /ibex/scratch/projects/c2014/rob/miniconda3/bin/activate bakta
python3 $W/02_extract_candidate_genes.py $W/set_232.txt $W/extract
