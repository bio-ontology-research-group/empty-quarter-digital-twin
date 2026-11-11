#!/bin/bash
#SBATCH --job-name=eq_cbb_calls
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111/logs/calls_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111/logs/calls_%j.err
# Re-run of the python step only (first run failed: python3 on PATH had no Biopython). Same script, explicit interpreter.
W=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111
/ibex/scratch/projects/c2014/rob/miniconda3/envs/bakta/bin/python $W/04_rubisco_calls.py $W/rubisco
