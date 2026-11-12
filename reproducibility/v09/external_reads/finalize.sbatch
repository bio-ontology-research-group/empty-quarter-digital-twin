#!/bin/bash
#SBATCH --job-name=ext_fin
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads/logs/fin_%j.out
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --partition=debug
set -euo pipefail
W=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads
python3 $W/code/finalize.py $W $W/derived
