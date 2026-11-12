#!/bin/bash
# Validation: rerun the screen on 3 Rub' al-Khali samples (processed reads, as in the programme's manifest)
# and compare with the programme's per_sample_L100 counts.   sbatch --array=1-3 validate_rak.sbatch
#SBATCH --job-name=ext_val
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads/logs/val_%A_%a.out
#SBATCH --error=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads/logs/val_%A_%a.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --partition=batch
set -euo pipefail
W=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads
S=$(echo 10Dr2 12Dr1 11PRr3 | cut -d' ' -f$SLURM_ARRAY_TASK_ID)
R1=/ibex/scratch/projects/c2014/EmptyQuarter_Data/soil/wgs_assemblies/processed_reads/${S}_R1.fastq.gz
TMP=$W/tmp/val_${SLURM_JOB_ID}_$S; mkdir -p "$TMP"; trap 'rm -rf "$TMP"' EXIT
bash $W/code/screen_reads.sh $S $R1 $W/validation/per_sample/$S $W/db $TMP 16
ORIG=/ibex/scratch/projects/c2014/rob/metagenomics/06_atmospheric/lifeonair_reads/per_sample_L100/$S
cmp $ORIG/subject_counts.tsv $W/validation/per_sample/$S/subject_counts.tsv && echo "IDENTICAL subject_counts $S"
