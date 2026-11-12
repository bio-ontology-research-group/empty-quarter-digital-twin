#!/bin/bash
# Aggregate to genome equivalents with the programme's r3_aggregate.py (unchanged): labels v2, MAG exclusion
# union of review round 3 (this combination reproduces eq_wgs_validation_panel exactly).
#   sbatch aggregate.sbatch ROOT   (ROOT/per_sample/<sample>/{subject_counts.tsv,meta.tsv}; ROOT/db links made here)
#SBATCH --job-name=ext_agg
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads/logs/agg_%j.out
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --partition=debug
set -euo pipefail
W=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads
ROOT=$1
mkdir -p $ROOT/db
ln -sf $W/db/subject_lengths.tsv $W/db/marker_labels_v2.tsv $ROOT/db/
python3 $W/code/r3_aggregate_verbatim.py $ROOT $W/db/mag_exclusion_union.txt guild_genome_equivalents_v2_r3noflagged.tsv db/marker_labels_v2.tsv
