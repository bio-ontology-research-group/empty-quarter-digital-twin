#!/bin/bash
# Pull GUNC columns from the proteome project's per-MAG table on IBEX (read-only; cut on the login node, no compute).
F=/ibex/scratch/projects/c2014/rob/metagenomics/rebuild_20260729/defensome_v2/current_cellularity_r232/summary/per_mag_current_cellularity.tsv
ssh ibex "cut -f1,3,4,5,10,11,39-47,49,50 $F" > "$1"   # $1 = output (all 12,434 bins; filter to reps in 05_assemble_table.py)
