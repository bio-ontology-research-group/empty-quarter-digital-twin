#!/bin/bash
# One array task per primary shotgun run in runs.tsv: ENA R1 download + md5 check, fastp QC, screen_reads.sh.
# Deviation: R2 is not downloaded (method uses R1 only).
#   sbatch --array=1-42%14 external_array.sbatch
#SBATCH --job-name=ext_reads
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads/logs/ext_%A_%a.out
#SBATCH --error=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads/logs/ext_%A_%a.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --partition=batch
set -euo pipefail
W=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads
FASTP=/ibex/scratch/projects/c2014/rob/miniconda3/envs/metabolism-env/bin/fastp
T=${SLURM_CPUS_PER_TASK:-16}
LINE=$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR == i + 1' "$W/code/runs.tsv")
[ -n "$LINE" ] || { echo "no row"; exit 0; }
IFS=$'\t' read -r STUDY SAMPLE RUN NREAD U1 M1 B1 U2 M2 B2 <<< "$LINE"
RD=$W/runs/$RUN; FQ=$W/fastq/$RUN; mkdir -p "$RD" "$FQ"
[ -s "$RD/DONE_RUN" ] && { echo "$RUN done"; exit 0; }
TMP=$W/tmp/${SLURM_JOB_ID:-0}_$RUN; mkdir -p "$TMP"; trap 'rm -rf "$TMP"' EXIT
echo "[$(date -Iseconds)] $RUN $STUDY $SAMPLE"
# R1 only (the method screens R1 only); aria2c -x8 from ENA over https (benchmark: ~20x faster than curl)
ARIA=/ibex/scratch/projects/c2014/rob/miniconda3/envs/eggnog/bin/aria2c
F=$FQ/${RUN}_1.fastq.gz
for try in 1 2 3 4 5; do
  [ -s "$F" ] && [ ! -e "$F.aria2" ] && [ "$(md5sum "$F" | cut -d' ' -f1)" = "$M1" ] && break
  echo "download $U1 try $try"
  rm -f "$F" "$F.aria2"
  $ARIA -x8 -s8 -k1M --max-tries=5 --retry-wait=10 --file-allocation=none -q -d "$FQ" -o "${RUN}_1.fastq.gz" "https://$U1" || sleep 20
done
[ "$(md5sum "$F" | cut -d' ' -f1)" = "$M1" ] || { echo "MD5 FAIL $F" >&2; exit 2; }
echo "$M1  ${RUN}_1.fastq.gz  ena_md5_verified" > "$RD/md5_verified.txt"
rm -f "$FQ/${RUN}_2.fastq.gz"*
# QC: fastp options of EmptyQuarter_Data/soil/wgs_assemblies/fastp.sh applied to R1 alone (single-end mode;
# --correction is paired-end only and is therefore dropped; no pair-survival filtering)
$FASTP --thread "$T" -i "$F" -o "$TMP/qc_R1.fastq.gz" -j "$RD/fastp.json" -h "$TMP/fastp.html" \
  --qualified_quality_phred 20 --unqualified_percent_limit 40 --length_required 50 --complexity_threshold 20
bash "$W/code/screen_reads.sh" "$RUN" "$TMP/qc_R1.fastq.gz" "$RD/screen" "$W/db" "$TMP" "$T"
date -Iseconds > "$RD/DONE_RUN"
