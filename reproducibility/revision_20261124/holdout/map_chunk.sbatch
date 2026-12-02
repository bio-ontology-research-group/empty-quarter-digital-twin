#!/bin/bash
#SBATCH --partition=workq
#SBATCH --job-name=r5t-map
#SBATCH --nodes=1
#SBATCH --time=10:00:00
# Usage: sbatch -A <account> -o <logdir>/map_%x_%A_%a.log --array=0-27 --export=ALL,WORK=<work dir>,MAPPING_BIN=<dir with coverm and
#        minimap2>,READS=<dir of the <sample>_R{1,2}.fastq.gz files> map_chunk.sbatch K   (K = 3, 4 or 5; 20 samples per task)
# Maps the first 10 million read pairs of each library to catalogue C$K (minimap2 -x sr via CoverM 0.6.1,
# reads counted at >= 95% identity), no minimum covered fraction; writes one small table per library.
set -euo pipefail
: "${WORK:?set WORK}" "${MAPPING_BIN:?set MAPPING_BIN}" "${READS:?set READS}"
K=$1; W=$WORK; B=$MAPPING_BIN
export PATH=$B:$PATH; F=$READS; O=$W/map/C$K; mkdir -p $O
T=/dev/shm/r5t_$SLURM_JOB_ID; mkdir -p $T; trap 'rm -rf $T' EXIT
cp $W/ref/C$K.mmi $T/ref.mmi
sed -n "$((SLURM_ARRAY_TASK_ID*20+1)),$((SLURM_ARRAY_TASK_ID*20+20))p" $W/code/samples.txt | while read S; do
  [ -s $O/$S.tsv ] && continue
  [ -s $F/${S}_R1.fastq.gz ] || { echo "no reads $S"; continue; }
  (zcat $F/${S}_R1.fastq.gz || true) | head -n 40000000 > $T/r1.fq & (zcat $F/${S}_R2.fastq.gz || true) | head -n 40000000 > $T/r2.fq & wait
  n=$(( $(wc -l < $T/r1.fq) / 4 ))
  coverm genome --reference $T/ref.mmi --minimap2-reference-is-index --mapper minimap2-sr -1 $T/r1.fq -2 $T/r2.fq \
    --genome-definition $W/ref/C$K.genomes.tsv --min-read-percent-identity 95 --min-covered-fraction 0 \
    -m relative_abundance count covered_fraction -t 200 -o $T/out.tsv 2> $T/coverm.err || { echo "FAILED $S"; tail -5 $T/coverm.err; continue; }
  awk -v n=$n 'NR==1{print "#read_pairs\t" n} {print}' $T/out.tsv > $O/$S.tsv.tmp && mv $O/$S.tsv.tmp $O/$S.tsv
  echo "done $S pairs $n $(date +%T)"
done
