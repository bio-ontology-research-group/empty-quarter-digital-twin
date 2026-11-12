#!/bin/bash
# Read-level trace-gas gene screen: the programme's stage R2 (lifeonair/code/r2_reads_array.sh, IBEX
# job 53524441, output per_sample_L100) with the manifest lookup replaced by arguments. The commands
# (seqtk sample -s 11 10 M | trimfq -L 100 | seq -A -L 75; DIAMOND 2.0.15 blastx against the
# competitive database db/loa_reads, --id 50 --evalue 1e-5 --max-target-seqs 1 --block-size 4
# --index-chunks 1, best hit per read, alignment >= 25 aa, counts at 50/60/70 % identity) are unchanged.
#   screen_reads.sh SAMPLE R1.fastq.gz OUTDIR DBDIR TMPDIR [THREADS]
set -euo pipefail
S=$1; R1=$2; OUT=$3; DB=$4; TMP=$5; T=${6:-16}
CONDA=/ibex/scratch/projects/c2014/rob/miniconda3/envs
DIAMOND=$CONDA/eggnog/bin/diamond
SEQTK=$CONDA/eco_probes/bin/seqtk
NSUB=10000000
SEED=11
mkdir -p "$OUT" "$TMP"
[ -s "$OUT/DONE" ] && { echo "$S already done"; exit 0; }
echo "[$(date -Iseconds)] $S subsample $NSUB reads (seed $SEED) from $R1"
"$SEQTK" sample -s "$SEED" "$R1" "$NSUB" | "$SEQTK" trimfq -L 100 - | "$SEQTK" seq -A -L 75 - > "$TMP/r1.fa"
NREADS=$(grep -c '^>' "$TMP/r1.fa")
echo "[$(date -Iseconds)] $S blastx ($NREADS reads)"
"$DIAMOND" blastx -q "$TMP/r1.fa" -d "$DB/loa_reads" -p "$T" --id 50 --evalue 1e-5 \
    --max-target-seqs 1 --block-size 4 --index-chunks 1 --tmpdir "$TMP" \
    --outfmt 6 qseqid sseqid pident length evalue bitscore --quiet -o "$TMP/hits.tsv"
awk -F'\t' '$4 >= 25 && !seen[$1]++ {
        c50[$2]++; if ($3 >= 60) c60[$2]++; if ($3 >= 70) c70[$2]++ }
     END { for (s in c50) printf "%s\t%d\t%d\t%d\n", s, c50[s], c60[s] + 0, c70[s] + 0 }' \
    "$TMP/hits.tsv" | sort > "$OUT/subject_counts.tsv"
printf "sample\treads_screened\tR1\tseed\ttruncate_nt\tmin_aln_aa\n%s\t%s\t%s\t%s\t100\t25\n" "$S" "$NREADS" "$R1" "$SEED" > "$OUT/meta.tsv"
# EXTENSION (not in the programme's pipeline): RuBisCO forms I-IV, same reads and thresholds, separate database
if [ -s "$DB/rubisco_refs.dmnd" ]; then
  "$DIAMOND" blastx -q "$TMP/r1.fa" -d "$DB/rubisco_refs" -p "$T" --id 50 --evalue 1e-5 \
    --max-target-seqs 1 --block-size 4 --index-chunks 1 --tmpdir "$TMP" \
    --outfmt 6 qseqid sseqid pident length evalue bitscore --quiet -o "$TMP/rbc_hits.tsv"
  awk -F'\t' '$4 >= 25 && !seen[$1]++ {
        c50[$2]++; if ($3 >= 60) c60[$2]++; if ($3 >= 70) c70[$2]++ }
     END { for (s in c50) printf "%s\t%d\t%d\t%d\n", s, c50[s], c60[s] + 0, c70[s] + 0 }' \
    "$TMP/rbc_hits.tsv" | sort > "$OUT/rubisco_counts.tsv"
fi
date -Iseconds > "$OUT/DONE"
echo "[$(date -Iseconds)] $S done: $(wc -l < "$OUT/subject_counts.tsv") subjects hit"
