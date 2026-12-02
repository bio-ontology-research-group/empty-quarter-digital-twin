#!/bin/bash
#SBATCH --partition=workq
#SBATCH --job-name=r5t-index
#SBATCH --nodes=1
#SBATCH --time=03:00:00
#SBATCH --array=3-5
# One minimap2 index per catalogue: C3 (species with a bin from campaigns 1-3), C4 (1-4), C5 (all 5,438).
# Usage: sbatch -A <account> -o <logdir>/index_%a_%j.log --export=ALL,WORK=<work dir>,MAPPING_BIN=<dir with minimap2>,MAGS=<dir of the
#        dereplicated genome FASTA files> build_index.sbatch   (WORK/code/catalogue_C{3,4,5}.txt: the lists in this folder)
set -euo pipefail
: "${WORK:?set WORK}" "${MAPPING_BIN:?set MAPPING_BIN}" "${MAGS:?set MAGS}"
W=$WORK; K=$SLURM_ARRAY_TASK_ID
B=$MAPPING_BIN; M=$MAGS
mkdir -p $W/ref; cd $W/ref
: > C$K.fa; : > C$K.genomes.tsv
while read g; do
  if [ -e $M/$g.fa.gz ]; then zcat $M/$g.fa.gz; else cat $M/$g.fa; fi | awk -v g="$g" '/^>/{sub(/^>/,""); split($0,a," "); print ">" g "~" a[1]; next} {print}' >> C$K.fa
done < $W/code/catalogue_C$K.txt
grep '^>' C$K.fa | sed 's/^>//' | awk -F'~' '{print $1 "\t" $0}' > C$K.genomes.tsv
echo "genomes $(cut -f1 C$K.genomes.tsv | sort -u | wc -l) contigs $(wc -l < C$K.genomes.tsv) bases $(grep -v '^>' C$K.fa | tr -d '\n' | wc -c)"
$B/minimap2 -x sr -I 200G -t 64 -d C$K.mmi C$K.fa
ls -la C$K.mmi; rm C$K.fa; touch C$K.DONE
