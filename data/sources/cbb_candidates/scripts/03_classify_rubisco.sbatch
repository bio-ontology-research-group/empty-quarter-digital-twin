#!/bin/bash
#SBATCH --job-name=eq_cbb_rubisco
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111/logs/rubisco_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111/logs/rubisco_%j.err
# Classify the K01601 proteins of the 232 candidates by form. Needs extract/rbcL.faa from 02_extract.sbatch.
set -euo pipefail
W=/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111
P=$W/rubisco; mkdir -p $P; cd $P
E=/ibex/scratch/projects/c2014/rob/miniconda3/envs
DIAMOND=$E/eggnog/bin/diamond; MAFFT=$E/busco/bin/mafft; FASTTREE=$E/busco/bin/FastTree
T=$SLURM_CPUS_PER_TASK
LEG=/ibex/scratch/projects/c2014/rob/metagenomics/06_atmospheric/refs/rubisco/rubisco_refs.faa   # legacy 45-seq panel (script 82k)
dl () { # $1 query  $2 form tag  $3 outfile
  curl -fsSL -G "https://rest.uniprot.org/uniprotkb/stream" --data-urlencode "query=$1" --data "format=fasta" -D $3.hdr -o $3.raw
  awk -v tag="$2" '/^>/{split($1,a,"|"); print ">"tag"|"a[2]; next}{print}' $3.raw > $3
  echo "$2 $(grep -c '>' $3) $(grep -i x-uniprot-release $3.hdr | tr -d '\r') $1" >> panel_sources.txt
}
: > panel_sources.txt
dl '(protein_name:"ribulose bisphosphate carboxylase large chain") AND (reviewed:true) AND (NOT taxonomy_id:2157)' formI uni_formI.faa
dl '(gene:cbbM) AND (reviewed:true)' formII uni_formII.faa
dl '(gene:rbcL) AND (taxonomy_id:2157) AND (reviewed:true)' formIII uni_formIII.faa
dl '(protein_name:"ribulose bisphosphate carboxylase-like protein") AND (reviewed:true)' formIV uni_formIV_a.faa
dl '(protein_name:"2,3-diketo-5-methylthiopentyl-1-phosphate enolase") AND (reviewed:true)' formIV uni_formIV_b.faa
cat $LEG uni_*.faa | python3 -c "
import sys
seen=set(); n=None; s=[]
def flush():
    if n and n.split('|')[1] not in seen:
        seen.add(n.split('|')[1]); print('>'+n); print(''.join(s))
for l in sys.stdin:
    l=l.strip()
    if l.startswith('>'):
        flush(); n=l[1:]; s=[]
    else: s.append(l)
flush()" > panel.faa
grep -c '>' panel.faa; grep '>' panel.faa | cut -d'|' -f1 | sort | uniq -c
$DIAMOND --version > versions.txt; $MAFFT --version >> versions.txt 2>&1; $FASTTREE 2>&1 | head -1 >> versions.txt || true
$DIAMOND makedb --in panel.faa -d panel --quiet
$DIAMOND blastp -q ../extract/rbcL.faa -d panel -p $T --ultra-sensitive -k 5 -e 1e-5 \
  --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp evalue bitscore -o rbcL_vs_panel.tsv --quiet
# whole-panel + candidates alignment and tree
cat panel.faa ../extract/rbcL.faa > all.faa
$MAFFT --auto --thread $T all.faa > all.aln 2> mafft.log
$FASTTREE -lg all.aln > all.nwk 2> fasttree.log
/ibex/scratch/projects/c2014/rob/miniconda3/envs/bakta/bin/python $W/04_rubisco_calls.py $P
