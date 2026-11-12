#!/bin/bash
#SBATCH --job-name=ext_bench
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads/logs/bench_%j.out
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --partition=batch
W=/ibex/scratch/projects/c2014/eq-biodt-v09/external_reads/bench; mkdir -p $W; cd $W; rm -f *
ARIA=/ibex/scratch/projects/c2014/rob/miniconda3/envs/eggnog/bin/aria2c
R=SRR11719864; P=SRR117/${R: -2:2}
U=ftp.sra.ebi.ac.uk/vol1/fastq/SRR117/064/SRR11719864/SRR11719864_1.fastq.gz
b(){ n=$1; shift; s=$(date +%s); timeout 120 "$@" >/dev/null 2>&1; e=$(date +%s); echo "$n $(du -b $W/$n.dat 2>/dev/null| cut -f1) bytes in $((e-s)) s"; }
b a_https curl -fsSL -o $W/a_https.dat https://$U
b b_ftp_wget wget -q -O $W/b_ftp_wget.dat ftp://$U
b b_ftp_aria $ARIA -x8 -s8 -q -d $W -o b_ftp_aria.dat ftp://$U
b b2_https_aria $ARIA -x8 -s8 -q -d $W -o b2_https_aria.dat https://$U
b c_sra_aria $ARIA -x8 -s8 -q -d $W -o c_sra_aria.dat https://sra-pub-run-odp.s3.amazonaws.com/sra/$R/$R
rm -f $W/*
