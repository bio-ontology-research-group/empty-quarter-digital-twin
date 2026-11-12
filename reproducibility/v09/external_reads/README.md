# Read-level trace-gas gene capacity for external metagenomes

Same method as the 551 Rub' al-Khali metagenomes (programme repo `empty-quarter-lifeonair`, `lifeonair/code/`):
r1_build_db.sh (competitive DIAMOND db `loa_reads`: EQ hydB + HydDB refs, EQ coxL + 3 Cordero form-I refs, 14 SCG ribosomal proteins),
r2_reads_array.sh (seqtk sample -s 11 of 10 M R1 reads | trimfq -L 100 | seq -A -L 75; DIAMOND 2.0.15 blastx --id 50 --evalue 1e-5
--max-target-seqs 1 --block-size 4 --index-chunks 1; best hit per read; alignment >= 25 aa; counts at 50/60/70 % identity),
r3_aggregate.py (RPK per label with subject length in nt; GE = RPK / median RPK of the 14 SCGs, >= 10 SCGs required),
labels `marker_labels_v2.tsv` and exclusion `mag_exclusion_union.txt`. Panel = `guild_genome_equivalents_v2_r3noflagged.tsv`, id_floor 60 (exact match, max abs diff 0).
Database files reused unchanged (sha256 verified): loa_reads.faa 190648ec..., marker_labels_v2.tsv f7a3c89d..., subject_lengths.tsv eae3444a..., mag_exclusion_union.txt 7bdcf8d0....

Validation: `validate_rak.sbatch` reran stage R2 on 10Dr2, 12Dr1, 11PRr3: subject counts byte-identical to the programme's, aggregated GE identical to the panel (max abs diff 0).

## Files
- `runs.tsv` primary shotgun runs (Ortiz 16, Ray 18, Hutchinson 8; ENA urls and md5).
- `external_array.sbatch` download (ENA https, aria2c -x8, md5 check) + fastp + `screen_reads.sh`; `finalize.py` pools runs per sample and runs the verbatim `r3_aggregate_verbatim.py`.
- `compare_published.py`, `identity_floor_diagnostic.py`, `bench_download.sbatch` (transport benchmark).
- Results: `data/external/trace_gas_external/derived/` (`<study>_gene_capacity.tsv`, `_per_run.tsv`, `concordance_spearman.tsv`, `identity_floor_diagnostic.tsv`, `manifest_R1_md5.tsv`).

## Deviations
- **R2 not downloaded (method uses R1 only).** fastp was therefore run in single-end mode on R1 with the programme's options (q20, unqualified 40 %, length >= 50, complexity_threshold 20); `--correction` (paired-end only) and pair survival are not applied. The programme's reads were fastp-processed as pairs. fastp 1.3.3 vs 1.0.1. `--complexity_threshold` is given without `-y`, as in the programme's fastp.sh, so it has no effect.
- Raw Rub' al-Khali reads were not located; fastp could not be validated, only DIAMOND + aggregation.
- Transport: aria2c -x8 over ENA https (benchmark on one 1.7 GB R1 in 120 s: curl 90 MB, wget ftp 33 MB, aria2c ftp and https complete 1.7 GB; AWS SRA 2.5 GB, not needed). md5 against ENA for every R1; fastp read counts equal ENA read_count.
- EXT_rbc_* columns: RuBisCO extension, not in the programme's pipeline. Same reads and thresholds against the 45 form I-IV references (`refs/rubisco/rubisco_refs.faa`), non-competitive, normalised by the same SCG median. Forms III/IV are not rbcL proper.
- Raw FASTQ deleted from IBEX scratch after verification; md5s in `manifest_R1_md5.tsv`.
- Two tasks (SRR33880243, SRR33880236) hung in fastp and were rerun.
