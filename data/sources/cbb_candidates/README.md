# Quality evidence for the carbon-fixation candidate MAGs (v0.9, design D5)

Per-representative evidence for the 232 KEGG M00165 (all 11 steps) candidates and their subsets (136 H2 carriers,
100 H2 carriers mapped in the read panel, 34 dual H2/CO candidates): GUNC chimerism status, RuBisCO form, PRK, and
the best hydrogenase alignment. The twin uses these columns only as **optional gates** in a sensitivity table
(`reproducibility/v09/candidate_gates.py`); the default class definitions (KEGG module, reasoner-entailed) are unchanged.

| File | Content |
|---|---|
| `cbb_candidate_evidence.tsv` | one row per candidate representative (232 rows); columns described in `scripts/05_assemble_table.py` |
| `gate_counts.json` | candidate counts per gate for the 232/136/100/34 sets |
| `gunc_representatives_5438.tsv.gz` | GUNC columns for all 5,438 representatives |
| `ibex_outputs/` | candidate gene extraction, RuBisCO calls, resolution status, reference panel sources, tool versions |
| `scripts/` | the pipeline (00 pull GUNC, 01 reproduce candidate sets, 02 extract genes, 03 classify RuBisCO, 04 calls, 05 assemble) |

Provenance
- GUNC: `/ibex/scratch/projects/c2014/rob/metagenomics/rebuild_20260729/defensome_v2/current_cellularity_r232/summary/per_mag_current_cellularity.tsv` (proteome companion project; read-only cut, `scripts/00_pull_gunc.sh`).
- RuBisCO classification: working directory `/ibex/scratch/projects/c2014/hohndor/eq_biodt_cbb_review_20261111/` (`extract/candidate_genes.tsv`, `rubisco/rubisco_calls.tsv`).
- Tools: DIAMOND 2.0.15, MAFFT 7.526, FastTree 2.2.0 (`ibex_outputs/versions.txt`).
- Reference panel: reviewed UniProtKB entries, release 2026_04 (form I, II, III, IV queries in `scripts/03_classify_rubisco.sbatch`, sources in `ibex_outputs/panel_sources.txt`), plus the legacy 45-sequence panel.
- Bona fide RuBisCO (form I or II) requires the catalytic residues K175, K177, K201, D203, E204, H294, R295, H327 and K334 (spinach numbering). The literature source for this residue set is **to be confirmed by the authors**; it is not cited in generated manuscript text.
- PRK: present in all 232 by the module definition (K00855 or K28462).

Counts (232/136/100/34)
- GUNC pass 199/119/88/30; pass or unscored 216/134/99/34; fail 16/2/1/0.
- Bona fide RuBisCO (I/II) 187/110/89/30 (lower bounds). Representatives whose K01601 proteins are all unresolved (mostly truncated gene models): 38/23/8/3, so upper bounds are 225/133/97/33; the rest carry only form IV (RuBisCO-like).
- GUNC pass and bona fide RuBisCO: 158/95/78/27.
- Hydrogenase alignment floor (identity >= 30 %, coverage >= 50 %): all pass on the best protein. Hydrogenase and RuBisCO share a contig in 18 of the 136.
