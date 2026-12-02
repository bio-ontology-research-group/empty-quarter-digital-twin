# Biological state: carrier shares, gates and the retrospective replay (v0.10)

What this module answers: do carrier shares follow the compartment rather than the site or the campaign; how far
does the retrospective replay (state from campaigns 1-3 predicts campaign 4; updated state predicts campaign 5)
improve on plain compartment means; what the capacity gates are under the two mapping products; and the read-level
check of the shift between campaigns. Outputs are in `reviews/v10/state/`; the manuscript macros (prefix `\St`) and
tables are `paper/tables/v10_state_numbers.tex`, `paper/tables/v10_holdout.tex`,
`paper/tables/v10_holdout_intervals.tex`, `paper/tables/v10_holdout_variance.tex`; the figure is
`paper/figures/v10_state_holdout.pdf`.

## Steps, in order

1. **Mapping (cluster; needs the reads).** The first 10 million read pairs of every library are mapped to the
   catalogues of campaigns 1-3, 1-4 and 1-5 (`reproducibility/revision_20261124/holdout/`: `build_index.sbatch`, then
   `map_chunk.sbatch K` for K = 3, 4, 5; catalogues `catalogue_C{3,4,5}.txt`; library list `samples.txt`).
   Tools and versions: `holdout_mapping_env.yml` (CoverM 0.6.1 with minimap2 2.28, 95 % read identity, no
   covered-fraction filter at mapping time). Output: one CoverM table per library and catalogue (1,647 tables),
   kept as the archive `map-all.tgz` (120 MB; md5 `0fd75aed2853e405b937012e1d7a46fe`). The archive is not in this
   repository; its deposit is being prepared.
   Two of the 551 libraries are absent from the hold-out mapping: F5Dr1 and F45PRr3 were not part of the copy of the
   reads on the cluster (the copy's exclusion list marks both "failed library, not copied"), and the mapping job logged
   `no reads` for them. F5Dr1 has no mapped read in any product; F45PRr3 has reads and a composition in the primary
   mapping product, so its absence from the hold-out is an artefact of the copy, not of the library.
2. **Endpoints (needs `map-all.tgz`).** `reproducibility/revision_20261124/holdout_twin.py remap <map-dir> <out-dir>`
   applies the 10 % covered-fraction rule and writes the per-library carrier shares and mapped share under each
   catalogue (`library_endpoints_C{3,4,5}.tsv`, committed in `reviews/revision-20261124/holdout_remap/`). Everything
   below starts from these committed tables and from committed inputs in `data/`.
3. **Analyses (cluster, one Slurm job; no archive needed).** From the repository root after `uv sync --locked`:
   `sbatch reproducibility/v10/state/run.sbatch` runs, in order,
   - `holdout.py`: replay against compartment means, site and spatial-block bootstrap intervals, ordering of compartments;
   - `reads.py`: catalogue-independent read markers, campaigns 1-3 against 4-5 within site x compartment pairs;
   - `gates.py`: three-valued gates under the primary and the hold-out mapping, and their change at each update;
   - `composition.py`: Spearman correlation of carrier share with mapped share per campaign;
   - `contrast.py`: shallow subsurface minus root-adjacent contrast, visit-weighted and equal-site, site and block bootstrap;
   - `variance.py`: variance partition into compartment, site and campaign;
   - `ablation_quality.py`: the genome-evidence ablation (`reproducibility/revision_20261124/genomic_ablation.py`, with
     the library without composition excluded explicitly) and the cohort of the quality-screen summary;
   - `state_numbers.py`: macros and table bodies from the JSON outputs; `figure.py`: the hold-out figure;
   - `reproducibility/revision_20261124/make_numbers.py`: the earlier replay macros (unchanged output).
   `run.sbatch analyses` stops after the analyses.
4. **Number check.** `state_numbers.expectations()` returns `{macro name: printed value}` recomputed from the committed
   JSON outputs, for registration in the package's number checker.

Fixed seeds: `common.SEEDS`; bootstrap sizes `common.B_SITE`, `common.B_BLOCK` (5,000 each). Spatial blocks: the 61
sites ordered by longitude along the transect and cut into six contiguous groups of ten or eleven sites.
