# Campaign hold-out of the biological state (24 November 2026)

Build the twin from campaigns 1-3, predict campaign 4; update with campaign 4,
predict campaign 5. Species are the 5,438 dRep clusters of the 12,433 genome
bins; the catalogue of campaign k holds the species with at least one bin from
campaigns 1..k (`catalogue_C3/C4/C5.txt`, from `species_first_campaign.tsv`).

## What ran where

The first 10 million read pairs of each of the 551 libraries were mapped to each
of the three catalogues on Shaheen (minimap2 v2.28 short-read preset through
CoverM v0.6.1, 95% identity, `--min-covered-fraction 0`; the 10% covered
fraction is applied in the analysis). 549 libraries delivered reads;
F45PRr3 and F5Dr1 did not and are absent from the hold-out.

    build_index.sbatch     one minimap2 index per catalogue
    map_chunk.sbatch       array, 20 samples per task, per catalogue
    samples.txt            the library list

Slurm job ids and states: `slurm_jobs.txt` beside the archive named below.

## Where the data are

The per-library CoverM tables (1,647 files, 413 MB; 120 MB packed) are kept at

    shaheen:/project/k10018/work/eq-twin-holdout-20261124/map-all.tgz
    (md5 0fd75aed2853e405b937012e1d7a46fe, with code/ and logs/ beside it)

They are not in this repository. Everything the manuscript states is derived
from them by `../holdout_twin.py remap <map-dir> <out-dir>`, whose outputs are
committed under `reviews/revision-20261124/holdout_remap/`:
`library_endpoints_C{3,4,5}.tsv` (per-library carrier shares and mapped share
under each catalogue), `holdout_summary.json` and `forecast_scores.tsv`.
`../make_numbers.py` turns those into `paper/tables/r24_*.tex`.

Re-running the mapping requires the cluster; re-running the analysis and the
manuscript numbers requires only the committed tables.
