# Sentinel-2 acquisition (IBEX)

Run order (project root `/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2`; copy this folder to `$ROOT/code`):
1. `sbatch env_setup.sbatch` builds a venv (python/3.11.0 module; pystac-client, odc-stac, rasterio, xarray, zarr>=3.1, pandas).
2. `sbatch run_array.sbatch` runs `fetch_site.py` for array tasks 1-81 (%10, one task per row of `sites.tsv`; restartable via `cubes/site_NN.done`); each task also writes `summaries/site_NN.scenes.tsv.gz` via `summarize.py`.
3. `sbatch aggregate.sbatch` runs `aggregate.py` (QC, rain first-look, figure) into `products/`.
`sites.tsv` is a copy of `site_altitudes.tsv`; labels are not all integers, the array index is the row number. Design notes and caveats: `data/external/sentinel2/README.md`. Retries: STAC search (pystac-client, 5 retries), per-item loads (6 tries, exponential backoff), GDAL HTTP retries.
