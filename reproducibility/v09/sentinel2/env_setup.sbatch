#!/bin/bash
#SBATCH --job-name=s2_env
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --partition=batch
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2/logs/env_%j.out
# Builds the Python environment in the project space (no /tmp use).
set -euo pipefail
ROOT=/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2
export TMPDIR=$ROOT/tmp; mkdir -p $TMPDIR
export PIP_CACHE_DIR=$ROOT/pip-cache
module load python/3.11.0
unset PYTHONPATH PYTHONHOME
rm -rf $ROOT/venv
python -m venv $ROOT/venv
source $ROOT/venv/bin/activate
unset PYTHONPATH
python -m pip install --upgrade pip
python -m pip install pystac-client odc-stac odc-geo rasterio xarray "zarr>=3.1" numcodecs netcdf4 pandas numpy scipy dask matplotlib pyproj
python -c "import odc.stac, pystac_client, rasterio, xarray, zarr, pandas; print('ok', odc.stac.__version__, zarr.__version__, rasterio.__version__)"
python -m pip freeze > $ROOT/requirements.freeze.txt
