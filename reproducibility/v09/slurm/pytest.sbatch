#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-v09-pytest
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/logs/pytest_%j.out
# pytest in a separate copy of the tree (never in a tree where a reproduction rewrites data/v03/manifest.json).
set -euo pipefail
BASE=/ibex/scratch/projects/c2014/eq-biodt-v09
export PATH="$HOME/.local/bin:$PATH" TMPDIR="${BASE}/tmp/pytest_${SLURM_JOB_ID}" UV_CACHE_DIR="${BASE}/uv-cache"
mkdir -p "$TMPDIR"
cd "${BASE}/${TREE:-twin-test}"
uv sync --locked
/usr/bin/time -f "%e s wall" .venv/bin/python -m pytest -q -p no:cacheprovider --basetemp "$TMPDIR/pt" 2>&1 | tail -60
