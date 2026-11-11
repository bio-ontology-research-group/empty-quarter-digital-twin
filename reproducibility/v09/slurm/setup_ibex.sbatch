#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-v09-setup
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/logs/setup_%j.out
# Environment setup for the v0.9 regeneration on IBEX (uv environment + pinned km reasoner).
set -euo pipefail
BASE=/ibex/scratch/projects/c2014/eq-biodt-v09
export PATH="$HOME/.local/bin:$PATH"
export TMPDIR="${BASE}/tmp"; mkdir -p "$TMPDIR"
export UV_CACHE_DIR="${BASE}/uv-cache"
cd "${BASE}/${TREE:-twin}"
uv sync --locked
uv run python scripts/install_reasoner.py
uv run python -c "import eq_biodt, sys; print(eq_biodt.__file__, sys.version)"
