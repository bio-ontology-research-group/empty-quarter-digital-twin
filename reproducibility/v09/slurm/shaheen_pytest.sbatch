#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-pytest
#SBATCH --partition=workq
#SBATCH --cpus-per-task=16
#SBATCH --nodes=1
#SBATCH --time=04:00:00
# Full test suite in a copy of the tree with its git metadata (tests/test_web_bundle.py needs the commit id).
#   sbatch -A <account> -o <logdir>/pytest_%j.out --export=ALL,TREE=<tree>[,PYTEST_ARGS="-x tests/test_uq.py"] shaheen_pytest.sbatch
set -euo pipefail
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
: "${TREE:?set TREE}"
export TMPDIR="${TREE}/../work/eqbdt_pytest_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"; trap 'rm -rf "$TMPDIR"' EXIT
export MPLCONFIGDIR="$TMPDIR/mpl" PYTHONDONTWRITEBYTECODE=1
export EQ_BIODT_REASONER_WORKDIR="$TMPDIR" EQ_BIODT_KM_WORKERS="${SLURM_CPUS_PER_TASK:-1}"
cd "$TREE"
echo "node $(hostname) start $(date -Is) commit $(git rev-parse --short HEAD 2>/dev/null || echo none)"
/usr/bin/time -f "%e s wall" .venv/bin/python -m pytest -q -p no:cacheprovider --basetemp "$TMPDIR/pt" ${PYTEST_ARGS:-} 2>&1 | tail -80
echo "end $(date -Is)"
