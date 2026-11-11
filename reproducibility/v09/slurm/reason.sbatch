#!/usr/bin/env bash
#SBATCH --job-name=eqbdt-v09-reason
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/eq-biodt-v09/logs/reason_%j.out
# Reasoner stage only (km classify + observation table + 334 justifications), scratch on the WekaIO scratch filesystem.
set -euo pipefail
BASE=/ibex/scratch/projects/c2014/eq-biodt-v09
export PATH="$HOME/.local/bin:$PATH"
# km explain spawns one child check per candidate subsumption and writes its temporary files to TMPDIR; on shared
# disks this dominates the wall time, so TMPDIR and the reasoner scratch go to node-local memory (removed on exit).
export TMPDIR="${SLURM_TMPDIR:-/dev/shm}/eqbdt_reason_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"
export EQ_BIODT_REASONER_WORKDIR="$TMPDIR"
export EQ_BIODT_KM_CACHE="${BASE}/km-cache"
export EQ_BIODT_KM_WORKERS="${SLURM_CPUS_PER_TASK}"
cd "${BASE}/${TREE:-twin}"
# one reasoner run at a time per tree (duplicate submissions to several partitions exit here)
mkdir "${BASE}/locks/reason_${TREE:-twin}" 2>/dev/null || { echo "another reasoner run holds the lock"; exit 0; }
trap 'rmdir "${BASE}/locks/reason_${TREE:-twin}"; rm -rf "$TMPDIR"' EXIT
echo "node $(hostname) cpus ${SLURM_CPUS_PER_TASK} start $(date -Is)"
/usr/bin/time -v .venv/bin/python reproducibility/v09/reason.py
echo "end $(date -Is)"
