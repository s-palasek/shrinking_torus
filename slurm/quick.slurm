#!/bin/bash
# Template: quick verification (rotational torus, step 6 for both tori, Morse index) as one slurm job.
#   REPO=<path of this repository> PY=<python> OUT=<run dir> sbatch [site options] slurm/quick.slurm
# About 10-15 min on 8 cores; the index step s2 needs about 6 GB of memory.
#SBATCH --job-name=st_quick
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=02:00:00
set -euo pipefail
ulimit -s 65536 || true; ulimit -c 0
: "${REPO:?}" "${PY:?}" "${OUT:?}"
cd "$REPO"
PYTHONPATH="$REPO/src" exec "$PY" -u -m shrinking_torus.verify --mode quick --out "$OUT" --threads "${SLURM_CPUS_PER_TASK:-8}"
