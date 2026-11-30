#!/bin/bash
# Thin slurm wrapper: runs post.py with the arguments given after the script name.
#   sbatch [--chdir=OUTDIR] run_post.slurm --ubar U.json --radii R.json --out OUT.json --quantities Q.json
# Environment: CODE_DIR (directory of post.py), PYTHON (interpreter with python-flint 0.9.0).
#SBATCH --job-name=exact_post
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --exclude=polar01,polar07,polar08,polar09
set -euo pipefail
: "${CODE_DIR:?set CODE_DIR to the directory of post.py}"
: "${PYTHON:?set PYTHON to an interpreter with python-flint 0.9.0}"
ulimit -s 65536; ulimit -c 0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
exec "${PYTHON}" -u "${CODE_DIR}/post.py" --threads "${SLURM_CPUS_PER_TASK:-1}" "$@"
