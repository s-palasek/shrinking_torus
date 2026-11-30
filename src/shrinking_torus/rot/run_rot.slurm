#!/bin/bash
# Thin slurm wrapper around run_chain.sh.
#   CODE=<directory of run_chain.sh> PYTHON=<interpreter with numpy and python-flint 0.9.0> \
#     sbatch --export=ALL run_rot.slurm UBAR AK D3_STEP6 OUTDIR [POST_PY]
#SBATCH --job-name=xrot
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --exclude=polar01,polar07,polar08,polar09
set -euo pipefail
: "${CODE:?set CODE to the directory of run_chain.sh}"
: "${PYTHON:?set PYTHON to an interpreter with numpy and python-flint 0.9.0}"
ulimit -s 65536; ulimit -c 0
export PYTHON PROCS=${SLURM_CPUS_PER_TASK:-16}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
exec bash "$CODE/run_chain.sh" "$@"
