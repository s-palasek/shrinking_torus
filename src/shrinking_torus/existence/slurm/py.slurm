#!/bin/bash
# thin slurm wrapper: run a python script of the existence code directory.
#   CODE=<existence code dir> PY=<python> SCRIPT=<script.py> ARGS="..." sbatch [site options] py.slurm
# ARGS is split on whitespace and not glob-expanded (set -f).
set -euo pipefail
ulimit -s 65536 || true; ulimit -c 0
: "${CODE:?}" "${PY:?}" "${SCRIPT:?}"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
cd "$CODE"
set -f
exec "$PY" -u "$SCRIPT" ${ARGS:-}
