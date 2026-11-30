#!/bin/bash
# thin slurm wrapper for the Z1 scripts (prep_as.py, z1_cols.py, z1_final.py): SCRIPT and ARGS from the environment.
#   CODE=<existence code dir> PY=<python> SCRIPT=<script.py> ARGS="..." [NUMBA_CACHE_DIR=...] sbatch [site options] z1_run.slurm
set -euo pipefail
ulimit -s 65536 || true; ulimit -c 0
: "${CODE:?}" "${PY:?}" "${SCRIPT:?}"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
cd "$CODE"
set -f
exec "$PY" -u "$SCRIPT" ${ARGS:-}
