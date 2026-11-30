#!/bin/bash
# Generic slurm wrapper for one step of a chain (used by `verify --mode full --executor slurm` and the templates here).
#   CODE=<package subdirectory> PY=<python> SCRIPT=<script.py> ARGS="..." sbatch [options] step.slurm
# In ARGS the tokens {TASK} and {TASK02} are replaced by SLURM_ARRAY_TASK_ID (plain and zero-padded to two digits).
# Add site-specific options (account, partition, --exclude) on the sbatch command line, not here.
# Paths in ARGS must not contain spaces.
set -euo pipefail
ulimit -s 65536 || true; ulimit -c 0
: "${CODE:?}" "${PY:?}" "${SCRIPT:?}"
N=${SLURM_CPUS_PER_TASK:-1}
export OMP_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N NUMBA_NUM_THREADS=$N PYTHONDONTWRITEBYTECODE=1
A=${ARGS:-}
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  A=${A//\{TASK02\}/$(printf %02d "$SLURM_ARRAY_TASK_ID")}; A=${A//\{TASK\}/$SLURM_ARRAY_TASK_ID}
fi
cd "$CODE"
set -f            # ARGS may contain glob patterns that the script expands itself (ex_z0_reduce.py --tiles)
echo "node $(hostname) start $(date) script $SCRIPT"
exec "$PY" -u "$SCRIPT" $A
