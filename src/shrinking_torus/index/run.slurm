#!/bin/bash
# Thin slurm wrapper for one step of the chain. Submitted by submit_chain.sh, which sets --output, cores, memory, time.
# usage: CODE=<dir of the package index> PY=<python> SCRIPT=s2_exact.py ARGS="..." sbatch [options] run.slurm
set -euo pipefail
ulimit -s 65536; ulimit -c 0
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}
cd "${CODE}"
echo "node $(hostname) start $(date) script ${SCRIPT}"
exec "${PY}" -u ${SCRIPT} ${ARGS}
