#!/bin/bash
# Full-size run of test_kernel_int.py (release code) on the final run's inputs, 4 of the 16 published columns per array task.
set -euo pipefail
ulimit -s 65536 || true; ulimit -c 0
D=/scratch/universal/spalasek/shrinking_torus/kernel_tests_release
R=/scratch/universal/spalasek/shrinking_torus/final_run2/existence_run
PY=/scratch/universal/spalasek/shrinking_torus/env/bin/python
N=${SLURM_CPUS_PER_TASK:-1}
export OMP_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N NUMBA_NUM_THREADS=$N PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
T=$SLURM_ARRAY_TASK_ID
C="$((4*T)),$((4*T+1)),$((4*T+2)),$((4*T+3))"
cd $D/repo/src/shrinking_torus/existence
echo "node $(hostname) start $(date) cols $C"
$PY -u test_kernel_int.py $R/ubar_T250.json $R/z1prep - - $D/out/test_kernel_int_cols_${C//,/_}.json full rho0=200 $C
echo "end $(date)"
