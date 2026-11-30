#!/bin/bash
# Full-size run of test_kernel_cols.py (release code) on the final run's inputs and the final run's alpha (ex_alpha.pkl).
set -euo pipefail
ulimit -s 65536 || true; ulimit -c 0
D=/scratch/universal/spalasek/shrinking_torus/kernel_tests_release
R=/scratch/universal/spalasek/shrinking_torus/final_run2/existence_run
PY=/scratch/universal/spalasek/shrinking_torus/env/bin/python
N=${SLURM_CPUS_PER_TASK:-1}
export OMP_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N NUMBA_NUM_THREADS=$N PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=$D/numba_cache
unset PYTHONOPTIMIZE
cd $D/repo/src/shrinking_torus/existence
echo "node $(hostname) start $(date)"
$PY -u test_kernel_cols.py $R/ubar_T250.json $R/z1prep exact:$R/ex_alpha.pkl $D/out/test_kernel_cols.json 200
echo "end $(date)"
