#!/bin/bash
# thin slurm wrapper for ex_z0_tile.py as an array job: task = SLURM_ARRAY_TASK_ID.
#   CODE=<existence code dir> PY=<python> RUN=<run dir> GRID=<z1prep_As.npz> OUTDIR=<tile dir> VARTHETA_HEX=<hex> \
#     [EXTRA="..."] sbatch --array=0-11 [site options] z0_tile.sh
set -euo pipefail
ulimit -s 65536 || true; ulimit -c 0
: "${CODE:?}" "${PY:?}" "${RUN:?}" "${GRID:?}" "${OUTDIR:?}" "${VARTHETA_HEX:?}"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
cd "$CODE"
T=${SLURM_ARRAY_TASK_ID}
set -f
exec "$PY" -u ex_z0_tile.py --ahat "$RUN/aprime_Ahat.npy" --S "$RUN/aprime_S.npy" \
  --grid "$GRID" --s2 "$RUN/ex_s2.pkl" --ubar "$RUN/ubar_T250.json" --vartheta-hex "$VARTHETA_HEX" \
  --task "$T" --out "$OUTDIR/z0tile_$(printf %02d "$T")" ${EXTRA:-}
