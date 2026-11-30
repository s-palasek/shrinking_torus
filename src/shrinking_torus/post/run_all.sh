#!/bin/bash
# One-command rerun of the float-free post-processing for both tori (submits two slurm jobs).
#   PYTHON=... D3_UBAR=... ROT_UBAR=... bash run_all.sh D3_RADII ROT_RADII [OUTDIR]
# D3_RADII, ROT_RADII: existence certificates (JSON with r_min, vartheta, ubar_sha256; or s5.pkl) of the D3 torus and of
# the rotational torus.  Required environment: PYTHON (interpreter with python-flint 0.9.0), D3_UBAR, ROT_UBAR
# (approximate solutions).  Optional: SBATCH_ARGS.
# Outputs in OUTDIR: d3_step6_postprocessing.json, d3_post_quantities.json, rot_step6_postprocessing.json,
# rot_post_quantities.json, and the slurm logs.
set -euo pipefail
[ $# -ge 2 ] || { echo "usage: bash run_all.sh D3_RADII ROT_RADII [OUTDIR]" >&2; exit 2; }
: "${PYTHON:?set PYTHON to an interpreter with python-flint 0.9.0}"
: "${D3_UBAR:?set D3_UBAR to the approximate solution of the D3 torus}"
: "${ROT_UBAR:?set ROT_UBAR to the approximate solution of the rotational torus}"
D3_RADII=$(realpath "$1"); ROT_RADII=$(realpath "$2"); OUTDIR=${3:-$PWD}
export CODE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export PYTHON
D3_UBAR=$(realpath "$D3_UBAR"); ROT_UBAR=$(realpath "$ROT_UBAR")
mkdir -p "$OUTDIR"; OUTDIR=$(realpath "$OUTDIR"); cd "$OUTDIR"
sbatch --parsable ${SBATCH_ARGS:-} --job-name=xpost_d3 --output="$OUTDIR/%x_%j.out" --export=ALL "$CODE_DIR/run_post.slurm" \
  --case d3 --ubar "$D3_UBAR" --radii "$D3_RADII" --out d3_step6_postprocessing.json --quantities d3_post_quantities.json
sbatch --parsable ${SBATCH_ARGS:-} --job-name=xpost_rot --cpus-per-task=2 --output="$OUTDIR/%x_%j.out" --export=ALL "$CODE_DIR/run_post.slurm" \
  --case rot --ubar "$ROT_UBAR" --radii "$ROT_RADII" --out rot_step6_postprocessing.json --quantities rot_post_quantities.json
