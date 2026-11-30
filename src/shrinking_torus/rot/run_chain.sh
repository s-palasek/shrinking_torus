#!/bin/bash
# One-command certification of the rotationally symmetric torus (paper, sec:rot), float-free.
#   bash run_chain.sh UBAR_JSON AK_NPY D3_STEP6_JSON OUTDIR [POST_PY]
# UBAR_JSON: Ubar_rot (ubar_T500.json); AK_NPY: the binary64 approximate inverse A_K (s3_AK.npy, used exactly);
# D3_STEP6_JSON: step-6 certificate of the D3 x Z2 torus (entropy lower bound for step 7);
# POST_PY: the float-free post-processing driver post.py of the package post (default: ../post/post.py next to this
# directory, or ../exact_post/post.py if that does not exist).
# Environment: PYTHON (default python3), PROCS (default 4), VARTHETA_HEX (default 0x1.a7408c011a023p+3).
# Exits nonzero if any step fails or any check fails.
set -euo pipefail
[ $# -ge 4 ] || { echo "usage: bash run_chain.sh UBAR_JSON AK_NPY D3_STEP6_JSON OUTDIR [POST_PY]" >&2; exit 2; }
UBAR=$(realpath "$1"); AK=$(realpath "$2"); D3=$(realpath "$3"); OUT=$4
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ $# -ge 5 ]; then POST=$5
elif [ -f "$HERE/../post/post.py" ]; then POST=$HERE/../post/post.py
elif [ -f "$HERE/../exact_post/post.py" ]; then POST=$HERE/../exact_post/post.py
else echo "post.py not found; pass POST_PY" >&2; exit 2; fi
POST=$(realpath "$POST")
PY=${PYTHON:-python3}; NP=${PROCS:-4}; VH=${VARTHETA_HEX:-0x1.a7408c011a023p+3}
mkdir -p "$OUT"; OUT=$(realpath "$OUT"); cd "$HERE"
t() { echo "[$(date +%T)] $*"; }
t step2; "$PY" -u step2_exact.py "$UBAR" "$OUT" --rho0 400 > "$OUT/log_step2.txt"
t step3; "$PY" -u step3_linear.py "$OUT" "$AK" "$OUT" --vartheta-hex "$VH" --procs "$NP" > "$OUT/log_step3.txt"
t step4; "$PY" -u step4_z1.py "$OUT" "$OUT" "$OUT" --procs "$NP" > "$OUT/log_step4.txt"
t step5; "$PY" -u step5_radii.py "$UBAR" "$OUT" "$OUT" "$OUT" "$OUT" > "$OUT/log_step5.txt"
t step6 post; "$PY" -u "$POST" --case rot --ubar "$UBAR" --radii "$OUT/step5_radii_certificate.json" \
    --out "$OUT/step6_postprocessing.json" --quantities "$OUT/post_quantities.json" --threads "$NP" > "$OUT/log_step6.txt"
t step7; "$PY" -u step7_compare.py "$OUT/step6_postprocessing.json" "$D3" "$OUT/step7_entropy_comparison.json" > "$OUT/log_step7.txt"
t checks; "$PY" -u check_all.py "$OUT"
t done
