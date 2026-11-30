#!/bin/bash
# One-command driver for the float-free Morse-index chain on a slurm cluster (dependencies between the steps).
# usage: submit_chain.sh EXIST_CERT_DIR EXIST_FORMAT RUN_DIR OUT_CERT_DIR [UBAR_JSON]
#   EXIST_CERT_DIR  directory of the existence certificate (read only)
#   EXIST_FORMAT    exact | planA | auto      (see existence_cert.py)
#   RUN_DIR         new or empty run directory (all intermediate files, logs/)
#   OUT_CERT_DIR    where s6 writes the certificate copies and MANIFEST.json
#   UBAR_JSON       approximate zero Ubar (default: EXIST_CERT_DIR/ubar_T250.json); its sha256 must match the certificate
# environment (required): PY (python with numpy, scipy, python-flint, mpmath), PREFLIGHT (spectrum_sigma.json, used only
#   for a non-rigorous comparison).
# environment (optional): SBATCH_EXTRA (extra sbatch options, e.g. --exclude=...), K_G=200 NG=2048 K_V=300 K_MAT=48
#   NG_CHECK=1024.
# Peak use: 6 x 4 cores for s4 plus 4 cores for s5 (28 cores).
set -euo pipefail
CERT=$1; FMT=$2; RB=$3; OUT=$4; UBAR=${5:-$1/ubar_T250.json}
CODE=$(cd "$(dirname "$0")" && pwd)
: "${PY:?set PY to a python with numpy, scipy, python-flint, mpmath}"
: "${PREFLIGHT:?set PREFLIGHT to the preflight spectrum JSON (spectrum_sigma.json)}"
K_G=${K_G:-200}; NG=${NG:-2048}; K_V=${K_V:-300}; K_MAT=${K_MAT:-48}; NG_CHECK=${NG_CHECK:-1024}
mkdir -p "$RB/logs" "$RB/sectors"
if [ -e "$RB/s2_exact.pkl" ] || [ -e "$RB/index_certificate.json" ]; then echo "run dir $RB not empty" >&2; exit 1; fi
cp "$UBAR" "$RB/ubar.json"
cp "$PREFLIGHT" "$RB/preflight_spectrum.json"
export CODE PY
sub() {   # sub NAME CORES MEM TIME DEPENDENCY SCRIPT ARGS...
  local name=$1 c=$2 m=$3 t=$4 dep=$5 script=$6; shift 6
  local d=""; [ -n "$dep" ] && d="--dependency=afterok:$dep"
  SCRIPT=$script ARGS="$*" sbatch --parsable --job-name="xi_$name" --cpus-per-task="$c" --mem="$m" --time="$t" $d \
     --output="$RB/logs/%x_%j.out" ${SBATCH_EXTRA:-} "$CODE/run.slurm"
}
J0=$(sub envinfo 1 2G 00:10:00 "" envinfo.py "$RB/envinfo.json")
J1=$(sub s1 4 16G 01:00:00 "" s1_g.py "$RB/ubar.json $K_G $NG $RB/g_K${K_G}.json")
J2=$(sub s2 2 32G 04:00:00 "$J1" s2_exact.py "$RB/ubar.json $RB/g_K${K_G}.json $K_V $K_MAT $RB/s2")
J3=$(sub s3 1 8G 00:30:00 "$J2" s3_eps.py "$RB/ubar.json $RB/s2 $CERT $FMT $RB/s3_eps.json")
J5=$(sub s5 4 16G 01:00:00 "$J2" s5_float_checks.py "$RB/ubar.json $RB/s2 $NG_CHECK $RB/s5_float_checks.json")
J4=""
for s in A_ee A_oe A_eo A_oo E_e E_o; do
  j=$(sub "s4_$s" 4 16G 04:00:00 "$J3" s4_sectors.py "$RB/s2 $RB/s3_eps.pkl $K_MAT $RB/preflight_spectrum.json $RB/sectors $s")
  J4="$J4:$j"
done
J6=$(sub s6 1 4G 00:30:00 "$J0:$J5$J4" s6_final.py "$RB $OUT")
echo "envinfo $J0  s1 $J1  s2 $J2  s3 $J3  s5 $J5  s4 ${J4#:}  s6 $J6" | tee "$RB/JOBS.txt"
