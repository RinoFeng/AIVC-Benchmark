#!/usr/bin/env bash
set -Eeuo pipefail
OUT=${OUT:-/data/zyfeng/State/results/summary/sle_external_validation_20260831/all_donor_umap_20260907}
PYTHON=${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$OUT/logs"
exec > >(tee -a "$OUT/logs/run.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 'code=$?; echo "[$(date -Is)] EXIT code=$code line=$LINENO"' EXIT
exec 9>"$OUT/run.lock"
flock -n 9 || { echo 'Another logged run holds the output lock'; exit 1; }
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 NUMBA_NUM_THREADS=8
echo "[$(date -Is)] START out=$OUT"
printf 'COMMAND: %q -u %q --outdir %q\n' "$PYTHON" "$SCRIPT_DIR/run_all_donor_umap.py" "$OUT"
"$PYTHON" -u "$SCRIPT_DIR/run_all_donor_umap.py" --outdir "$OUT"
