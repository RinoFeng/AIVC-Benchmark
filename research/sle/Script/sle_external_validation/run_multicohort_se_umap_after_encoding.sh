#!/usr/bin/env bash
set -Eeuo pipefail
ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907
trap 'echo "[$(date -Is)] FAILED line=$LINENO status=$?"' ERR
printf '[%s] Waiting for verified SE and Parse encoding; no State prediction\n' "$(date -Is)"
for ((i=0;i<2880;i++)); do
  if [[ -f "$ROOT/SE_ENCODED.done" && -f "$ROOT/PARSE_PREPARED.done" ]]; then
    export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8
    /home/ziyao_feng/miniforge3/envs/state_env/bin/python -u /data/zyfeng/State/Script/sle_external_validation/fit_plot_multicohort_full_se.py
    printf '[%s] Finished adapter fit and UMAP\n' "$(date -Is)"
    exit 0
  fi
  if grep -q 'Traceback (most recent call last)' "$ROOT/logs/encode_se.log"; then
    echo 'Encoder error found; stopping rather than fitting partial embeddings'; exit 1
  fi
  sleep 30
done
echo 'Timed out after 24h waiting for verified inputs'; exit 1
