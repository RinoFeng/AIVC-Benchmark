#!/usr/bin/env bash
set -euo pipefail
ROOT="/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804"
cd "${ROOT}"
mkdir -p logs
TS="$(date +%Y%m%d_%H%M%S)"

echo "[start] donor predict + full cell-eval on GPU ${DONOR_GPU:-0}"
bash run_one.sh donor_predict_full_eval.env "${DONOR_GPU:-0}"
DONOR_LOG="$(ls -t logs/donor_predict_full_eval_gpu${DONOR_GPU:-0}.*.log | head -n 1)"
echo "[wait] ${DONOR_LOG}"
while true; do
  if grep -q "Finished:" "${DONOR_LOG}"; then
    echo "[done] donor finished"
    break
  fi
  if grep -q "ERROR\|Traceback\|ValueError\|RuntimeError" "${DONOR_LOG}"; then
    echo "[error] donor failed; see ${DONOR_LOG}" >&2
    tail -n 80 "${DONOR_LOG}" >&2
    exit 1
  fi
  sleep 60
done

echo "[start] celltype predict + full cell-eval on GPU ${CELLTYPE_GPU:-2}"
bash run_one.sh celltype_predict_full_eval.env "${CELLTYPE_GPU:-2}"
CELLTYPE_LOG="$(ls -t logs/celltype_predict_full_eval_gpu${CELLTYPE_GPU:-2}.*.log | head -n 1)"
echo "[wait] ${CELLTYPE_LOG}"
while true; do
  if grep -q "Finished:" "${CELLTYPE_LOG}"; then
    echo "[done] celltype finished"
    break
  fi
  if grep -q "ERROR\|Traceback\|ValueError\|RuntimeError" "${CELLTYPE_LOG}"; then
    echo "[error] celltype failed; see ${CELLTYPE_LOG}" >&2
    tail -n 80 "${CELLTYPE_LOG}" >&2
    exit 1
  fi
  sleep 60
done

echo "[all done] logs timestamp=${TS}"
