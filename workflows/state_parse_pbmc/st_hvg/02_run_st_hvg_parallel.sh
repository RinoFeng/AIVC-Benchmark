#!/usr/bin/env bash
set -euo pipefail

GPU_DONOR="${GPU_DONOR:-0}"
GPU_CELLTYPE="${GPU_CELLTYPE:-1}"
ROOT="/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_hvg"
LOG_DIR="${ROOT}/logs"
mkdir -p "${LOG_DIR}"
TS="$(date +%Y%m%d_%H%M%S)"

nohup bash "${ROOT}/01_run_one_train_predict_full.sh" donor "${GPU_DONOR}" \
  > "${LOG_DIR}/st_hvg_donor_gpu${GPU_DONOR}.${TS}.log" 2>&1 &
echo "[donor pid] $!"
echo "[donor log] ${LOG_DIR}/st_hvg_donor_gpu${GPU_DONOR}.${TS}.log"

nohup bash "${ROOT}/01_run_one_train_predict_full.sh" celltype "${GPU_CELLTYPE}" \
  > "${LOG_DIR}/st_hvg_celltype_gpu${GPU_CELLTYPE}.${TS}.log" 2>&1 &
echo "[celltype pid] $!"
echo "[celltype log] ${LOG_DIR}/st_hvg_celltype_gpu${GPU_CELLTYPE}.${TS}.log"
