#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "Usage: bash run_one.sh <env_file> [gpu_id]" >&2
  exit 1
fi

ENV_FILE="$1"
GPU_ID="${2:-0}"
ROOT="/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804"
LOG_DIR="${ROOT}/logs"
mkdir -p "${LOG_DIR}"

base="$(basename "${ENV_FILE}" .env)"
LOG="${LOG_DIR}/${base}_gpu${GPU_ID}.$(date +%Y%m%d_%H%M%S).log"
export CUDA_VISIBLE_DEVICES="${GPU_ID}"
export CUDA_VISIBLE_DEVICES_CFG="${GPU_ID}"
export PYTHONUNBUFFERED=1

cd "${ROOT}"
echo "[env] ${ENV_FILE}"
echo "[gpu] ${GPU_ID}"
echo "[log] ${LOG}"
nohup bash /data/zyfeng/CellFlow/Script/state_matched/CellFlow_StateMatched_use_env.sh "${ENV_FILE}" > "${LOG}" 2>&1 &
echo "[pid] $!"
echo "[tail] tail -f ${LOG}"
