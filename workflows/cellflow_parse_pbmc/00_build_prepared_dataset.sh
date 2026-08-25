#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804"
STATE_HVG2000="${STATE_HVG2000:-/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad}"
OFFICIAL="${OFFICIAL:-/data/zyfeng/CellFlow/Parse_PBMC/offical_dataset/pbmc_parse.h5ad}"
OUT="${OUT:-/data/zyfeng/CellFlow/Parse_PBMC/protein_hvg2000_cellflow_embeddings/pbmc_protein_hvg2000_cellflow_embeddings.h5ad}"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/cellflow/bin/python}"

mkdir -p "$(dirname "${OUT}")" "${ROOT}/logs" /data/zyfeng/State/tmp /data/zyfeng/State/tmp/matplotlib_cache /data/zyfeng/State/tmp/numba_cache
export TMPDIR="/data/zyfeng/State/tmp"
export MPLCONFIGDIR="/data/zyfeng/State/tmp/matplotlib_cache"
export NUMBA_CACHE_DIR="/data/zyfeng/State/tmp/numba_cache"
export PYTHONUNBUFFERED=1

"${PY}" "${ROOT}/build_protein_hvg2000_cellflow_prepared.py" \
  --state-hvg2000-path "${STATE_HVG2000}" \
  --official-cellflow-path "${OFFICIAL}" \
  --output "${OUT}" \
  --overwrite
