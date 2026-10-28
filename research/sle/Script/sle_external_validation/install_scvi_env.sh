#!/usr/bin/env bash
set -euo pipefail

ENV_DIR="${SCVI_ENV:-/data/zyfeng/conda_envs/scvi_env}"
CUDA_EXTRA="${CUDA_EXTRA:-cuda13}"
SCVI_VERSION="${SCVI_VERSION:-1.5.1}"
LOG_DIR="/data/zyfeng/State/Script/sle_external_validation/logs"
mkdir -p "$LOG_DIR"
LOG="$LOG_DIR/install_scvi_env.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1

echo "[$(date '+%F %T')] environment=$ENV_DIR scvi_tools=$SCVI_VERSION extra=$CUDA_EXTRA"
if [[ ! -x "$ENV_DIR/bin/python" ]]; then
  /home/ziyao_feng/miniforge3/bin/mamba create -y -p "$ENV_DIR" python=3.12 pip
fi
"$ENV_DIR/bin/python" -m pip install --upgrade pip
"$ENV_DIR/bin/python" -m pip install --upgrade "scvi-tools[$CUDA_EXTRA]==$SCVI_VERSION"

MPLCONFIGDIR=/tmp/mpl "$ENV_DIR/bin/python" - <<'PY'
import importlib.metadata as md
import anndata
import scanpy
import scvi
import torch

print("scvi-tools", md.version("scvi-tools"))
print("torch", torch.__version__)
print("anndata", anndata.__version__)
print("scanpy", scanpy.__version__)
print("torch CUDA", torch.version.cuda)
print("CUDA available", torch.cuda.is_available())
print("CUDA device count", torch.cuda.device_count())
PY
echo "[$(date '+%F %T')] COMPLETE log=$LOG"
