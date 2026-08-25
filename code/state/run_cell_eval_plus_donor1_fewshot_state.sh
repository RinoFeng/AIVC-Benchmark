#!/usr/bin/env bash
set -euo pipefail

export TMPDIR="/data/zyfeng/State/tmp"
export MPLCONFIGDIR="/data/zyfeng/State/tmp/matplotlib_cache"
export NUMBA_CACHE_DIR="/data/zyfeng/State/tmp/numba_cache"
mkdir -p "${TMPDIR}" "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}"

PYTHON="/home/ziyao_feng/miniforge3/envs/state_env/bin/python"
SCRIPT="/data/zyfeng/State/Script/compute_cell_eval_plus_distribution_metrics.py"
EVAL_DIR="/data/zyfeng/State/results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/eval_best.ckpt"
OUT_DIR="/data/zyfeng/State/results/summary/cell_eval_plus_distribution/donor1_fewshot_state_st_hvg_eval_best"

"${PYTHON}" "${SCRIPT}" \
  --adata-pred "${EVAL_DIR}/adata_pred.h5ad" \
  --adata-real "${EVAL_DIR}/adata_real.h5ad" \
  --outdir "${OUT_DIR}" \
  --pert-col cytokine \
  --control-pert PBS \
  --group-cols cytokine \
  --pca-reference real_control \
  --n-pcs "${N_PCS:-50}" \
  --max-pca-fit-cells "${MAX_PCA_FIT_CELLS:-50000}" \
  --max-cells-per-group "${MAX_CELLS_PER_GROUP:-1000}" \
  --min-cells-per-group "${MIN_CELLS_PER_GROUP:-50}" \
  --mmd-subsample "${MMD_SUBSAMPLE:-1000}" \
  --n-sliced-projections "${N_SLICED_PROJECTIONS:-128}" \
  --n-clusters "${N_CLUSTERS:-10}" \
  --seed "${SEED:-42}"
