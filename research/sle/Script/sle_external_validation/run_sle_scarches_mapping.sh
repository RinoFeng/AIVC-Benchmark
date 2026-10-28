#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=/data/zyfeng/State/Script/sle_external_validation
PYTHON=${PYTHON:-/data/zyfeng/conda_envs/scvi_env/bin/python}
ROOT=${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/sle_scarches_mapping_20260922}
REFERENCE_ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922/models
REFERENCE_ADATA=/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922/data/parse_response_retention_balanced.h5ad
REFERENCE_META=${REFERENCE_ROOT}/latent_cell_metadata.tsv.gz
SLE_SOURCE=/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad
QUERY_ADATA=${ROOT}/data/sle_six_celltypes_raw_counts_query.h5ad
STAGE=${STAGE:-all}
GPU_ID=${GPU_ID:-2}
BRANCHES=${BRANCHES:-scvi_64,scanvi_30,scanvi_128}
EPOCHS=${EPOCHS:-60}
BATCH_SIZE=${BATCH_SIZE:-2048}
MAX_CELLS_PER_STRATUM=${MAX_CELLS_PER_STRATUM:-500}

mkdir -p "${ROOT}/logs" "${ROOT}/data" "${ROOT}/mapping" "${ROOT}/evaluation" "${ROOT}/.mplconfig"
export MPLCONFIGDIR="${ROOT}/.mplconfig"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-16}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-16}
RUN_LOG="${ROOT}/logs/scarches_mapping.${STAGE}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$RUN_LOG") 2>&1
trap 'rc=$?; echo "[$(date "+%F %T")] EXIT status=$rc stage=$STAGE log=$RUN_LOG"; exit $rc' EXIT

echo "[$(date '+%F %T')] START stage=$STAGE root=$ROOT gpu=$GPU_ID branches=$BRANCHES"

if [[ "$STAGE" == all || "$STAGE" == prepare ]]; then
  PREP_FORCE=()
  [[ "${FORCE_PREP:-0}" == 1 ]] && PREP_FORCE=(--force)
  "$PYTHON" -u "$SCRIPT_DIR/prepare_sle_scarches_query.py" \
    --sle-h5ad "$SLE_SOURCE" \
    --reference-adata "$REFERENCE_ADATA" \
    --output "$QUERY_ADATA" \
    --max-cells-per-donor-state-celltype "$MAX_CELLS_PER_STRATUM" \
    --block-rows "${BLOCK_ROWS:-4096}" \
    "${PREP_FORCE[@]}"
fi

if [[ "$STAGE" == all || "$STAGE" == map ]]; then
  MAP_FORCE=()
  [[ "${FORCE_MAP:-0}" == 1 ]] && MAP_FORCE=(--force)
  CUDA_VISIBLE_DEVICES="$GPU_ID" "$PYTHON" -u "$SCRIPT_DIR/run_sle_scarches_query_mapping.py" \
    --query-adata "$QUERY_ADATA" \
    --reference-root "$REFERENCE_ROOT" \
    --outdir "$ROOT/mapping" \
    --branches "$BRANCHES" \
    --epochs "$EPOCHS" \
    --batch-size "$BATCH_SIZE" \
    --accelerator gpu \
    --devices 1 \
    "${MAP_FORCE[@]}"
fi

if [[ "$STAGE" == all || "$STAGE" == evaluate ]]; then
  "$PYTHON" -u "$SCRIPT_DIR/evaluate_plot_sle_scarches_mapping.py" \
    --mapping-root "$ROOT/mapping" \
    --reference-root "$REFERENCE_ROOT" \
    --reference-metadata "$REFERENCE_META" \
    --query-adata "$QUERY_ADATA" \
    --outdir "$ROOT/evaluation" \
    --qc-cap "${QC_CAP:-256}" \
    --umap-cap "${UMAP_CAP:-100}" \
    --plot-cap "${PLOT_CAP:-50}"
fi

echo "[$(date '+%F %T')] COMPLETE stage=$STAGE root=$ROOT"
