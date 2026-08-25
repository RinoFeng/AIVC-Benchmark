#!/usr/bin/env bash
set -euo pipefail

TASK="${1:?Usage: bash 01_run_one_train_predict_full.sh <donor|celltype> <gpu_id>}"
GPU_ID="${2:?Usage: bash 01_run_one_train_predict_full.sh <donor|celltype> <gpu_id>}"

ROOT="/data/zyfeng/State"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
STATE_PYTHONPATH="${STATE_PYTHONPATH:-${ROOT}/git_clone/state/src}"
SAFE_CONSECUTIVE_FALLBACK="${SAFE_CONSECUTIVE_FALLBACK:-1}"
SAFE_CONSECUTIVE_PATCH_DIR="${SAFE_CONSECUTIVE_PATCH_DIR:-${ROOT}/Script/patches/cell_load_safe_consecutive}"
if [[ "${SAFE_CONSECUTIVE_FALLBACK}" == "1" ]]; then
  export CELL_LOAD_SAFE_CONSECUTIVE_FALLBACK=1
  export PYTHONPATH="${SAFE_CONSECUTIVE_PATCH_DIR}:${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
else
  export PYTHONPATH="${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
fi
export WANDB_MODE="${WANDB_MODE:-disabled}"
export TMPDIR="${ROOT}/tmp"
export NUMBA_CACHE_DIR="${ROOT}/tmp/numba_cache"
export MPLCONFIGDIR="${ROOT}/tmp/matplotlib_cache"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

SEED="${SEED:-42}"
TRAIN_MAX_STEPS="${TRAIN_MAX_STEPS:-150000}"
TRAIN_CKPT_EVERY_N_STEPS="${TRAIN_CKPT_EVERY_N_STEPS:-5000}"
TRAIN_VAL_FREQ="${TRAIN_VAL_FREQ:-5000}"
TRAIN_BATCH_SIZE="${TRAIN_BATCH_SIZE:-32}"
TRAIN_LR="${TRAIN_LR:-3e-4}"
CELL_SET_LEN="${CELL_SET_LEN:-512}"
DATA_NUM_WORKERS="${DATA_NUM_WORKERS:-16}"
VAL_SUBSAMPLE_FRACTION="${VAL_SUBSAMPLE_FRACTION:-0.02}"
RUN_PREDICT="${RUN_PREDICT:-0}"
PREDICT_PROFILE="${PREDICT_PROFILE:-full}"
PREDICT_PSEUDOBULK="${PREDICT_PSEUDOBULK:-0}"
PREDICT_SKIP_ADATAS="${PREDICT_SKIP_ADATAS:-0}"
PREDICT_SHARED_ONLY="${PREDICT_SHARED_ONLY:-0}"

DATA_ROOT="${ROOT}/Parse_PBMC/data/context_zeroshot_protein_hvg2000_20260804/st_se_sorted"
SPLIT_ROOT="${ROOT}/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se"
RESULT_ROOT="${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se"

case "${TASK}" in
  donor)
    TASK_NAME="donor8_train1_val3_test_zeroshot"
    DATASET_NAME="parse_pbmc_st_se_protein_donor8_train1_val3_test_zeroshot"
    CONTEXT_COL="donor"
    BATCH_COL="cell_type"
    DEFAULT_USE_CONSECUTIVE_LOADING="true"
    RUN_TAG="donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k"
    ;;
  celltype)
    TASK_NAME="celltype13_train1_val4_test_zeroshot"
    DATASET_NAME="parse_pbmc_st_se_protein_celltype13_train1_val4_test_zeroshot"
    CONTEXT_COL="cell_type"
    BATCH_COL="donor"
    DEFAULT_USE_CONSECUTIVE_LOADING="true"
    RUN_TAG="celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k"
    ;;
  *)
    echo "[error] TASK must be donor or celltype, got: ${TASK}" >&2
    exit 1
    ;;
esac

USE_CONSECUTIVE_LOADING="${USE_CONSECUTIVE_LOADING:-${DEFAULT_USE_CONSECUTIVE_LOADING}}"

STATE_DATASET_DIR="${DATA_ROOT}/${TASK_NAME}"
STATE_TOML_PATH="${SPLIT_ROOT}/${TASK_NAME}/seed_${SEED}/${DATASET_NAME}_seed${SEED}.toml"
RUN_PARENT_DIR="${RESULT_ROOT}/${TASK_NAME}/seed_${SEED}"
RUN_DIR="${RUN_PARENT_DIR}/${RUN_TAG}"
mkdir -p "${RUN_PARENT_DIR}" "${RUN_DIR}"

[[ -e "${STATE_DATASET_DIR}/train_data.h5ad" ]] || { echo "[error] missing sorted h5ad: ${STATE_DATASET_DIR}/train_data.h5ad" >&2; exit 1; }
[[ -f "${STATE_TOML_PATH}" ]] || { echo "[error] missing TOML: ${STATE_TOML_PATH}" >&2; exit 1; }

cat > "${RUN_DIR}/run_request_metadata.json" <<JSON
{
  "model_variant": "State ST+SE",
  "gene_space": "SE protein gene-space",
  "embed_key": "X_state",
  "output_space": "all",
  "task": "${TASK}",
  "task_name": "${TASK_NAME}",
  "dataset_name": "${DATASET_NAME}",
  "state_dataset_dir": "${STATE_DATASET_DIR}",
  "toml": "${STATE_TOML_PATH}",
  "seed": ${SEED},
  "train_max_steps": ${TRAIN_MAX_STEPS},
  "predict_profile": "${PREDICT_PROFILE}",
  "use_consecutive_loading": "${USE_CONSECUTIVE_LOADING}",
  "safe_consecutive_fallback": "${SAFE_CONSECUTIVE_FALLBACK}",
  "safe_consecutive_patch_dir": "${SAFE_CONSECUTIVE_PATCH_DIR}",
  "run_predict_after_train": ${RUN_PREDICT},
  "full_cell_eval": false,
  "warning": "Full single-cell cell-eval over protein gene-space can generate very large adata_pred/adata_real files."
}
JSON

train_cmd=(
  "${PY}" -m state tx train
  "data.kwargs.toml_config_path=${STATE_TOML_PATH}"
  "data.kwargs.num_workers=${DATA_NUM_WORKERS}"
  "data.kwargs.embed_key=X_state"
  "data.kwargs.output_space=all"
  "data.kwargs.batch_col=${BATCH_COL}"
  "data.kwargs.pert_col=cytokine"
  "data.kwargs.cell_type_key=${CONTEXT_COL}"
  "data.kwargs.control_pert=PBS"
  "data.kwargs.val_subsample_fraction=${VAL_SUBSAMPLE_FRACTION}"
  "data.kwargs.use_consecutive_loading=${USE_CONSECUTIVE_LOADING}"
  "training.max_steps=${TRAIN_MAX_STEPS}"
  "training.ckpt_every_n_steps=${TRAIN_CKPT_EVERY_N_STEPS}"
  "training.batch_size=${TRAIN_BATCH_SIZE}"
  "training.lr=${TRAIN_LR}"
  "model.kwargs.cell_set_len=${CELL_SET_LEN}"
  "model.kwargs.hidden_dim=768"
  "model.kwargs.batch_encoder=true"
  "model=state"
  "training.val_freq=${TRAIN_VAL_FREQ}"
  "model.kwargs.n_encoder_layers=4"
  "model.kwargs.n_decoder_layers=4"
  "model.kwargs.transformer_backbone_key=llama"
  "model.kwargs.transformer_backbone_kwargs.num_attention_heads=12"
  "output_dir=${RUN_PARENT_DIR}"
  "name=${RUN_TAG}"
)

echo "[$(date '+%F %T')] [train] task=${TASK} gpu=${GPU_ID}"
echo "[run_dir] ${RUN_DIR}"
CUDA_VISIBLE_DEVICES="${GPU_ID}" "${train_cmd[@]}"

if [[ "${RUN_PREDICT}" != "1" ]]; then
  echo "[$(date '+%F %T')] [done] ${TASK} training finished; RUN_PREDICT=${RUN_PREDICT}, skip predict/cell-eval"
  exit 0
fi

checkpoint="best.ckpt"
if [[ ! -f "${RUN_DIR}/checkpoints/best.ckpt" ]]; then
  if [[ -f "${RUN_DIR}/checkpoints/final.ckpt" ]]; then
    checkpoint="final.ckpt"
  else
    checkpoint="last.ckpt"
  fi
fi

predict_cmd=(
  "${PY}" -m state tx predict
  --output-dir "${RUN_DIR}"
  --checkpoint "${checkpoint}"
  --toml "${STATE_TOML_PATH}"
  --profile "${PREDICT_PROFILE}"
)
[[ "${PREDICT_PSEUDOBULK}" == "1" ]] && predict_cmd+=(--pseudobulk)
[[ "${PREDICT_SKIP_ADATAS}" == "1" ]] && predict_cmd+=(--skip-adatas)
[[ "${PREDICT_SHARED_ONLY}" == "1" ]] && predict_cmd+=(--shared-only)

echo "[$(date '+%F %T')] [predict] task=${TASK} checkpoint=${checkpoint} profile=${PREDICT_PROFILE}"
CUDA_VISIBLE_DEVICES="${GPU_ID}" "${predict_cmd[@]}"
echo "[$(date '+%F %T')] [done] ${TASK}"
