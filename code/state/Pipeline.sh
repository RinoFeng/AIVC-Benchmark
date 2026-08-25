#!/usr/bin/env bash
set -euo pipefail

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

require_file() {
    local path="$1"
    if [[ ! -f "$path" ]]; then
        echo "Required file not found: $path" >&2
        exit 1
    fi
}

require_dir() {
    local path="$1"
    if [[ ! -d "$path" ]]; then
        echo "Required directory not found: $path" >&2
        exit 1
    fi
}

run_step() {
    local enabled="$1"
    shift
    if [[ "$enabled" == "1" ]]; then
        log "RUN $*"
        "$@"
    else
        log "SKIP $*"
    fi
}

write_run_metadata() {
    cat > "$RUN_METADATA_PATH" <<EOF
{
  "model": "${MODEL}",
  "dataset": "${DATASET}",
  "protocol": "${PROTOCOL}",
  "alpha": ${ALPHA_JSON},
  "seed": ${SEED},
  "manifest_path": "${MANIFEST_PATH}",
  "validation_json_path": "${VALIDATION_JSON_PATH}",
  "validation_md_path": "${VALIDATION_MD_PATH}",
  "result_dir": "${RUN_DIR}",
  "split_dir": "${SPLIT_DIR}",
  "state_toml_path": ${STATE_TOML_JSON},
  "context": "${CONTEXT_LABEL}",
  "raw_adata_path": "${RAW_ADATA_PATH}",
  "processed_data_dir": "${STATE_DATASET_DIR}"
}
EOF
}

sanitize_label() {
    local raw="$1"
    local value="${raw//,/__}"
    value="${value// /_}"
    echo "$value"
}

build_split_cmd() {
    local cmd=(
        conda run -n "${CONDA_ENV}"
        python "${SPLIT_SCRIPT}"
        --dataset-name "${DATASET}"
        --metadata-path "${METADATA_PATH}"
        --output-dir "${SPLIT_DIR}"
        --protocol "${PROTOCOL}"
        --context-col "${CONTEXT_COL}"
        --pert-col "${PERT_COL}"
        --control-pert "${CONTROL_PERT}"
        --min-cells-per-combo "${MIN_CELLS_PER_COMBO}"
        --seed "${SEED}"
    )

    if [[ -n "${BATCH_COL}" ]]; then
        cmd+=(--batch-col "${BATCH_COL}")
    fi

    case "${PROTOCOL}" in
        in_distribution)
            cmd+=(--id-contexts "${TARGET_CONTEXT}" --train-frac "${TRAIN_FRAC}" --val-frac "${VAL_FRAC}")
            ;;
        fewshot)
            cmd+=(
                --target-contexts "${TARGET_CONTEXT}"
                --support-frac "${ALPHA}"
                --val-frac "${VAL_FRAC}"
                --state-dataset-dir "${STATE_DATASET_DIR}"
            )
            ;;
        zeroshot)
            cmd+=(--target-contexts "${TARGET_CONTEXT}" --state-dataset-dir "${STATE_DATASET_DIR}")
            if [[ -n "${VAL_CONTEXTS}" ]]; then
                cmd+=(--val-contexts "${VAL_CONTEXTS}")
            fi
            ;;
        perturb_holdout)
            if [[ -n "${HOLDOUT_PERTS}" ]]; then
                cmd+=(--holdout-perts "${HOLDOUT_PERTS}" --val-frac "${VAL_FRAC}")
            else
                cmd+=(--holdout-frac "${HOLDOUT_FRAC}" --val-frac "${VAL_FRAC}")
            fi
            ;;
        *)
            echo "Unsupported protocol: ${PROTOCOL}" >&2
            exit 1
            ;;
    esac

    printf '%q ' "${cmd[@]}"
    echo
}

build_validate_cmd() {
    local cmd=(
        conda run -n "${CONDA_ENV}"
        python "${VALIDATE_SCRIPT}"
        --manifest-path "${MANIFEST_PATH}"
        --output-dir "${VALIDATION_DIR}"
    )
    printf '%q ' "${cmd[@]}"
    echo
}

print_state_cmds() {
    log "State preprocessing command:"
    cat <<EOF
state tx preprocess_train \\
  --adata ${RAW_ADATA_PATH} \\
  --output ${PROCESSED_TRAIN_PATH} \\
  --num_hvgs ${NUM_HVGS}
EOF
    echo

    if [[ "${PROTOCOL}" == "fewshot" || "${PROTOCOL}" == "zeroshot" ]]; then
        log "State train command:"
        cat <<EOF
state tx train \\
  data.kwargs.toml_config_path="${STATE_TOML_PATH}" \\
  data.kwargs.embed_key="${EMBED_KEY}" \\
  data.kwargs.batch_col="${BATCH_COL}" \\
  data.kwargs.pert_col="${PERT_COL}" \\
  data.kwargs.cell_type_key="${CONTEXT_COL}" \\
  data.kwargs.control_pert="${CONTROL_PERT}" \\
  training.max_steps=${TRAIN_MAX_STEPS} \\
  training.batch_size=${TRAIN_BATCH_SIZE} \\
  model.kwargs.cell_set_len=${CELL_SET_LEN} \\
  output_dir="${RUN_PARENT_DIR}" \\
  name="${RUN_NAME}"
EOF
        echo

        log "State predict command:"
        cat <<EOF
state tx predict \\
  --output-dir ${RUN_DIR} \\
  --checkpoint ${PREDICT_CHECKPOINT} \\
  --toml ${STATE_TOML_PATH}
EOF
        echo
    else
        log "Protocol ${PROTOCOL} currently has no direct State TOML mapping."
        log "Split and validation artifacts are ready, but train/predict requires a custom loader or TOML extension."
    fi
}

PROJECT_ROOT="/data/zyfeng/State"
MODEL="state"
DATASET="replogle"
PROTOCOL="fewshot"

# For fewshot/zeroshot: target context, e.g. k562.
# For in_distribution: contexts included in random split.
# For perturb_holdout: use a context label such as all_contexts for directory naming.
TARGET_CONTEXT="k562"
VAL_CONTEXTS=""
ALPHA="0.3"
SEED="42"

CONTROL_PERT="non-targeting"
CONTEXT_COL="cell_line"
PERT_COL="gene"
BATCH_COL="gem_group"
MIN_CELLS_PER_COMBO="20"

TRAIN_FRAC="0.7"
VAL_FRAC="0.1"
HOLDOUT_FRAC="0.2"
HOLDOUT_PERTS=""

CONDA_ENV="state_env"
WANDB_MODE="disabled"

RAW_ADATA_PATH="/data_fast/jony/AIVC/datasets/Replogle_Nadig/replogle.h5ad"
METADATA_PATH="${RAW_ADATA_PATH}"
STATE_DATASET_DIR="/data/zyfeng/State/replogle/data/processed_data"
PROCESSED_TRAIN_PATH="${STATE_DATASET_DIR}/train_data.h5ad"

SPLIT_SCRIPT="${PROJECT_ROOT}/Script/build_split_manifest.py"
VALIDATE_SCRIPT="${PROJECT_ROOT}/Script/validate_split_manifest.py"

RESULTS_ROOT="${PROJECT_ROOT}/results"
SPLITS_ROOT="${PROJECT_ROOT}/splits"

NUM_HVGS="2000"
EMBED_KEY="X_hvg"
TRAIN_MAX_STEPS="200"
TRAIN_BATCH_SIZE="8"
CELL_SET_LEN="256"
PREDICT_CHECKPOINT="final.ckpt"

# Execution switches.
# The script is safe by default: split/validation enabled, State execution disabled.
RUN_SPLIT_BUILD="1"
RUN_SPLIT_VALIDATE="1"
RUN_PREPROCESS="0"
RUN_TRAIN="0"
RUN_PREDICT="0"

CONTEXT_LABEL="$(sanitize_label "${TARGET_CONTEXT}")"
if [[ -z "${CONTEXT_LABEL}" ]]; then
    CONTEXT_LABEL="all_contexts"
fi

if [[ "${PROTOCOL}" == "fewshot" ]]; then
    ALPHA_LABEL="${ALPHA}"
    ALPHA_JSON="${ALPHA}"
else
    ALPHA_LABEL="na"
    ALPHA_JSON="null"
fi

RUN_PARENT_DIR="${RESULTS_ROOT}/${MODEL}/${DATASET}/${PROTOCOL}/${CONTEXT_LABEL}/alpha_${ALPHA_LABEL}"
RUN_NAME="seed_${SEED}"
RUN_DIR="${RUN_PARENT_DIR}/${RUN_NAME}"

SPLIT_DIR="${SPLITS_ROOT}/${DATASET}/${PROTOCOL}/${CONTEXT_LABEL}/alpha_${ALPHA_LABEL}/seed_${SEED}"
VALIDATION_DIR="${SPLIT_DIR}/validation"

MANIFEST_STEM="${DATASET}_${PROTOCOL}_seed${SEED}"
MANIFEST_PATH="${SPLIT_DIR}/${MANIFEST_STEM}_manifest.json"
VALIDATION_JSON_PATH="${VALIDATION_DIR}/${MANIFEST_STEM}_validation.json"
VALIDATION_MD_PATH="${VALIDATION_DIR}/${MANIFEST_STEM}_validation.md"
RUN_METADATA_PATH="${RUN_DIR}/run_metadata.json"

if [[ "${PROTOCOL}" == "fewshot" || "${PROTOCOL}" == "zeroshot" ]]; then
    STATE_TOML_PATH="${SPLIT_DIR}/${MANIFEST_STEM}.toml"
    STATE_TOML_JSON="\"${STATE_TOML_PATH}\""
else
    STATE_TOML_PATH=""
    STATE_TOML_JSON="null"
fi

log "========================================"
log "State Benchmark Pipeline Template"
log "========================================"
log "model=${MODEL}"
log "dataset=${DATASET}"
log "protocol=${PROTOCOL}"
log "context=${CONTEXT_LABEL}"
log "alpha_label=${ALPHA_LABEL}"
log "seed=${SEED}"
log "run_dir=${RUN_DIR}"
log "split_dir=${SPLIT_DIR}"

require_file "${SPLIT_SCRIPT}"
require_file "${VALIDATE_SCRIPT}"
require_file "${RAW_ADATA_PATH}"

mkdir -p "${RUN_DIR}" "${SPLIT_DIR}" "${VALIDATION_DIR}" "${RUN_PARENT_DIR}"
require_dir "${STATE_DATASET_DIR}"

SPLIT_CMD="$(build_split_cmd)"
VALIDATE_CMD="$(build_validate_cmd)"

log "Build split command:"
echo "${SPLIT_CMD}"
if [[ "${RUN_SPLIT_BUILD}" == "1" ]]; then
    eval "${SPLIT_CMD}"
fi

require_file "${MANIFEST_PATH}"

log "Validate split command:"
echo "${VALIDATE_CMD}"
if [[ "${RUN_SPLIT_VALIDATE}" == "1" ]]; then
    eval "${VALIDATE_CMD}"
fi

if [[ "${RUN_SPLIT_VALIDATE}" == "1" ]]; then
    require_file "${VALIDATION_JSON_PATH}"
fi

write_run_metadata
log "Wrote run metadata: ${RUN_METADATA_PATH}"

eval "$(conda shell.bash hook)"
conda activate "${CONDA_ENV}"
export WANDB_MODE="${WANDB_MODE}"

print_state_cmds

if [[ "${PROTOCOL}" != "fewshot" && "${PROTOCOL}" != "zeroshot" ]]; then
    log "Skipping State preprocess/train/predict execution for protocol ${PROTOCOL}."
    exit 0
fi

if [[ "${RUN_PREPROCESS}" == "1" ]]; then
    log "Running State preprocess step"
    state tx preprocess_train \
      --adata "${RAW_ADATA_PATH}" \
      --output "${PROCESSED_TRAIN_PATH}" \
      --num_hvgs "${NUM_HVGS}"
fi

if [[ "${RUN_TRAIN}" == "1" ]]; then
    log "Running State train step"
    state tx train \
      data.kwargs.toml_config_path="${STATE_TOML_PATH}" \
      data.kwargs.embed_key="${EMBED_KEY}" \
      data.kwargs.batch_col="${BATCH_COL}" \
      data.kwargs.pert_col="${PERT_COL}" \
      data.kwargs.cell_type_key="${CONTEXT_COL}" \
      data.kwargs.control_pert="${CONTROL_PERT}" \
      training.max_steps="${TRAIN_MAX_STEPS}" \
      training.batch_size="${TRAIN_BATCH_SIZE}" \
      model.kwargs.cell_set_len="${CELL_SET_LEN}" \
      output_dir="${RUN_PARENT_DIR}" \
      name="${RUN_NAME}"
fi

if [[ "${RUN_PREDICT}" == "1" ]]; then
    log "Running State predict step"
    state tx predict \
      --output-dir "${RUN_DIR}" \
      --checkpoint "${PREDICT_CHECKPOINT}" \
      --toml "${STATE_TOML_PATH}"
fi

log "Pipeline definition complete."
