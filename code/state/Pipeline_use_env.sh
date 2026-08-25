#!/usr/bin/env bash
set -euo pipefail

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

require_file() {
    local path="$1"
    [[ -f "$path" ]] || die "Required file not found: $path"
}

require_dir() {
    local path="$1"
    [[ -d "$path" ]] || die "Required directory not found: $path"
}

ensure_dir() {
    local path="$1"
    if [[ -d "$path" ]]; then
        log "Directory exists: $path"
    else
        log "Directory not found, creating with mkdir -p: $path"
        mkdir -p "$path"
    fi
}

require_var() {
    local name="$1"
    if [[ -z "${!name:-}" ]]; then
        die "Required variable is not set: ${name}"
    fi
}

sanitize_label() {
    local raw="$1"
    local value="${raw//,/__}"
    value="${value// /_}"
    echo "$value"
}

usage() {
    cat <<'EOF'
Usage:
  bash /data/zyfeng/State/Script/Pipeline_use_env.sh /path/to/pipeline.env

The env file is a shell-compatible variable file. See:
  /data/zyfeng/State/Script/pipeline_env_template.env
  /data/zyfeng/State/Script/Pipeline_use_env.md
EOF
}

load_env() {
    local env_path="$1"
    require_file "$env_path"
    log "Loading env file: $env_path"
    # shellcheck disable=SC1090
    source "$env_path"
}

set_defaults() {
    PROJECT_ROOT="${PROJECT_ROOT:-/data/zyfeng/State}"
    MODEL="${MODEL:-state}"
    CONDA_ENV="${CONDA_ENV:-state_env}"
    WANDB_MODE="${WANDB_MODE:-disabled}"
    NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${PROJECT_ROOT}/tmp/numba_cache}"
    MPLCONFIGDIR="${MPLCONFIGDIR:-${PROJECT_ROOT}/tmp/matplotlib_cache}"

    METADATA_PATH="${METADATA_PATH:-${RAW_ADATA_PATH:-}}"

    SPLIT_SCRIPT="${SPLIT_SCRIPT:-${PROJECT_ROOT}/Script/build_split_manifest.py}"
    VALIDATE_SCRIPT="${VALIDATE_SCRIPT:-${PROJECT_ROOT}/Script/validate_split_manifest.py}"

    RESULTS_ROOT="${RESULTS_ROOT:-${PROJECT_ROOT}/results}"
    SPLITS_ROOT="${SPLITS_ROOT:-${PROJECT_ROOT}/splits}"

    NUM_HVGS="${NUM_HVGS:-2000}"
    EMBED_KEY="${EMBED_KEY:-X_hvg}"
    OUTPUT_SPACE="${OUTPUT_SPACE:-gene}"
    DATA_NUM_WORKERS="${DATA_NUM_WORKERS:-4}"
    TRAIN_MAX_STEPS="${TRAIN_MAX_STEPS:-200}"
    TRAIN_CKPT_EVERY_N_STEPS="${TRAIN_CKPT_EVERY_N_STEPS:-2000}"
    TRAIN_BATCH_SIZE="${TRAIN_BATCH_SIZE:-8}"
    TRAIN_LR="${TRAIN_LR:-1e-3}"
    CELL_SET_LEN="${CELL_SET_LEN:-256}"
    MODEL_HIDDEN_DIM="${MODEL_HIDDEN_DIM:-}"
    MODEL_BATCH_ENCODER="${MODEL_BATCH_ENCODER:-}"
    STATE_TRAIN_EXTRA_ARGS="${STATE_TRAIN_EXTRA_ARGS:-}"
    STATE_PYTHONPATH="${STATE_PYTHONPATH:-${PROJECT_ROOT}/git_clone/state/src}"
    MODEL_CONFIG_NAME="${MODEL_CONFIG_NAME:-${MODEL}}"
    WANDB_TAGS="${WANDB_TAGS:-}"
    PREDICT_CHECKPOINT="${PREDICT_CHECKPOINT:-final.ckpt}"
    RUN_TAG="${RUN_TAG:-}"

    MIN_CELLS_PER_COMBO="${MIN_CELLS_PER_COMBO:-20}"
    TRAIN_FRAC="${TRAIN_FRAC:-0.7}"
    VAL_FRAC="${VAL_FRAC:-0.1}"
    HOLDOUT_FRAC="${HOLDOUT_FRAC:-0.2}"
    HOLDOUT_PERTS="${HOLDOUT_PERTS:-}"
    VAL_CONTEXTS="${VAL_CONTEXTS:-}"

    RUN_SPLIT_BUILD="${RUN_SPLIT_BUILD:-1}"
    RUN_SPLIT_VALIDATE="${RUN_SPLIT_VALIDATE:-1}"
    RUN_PREPROCESS="${RUN_PREPROCESS:-0}"
    RUN_TRAIN="${RUN_TRAIN:-0}"
    RUN_PREDICT="${RUN_PREDICT:-0}"
}

validate_common_config() {
    require_var PROJECT_ROOT
    require_var MODEL
    require_var DATASET
    require_var PROTOCOL
    require_var RAW_ADATA_PATH
    require_var METADATA_PATH
    require_var STATE_DATASET_DIR
    require_var CONTEXT_COL
    require_var PERT_COL
    require_var CONTROL_PERT
    require_var SEED

    require_file "$RAW_ADATA_PATH"
    require_file "$SPLIT_SCRIPT"
    require_file "$VALIDATE_SCRIPT"
    ensure_dir "$STATE_DATASET_DIR"
    ensure_dir "$NUMBA_CACHE_DIR"
    ensure_dir "$MPLCONFIGDIR"

    case "$PROTOCOL" in
        in_distribution)
            require_var TARGET_CONTEXT
            ;;
        fewshot)
            require_var TARGET_CONTEXT
            require_var ALPHA
            ;;
        zeroshot)
            require_var TARGET_CONTEXT
            ;;
        perturb_holdout)
            if [[ -z "${HOLDOUT_PERTS}" && -z "${HOLDOUT_FRAC}" ]]; then
                die "For perturb_holdout, set HOLDOUT_PERTS or HOLDOUT_FRAC"
            fi
            ;;
        *)
            die "Unsupported PROTOCOL: $PROTOCOL"
            ;;
    esac

    if [[ -z "${TARGET_CONTEXT:-}" ]]; then
        CONTEXT_LABEL="all_contexts"
    else
        CONTEXT_LABEL="$(sanitize_label "${TARGET_CONTEXT}")"
    fi

    if [[ "$PROTOCOL" == "fewshot" ]]; then
        ALPHA_LABEL="${ALPHA}"
        ALPHA_JSON="${ALPHA}"
    else
        ALPHA_LABEL="na"
        ALPHA_JSON="null"
    fi
}

build_paths() {
    local base_seed_dir
    base_seed_dir="${RESULTS_ROOT}/${MODEL}/${DATASET}/${PROTOCOL}/${CONTEXT_LABEL}/alpha_${ALPHA_LABEL}/seed_${SEED}"
    if [[ -n "${RUN_TAG}" ]]; then
        RUN_PARENT_DIR="${base_seed_dir}"
        RUN_NAME="${RUN_TAG}"
        RUN_DIR="${RUN_PARENT_DIR}/${RUN_NAME}"
    else
        RUN_PARENT_DIR="${RESULTS_ROOT}/${MODEL}/${DATASET}/${PROTOCOL}/${CONTEXT_LABEL}/alpha_${ALPHA_LABEL}"
        RUN_NAME="seed_${SEED}"
        RUN_DIR="${RUN_PARENT_DIR}/${RUN_NAME}"
    fi

    SPLIT_DIR="${SPLITS_ROOT}/${DATASET}/${PROTOCOL}/${CONTEXT_LABEL}/alpha_${ALPHA_LABEL}/seed_${SEED}"
    VALIDATION_DIR="${SPLIT_DIR}/validation"

    MANIFEST_STEM="${DATASET}_${PROTOCOL}_seed${SEED}"
    MANIFEST_PATH="${SPLIT_DIR}/${MANIFEST_STEM}_manifest.json"
    VALIDATION_JSON_PATH="${VALIDATION_DIR}/${MANIFEST_STEM}_validation.json"
    VALIDATION_MD_PATH="${VALIDATION_DIR}/${MANIFEST_STEM}_validation.md"
    RUN_METADATA_PATH="${RUN_DIR}/run_metadata.json"
    PROCESSED_TRAIN_PATH="${STATE_DATASET_DIR}/train_data.h5ad"

    if [[ "$PROTOCOL" == "fewshot" || "$PROTOCOL" == "zeroshot" ]]; then
        STATE_TOML_PATH="${SPLIT_DIR}/${MANIFEST_STEM}.toml"
        STATE_TOML_JSON="\"${STATE_TOML_PATH}\""
    else
        STATE_TOML_PATH=""
        STATE_TOML_JSON="null"
    fi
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

    if [[ -n "${BATCH_COL:-}" ]]; then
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

build_state_train_cmd() {
    local cmd=(
        python -m state tx train
        "data.kwargs.toml_config_path=${STATE_TOML_PATH}"
        "data.kwargs.num_workers=${DATA_NUM_WORKERS}"
        "data.kwargs.embed_key=${EMBED_KEY}"
        "data.kwargs.output_space=${OUTPUT_SPACE}"
        "data.kwargs.pert_col=${PERT_COL}"
        "data.kwargs.cell_type_key=${CONTEXT_COL}"
        "data.kwargs.control_pert=${CONTROL_PERT}"
        "training.max_steps=${TRAIN_MAX_STEPS}"
        "training.ckpt_every_n_steps=${TRAIN_CKPT_EVERY_N_STEPS}"
        "training.batch_size=${TRAIN_BATCH_SIZE}"
        "training.lr=${TRAIN_LR}"
        "model.kwargs.cell_set_len=${CELL_SET_LEN}"
        "model=${MODEL_CONFIG_NAME}"
        "output_dir=${RUN_PARENT_DIR}"
        "name=${RUN_NAME}"
    )

    if [[ -n "${BATCH_COL:-}" ]]; then
        cmd+=("data.kwargs.batch_col=${BATCH_COL}")
    fi
    if [[ -n "${MODEL_HIDDEN_DIM:-}" ]]; then
        cmd+=("model.kwargs.hidden_dim=${MODEL_HIDDEN_DIM}")
    fi
    if [[ -n "${MODEL_BATCH_ENCODER:-}" ]]; then
        cmd+=("model.kwargs.batch_encoder=${MODEL_BATCH_ENCODER}")
    fi
    if [[ -n "${WANDB_TAGS:-}" ]]; then
        cmd+=("wandb.tags=${WANDB_TAGS}")
    fi
    if [[ -n "${STATE_TRAIN_EXTRA_ARGS:-}" ]]; then
        # Intentionally allow additional raw Hydra-style overrides from env files.
        # shellcheck disable=SC2206
        local extra_args=( ${STATE_TRAIN_EXTRA_ARGS} )
        cmd+=("${extra_args[@]}")
    fi

    printf '%q ' "${cmd[@]}"
    echo
}

build_state_predict_cmd() {
    local cmd=(
        python -m state tx predict
        --output-dir "${RUN_DIR}"
        --checkpoint "${PREDICT_CHECKPOINT}"
        --toml "${STATE_TOML_PATH}"
    )
    printf '%q ' "${cmd[@]}"
    echo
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
  "run_tag": "${RUN_TAG}",
  "raw_adata_path": "${RAW_ADATA_PATH}",
  "processed_data_dir": "${STATE_DATASET_DIR}",
  "state_pythonpath": "${STATE_PYTHONPATH}",
  "config_env_path": "${ENV_PATH}",
  "state_hparams": {
    "model_config_name": "${MODEL_CONFIG_NAME}",
    "num_hvgs": "${NUM_HVGS}",
    "embed_key": "${EMBED_KEY}",
    "output_space": "${OUTPUT_SPACE}",
    "data_num_workers": "${DATA_NUM_WORKERS}",
    "train_max_steps": "${TRAIN_MAX_STEPS}",
    "train_ckpt_every_n_steps": "${TRAIN_CKPT_EVERY_N_STEPS}",
    "train_batch_size": "${TRAIN_BATCH_SIZE}",
    "train_lr": "${TRAIN_LR}",
    "cell_set_len": "${CELL_SET_LEN}",
    "model_hidden_dim": "${MODEL_HIDDEN_DIM}",
    "model_batch_encoder": "${MODEL_BATCH_ENCODER}",
    "state_train_extra_args": "${STATE_TRAIN_EXTRA_ARGS}",
    "wandb_tags": "${WANDB_TAGS}"
  }
}
EOF
}

print_state_cmds() {
    log "State preprocessing command:"
    cat <<EOF
PYTHONPATH=${STATE_PYTHONPATH} python -m state tx preprocess_train \\
  --adata ${RAW_ADATA_PATH} \\
  --output ${PROCESSED_TRAIN_PATH} \\
  --num_hvgs ${NUM_HVGS}
EOF
    echo

    if [[ "${PROTOCOL}" == "fewshot" || "${PROTOCOL}" == "zeroshot" ]]; then
        log "State train command:"
        build_state_train_cmd
        echo

        log "State predict command:"
        build_state_predict_cmd
        echo
    else
        log "Protocol ${PROTOCOL} currently has no direct State TOML mapping."
        log "Split and validation artifacts are ready, but train/predict requires a custom loader or TOML extension."
    fi
}

run_state_steps_if_enabled() {
    eval "$(conda shell.bash hook)"
    conda activate "${CONDA_ENV}"
    export WANDB_MODE="${WANDB_MODE}"
    export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR}"
    export MPLCONFIGDIR="${MPLCONFIGDIR}"
    if [[ -d "${STATE_PYTHONPATH}" ]]; then
        export PYTHONPATH="${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
        log "Using State source via PYTHONPATH=${STATE_PYTHONPATH}"
    else
        log "STATE_PYTHONPATH not found, relying on env installation: ${STATE_PYTHONPATH}"
    fi

    if [[ "${PROTOCOL}" != "fewshot" && "${PROTOCOL}" != "zeroshot" ]]; then
        log "Skipping State preprocess/train/predict execution for protocol ${PROTOCOL}."
        return
    fi

    if [[ "${RUN_PREPROCESS}" == "1" ]]; then
        log "Running State preprocess step"
        python -m state tx preprocess_train \
          --adata "${RAW_ADATA_PATH}" \
          --output "${PROCESSED_TRAIN_PATH}" \
          --num_hvgs "${NUM_HVGS}"
    fi

    if [[ "${RUN_TRAIN}" == "1" ]]; then
        log "Running State train step"
        eval "$(build_state_train_cmd)"
    fi

    if [[ "${RUN_PREDICT}" == "1" ]]; then
        log "Running State predict step"
        eval "$(build_state_predict_cmd)"
    fi
}

main() {
    if [[ $# -ne 1 ]]; then
        usage
        exit 1
    fi

    ENV_PATH="$(python - <<'PY' "$1"
import os, sys
print(os.path.abspath(sys.argv[1]))
PY
)"

    load_env "${ENV_PATH}"
    set_defaults
    validate_common_config
    build_paths

    log "========================================"
    log "State Benchmark Env Pipeline"
    log "========================================"
    log "env=${ENV_PATH}"
    log "model=${MODEL}"
    log "dataset=${DATASET}"
    log "protocol=${PROTOCOL}"
    log "context=${CONTEXT_LABEL}"
    log "alpha_label=${ALPHA_LABEL}"
    log "seed=${SEED}"
    log "run_dir=${RUN_DIR}"
    log "split_dir=${SPLIT_DIR}"
    log "numba_cache_dir=${NUMBA_CACHE_DIR}"
    log "mplconfigdir=${MPLCONFIGDIR}"

    mkdir -p "${RUN_DIR}" "${SPLIT_DIR}" "${VALIDATION_DIR}" "${RUN_PARENT_DIR}"

    local split_cmd validate_cmd
    split_cmd="$(build_split_cmd)"
    validate_cmd="$(build_validate_cmd)"

    log "Build split command:"
    echo "${split_cmd}"
    if [[ "${RUN_SPLIT_BUILD}" == "1" ]]; then
        eval "${split_cmd}"
    fi

    require_file "${MANIFEST_PATH}"

    log "Validate split command:"
    echo "${validate_cmd}"
    if [[ "${RUN_SPLIT_VALIDATE}" == "1" ]]; then
        eval "${validate_cmd}"
        require_file "${VALIDATION_JSON_PATH}"
    fi

    write_run_metadata
    log "Wrote run metadata: ${RUN_METADATA_PATH}"

    print_state_cmds
    run_state_steps_if_enabled

    log "Pipeline definition complete."
}

main "$@"
