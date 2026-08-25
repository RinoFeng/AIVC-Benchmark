#!/usr/bin/env bash
set -euo pipefail

# Run full cell-eval for each split State ST+SE celltype pair.
# Example:
#   THREADS=16 PARALLEL_JOBS=2 bash run_cell_eval_st_se_celltype_split_full.sh

ROOT="/data/zyfeng/State"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/cell-eval}"
STATE_PYTHONPATH="${STATE_PYTHONPATH:-${ROOT}/git_clone/state/src}"
export PYTHONPATH="${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
export PYTHONUNBUFFERED=1
export TMPDIR="${TMPDIR:-${ROOT}/tmp_cell_eval_st_se_celltype_split}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

THREADS="${THREADS:-16}"
PARALLEL_JOBS="${PARALLEL_JOBS:-1}"
PROFILE="${PROFILE:-full}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"

BASE_DIR="${BASE_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
SPLIT_ROOT="${SPLIT_ROOT:-${BASE_DIR}/split_by_cell_type_for_cell_eval}"
OUT_BASE="${OUT_BASE:-${SPLIT_ROOT}/cell_eval_${PROFILE}_by_cell_type}"
LOG_DIR="${LOG_DIR:-${OUT_BASE}/logs}"
mkdir -p "${OUT_BASE}" "${LOG_DIR}"

LABELS=(B_Intermediate_Memory CD4_Memory CD14_Mono pDC)

echo "[$(date '+%F %T')] cell-eval State ST+SE split celltype"
echo "[split_root] ${SPLIT_ROOT}"
echo "[out_base] ${OUT_BASE}"
echo "[threads] ${THREADS} parallel_jobs=${PARALLEL_JOBS} profile=${PROFILE}"
df -h /data /data_fast || true

run_one() {
  local label="$1"
  local pair_dir="${SPLIT_ROOT}/${label}"
  local pred="${pair_dir}/adata_pred.h5ad"
  local real="${pair_dir}/adata_real.h5ad"
  local outdir="${OUT_BASE}/${label}"
  local log_file="${LOG_DIR}/${label}.cell_eval_${PROFILE}.$(date +%Y%m%d_%H%M%S).log"
  if [[ ! -f "${pred}" || ! -f "${real}" ]]; then
    echo "[error] ${label} missing pred/real under ${pair_dir}" >&2
    return 1
  fi
  if [[ -d "${outdir}" && "${FORCE_EVAL:-0}" != "1" ]]; then
    echo "[skip] ${label} existing outdir=${outdir}; set FORCE_EVAL=1 to rerun"
    return 0
  fi
  if [[ -d "${outdir}" && "${FORCE_EVAL:-0}" == "1" ]]; then
    mv "${outdir}" "${outdir}.backup_$(date +%Y%m%d_%H%M%S)"
  fi
  mkdir -p "${outdir}"
  cat > "${outdir}/cell_eval_request.json" <<JSON
{
  "model_variant": "State ST+SE",
  "task": "celltype13_train1_val4_test_zeroshot",
  "split_label": "${label}",
  "adata_pred": "${pred}",
  "adata_real": "${real}",
  "outdir": "${outdir}",
  "profile": "${PROFILE}",
  "control_pert": "PBS",
  "pert_col": "cytokine",
  "celltype_col": "cell_type",
  "threads": "${THREADS}"
}
JSON
  echo "[start] ${label} log=${log_file}"
  (
    set -euo pipefail
    echo "[$(date '+%F %T')] [cell-eval] ${label}"
    ls -lh "${pred}" "${real}"
    "${CELL_EVAL_BIN}" run \
      --adata-pred "${pred}" \
      --adata-real "${real}" \
      --control-pert PBS \
      --pert-col cytokine \
      --celltype-col cell_type \
      --profile "${PROFILE}" \
      --num-threads "${THREADS}" \
      --outdir "${outdir}"
    echo "[$(date '+%F %T')] [done] ${label}"
    find "${outdir}" -maxdepth 2 -type f -printf '%s %p\n' | sort -nr | head -80
  ) > "${log_file}" 2>&1
}

active=0
for label in "${LABELS[@]}"; do
  run_one "${label}" &
  active=$((active + 1))
  if (( active >= PARALLEL_JOBS )); then
    wait -n
    active=$((active - 1))
  fi
done
wait

echo "[$(date '+%F %T')] done all split cell-eval"
find "${OUT_BASE}" -maxdepth 3 -type f -name 'metrics.csv' -o -name '*_de.csv' | sort
