#!/usr/bin/env bash
set -euo pipefail

# Run cell-eval independently for each split donor h5ad pair.
#
# Default mode is a DE-retaining but faster profile:
#   PROFILE=de
#   SKIP_METRICS=pr_auc,roc_auc,de_spearman_lfc_sig,de_direction_match
#
# Because each donor is evaluated as a separate h5ad pair, this script does not
# pass --celltype-col donor. That avoids the large internal split/copy performed
# by cell-eval when --celltype-col is used on the original full adata.

ROOT="/data/zyfeng/State"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/cell-eval}"
export PYTHONUNBUFFERED=1
export PYTHONPATH="${ROOT}/git_clone/state/src${PYTHONPATH:+:${PYTHONPATH}}"

THREADS="${THREADS:-12}"
PARALLEL_JOBS="${PARALLEL_JOBS:-2}"
PROFILE="${PROFILE:-de}"
SKIP_METRICS="${SKIP_METRICS:-pr_auc,roc_auc,de_spearman_lfc_sig,de_direction_match}"
PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export TMPDIR="${TMPDIR:-${ROOT}/tmp_cell_eval_split_donors}"
mkdir -p "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}" "${TMPDIR}"

SEED="${SEED:-42}"
TASK_NAME="donor8_train1_val3_test_zeroshot"
RUN_TAG="donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k"

RUN_DIR="${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/${TASK_NAME}/seed_${SEED}/${RUN_TAG}"
ARCHIVE_DIR="/data_fast/zyfeng/State_prediction_adatas_archive_20260806/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/${TASK_NAME}/seed_${SEED}/${RUN_TAG}/eval_best.ckpt"
GROUP_COL="${GROUP_COL:-donor}"
SPLIT_DIR="${SPLIT_DIR:-${RUN_DIR}/eval_best.ckpt/split_by_${GROUP_COL}_for_cell_eval}"
GROUPS="${GROUPS:-Donor6,Donor3,Donor4}"

OUT_ROOT="${OUT_ROOT:-${RUN_DIR}/eval_best.ckpt/cell_eval_${PROFILE}_split_by_${GROUP_COL}}"
LOG_DIR="${LOG_DIR:-$(dirname "$0")/logs}"
mkdir -p "${OUT_ROOT}" "${LOG_DIR}"

[[ -x "${CELL_EVAL_BIN}" ]] || { echo "[error] missing executable cell-eval: ${CELL_EVAL_BIN}" >&2; exit 1; }
[[ -d "${SPLIT_DIR}" ]] || { echo "[error] missing split dir: ${SPLIT_DIR}. Run split_donor_adatas_for_cell_eval.sh first." >&2; exit 1; }

IFS=',' read -r -a GROUP_ARRAY <<< "${GROUPS}"

cat > "${OUT_ROOT}/cell_eval_split_request.json" <<JSON
{
  "task": "${TASK_NAME}",
  "model_variant": "State ST+SE",
  "mode": "split_by_context_cell_eval",
  "group_col": "${GROUP_COL}",
  "groups": "${GROUPS}",
  "profile": "${PROFILE}",
  "skip_metrics": "${SKIP_METRICS}",
  "threads_per_group": "${THREADS}",
  "parallel_jobs": "${PARALLEL_JOBS}",
  "split_dir": "${SPLIT_DIR}",
  "out_root": "${OUT_ROOT}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}"
}
JSON

echo "[$(date '+%F %T')] split donor cell-eval"
echo "[split_dir] ${SPLIT_DIR}"
echo "[out_root] ${OUT_ROOT}"
echo "[groups] ${GROUPS}"
echo "[profile] ${PROFILE}"
echo "[skip_metrics] ${SKIP_METRICS}"
echo "[threads_per_group] ${THREADS}"
echo "[parallel_jobs] ${PARALLEL_JOBS}"
df -h /data /data_fast || true

safe_name() {
  printf '%s' "$1" | sed -e 's#[/ ]#_#g' -e 's#[()]##g' -e 's#\\[#_#g' -e 's#\\]#_#g'
}

run_one_group() {
  local group="$1"
  local safe
  safe="$(safe_name "${group}")"
  local group_dir="${SPLIT_DIR}/${safe}"
  local pred="${group_dir}/adata_pred.h5ad"
  local real="${group_dir}/adata_real.h5ad"
  local outdir="${OUT_ROOT}/${safe}"
  local log_file="${LOG_DIR}/cell_eval_${PROFILE}_${safe}.$(date +%Y%m%d_%H%M%S).log"

  if [[ ! -f "${pred}" || ! -f "${real}" ]]; then
    echo "[error] ${group}: missing split adata under ${group_dir}" >&2
    return 1
  fi

  mkdir -p "${outdir}"
  if [[ -f "${outdir}/results.csv" && "${FORCE_RERUN:-0}" != "1" ]]; then
    echo "[$(date '+%F %T')] [skip] ${group}: existing ${outdir}/results.csv"
    return 0
  fi

  local args=(
    run
    --adata-pred "${pred}"
    --adata-real "${real}"
    --control-pert "${CONTROL_PERT}"
    --pert-col "${PERT_COL}"
    --profile "${PROFILE}"
    --num-threads "${THREADS}"
    --outdir "${outdir}"
  )

  # Reuse cached DE if both files exist. This allows cheap metric re-runs.
  if [[ -f "${outdir}/pred_de.csv" && -f "${outdir}/real_de.csv" ]]; then
    args+=(--de-pred "${outdir}/pred_de.csv" --de-real "${outdir}/real_de.csv")
  fi
  if [[ -n "${SKIP_METRICS}" ]]; then
    args+=(--skip-metrics "${SKIP_METRICS}")
  fi

  cat > "${outdir}/cell_eval_request.json" <<JSON
{
  "group": "${group}",
  "group_dir": "${group_dir}",
  "adata_pred": "${pred}",
  "adata_real": "${real}",
  "outdir": "${outdir}",
  "profile": "${PROFILE}",
  "skip_metrics": "${SKIP_METRICS}",
  "threads": "${THREADS}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}",
  "uses_cached_de": $([[ -f "${outdir}/pred_de.csv" && -f "${outdir}/real_de.csv" ]] && echo true || echo false)
}
JSON

  {
    echo "[$(date '+%F %T')] [start] ${group}"
    echo "[pred] ${pred}"
    echo "[real] ${real}"
    echo "[outdir] ${outdir}"
    ls -lh "${pred}" "${real}"
    "${CELL_EVAL_BIN}" "${args[@]}"
    echo "[$(date '+%F %T')] [done] ${group}"
    find "${outdir}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
  } > "${log_file}" 2>&1
}

active_jobs=0
for group in "${GROUP_ARRAY[@]}"; do
  group="$(echo "${group}" | xargs)"
  [[ -n "${group}" ]] || continue
  run_one_group "${group}" &
  active_jobs=$((active_jobs + 1))
  if (( active_jobs >= PARALLEL_JOBS )); then
    wait -n
    active_jobs=$((active_jobs - 1))
  fi
done
wait

echo "[$(date '+%F %T')] all split donor cell-eval jobs finished"
find "${OUT_ROOT}" -maxdepth 2 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort | tail -100
