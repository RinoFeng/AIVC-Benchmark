#!/usr/bin/env bash
set -euo pipefail
BASE_DIR="$(cd "$(dirname "$0")" && pwd)"
MANIFEST="${MANIFEST:-${BASE_DIR}/parse_pbmc_completed_pairs.tsv}"
WRAPPER="${WRAPPER:-/data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh}"
MERGE_DE_SCRIPT="${MERGE_DE_SCRIPT:-${BASE_DIR}/merge_context_de_files.py}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
TASK_FILTER="${TASK_FILTER:-all}"
MODEL_FILTER="${MODEL_FILTER:-all}"
FORCE="${FORCE:-0}"

# Fast but stable defaults for large Parse-PBMC adatas. Increase caps for final high-precision distribution metrics.
RUN_DELTA_DEFAULT="${RUN_DELTA:-1}"
RUN_DISTRIBUTION_DEFAULT="${RUN_DISTRIBUTION:-1}"
RUN_DISTRIBUTION_STACK_DEFAULT="${RUN_DISTRIBUTION_STACK:-0}"
RUN_DE_RECOVERY_DEFAULT="${RUN_DE_RECOVERY:-1}"
PRELOAD_X_IN_MEMORY_DEFAULT="${PRELOAD_X_IN_MEMORY:-0}"
MAX_CELLS_PER_GROUP_DELTA_DEFAULT="${MAX_CELLS_PER_GROUP_DELTA:-5000}"
MAX_CELLS_PER_GROUP_DIST_DEFAULT="${MAX_CELLS_PER_GROUP_DIST:-500}"
MMD_SUBSAMPLE_DEFAULT="${MMD_SUBSAMPLE:-500}"
N_SLICED_PROJECTIONS_DEFAULT="${N_SLICED_PROJECTIONS:-64}"
MIN_CELLS_PER_GROUP_DEFAULT="${MIN_CELLS_PER_GROUP:-20}"

mkdir -p "${BASE_DIR}/logs"

echo "[$(date '+%F %T')] manifest=${MANIFEST} task_filter=${TASK_FILTER} model_filter=${MODEL_FILTER}"
awk -F'\t' 'NR==1 {next} {print}' "${MANIFEST}" | while IFS=$'\t' read -r model task layout pred real cell_eval_dir pred_de real_de outdir; do
  [[ "${pred_de}" == "NA" ]] && pred_de=""
  [[ "${real_de}" == "NA" ]] && real_de=""
  [[ "${TASK_FILTER}" != "all" && "${task}" != "${TASK_FILTER}" ]] && continue
  [[ "${MODEL_FILTER}" != "all" && "${model}" != "${MODEL_FILTER}" ]] && continue

  if [[ ! -s "${pred}" || ! -s "${real}" ]]; then
    echo "[$(date '+%F %T')] [skip missing adata] ${model}/${task} pred=${pred} real=${real}" >&2
    continue
  fi
  run_delta_current="${RUN_DELTA_DEFAULT}"
  run_distribution_current="${RUN_DISTRIBUTION_DEFAULT}"
  run_de_recovery_current="${RUN_DE_RECOVERY_DEFAULT}"
  if [[ "${model}" == "Stack" ]]; then
    run_distribution_current="${RUN_DISTRIBUTION_STACK_DEFAULT}"
  fi
  if [[ "${FORCE}" != "1" ]]; then
    if [[ "${run_delta_current}" == "1" && -s "${outdir}/delta/cell_eval_plus_delta_summary.json" ]]; then
      run_delta_current=0
    fi
    if [[ "${run_distribution_current}" == "1" && -s "${outdir}/distribution/cell_eval_plus_distribution_summary.json" ]]; then
      run_distribution_current=0
    fi
    if [[ "${run_de_recovery_current}" == "1" && -s "${outdir}/de_recovery/cell_eval_plus_de_recovery_summary.json" ]]; then
      run_de_recovery_current=0
    fi
  fi
  if [[ "${run_delta_current}" == "0" && "${run_distribution_current}" == "0" && "${run_de_recovery_current}" == "0" ]]; then
    echo "[$(date '+%F %T')] [skip exists] ${model}/${task} ${outdir}"
    continue
  fi

  mkdir -p "${outdir}"
  if [[ "${run_de_recovery_current}" == "1" ]]; then
    if [[ -z "${pred_de}" || -z "${real_de}" ]]; then
      if compgen -G "${cell_eval_dir}/*_pred_de.csv" > /dev/null && compgen -G "${cell_eval_dir}/*_real_de.csv" > /dev/null; then
        de_input_dir="${outdir}/de_inputs"
      if [[ "${FORCE}" == "1" || ! -s "${de_input_dir}/merged_pred_de.csv" || ! -s "${de_input_dir}/merged_real_de.csv" ]]; then
        echo "[$(date '+%F %T')] [merge de] ${model}/${task} from ${cell_eval_dir}"
        merge_args=("${PYTHON_BIN}" "${MERGE_DE_SCRIPT}" \
          --cell-eval-dir "${cell_eval_dir}" \
          --outdir "${de_input_dir}")
        context_regex="${MERGE_DE_CONTEXT_REGEX:-}"
        if [[ -z "${context_regex}" && "${task}" == "donor" ]]; then
          context_regex='^Donor[0-9]+$'
        fi
        if [[ -n "${context_regex}" ]]; then
          merge_args+=(--context-regex "${context_regex}")
        fi
        merge_log="${de_input_dir}.merge_de.$(date +%Y%m%d_%H%M%S).log"
        printf '[%s] [merge command]' "$(date '+%F %T')" > "${merge_log}"
        printf ' %q' "${merge_args[@]}" >> "${merge_log}"
        printf '\n' >> "${merge_log}"
        "${merge_args[@]}" >> "${merge_log}" 2>&1
      fi
        pred_de="${de_input_dir}/merged_pred_de.csv"
        real_de="${de_input_dir}/merged_real_de.csv"
      else
        echo "[$(date '+%F %T')] [skip de_recovery no de files] ${model}/${task} cell_eval_dir=${cell_eval_dir}"
        run_de_recovery_current=0
      fi
    fi
  fi
  cat > "${outdir}/source_manifest_row.tsv" <<EOF
model\ttask\tadata_layout\tadata_pred\tadata_real\tcell_eval_dir\tpred_de\treal_de\toutdir
${model}\t${task}\t${layout}\t${pred}\t${real}\t${cell_eval_dir}\t${pred_de}\t${real_de}\t${outdir}
EOF

  task_log="${outdir}/cell_eval_plus_run.$(date +%Y%m%d_%H%M%S).log"
  echo "[$(date '+%F %T')] [run] ${model}/${task} -> ${outdir}"
  echo "[$(date '+%F %T')] [settings] run_delta=${run_delta_current} run_distribution=${run_distribution_current} run_de_recovery=${run_de_recovery_current}"
  echo "[$(date '+%F %T')] [task log] ${task_log}"
  if env \
      ADATA_PRED="${pred}" \
      ADATA_REAL="${real}" \
      OUTDIR="${outdir}" \
      PERT_COL="cytokine" \
      CONTROL_PERT="PBS" \
      PARSE_PBMC_TEMPLATE_TASK="${task}" \
      PARSE_PBMC_ADATA_LAYOUT="${layout}" \
      RUN_DELTA="${run_delta_current}" \
      RUN_DISTRIBUTION="${run_distribution_current}" \
      RUN_DE_RECOVERY="${run_de_recovery_current}" \
      PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY_DEFAULT}" \
      PRED_DE="${pred_de}" \
      REAL_DE="${real_de}" \
      MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA_DEFAULT}" \
      MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST_DEFAULT}" \
      MMD_SUBSAMPLE="${MMD_SUBSAMPLE_DEFAULT}" \
      N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS_DEFAULT}" \
      MIN_CELLS_PER_GROUP="${MIN_CELLS_PER_GROUP_DEFAULT}" \
      bash "${WRAPPER}" \
        > "${task_log}" 2>&1; then
    :
  else
    rc=$?
    echo "[$(date '+%F %T')] [failed] ${model}/${task} exit_code=${rc} task_log=${task_log}" >&2
    echo "[$(date '+%F %T')] [failed tail]" >&2
    tail -80 "${task_log}" >&2 || true
    exit "${rc}"
  fi
  echo "[$(date '+%F %T')] [done one] ${model}/${task}"
done

echo "[$(date '+%F %T')] [done all]"
