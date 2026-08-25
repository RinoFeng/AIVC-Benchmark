#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="$(cd "$(dirname "$0")" && pwd)"
MANIFEST="${MANIFEST:-${BASE_DIR}/parse_pbmc_pending_de_recovery_only.tsv}"
MERGE_DE_SCRIPT="${MERGE_DE_SCRIPT:-/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/merge_context_de_files.py}"
DE_SCRIPT="${DE_SCRIPT:-/data/zyfeng/State/Script/compute_cell_eval_plus_de_recovery_metrics.py}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
TEMPLATE_ROOT="${TEMPLATE_ROOT:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates}"
TASK_FILTER="${TASK_FILTER:-all}"
MODEL_FILTER="${MODEL_FILTER:-all}"
FORCE="${FORCE:-0}"
FDR_THRESHOLD="${FDR_THRESHOLD:-0.05}"
MIN_ABS_LOGFC="${MIN_ABS_LOGFC:-0.0}"
TOP_KS="${TOP_KS:-50,100,200}"
MAX_TARGETS="${MAX_TARGETS:-}"

mkdir -p "${BASE_DIR}/logs"
main_log="${BASE_DIR}/logs/de_recovery_only.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${main_log}") 2>&1

echo "[$(date '+%F %T')] manifest=${MANIFEST} task_filter=${TASK_FILTER} model_filter=${MODEL_FILTER}"
echo "[$(date '+%F %T')] python=${PYTHON_BIN}"

awk -F'\t' 'NR==1 {next} NF {print}' "${MANIFEST}" | while IFS=$'\t' read -r model task cell_eval_dir outdir gene_list_mode; do
  [[ "${TASK_FILTER}" != "all" && "${task}" != "${TASK_FILTER}" ]] && continue
  [[ "${MODEL_FILTER}" != "all" && "${model}" != "${MODEL_FILTER}" ]] && continue

  echo "[$(date '+%F %T')] [start] ${model}/${task}"
  echo "[$(date '+%F %T')] [cell_eval_dir] ${cell_eval_dir}"

  if [[ ! -d "${cell_eval_dir}" ]]; then
    echo "[$(date '+%F %T')] [skip missing cell_eval_dir] ${model}/${task}: ${cell_eval_dir}" >&2
    continue
  fi
  if ! compgen -G "${cell_eval_dir}/*_pred_de.csv" > /dev/null || ! compgen -G "${cell_eval_dir}/*_real_de.csv" > /dev/null; then
    echo "[$(date '+%F %T')] [skip missing paired de csv] ${model}/${task}: ${cell_eval_dir}" >&2
    continue
  fi

  de_input_dir="${outdir}/de_inputs"
  de_outdir="${outdir}/de_recovery_common_hvg2000"
  mkdir -p "${de_input_dir}" "${de_outdir}"

  if [[ "${FORCE}" == "1" || ! -s "${de_input_dir}/merged_pred_de.csv" || ! -s "${de_input_dir}/merged_real_de.csv" ]]; then
    merge_log="${outdir}/de_inputs.merge_de.$(date +%Y%m%d_%H%M%S).log"
    echo "[$(date '+%F %T')] [merge de] ${model}/${task} -> ${de_input_dir}"
    merge_args=("${PYTHON_BIN}" "${MERGE_DE_SCRIPT}" \
      --cell-eval-dir "${cell_eval_dir}" \
      --outdir "${de_input_dir}")
    if [[ "${task}" == "donor" ]]; then
      merge_args+=(--context-regex '^Donor[0-9]+$')
    fi
    printf '[%s] [merge command]' "$(date '+%F %T')" > "${merge_log}"
    printf ' %q' "${merge_args[@]}" >> "${merge_log}"
    printf '\n' >> "${merge_log}"
    "${merge_args[@]}" >> "${merge_log}" 2>&1
    echo "[$(date '+%F %T')] [merge de done] log=${merge_log}"
  else
    echo "[$(date '+%F %T')] [merge de skip exists] ${de_input_dir}"
  fi

  gene_args=()
  gene_list="${TEMPLATE_ROOT}/${task}/pca_eval_genes.txt"
  if [[ "${gene_list_mode}" == "common_hvg2000" ]]; then
    if [[ -s "${gene_list}" ]]; then
      gene_args=(--gene-list "${gene_list}")
      echo "[$(date '+%F %T')] [gene list] ${gene_list}"
    else
      echo "[$(date '+%F %T')] [missing gene list, fallback native] ${gene_list}" >&2
    fi
  else
    echo "[$(date '+%F %T')] [gene list] native/no gene-list"
    de_outdir="${outdir}/de_recovery_native"
    mkdir -p "${de_outdir}"
  fi

  if [[ "${FORCE}" != "1" && -s "${de_outdir}/cell_eval_plus_de_recovery_summary.json" ]]; then
    echo "[$(date '+%F %T')] [skip exists] ${model}/${task} ${de_outdir}"
    continue
  fi

  run_log="${outdir}/de_recovery.$(date +%Y%m%d_%H%M%S).log"
  cmd=("${PYTHON_BIN}" "${DE_SCRIPT}"
    --pred-de "${de_input_dir}/merged_pred_de.csv"
    --real-de "${de_input_dir}/merged_real_de.csv"
    --outdir "${de_outdir}"
    --fdr-threshold "${FDR_THRESHOLD}"
    --min-abs-logfc "${MIN_ABS_LOGFC}"
    --top-ks "${TOP_KS}")
  if [[ -n "${MAX_TARGETS}" ]]; then
    cmd+=(--max-targets "${MAX_TARGETS}")
  fi
  cmd+=("${gene_args[@]}")

  echo "[$(date '+%F %T')] [run de recovery] ${model}/${task} -> ${de_outdir}"
  printf '[%s] [command]' "$(date '+%F %T')"
  printf ' %q' "${cmd[@]}"
  printf '\n'
  "${cmd[@]}" > "${run_log}" 2>&1
  echo "[$(date '+%F %T')] [done] ${model}/${task} run_log=${run_log}"
done

echo "[$(date '+%F %T')] [done all] main_log=${main_log}"
