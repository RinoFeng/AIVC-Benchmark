#!/usr/bin/env bash
set -euo pipefail
MANIFEST="${MANIFEST:-$(dirname "$0")/parse_pbmc_completed_pairs.tsv}"
TASK_FILTER="${TASK_FILTER:-all}"
MODEL_FILTER="${MODEL_FILTER:-all}"

awk -F'\t' 'NR==1 {next} {print}' "${MANIFEST}" | while IFS=$'\t' read -r model task layout pred real cell_eval_dir pred_de real_de outdir; do
  [[ "${pred_de}" == "NA" ]] && pred_de=""
  [[ "${real_de}" == "NA" ]] && real_de=""
  [[ "${TASK_FILTER}" != "all" && "${task}" != "${TASK_FILTER}" ]] && continue
  [[ "${MODEL_FILTER}" != "all" && "${model}" != "${MODEL_FILTER}" ]] && continue
  status="ok"
  [[ ! -s "${pred}" ]] && status="missing_pred"
  [[ ! -s "${real}" ]] && status="missing_real"
  [[ ! -d "${cell_eval_dir}" ]] && status="missing_cell_eval_dir"
  pred_size=$(stat -c %s "${pred}" 2>/dev/null || echo 0)
  real_size=$(stat -c %s "${real}" 2>/dev/null || echo 0)
  pred_de_n=$(find "${cell_eval_dir}" -maxdepth 1 -type f -name '*_pred_de.csv' 2>/dev/null | wc -l)
  real_de_n=$(find "${cell_eval_dir}" -maxdepth 1 -type f -name '*_real_de.csv' 2>/dev/null | wc -l)
  echo -e "${status}\t${model}\t${task}\t${layout}\tpred=${pred_size}\treal=${real_size}\tde_pairs=${pred_de_n}/${real_de_n}\t${outdir}"
done
