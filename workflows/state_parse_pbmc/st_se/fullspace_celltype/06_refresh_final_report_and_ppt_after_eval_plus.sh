#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/State"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
PLUS_ROOT="${PLUS_ROOT:-${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_full_protein_native/celltype/cell_eval_plus_by_celltype}"
REPORT_ROOT="${ROOT}/results/summary/parse_pbmc_all_completed_metrics_report_20260819"
LABELS=(pDC B_Intermediate_Memory CD14_Mono CD4_Memory)

for label in "${LABELS[@]}"; do
  for required in \
    "${PLUS_ROOT}/${label}/delta/cell_eval_plus_delta_metrics.csv" \
    "${PLUS_ROOT}/${label}/de_recovery/cell_eval_plus_de_recovery_metrics.csv"; do
    [[ -s "${required}" ]] || {
      echo "Cell-Eval+ is incomplete; missing: ${required}" >&2
      exit 2
    }
  done
done

export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${MPLCONFIGDIR}"

"${PYTHON_BIN}" "${ROOT}/Script/summarize_parse_pbmc_all_completed_metrics_20260819.py"
"${PYTHON_BIN}" "${ROOT}/Script/generate_parse_pbmc_final_evaluation_report_20260819.py"
"${PYTHON_BIN}" "${ROOT}/Script/generate_aivc_ziyao_reuse_report_figures_20260819.py"
"${PYTHON_BIN}" "${ROOT}/Script/export_markdown_to_basic_pdf.py" \
  "${REPORT_ROOT}/parse_pbmc_virtual_cell_evaluation_final_report_zh.md" \
  "${REPORT_ROOT}/parse_pbmc_virtual_cell_evaluation_final_report_zh.pdf"

echo "Refreshed outputs:"
ls -lh \
  "${REPORT_ROOT}/parse_pbmc_virtual_cell_evaluation_final_report_zh.md" \
  "${REPORT_ROOT}/parse_pbmc_virtual_cell_evaluation_final_report_zh.pdf" \
  "${REPORT_ROOT}/figures/bar_native_core_celltype_all_available.png" \
  "${REPORT_ROOT}/slides_ziyao_reuse_report_figures/aivc_ziyao_parse_pbmc_results_plan_reuse_figures_20260820.pptx"
