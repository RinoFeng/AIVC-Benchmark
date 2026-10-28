#!/usr/bin/env bash
set -euo pipefail

# Stage controls allow safe restart: 0=audit, 1=prepare, 2=control QC,
# 3=State prediction, 4=disease-direction evaluation, 5=decision summary.
START_STAGE="${START_STAGE:-0}"
STOP_STAGE="${STOP_STAGE:-5}"
FORCE_PREPARE="${FORCE_PREPARE:-0}"
REQUIRE_CONTROL_QC_PASS="${REQUIRE_CONTROL_QC_PASS:-1}"
STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-8}"
PARSE_EXCLUDE_DONORS="${PARSE_EXCLUDE_DONORS:-Donor1,Donor3,Donor4,Donor6}"

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_ROOT="${SCRIPT_ROOT:-/data/zyfeng/State/Script}"
SLE_SCRIPT_ROOT="${SLE_SCRIPT_ROOT:-${SCRIPT_ROOT}/sle_external_validation}"
SLE_H5AD="${SLE_H5AD:-/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad}"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_pilot}"
SUMMARY_ROOT="${SUMMARY_ROOT:-/data/zyfeng/State/results/summary/sle_external_validation_20260831}"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv}"
PARSE_CELL_TYPES="${PARSE_CELL_TYPES:-${SUMMARY_ROOT}/parse_pbmc_cell_types.txt}"
PARSE_CYTOKINES="${PARSE_CYTOKINES:-${SUMMARY_ROOT}/parse_pbmc_supported_cytokines.txt}"
PARSE_H5AD="${PARSE_H5AD:-/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad}"
SOURCE_RUN="${SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k}"
EXTERNAL_RUN="${EXTERNAL_RUN:-${OUT_ROOT}/state_external_run}"
CHECKPOINT="${CHECKPOINT:-best.ckpt}"

mkdir -p "${OUT_ROOT}/logs" "${SUMMARY_ROOT}"
LOG="${OUT_ROOT}/logs/pipeline.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1

stage_enabled() {
  [[ "$1" -ge "${START_STAGE}" && "$1" -le "${STOP_STAGE}" ]]
}

echo "[$(date '+%F %T')] START stages=${START_STAGE}-${STOP_STAGE} out=${OUT_ROOT}"

if stage_enabled 0; then
  echo "[$(date '+%F %T')] STAGE 0: audit source dataset and gene overlap"
  "${PYTHON}" "${SCRIPT_ROOT}/analyze_sle_external_validation_dataset.py" \
    --sle-h5ad "${SLE_H5AD}" --outdir "${SUMMARY_ROOT}"
fi

if stage_enabled 1; then
  echo "[$(date '+%F %T')] STAGE 1: build donor-balanced real reference and virtual intervention input"
  prepare_args=()
  [[ "${FORCE_PREPARE}" == "1" ]] && prepare_args+=(--force)
  "${PYTHON}" "${SLE_SCRIPT_ROOT}/prepare_sle_state_hvg_pilot.py" \
    --sle-h5ad "${SLE_H5AD}" \
    --gene-list "${GENE_LIST}" \
    --parse-cell-types "${PARSE_CELL_TYPES}" \
    --parse-cytokines "${PARSE_CYTOKINES}" \
    --outdir "${OUT_ROOT}/prepared" \
    "${prepare_args[@]}"
fi

if stage_enabled 2; then
  echo "[$(date '+%F %T')] STAGE 2: compare external healthy controls with Parse PBS controls"
  "${PYTHON}" "${SLE_SCRIPT_ROOT}/assess_sle_parse_control_compatibility.py" \
    --sle-reference "${OUT_ROOT}/prepared/reference_real.h5ad" \
    --parse-h5ad "${PARSE_H5AD}" \
    --gene-list "${GENE_LIST}" \
    --gene-mapping "${OUT_ROOT}/prepared/gene_mapping.tsv" \
    --parse-exclude-donors "${PARSE_EXCLUDE_DONORS}" \
    --outdir "${OUT_ROOT}/control_qc"
  echo "Review ${OUT_ROOT}/control_qc/control_compatibility_summary.json before Stage 3."
fi

if stage_enabled 3; then
  echo "[$(date '+%F %T')] STAGE 3: isolate checkpoint and run prediction-only streaming pseudobulk"
  if [[ "${REQUIRE_CONTROL_QC_PASS}" == "1" ]]; then
    "${PYTHON}" -c 'import json,sys; p=sys.argv[1]; d=json.load(open(p)); sys.exit(0 if d["advisory_pass"] else 3)' \
      "${OUT_ROOT}/control_qc/control_compatibility_summary.json" || {
        echo "Control compatibility gate failed. Inspect Stage 2; set REQUIRE_CONTROL_QC_PASS=0 only for a labeled sensitivity run."
        exit 3
      }
  fi
  "${PYTHON}" "${SLE_SCRIPT_ROOT}/prepare_state_external_run_dir.py" \
    --source-run "${SOURCE_RUN}" --outdir "${EXTERNAL_RUN}" --checkpoint "${CHECKPOINT}"
  export PYTHONPATH="/data/zyfeng/State/git_clone/state/src${PYTHONPATH:+:${PYTHONPATH}}"
  export STATE_PREDICT_NUM_WORKERS
  "${PYTHON}" -m state tx predict \
    --output-dir "${EXTERNAL_RUN}" \
    --toml "${OUT_ROOT}/prepared/sle_state_external.toml" \
    --checkpoint "${CHECKPOINT}" \
    --profile anndata \
    --predict-only \
    --pseudobulk
  echo "Synthetic adata_real is a template artifact and must not be used as perturbation truth."
fi

if stage_enabled 4; then
  echo "[$(date '+%F %T')] STAGE 4: score virtual deltas against donor-level SLE disease deltas"
  "${PYTHON}" "${SLE_SCRIPT_ROOT}/evaluate_sle_virtual_disease_direction.py" \
    --adata-pred "${EXTERNAL_RUN}/eval_${CHECKPOINT}/adata_pred.h5ad" \
    --reference-real "${OUT_ROOT}/prepared/reference_real.h5ad" \
    --gene-list "${GENE_LIST}" \
    --gene-mapping "${OUT_ROOT}/prepared/gene_mapping.tsv" \
    --outdir "${OUT_ROOT}/disease_direction"
fi

if stage_enabled 5; then
  echo "[$(date '+%F %T')] STAGE 5: combine gates and write continue/stop decision"
  "${PYTHON}" "${SLE_SCRIPT_ROOT}/summarize_sle_pilot_decision.py" \
    --pilot-root "${OUT_ROOT}" --outdir "${OUT_ROOT}/decision"
fi

echo "[$(date '+%F %T')] COMPLETE log=${LOG}"
