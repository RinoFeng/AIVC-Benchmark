#!/usr/bin/env bash
set -euo pipefail

PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT="/data/zyfeng/State/Script/fit_frozen_eval_pca_from_h5ad.py"
H5AD="${H5AD:-/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad}"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates}"

N_PCS="${N_PCS:-50}"
MAX_FIT_CELLS="${MAX_FIT_CELLS:-50000}"
MMD_MAX_CELLS="${MMD_MAX_CELLS:-5000}"
FIT_CELL_BATCH_SIZE="${FIT_CELL_BATCH_SIZE:-5000}"
REFERENCE_POLICY="${REFERENCE_POLICY:-train_all_plus_target_controls}"
SEED="${SEED:-42}"

mkdir -p "${OUT_ROOT}/donor" "${OUT_ROOT}/celltype"

common_args=(
  --h5ad "${H5AD}"
  --pert-col cytokine
  --control-pert PBS
  --n-pcs "${N_PCS}"
  --max-fit-cells "${MAX_FIT_CELLS}"
  --mmd-max-cells "${MMD_MAX_CELLS}"
  --fit-cell-batch-size "${FIT_CELL_BATCH_SIZE}"
  --reference-policy "${REFERENCE_POLICY}"
  --seed "${SEED}"
)

echo "[$(date '+%F %T')] [donor] fitting frozen PCA template"
"${PYTHON_BIN}" "${SCRIPT}" \
  "${common_args[@]}" \
  --task donor \
  --donor-col donor \
  --train-contexts "Donor2,Donor5,Donor7,Donor8,Donor10,Donor11,Donor12,Donor9" \
  --val-contexts "Donor1" \
  --test-contexts "Donor6,Donor3,Donor4" \
  --outdir "${OUT_ROOT}/donor"

echo "[$(date '+%F %T')] [celltype] fitting frozen PCA template"
"${PYTHON_BIN}" "${SCRIPT}" \
  "${common_args[@]}" \
  --task celltype \
  --celltype-col cell_type \
  --train-contexts "B Naive,CD16 Mono,CD4 Naive,CD8 Memory,CD8 Naive,HSPC,MAIT,NK,NK CD56bright,NKT,Treg,Plasmablast,ILC" \
  --val-contexts "cDC" \
  --test-contexts "B Intermediate/Memory,CD4 Memory,CD14 Mono,pDC" \
  --outdir "${OUT_ROOT}/celltype"

echo "[$(date '+%F %T')] [done] templates under ${OUT_ROOT}"
find "${OUT_ROOT}" -maxdepth 2 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
