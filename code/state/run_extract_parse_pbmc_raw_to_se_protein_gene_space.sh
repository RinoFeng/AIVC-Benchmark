#!/usr/bin/env bash
set -euo pipefail

STATE_ENV="${STATE_ENV:-/home/ziyao_feng/miniforge3/envs/state_env}"
SCRIPT="/data/zyfeng/State/Script/extract_h5ad_to_se_protein_gene_space_fast.py"

INPUT="${INPUT:-/data_fast/jony/AIVC/datasets/Parse_PBMC/Parse_10M_PBMC_cytokines.h5ad}"
OUTPUT="${OUTPUT:-/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad}"
PROTEIN_EMBEDDINGS="${PROTEIN_EMBEDDINGS:-/data/zyfeng/State/models/SE-600M/protein_embeddings.pt}"

# The raw matrix has 18.83B nonzeros. ROW_CHUNK=300k usually keeps memory far
# below 800G while reducing Python/HDF5 overhead. Increase to 500000 if I/O is
# stable and enough RAM is free.
ROW_CHUNK="${ROW_CHUNK:-300000}"
OUTPUT_INDICES_DTYPE="${OUTPUT_INDICES_DTYPE:-int32}"
PROGRESS_EVERY="${PROGRESS_EVERY:-1}"
OVERWRITE="${OVERWRITE:-0}"
DRY_RUN="${DRY_RUN:-0}"

mkdir -p "$(dirname "${OUTPUT}")"

args=(
  "${SCRIPT}"
  --input "${INPUT}"
  --output "${OUTPUT}"
  --protein-embeddings "${PROTEIN_EMBEDDINGS}"
  --row-chunk "${ROW_CHUNK}"
  --output-indices-dtype "${OUTPUT_INDICES_DTYPE}"
  --progress-every "${PROGRESS_EVERY}"
)

if [[ "${OVERWRITE}" == "1" ]]; then
  args+=(--overwrite)
fi

if [[ "${DRY_RUN}" == "1" ]]; then
  args+=(--dry-run)
fi

echo "[input] ${INPUT}"
echo "[output] ${OUTPUT}"
echo "[protein] ${PROTEIN_EMBEDDINGS}"
echo "[row_chunk] ${ROW_CHUNK}"
echo "[output_indices_dtype] ${OUTPUT_INDICES_DTYPE}"
echo "[overwrite] ${OVERWRITE}"
echo "[dry_run] ${DRY_RUN}"

"${STATE_ENV}/bin/python" "${args[@]}"
