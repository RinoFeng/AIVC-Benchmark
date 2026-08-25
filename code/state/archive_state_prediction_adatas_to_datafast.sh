#!/usr/bin/env bash
set -euo pipefail

# Archive/move State prediction AnnData files from /data to /data_fast.
#
# Default is dry-run. To actually move:
#   DRY_RUN=0 ACTION=move bash archive_state_prediction_adatas_to_datafast.sh
#
# The script scans eval directories that contain both:
#   adata_pred.h5ad
#   adata_real.h5ad
#
# It preserves the relative result path under DEST_ROOT and writes per-run
# provenance files plus a global manifest for later traceability.

SRC_ROOT="${SRC_ROOT:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804}"
DEST_ROOT="${DEST_ROOT:-/data_fast/zyfeng/State_prediction_adatas/parse_pbmc_context_zeroshot_protein_hvg2000_20260804}"
DRY_RUN="${DRY_RUN:-1}"
ACTION="${ACTION:-move}"  # move or copy
INCLUDE_MODELS_REGEX="${INCLUDE_MODELS_REGEX:-st_hvg|st_se}"

if [[ "${ACTION}" != "move" && "${ACTION}" != "copy" ]]; then
  echo "[error] ACTION must be move or copy, got: ${ACTION}" >&2
  exit 1
fi

if [[ ! -d "${SRC_ROOT}" ]]; then
  echo "[error] SRC_ROOT not found: ${SRC_ROOT}" >&2
  exit 1
fi

STAMP="$(date +%Y%m%d_%H%M%S)"
MANIFEST_DIR="${DEST_ROOT}/_manifests"
MANIFEST_TSV="${MANIFEST_DIR}/archive_manifest_${STAMP}.tsv"
MANIFEST_MD="${MANIFEST_DIR}/archive_summary_${STAMP}.md"

if [[ "${DRY_RUN}" == "0" ]]; then
  mkdir -p "${MANIFEST_DIR}"
fi

tmp_manifest="$(mktemp)"
tmp_summary="$(mktemp)"
trap 'rm -f "${tmp_manifest}" "${tmp_summary}"' EXIT

printf 'status\taction\tmodel_variant\ttask\teval_dir\tsource_pred\tsource_real\tsource_pred_bytes\tsource_real_bytes\tdest_dir\tdest_pred\tdest_real\n' > "${tmp_manifest}"

cat > "${tmp_summary}" <<EOF
# State Prediction AnnData Archive Summary

- Created: ${STAMP}
- Source root: \`${SRC_ROOT}\`
- Destination root: \`${DEST_ROOT}\`
- Action: \`${ACTION}\`
- Dry run: \`${DRY_RUN}\`

EOF

infer_model_variant() {
  local path="$1"
  if [[ "${path}" == *"/st_hvg/"* ]]; then
    echo "st_hvg"
  elif [[ "${path}" == *"/st_se/"* ]]; then
    echo "st_se"
  else
    echo "unknown"
  fi
}

infer_task() {
  local path="$1"
  if [[ "${path}" == *"donor8_train1_val3_test_zeroshot"* ]]; then
    echo "donor8_train1_val3_test_zeroshot"
  elif [[ "${path}" == *"celltype13_train1_val4_test_zeroshot"* ]]; then
    echo "celltype13_train1_val4_test_zeroshot"
  elif [[ "${path}" == *"donor"* ]]; then
    echo "donor"
  elif [[ "${path}" == *"celltype"* ]]; then
    echo "celltype"
  else
    echo "unknown"
  fi
}

copy_small_if_exists() {
  local src="$1"
  local dest="$2"
  if [[ -f "${src}" ]]; then
    if [[ "${DRY_RUN}" == "0" ]]; then
      cp -a "${src}" "${dest}/"
    fi
  fi
}

write_provenance() {
  local eval_dir="$1"
  local dest_dir="$2"
  local model_variant="$3"
  local task="$4"
  local pred="$5"
  local real="$6"
  local pred_bytes="$7"
  local real_bytes="$8"
  local run_dir
  run_dir="$(dirname "${eval_dir}")"

  if [[ "${DRY_RUN}" != "0" ]]; then
    return
  fi

  cat > "${dest_dir}/README.md" <<EOF
# Archived State Prediction AnnData

## Identity

| Field | Value |
|---|---|
| model_variant | \`${model_variant}\` |
| task | \`${task}\` |
| source_eval_dir | \`${eval_dir}\` |
| archived_at | \`${STAMP}\` |
| action | \`${ACTION}\` |

## Files

| File | Source | Bytes |
|---|---|---:|
| \`adata_pred.h5ad\` | \`${pred}\` | ${pred_bytes} |
| \`adata_real.h5ad\` | \`${real}\` | ${real_bytes} |

## Source Run

- run_dir: \`${run_dir}\`
- checkpoint/eval folder: \`$(basename "${eval_dir}")\`

Copied provenance files, if present:

- \`run_request_metadata.json\`
- \`run_metadata.json\`
- \`config.yaml\`
- \`version_0/hparams.yaml\`
- \`version_0/metrics.csv\`

EOF

  copy_small_if_exists "${run_dir}/run_request_metadata.json" "${dest_dir}"
  copy_small_if_exists "${run_dir}/run_metadata.json" "${dest_dir}"
  copy_small_if_exists "${run_dir}/config.yaml" "${dest_dir}"
  copy_small_if_exists "${run_dir}/version_0/hparams.yaml" "${dest_dir}"
  copy_small_if_exists "${run_dir}/version_0/metrics.csv" "${dest_dir}"
}

transfer_file() {
  local src="$1"
  local dest="$2"
  if [[ "${DRY_RUN}" != "0" ]]; then
    echo "[dry-run] ${ACTION}: ${src} -> ${dest}"
    return 0
  fi

  mkdir -p "$(dirname "${dest}")"
  if [[ -e "${dest}" ]]; then
    echo "[skip] destination exists: ${dest}" >&2
    return 0
  fi

  if command -v rsync >/dev/null 2>&1; then
    if [[ "${ACTION}" == "move" ]]; then
      rsync -a --info=progress2 --remove-source-files "${src}" "${dest}"
    else
      rsync -a --info=progress2 "${src}" "${dest}"
    fi
  else
    if [[ "${ACTION}" == "move" ]]; then
      mv "${src}" "${dest}"
    else
      cp -a "${src}" "${dest}"
    fi
  fi
}

found=0
while IFS= read -r -d '' eval_dir; do
  pred="${eval_dir}/adata_pred.h5ad"
  real="${eval_dir}/adata_real.h5ad"
  [[ -f "${pred}" && -f "${real}" ]] || continue
  [[ "${eval_dir}" =~ ${INCLUDE_MODELS_REGEX} ]] || continue

  found=$((found + 1))
  rel="${eval_dir#${SRC_ROOT}/}"
  dest_dir="${DEST_ROOT}/${rel}"
  model_variant="$(infer_model_variant "${eval_dir}")"
  task="$(infer_task "${eval_dir}")"
  pred_bytes="$(stat -c '%s' "${pred}")"
  real_bytes="$(stat -c '%s' "${real}")"
  dest_pred="${dest_dir}/adata_pred.h5ad"
  dest_real="${dest_dir}/adata_real.h5ad"

  printf '\n## %s | %s\n\n' "${model_variant}" "${task}" >> "${tmp_summary}"
  cat >> "${tmp_summary}" <<EOF
- Source eval dir: \`${eval_dir}\`
- Destination dir: \`${dest_dir}\`
- adata_pred: ${pred_bytes} bytes
- adata_real: ${real_bytes} bytes

EOF

  status="planned"
  if [[ "${DRY_RUN}" == "0" ]]; then
    mkdir -p "${dest_dir}"
    write_provenance "${eval_dir}" "${dest_dir}" "${model_variant}" "${task}" "${pred}" "${real}" "${pred_bytes}" "${real_bytes}"
    transfer_file "${pred}" "${dest_pred}"
    transfer_file "${real}" "${dest_real}"
    status="archived"
  else
    echo "[found] ${model_variant} ${task}"
    echo "        pred: ${pred} (${pred_bytes} bytes)"
    echo "        real: ${real} (${real_bytes} bytes)"
    echo "        dest: ${dest_dir}"
  fi

  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "${status}" "${ACTION}" "${model_variant}" "${task}" "${eval_dir}" \
    "${pred}" "${real}" "${pred_bytes}" "${real_bytes}" "${dest_dir}" "${dest_pred}" "${dest_real}" >> "${tmp_manifest}"
done < <(find "${SRC_ROOT}" -type d -name 'eval_*.ckpt' -print0 | sort -z)

if [[ "${found}" -eq 0 ]]; then
  echo "[info] no eval directories with both adata_pred.h5ad and adata_real.h5ad found under ${SRC_ROOT}"
fi

if [[ "${DRY_RUN}" == "0" ]]; then
  cp "${tmp_manifest}" "${MANIFEST_TSV}"
  cp "${tmp_summary}" "${MANIFEST_MD}"
  echo "[manifest] ${MANIFEST_TSV}"
  echo "[summary] ${MANIFEST_MD}"
else
  echo
  echo "[dry-run] would write manifest to: ${MANIFEST_TSV}"
  echo "[dry-run] would write summary to: ${MANIFEST_MD}"
  echo "[dry-run] set DRY_RUN=0 to actually ${ACTION} files."
fi
