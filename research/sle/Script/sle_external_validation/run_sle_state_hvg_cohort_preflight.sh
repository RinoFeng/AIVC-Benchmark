#!/usr/bin/env bash
set -euo pipefail

ACTION="${1:-}"
case "${ACTION}" in
  prepare|qc|fit-anchor|apply-anchor|all-preflight) ;;
  *)
    cat >&2 <<'EOF'
Usage: bash run_sle_state_hvg_cohort_preflight.sh ACTION

Actions:
  prepare        Build separate cohort-specific comparison inputs.
  qc             Audit unanchored healthy/PBS compatibility.
  fit-anchor     Fit donor-held-out healthy/PBS mean-shift anchors.
  apply-anchor   Materialize anchored State inputs after the anchor gate passes.
  all-preflight  Run prepare, qc, and fit-anchor; intentionally stop before apply.
EOF
    exit 2
    ;;
esac

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SLE_H5AD="${SLE_H5AD:-/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad}"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm}"
SUMMARY_ROOT="${SUMMARY_ROOT:-/data/zyfeng/State/results/summary/sle_external_validation_20260831}"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv}"
NORMALIZATION_GENE_REFERENCE_H5AD="${NORMALIZATION_GENE_REFERENCE_H5AD:-/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad}"
PARSE_CELL_TYPES="${PARSE_CELL_TYPES:-${SUMMARY_ROOT}/parse_pbmc_cell_types.txt}"
PARSE_CYTOKINES="${PARSE_CYTOKINES:-${SUMMARY_ROOT}/parse_pbmc_supported_cytokines.txt}"
PARSE_H5AD="${PARSE_H5AD:-/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad}"
SCENARIOS="${SCENARIOS:-c2_managed_vs_healthy c4_managed_vs_healthy c3_flare_vs_managed}"
FORCE_PREPARE="${FORCE_PREPARE:-0}"
FORCE_APPLY="${FORCE_APPLY:-0}"
REQUIRE_ANCHOR_PASS="${REQUIRE_ANCHOR_PASS:-1}"
MAX_PARSE_CELLS_PER_DONOR_CELLTYPE="${MAX_PARSE_CELLS_PER_DONOR_CELLTYPE:-128}"
CELL_TYPES="${CELL_TYPES:-CD14 Mono,CD16 Mono,CD4 Naive,CD4 Memory,B Naive,NK}"
PARSE_PROFILE_CACHE="${PARSE_PROFILE_CACHE:-/data/zyfeng/State/results/sle_external_validation_20260831/cache/parse_pbs_train8_donor_balanced_profiles.npz}"
PARSE_EXCLUDE_DONORS="${PARSE_EXCLUDE_DONORS:-Donor1,Donor3,Donor4,Donor6}"

mkdir -p "${OUT_ROOT}/logs"
SCENARIO_TAG="$(printf '%s' "${SCENARIOS}" | tr ' /' '__' | tr -cd '[:alnum:]_.-')"
LOG="${OUT_ROOT}/logs/${ACTION}.${SCENARIO_TAG}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1

echo "canonical_log=${LOG}"
echo "host=$(hostname) pid=$$ cwd=$(pwd)"
echo "python=${PYTHON}"
echo "sle_h5ad=${SLE_H5AD}"
echo "parse_h5ad=${PARSE_H5AD}"
echo "gene_list=${GENE_LIST}"
echo "normalization_gene_reference_h5ad=${NORMALIZATION_GENE_REFERENCE_H5AD}"
echo "parse_profile_cache=${PARSE_PROFILE_CACHE}"
echo "parse_exclude_donors=${PARSE_EXCLUDE_DONORS}"
echo "force_prepare=${FORCE_PREPARE} force_apply=${FORCE_APPLY} require_anchor_pass=${REQUIRE_ANCHOR_PASS}"

scenario_values() {
  case "$1" in
    c2_managed_vs_healthy) echo "2 managed_vs_healthy" ;;
    c4_managed_vs_healthy) echo "4 managed_vs_healthy" ;;
    c3_flare_vs_managed) echo "3 flare_vs_managed" ;;
    *) echo "unknown scenario: $1" >&2; return 2 ;;
  esac
}

check_normalization_contract() {
  local reference="$1"
  "${PYTHON}" - "${reference}" "${NORMALIZATION_GENE_REFERENCE_H5AD}" <<'PY'
import sys
import anndata as ad

reference, expected = sys.argv[1:]
adata = ad.read_h5ad(reference, backed="r")
normalization = dict(adata.uns.get("normalization", {}))
actual = normalization.get("normalization_gene_reference_h5ad")
n_genes = int(normalization.get("n_reference_normalization_genes", 0))
if actual != expected or n_genes != 18308:
    raise SystemExit(
        "Prepared input violates the ST+HVG normalization contract: "
        f"reference={reference}, actual_gene_reference={actual!r}, "
        f"expected_gene_reference={expected!r}, n_reference_genes={n_genes}. "
        "Rebuild in a clean output root before QC/anchor fitting."
    )
print(f"normalization_contract=pass n_reference_genes={n_genes} reference={actual}")
PY
}

check_anchor_gate() {
  local summary="$1"
  if [[ "${REQUIRE_ANCHOR_PASS}" == "1" ]]; then
    "${PYTHON}" -c 'import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d["validation_pass"] else 3)' \
      "${summary}" || {
        echo "Anchor validation failed: ${summary}" >&2
        echo "Do not apply by default. Set REQUIRE_ANCHOR_PASS=0 only for a labeled engineering sensitivity run." >&2
        return 3
      }
  fi
}

ensure_parse_cache() {
  if [[ ! -s "${PARSE_PROFILE_CACHE}" ]]; then
    echo "[$(date '+%F %T')] build Parse PBS profile cache once: ${PARSE_PROFILE_CACHE}"
    "${PYTHON}" "${SCRIPT_DIR}/build_parse_pbs_profile_cache.py" \
      --parse-h5ad "${PARSE_H5AD}" \
      --gene-list "${GENE_LIST}" \
      --cell-types "${CELL_TYPES}" \
      --exclude-donors "${PARSE_EXCLUDE_DONORS}" \
      --max-cells-per-donor-celltype "${MAX_PARSE_CELLS_PER_DONOR_CELLTYPE}" \
      --output "${PARSE_PROFILE_CACHE}"
  fi
}

run_prepare() {
  local scenario="$1" cohort="$2" comparison="$3" root="${OUT_ROOT}/${scenario}"
  local force_args=()
  [[ "${FORCE_PREPARE}" == "1" ]] && force_args+=(--force)
  "${PYTHON}" "${SCRIPT_DIR}/prepare_sle_state_hvg_comparison.py" \
    --sle-h5ad "${SLE_H5AD}" \
    --gene-list "${GENE_LIST}" \
    --normalization-gene-reference-h5ad "${NORMALIZATION_GENE_REFERENCE_H5AD}" \
    --parse-cell-types "${PARSE_CELL_TYPES}" \
    --parse-cytokines "${PARSE_CYTOKINES}" \
    --comparison "${comparison}" \
    --processing-cohort "${cohort}" \
    --outdir "${root}/prepared" \
    "${force_args[@]}"
}

run_qc() {
  local scenario="$1" root="${OUT_ROOT}/${scenario}"
  check_normalization_contract "${root}/prepared/reference_real.h5ad"
  ensure_parse_cache
  "${PYTHON}" "${SCRIPT_DIR}/assess_sle_parse_control_compatibility.py" \
    --sle-reference "${root}/prepared/reference_real.h5ad" \
    --parse-h5ad "${PARSE_H5AD}" \
    --gene-list "${GENE_LIST}" \
    --gene-mapping "${root}/prepared/gene_mapping.tsv" \
    --parse-profile-cache "${PARSE_PROFILE_CACHE}" \
    --max-parse-cells-per-donor-celltype "${MAX_PARSE_CELLS_PER_DONOR_CELLTYPE}" \
    --outdir "${root}/control_qc_unanchored"
}

run_fit_anchor() {
  local scenario="$1" root="${OUT_ROOT}/${scenario}"
  check_normalization_contract "${root}/prepared/reference_real.h5ad"
  ensure_parse_cache
  "${PYTHON}" "${SCRIPT_DIR}/fit_sle_parse_control_anchor.py" \
    --sle-reference "${root}/prepared/reference_real.h5ad" \
    --parse-h5ad "${PARSE_H5AD}" \
    --gene-list "${GENE_LIST}" \
    --gene-mapping "${root}/prepared/gene_mapping.tsv" \
    --parse-profile-cache "${PARSE_PROFILE_CACHE}" \
    --method mean_shift \
    --max-parse-cells-per-donor-celltype "${MAX_PARSE_CELLS_PER_DONOR_CELLTYPE}" \
    --outdir "${root}/anchor_mean_shift"
}

run_apply_anchor() {
  local scenario="$1" root="${OUT_ROOT}/${scenario}"
  local anchor_root="${root}/anchor_mean_shift"
  check_normalization_contract "${root}/prepared/reference_real.h5ad"
  check_anchor_gate "${anchor_root}/anchor_summary.json"
  mkdir -p "${anchor_root}/state_input"
  if [[ -e "${anchor_root}/state_input/train_data.h5ad" && "${FORCE_APPLY}" != "1" ]]; then
    echo "Anchored input exists; use FORCE_APPLY=1 to rebuild: ${anchor_root}/state_input/train_data.h5ad"
  else
    "${PYTHON}" "${SCRIPT_DIR}/apply_sle_control_anchor.py" \
      --input-h5ad "${root}/prepared/state_input/train_data.h5ad" \
      --anchor "${anchor_root}/healthy_parse_anchor.npz" \
      --output-h5ad "${anchor_root}/state_input/train_data.h5ad" \
      --audit-tsv "${anchor_root}/anchor_application_audit.tsv"
  fi
  sed "s|${root}/prepared/state_input|${anchor_root}/state_input|g" \
    "${root}/prepared/sle_state_external.toml" > "${anchor_root}/sle_state_external.toml"
}

echo "[$(date '+%F %T')] START action=${ACTION} scenarios=${SCENARIOS}"
for scenario in ${SCENARIOS}; do
  read -r cohort comparison <<< "$(scenario_values "${scenario}")"
  echo "[$(date '+%F %T')] scenario=${scenario} cohort=${cohort} comparison=${comparison}"
  case "${ACTION}" in
    prepare) run_prepare "${scenario}" "${cohort}" "${comparison}" ;;
    qc) run_qc "${scenario}" ;;
    fit-anchor) run_fit_anchor "${scenario}" ;;
    apply-anchor) run_apply_anchor "${scenario}" ;;
    all-preflight)
      run_prepare "${scenario}" "${cohort}" "${comparison}"
      run_qc "${scenario}"
      run_fit_anchor "${scenario}"
      ;;
  esac
done
echo "[$(date '+%F %T')] COMPLETE log=${LOG}"
