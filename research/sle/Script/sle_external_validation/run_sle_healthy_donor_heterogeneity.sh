#!/usr/bin/env bash
set -euo pipefail

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm}"
SCENARIOS="${SCENARIOS:-c2_managed_vs_healthy}"
PARSE_PROFILE_CACHE="${PARSE_PROFILE_CACHE:-/data/zyfeng/State/results/sle_external_validation_20260831/cache/parse_pbs_train8_donor_balanced_profiles.npz}"

mkdir -p "${OUT_ROOT}/logs"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${OUT_ROOT}/.matplotlib}"
mkdir -p "${MPLCONFIGDIR}"
SCENARIO_TAG="$(printf '%s' "${SCENARIOS}" | tr ' /' '__' | tr -cd '[:alnum:]_.-')"
LOG="${OUT_ROOT}/logs/healthy_heterogeneity.${SCENARIO_TAG}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1

echo "canonical_log=${LOG}"
echo "host=$(hostname) pid=$$ cwd=$(pwd)"
echo "python=${PYTHON} scenarios=${SCENARIOS}"
echo "parse_profile_cache=${PARSE_PROFILE_CACHE}"
echo "mplconfigdir=${MPLCONFIGDIR}"

for scenario in ${SCENARIOS}; do
  root="${OUT_ROOT}/${scenario}"
  echo "[$(date '+%F %T')] START scenario=${scenario}"
  "${PYTHON}" "${SCRIPT_DIR}/analyze_sle_healthy_donor_heterogeneity.py" \
    --reference-h5ad "${root}/prepared/reference_real.h5ad" \
    --gene-mapping "${root}/prepared/gene_mapping.tsv" \
    --parse-profile-cache "${PARSE_PROFILE_CACHE}" \
    --outdir "${root}/healthy_donor_heterogeneity"
  echo "[$(date '+%F %T')] COMPLETE scenario=${scenario}"
done

echo "[$(date '+%F %T')] COMPLETE log=${LOG}"
