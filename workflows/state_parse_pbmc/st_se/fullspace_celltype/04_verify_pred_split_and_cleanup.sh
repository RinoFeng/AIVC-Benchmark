#!/usr/bin/env bash
set -euo pipefail

PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
BASE_DIR="${BASE_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
PRED_SRC="${PRED_SRC:-${BASE_DIR}/adata_pred.h5ad}"
SPLIT_ROOT="${SPLIT_ROOT:-${BASE_DIR}/split_by_cell_type_full_space_for_cell_eval}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_se/logs}"
CONFIRM_DELETE="${CONFIRM_DELETE:-0}"
AUDIT_JSON="${AUDIT_JSON:-${LOG_DIR}/stse_celltype_pred_split_verification.$(date +%Y%m%d_%H%M%S).json}"

[[ -s "${PRED_SRC}" ]] || { echo "[error] missing original pred: ${PRED_SRC}" >&2; exit 1; }
[[ -s "${SPLIT_ROOT}/split_dense_pred_manifest.json" ]] || {
  echo "[error] missing pred split manifest under ${SPLIT_ROOT}" >&2
  exit 1
}
mkdir -p "${LOG_DIR}"

echo "[$(date '+%F %T')] strict pred split verification"
echo "PRED_SRC=${PRED_SRC}"
echo "SPLIT_ROOT=${SPLIT_ROOT}"
echo "AUDIT_JSON=${AUDIT_JSON}"

"${PYTHON_BIN}" - "${PRED_SRC}" "${SPLIT_ROOT}" "${AUDIT_JSON}" <<'PY'
import json
from pathlib import Path
import sys

import h5py
import numpy as np

source_path = Path(sys.argv[1])
split_root = Path(sys.argv[2])
audit_path = Path(sys.argv[3])
expected = {
    "B_Intermediate_Memory": "B Intermediate/Memory",
    "CD4_Memory": "CD4 Memory",
    "CD14_Mono": "CD14 Mono",
    "pDC": "pDC",
}


def decode(values):
    values = np.asarray(values)
    return np.asarray(
        [value.decode() if isinstance(value, bytes) else str(value) for value in values]
    )


def categorical_values(handle, key):
    node = handle[key]
    if isinstance(node, h5py.Group) and "codes" in node and "categories" in node:
        categories = decode(node["categories"][:])
        codes = np.asarray(node["codes"][:], dtype=np.int64)
        result = np.empty(codes.shape[0], dtype=object)
        valid = codes >= 0
        result[~valid] = ""
        result[valid] = categories[codes[valid]]
        return result.astype(str)
    if isinstance(node, h5py.Dataset):
        return decode(node[:])
    raise TypeError(f"unsupported categorical encoding at {key}")


part_files = sorted(
    str(path) for path in split_root.rglob("*") if path.is_file() and ".part" in path.name
)
if part_files:
    raise RuntimeError(f"temporary part files remain: {part_files}")

records = []
with h5py.File(source_path, "r") as source:
    if not isinstance(source["X"], h5py.Dataset):
        raise TypeError("strict cleanup validator currently requires dense HDF5 X")
    source_shape = tuple(source["X"].shape)
    source_celltypes = categorical_values(source, "obs/cell_type")
    source_var = decode(source["var/_index"][:])
    source_obs = source["obs/_index"]
    represented = set(source_celltypes.tolist())
    expected_values = set(expected.values())
    if represented != expected_values:
        raise RuntimeError(
            f"source cell_type values differ: found={sorted(represented)} "
            f"expected={sorted(expected_values)}"
        )

    total_rows = 0
    for label, value in expected.items():
        pred_path = split_root / label / "adata_pred.h5ad"
        real_path = split_root / label / "adata_real.h5ad"
        if not pred_path.is_file() or pred_path.stat().st_size == 0:
            raise FileNotFoundError(f"missing pred split: {pred_path}")
        if not real_path.is_file() or real_path.stat().st_size == 0:
            raise FileNotFoundError(f"missing real split: {real_path}")

        source_rows = np.flatnonzero(source_celltypes == value)
        n_rows = int(source_rows.size)
        total_rows += n_rows
        with h5py.File(pred_path, "r") as pred, h5py.File(real_path, "r") as real:
            pred_shape = tuple(pred["X"].shape)
            real_shape = tuple(real["X"].shape)
            shape_ok = pred_shape == (n_rows, source_shape[1]) == real_shape
            var_ok = (
                np.array_equal(decode(pred["var/_index"][:]), source_var)
                and np.array_equal(decode(real["var/_index"][:]), source_var)
            )
            celltype_ok = set(categorical_values(pred, "obs/cell_type").tolist()) == {value}

            obs_ok = True
            chunk_size = 131072
            for start in range(0, n_rows, chunk_size):
                end = min(start + chunk_size, n_rows)
                source_names = decode(source_obs[source_rows[start:end]])
                pred_names = decode(pred["obs/_index"][start:end])
                real_names = decode(real["obs/_index"][start:end])
                if not (
                    np.array_equal(pred_names, source_names)
                    and np.array_equal(real_names, source_names)
                ):
                    obs_ok = False
                    break

            x_sample_ok = True
            row_samples = sorted({0, n_rows // 4, n_rows // 2, 3 * n_rows // 4, n_rows - 1})
            gene_samples = sorted(
                {0, 1, source_shape[1] // 4, source_shape[1] // 2, source_shape[1] - 1}
            )
            for output_row in row_samples:
                source_row = int(source_rows[output_row])
                source_values = np.asarray(source["X"][source_row, gene_samples])
                pred_values = np.asarray(pred["X"][output_row, gene_samples])
                if not np.array_equal(source_values, pred_values, equal_nan=True):
                    x_sample_ok = False
                    break

            pair_ok = bool(shape_ok and var_ok and celltype_ok and obs_ok and x_sample_ok)
            record = {
                "label": label,
                "cell_type": value,
                "shape": list(pred_shape),
                "shape_ok": shape_ok,
                "obs_names_ok": obs_ok,
                "var_names_ok": var_ok,
                "cell_type_ok": celltype_ok,
                "sampled_X_matches_source": x_sample_ok,
                "ok": pair_ok,
            }
            records.append(record)
            print(
                f"[verify] {label} shape={pred_shape} shape_ok={shape_ok} "
                f"obs_names_ok={obs_ok} var_names_ok={var_ok} "
                f"cell_type_ok={celltype_ok} sampled_X_ok={x_sample_ok} ok={pair_ok}",
                flush=True,
            )

    row_sum_ok = total_rows == source_shape[0]
    all_ok = row_sum_ok and all(record["ok"] for record in records)
    audit = {
        "source": str(source_path),
        "source_shape": list(source_shape),
        "split_root": str(split_root),
        "temporary_part_files": part_files,
        "split_row_sum": total_rows,
        "row_sum_ok": row_sum_ok,
        "records": records,
        "status": "PASS" if all_ok else "FAIL",
    }

audit_path.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n")
print(f"[verify] row_sum={total_rows} source_rows={source_shape[0]} row_sum_ok={row_sum_ok}")
print(f"[verify] status={audit['status']} audit={audit_path}")
raise SystemExit(0 if audit["status"] == "PASS" else 1)
PY

echo "[$(date '+%F %T')] verification PASS"
if [[ "${CONFIRM_DELETE}" == "1" ]]; then
  echo "[delete] ${PRED_SRC}"
  rm -f -- "${PRED_SRC}"
  [[ ! -e "${PRED_SRC}" ]] || { echo "[error] original pred still exists" >&2; exit 1; }
  echo "[$(date '+%F %T')] original combined pred deleted"
else
  echo "[dry-run] verification passed; would delete ${PRED_SRC}"
  echo "[dry-run] rerun with CONFIRM_DELETE=1 to delete it"
fi

df -h /data_fast /data || true
