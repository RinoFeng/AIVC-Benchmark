#!/usr/bin/env python3
"""Prepare donor-balanced SLE raw counts for frozen scVI/scANVI query mapping."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from prepare_sle_state_hvg_pilot import map_cell_types
from sle_validation_utils import gene_symbols, read_column


DEFAULT_CELL_TYPES = "B Naive,CD14 Mono,CD16 Mono,CD4 Memory,CD4 Naive,NK"


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def stable_rng(seed: int, values: tuple[str, ...]) -> np.random.Generator:
    digest = hashlib.sha256((str(seed) + "\t" + "\t".join(values)).encode()).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], "little"))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-h5ad", type=Path, required=True)
    parser.add_argument("--reference-adata", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cell-types", default=DEFAULT_CELL_TYPES)
    parser.add_argument("--max-cells-per-donor-state-celltype", type=int, default=500)
    parser.add_argument("--block-rows", type=int, default=4096)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def analysis_state(disease: np.ndarray, state: np.ndarray) -> np.ndarray:
    result = np.char.title(state.astype(str))
    result[np.asarray(disease).astype(str) == "normal"] = "Healthy"
    return result


def main() -> None:
    args = parse_args()
    if args.output.exists() and not args.force:
        log(f"Output exists; reuse: {args.output}")
        return
    args.output.parent.mkdir(parents=True, exist_ok=True)
    wanted_types = [v.strip() for v in args.cell_types.split(",") if v.strip()]

    ref = ad.read_h5ad(args.reference_adata, backed="r")
    target_genes = np.asarray(ref.var_names.astype(str))
    ref.file.close()

    log(f"Read SLE metadata: {args.sle_h5ad}")
    with h5py.File(args.sle_h5ad, "r") as handle:
        keys = [
            "donor_id", "disease", "disease_state", "Processing_Cohort",
            "cell_type", "ct_cov", "sample_uuid", "sex",
        ]
        obs = pd.DataFrame({key: read_column(handle["obs"], key) for key in keys})
        obs["mapped_cell_type"] = map_cell_types(
            obs["cell_type"].astype(str).to_numpy(), obs["ct_cov"].astype(str).to_numpy()
        )
        obs["analysis_state"] = analysis_state(
            obs["disease"].astype(str).to_numpy(), obs["disease_state"].astype(str).to_numpy()
        )
        obs["source_row"] = np.arange(len(obs), dtype=np.int64)
        eligible = obs["mapped_cell_type"].isin(wanted_types) & obs["analysis_state"].isin(
            ["Healthy", "Managed", "Flare", "Treated"]
        )
        work = obs.loc[eligible].copy()
        selected_parts: list[np.ndarray] = []
        manifest_rows: list[dict[str, object]] = []
        group_cols = ["donor_id", "analysis_state", "mapped_cell_type"]
        for key, positions in work.groupby(group_cols, observed=True, sort=True).groups.items():
            donor, state, cell_type = map(str, key)
            rows = work.loc[positions, "source_row"].to_numpy(dtype=np.int64)
            cap = args.max_cells_per_donor_state_celltype
            n_take = min(len(rows), cap) if cap > 0 else len(rows)
            if n_take < len(rows):
                rows = stable_rng(args.seed, (donor, state, cell_type)).choice(
                    rows, n_take, replace=False
                )
            selected_parts.append(np.sort(rows))
            manifest_rows.append(
                {
                    "donor": donor, "analysis_state": state, "cell_type": cell_type,
                    "n_source": int(len(positions)), "n_selected": int(n_take),
                }
            )
        selected = np.sort(np.concatenate(selected_parts))
        manifest = pd.DataFrame(manifest_rows)
        log(
            f"Eligible={len(work):,}; selected={len(selected):,}; "
            f"donors={work.donor_id.nunique()}; strata={len(manifest):,}"
        )

        source_genes = np.asarray(gene_symbols(handle, "raw/var"), dtype=str)
        first_index: dict[str, int] = {}
        for idx, gene in enumerate(source_genes):
            first_index.setdefault(gene, idx)
        observed_targets = np.asarray(
            [idx for idx, gene in enumerate(target_genes) if gene in first_index], dtype=np.int64
        )
        observed_sources = np.asarray(
            [first_index[target_genes[idx]] for idx in observed_targets], dtype=np.int64
        )
        mapping = pd.DataFrame(
            {
                "target_column": np.arange(len(target_genes)),
                "gene": target_genes,
                "source_column": [first_index.get(gene, -1) for gene in target_genes],
            }
        )
        mapping["observed"] = mapping["source_column"].ge(0)
        log(
            f"Gene mapping observed={len(observed_targets):,}/{len(target_genes):,}; "
            f"missing={len(target_genes)-len(observed_targets):,}"
        )

        xgroup = handle["raw/X"]
        source_shape = tuple(int(v) for v in xgroup.attrs["shape"])
        data_ds, indices_ds, indptr_ds = xgroup["data"], xgroup["indices"], xgroup["indptr"]
        chunks: list[sparse.csr_matrix] = []
        pointer = 0
        started = time.time()
        for start in range(0, source_shape[0], args.block_rows):
            end = min(start + args.block_rows, source_shape[0])
            right = int(np.searchsorted(selected, end, side="left"))
            if right > pointer:
                ptr = np.asarray(indptr_ds[start : end + 1], dtype=np.int64)
                left_nnz, right_nnz = int(ptr[0]), int(ptr[-1])
                block = sparse.csr_matrix(
                    (
                        np.asarray(data_ds[left_nnz:right_nnz], dtype=np.float32),
                        np.asarray(indices_ds[left_nnz:right_nnz], dtype=np.int32),
                        ptr - left_nnz,
                    ),
                    shape=(end - start, source_shape[1]),
                )
                local_rows = selected[pointer:right] - start
                observed = block[local_rows][:, observed_sources].tocoo(copy=False)
                projected = sparse.csr_matrix(
                    (
                        observed.data,
                        (observed.row, observed_targets[observed.col]),
                    ),
                    shape=(len(local_rows), len(target_genes)),
                    dtype=np.float32,
                )
                projected.sum_duplicates()
                projected.sort_indices()
                chunks.append(projected)
                pointer = right
            if start == 0 or end == source_shape[0] or (start // args.block_rows) % 50 == 0:
                log(
                    f"Raw-count scan {end:,}/{source_shape[0]:,}; "
                    f"extracted={pointer:,}; elapsed={time.time()-started:.1f}s"
                )
        if pointer != len(selected):
            raise RuntimeError(f"Extracted {pointer:,}/{len(selected):,} selected rows")

    matrix = sparse.vstack(chunks, format="csr", dtype=np.float32)
    if matrix.shape != (len(selected), len(target_genes)):
        raise RuntimeError(f"Unexpected output shape: {matrix.shape}")
    if matrix.nnz and not np.allclose(matrix.data, np.round(matrix.data)):
        raise ValueError("SLE raw/X contains non-integer values; refusing NB query preparation")

    out_obs = obs.iloc[selected].copy()
    out_obs.index = pd.Index([f"SLE_{row}" for row in selected], dtype=str)
    out_obs["donor"] = out_obs["donor_id"].astype(str)
    out_obs["cell_type"] = out_obs["mapped_cell_type"].astype(str)
    cohort = out_obs["Processing_Cohort"].astype(str).str.removesuffix(".0")
    out_obs["reference_batch"] = pd.Categorical(
        "SLE_C" + cohort, categories=["SLE_C1", "SLE_C2", "SLE_C3", "SLE_C4"]
    )
    out_obs["scanvi_label"] = pd.Categorical(
        out_obs["cell_type"], categories=sorted(wanted_types) + ["Unknown"]
    )
    out = ad.AnnData(
        X=matrix,
        obs=out_obs,
        var=pd.DataFrame(index=pd.Index(target_genes, dtype=str)),
    )
    out.layers["counts"] = out.X
    out.uns["query_preparation"] = {
        "source": str(args.sle_h5ad),
        "reference_adata": str(args.reference_adata),
        "matrix": "raw/X integer counts",
        "seed": args.seed,
        "max_cells_per_donor_state_celltype": args.max_cells_per_donor_state_celltype,
        "missing_reference_genes_zero_filled": int((~mapping.observed).sum()),
        "disease_rows_not_used_for_adapter_training": True,
    }
    tmp = args.output.with_suffix(".partial.h5ad")
    log(f"Write query data {out.shape}, nnz={out.X.nnz:,}: {args.output}")
    out.write_h5ad(tmp, compression="lzf")
    tmp.replace(args.output)
    manifest.to_csv(args.output.with_suffix(".sampling_manifest.tsv"), sep="\t", index=False)
    mapping.to_csv(args.output.with_suffix(".gene_mapping.tsv"), sep="\t", index=False)
    summary = {
        "output": str(args.output), "shape": list(out.shape), "nnz": int(out.X.nnz),
        "n_donors": int(out.obs.donor.nunique()),
        "state_counts": out.obs.analysis_state.value_counts().to_dict(),
        "cohort_counts": out.obs.reference_batch.value_counts().to_dict(),
        "cell_type_counts": out.obs.cell_type.value_counts().to_dict(),
        "n_observed_genes": int(mapping.observed.sum()),
        "n_missing_genes": int((~mapping.observed).sum()),
    }
    args.output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    log(f"Preparation complete: {json.dumps(summary)}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
