#!/usr/bin/env python3
"""Build donor-level SLE pseudobulks and adjusted disease signatures.

The raw-count matrix is streamed once. Differential effects are estimated on
donor pseudobulk log-CPM values with an OLS design that always includes disease
status and conditionally includes identifiable age, sex, and ancestry terms.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import t as student_t

from prepare_sle_state_hvg_pilot import DEFAULT_CELL_TYPES, build_projection, load_aliases, map_cell_types
from sle_validation_utils import gene_symbols, majority, read_column


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-h5ad", type=Path, required=True)
    parser.add_argument("--gene-reference-h5ad", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--cell-types", default=DEFAULT_CELL_TYPES)
    parser.add_argument("--cohorts", default="2.0,4.0")
    parser.add_argument(
        "--states",
        default="healthy,managed",
        help="Comma-separated analysis states retained in the pseudobulk cache.",
    )
    parser.add_argument(
        "--skip-default-signatures",
        action="store_true",
        help="Only build the reusable pseudobulk cache; skip the built-in C2/C4 managed-vs-healthy analyses.",
    )
    parser.add_argument("--min-cells-per-pseudobulk", type=int, default=10)
    parser.add_argument("--row-block-size", type=int, default=10000)
    parser.add_argument("--alias-tsv", type=Path)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    pvalues = np.asarray(pvalues, dtype=float)
    result = np.full_like(pvalues, np.nan)
    valid = np.isfinite(pvalues)
    values = pvalues[valid]
    if len(values) == 0:
        return result
    order = np.argsort(values)
    ranked = values[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    restored = np.empty_like(adjusted)
    restored[order] = np.clip(adjusted, 0, 1)
    result[valid] = restored
    return result


def age_years(value: str) -> float:
    match = re.search(r"(\d+(?:\.\d+)?)", str(value))
    return float(match.group(1)) if match else float("nan")


def add_if_identifiable(columns: list[np.ndarray], names: list[str], candidate: np.ndarray, name: str) -> None:
    candidate = np.asarray(candidate, dtype=float)
    current = np.column_stack(columns)
    trial = np.column_stack([current, candidate])
    if np.linalg.matrix_rank(trial) > np.linalg.matrix_rank(current):
        columns.append(candidate)
        names.append(name)


def design_matrix(meta: pd.DataFrame) -> tuple[np.ndarray, list[str]]:
    disease = meta["analysis_state"].eq("managed").astype(float).to_numpy()
    columns = [np.ones(len(meta)), disease]
    names = ["intercept", "disease_managed"]

    age = meta["age_years"].astype(float).to_numpy()
    if np.isfinite(age).sum() == len(age) and np.nanstd(age) > 0:
        age = (age - np.mean(age)) / np.std(age)
        add_if_identifiable(columns, names, age, "age_z")

    for source, prefix in (("sex", "sex"), ("ethnicity", "ancestry")):
        categories = sorted(x for x in meta[source].astype(str).unique() if x not in {"NA", "nan", ""})
        for category in categories[1:]:
            add_if_identifiable(
                columns,
                names,
                meta[source].astype(str).eq(category).astype(float).to_numpy(),
                f"{prefix}_{category}",
            )
    return np.column_stack(columns), names


def fit_signature(counts: sp.csr_matrix, meta: pd.DataFrame, genes: list[str], observed: np.ndarray) -> tuple[pd.DataFrame, dict]:
    library = np.asarray(counts[:, observed].sum(axis=1)).ravel().astype(float)
    if np.any(library <= 0):
        raise ValueError("pseudobulk with zero observed-gene library size")
    dense = counts.toarray().astype(np.float64, copy=False)
    log_cpm = np.log2((dense + 0.5) / (library[:, None] + 1.0) * 1e6)
    x, design_names = design_matrix(meta)
    disease_idx = design_names.index("disease_managed")
    rank = int(np.linalg.matrix_rank(x))
    df = len(meta) - rank
    if df < 3:
        raise ValueError(f"insufficient residual degrees of freedom: n={len(meta)}, rank={rank}")
    xtx_inv = np.linalg.pinv(x.T @ x)
    beta = xtx_inv @ x.T @ log_cpm
    resid = log_cpm - x @ beta
    sigma2 = np.sum(resid * resid, axis=0) / df
    se = np.sqrt(np.maximum(sigma2 * xtx_inv[disease_idx, disease_idx], 0))
    effect = beta[disease_idx]
    t_stat = np.divide(effect, se, out=np.full_like(effect, np.nan), where=se > 0)
    pvalue = 2 * student_t.sf(np.abs(t_stat), df=df)
    healthy = meta["analysis_state"].eq("healthy").to_numpy()
    managed = meta["analysis_state"].eq("managed").to_numpy()
    unadjusted = log_cpm[managed].mean(axis=0) - log_cpm[healthy].mean(axis=0)
    frame = pd.DataFrame({
        "gene": genes,
        "observed_in_sle": observed,
        "log2fc_adjusted": effect,
        "log2fc_unadjusted": unadjusted,
        "standard_error": se,
        "t_stat": t_stat,
        "pvalue": pvalue,
        "fdr_bh": bh_adjust(pvalue),
        "mean_logcpm_healthy": log_cpm[healthy].mean(axis=0),
        "mean_logcpm_managed": log_cpm[managed].mean(axis=0),
    })
    diagnostics = {
        "n_samples": int(len(meta)),
        "n_healthy": int(healthy.sum()),
        "n_managed": int(managed.sum()),
        "design_columns": design_names,
        "design_rank": rank,
        "residual_df": int(df),
        "median_library_size_observed_genes": float(np.median(library)),
    }
    return frame, diagnostics


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s %(message)s")
    args.outdir.mkdir(parents=True, exist_ok=True)
    complete = args.outdir / "P0_PSEUDOBULK_COMPLETE.json"
    if complete.exists() and not args.force:
        logging.info("complete output exists; use --force to rebuild")
        return

    selected_cell_types = [x.strip() for x in args.cell_types.split(",") if x.strip()]
    selected_cohorts = [x.strip() for x in args.cohorts.split(",") if x.strip()]
    selected_states = [x.strip() for x in args.states.split(",") if x.strip()]
    with h5py.File(args.gene_reference_h5ad, "r") as handle:
        target_genes = list(map(str, gene_symbols(handle, "var")))
    if len(target_genes) != len(set(target_genes)):
        raise ValueError("target gene reference contains duplicate symbols")

    logging.info("reading metadata")
    with h5py.File(args.sle_h5ad, "r") as handle:
        keys = [
            "donor_id", "disease", "disease_state", "Processing_Cohort", "cell_type", "ct_cov",
            "sex", "self_reported_ethnicity", "development_stage", "sample_uuid",
        ]
        obs = pd.DataFrame({key: read_column(handle["obs"], key) for key in keys})
        obs.index = np.arange(len(obs), dtype=np.int64)
        obs["mapped_cell_type"] = map_cell_types(obs["cell_type"].to_numpy(), obs["ct_cov"].to_numpy())
        obs["analysis_state"] = np.where(obs["disease"].eq("normal"), "healthy", obs["disease_state"])
        keep = (
            obs["Processing_Cohort"].astype(str).isin(selected_cohorts)
            & obs["analysis_state"].isin(selected_states)
            & obs["mapped_cell_type"].isin(selected_cell_types)
        )
        selected = obs.loc[keep].copy()
        group_cols = ["Processing_Cohort", "analysis_state", "donor_id", "mapped_cell_type"]
        counts_per_group = selected.groupby(group_cols, observed=True).size().rename("n_cells").reset_index()
        valid_groups = counts_per_group[counts_per_group["n_cells"] >= args.min_cells_per_pseudobulk].copy()
        valid_key = pd.MultiIndex.from_frame(valid_groups[group_cols])
        selected_key = pd.MultiIndex.from_frame(selected[group_cols])
        selected = selected[selected_key.isin(valid_key)].copy()
        group_key = pd.MultiIndex.from_frame(selected[group_cols])
        unique_keys = pd.MultiIndex.from_frame(valid_groups[group_cols])
        key_to_id = {key: idx for idx, key in enumerate(unique_keys.tolist())}
        selected["group_id"] = [key_to_id[key] for key in group_key.tolist()]

        source_genes = gene_symbols(handle, "raw/var")
        projection, mapping = build_projection(source_genes, target_genes, load_aliases(args.alias_tsv))
        observed = mapping["observed"].to_numpy(dtype=bool)
        raw = handle["raw/X"]
        shape = tuple(int(x) for x in raw.attrs["shape"])
        indptr_ds, data_ds, indices_ds = raw["indptr"], raw["data"], raw["indices"]
        sums = sp.csr_matrix((len(unique_keys), len(target_genes)), dtype=np.float64)
        selected_group_ids = np.full(shape[0], -1, dtype=np.int32)
        selected_group_ids[selected.index.to_numpy(dtype=np.int64)] = selected["group_id"].to_numpy(dtype=np.int32)
        logging.info("streaming raw counts: rows=%d genes=%d groups=%d", shape[0], shape[1], len(unique_keys))
        for start in range(0, shape[0], args.row_block_size):
            end = min(start + args.row_block_size, shape[0])
            local_groups = selected_group_ids[start:end]
            wanted = local_groups >= 0
            ptr = np.asarray(indptr_ds[start : end + 1], dtype=np.int64)
            base, stop = int(ptr[0]), int(ptr[-1])
            block = sp.csr_matrix(
                (
                    np.asarray(data_ds[base:stop], dtype=np.float32),
                    np.asarray(indices_ds[base:stop], dtype=np.int32),
                    ptr - base,
                ),
                shape=(end - start, shape[1]),
            )
            if wanted.any():
                projected = block[wanted] @ projection
                rows = local_groups[wanted]
                assign = sp.csr_matrix(
                    (np.ones(len(rows), dtype=np.float32), (rows, np.arange(len(rows)))),
                    shape=(len(unique_keys), len(rows)),
                )
                sums = sums + (assign @ projected).tocsr()
            if start == 0 or end == shape[0] or end % 100000 == 0:
                logging.info("raw rows processed=%d/%d", end, shape[0])
        sums = sums.tocsr()

    group_meta = valid_groups.copy()
    group_meta["group_id"] = np.arange(len(group_meta), dtype=int)
    donor_meta_rows = []
    for group_id, row in group_meta.set_index("group_id").iterrows():
        part = selected[selected["group_id"].eq(group_id)]
        donor_meta_rows.append({
            "group_id": group_id,
            "sex": majority(part["sex"].to_numpy()),
            "ethnicity": majority(part["self_reported_ethnicity"].to_numpy()),
            "development_stage": majority(part["development_stage"].to_numpy()),
            "age_years": age_years(majority(part["development_stage"].to_numpy())),
            "n_samples": int(part["sample_uuid"].nunique()),
        })
    group_meta = group_meta.merge(pd.DataFrame(donor_meta_rows), on="group_id", how="left")
    group_meta.to_csv(args.outdir / "pseudobulk_sample_metadata.tsv", sep="\t", index=False)
    mapping.to_csv(args.outdir / "gene_mapping.tsv", sep="\t", index=False)
    sp.save_npz(args.outdir / "pseudobulk_raw_counts.npz", sums)

    c2_managed = set(group_meta.loc[
        group_meta["Processing_Cohort"].astype(str).eq("2.0")
        & group_meta["analysis_state"].eq("managed"), "donor_id"
    ].astype(str))
    c4_managed = set(group_meta.loc[
        group_meta["Processing_Cohort"].astype(str).eq("4.0")
        & group_meta["analysis_state"].eq("managed"), "donor_id"
    ].astype(str))
    overlap_managed = sorted(c2_managed & c4_managed)
    (args.outdir / "c2_c4_overlapping_managed_donors.txt").write_text("\n".join(overlap_managed) + "\n")

    diagnostics_rows = []
    signatures_dir = args.outdir / "signatures"
    signatures_dir.mkdir(exist_ok=True)
    analysis_sets = [
        ("c2_discovery", "2.0", set()),
        ("c4_independent_replication", "4.0", set(overlap_managed)),
        ("c4_all_sensitivity", "4.0", set()),
    ]
    for analysis_name, cohort, excluded_managed in ([] if args.skip_default_signatures else analysis_sets):
        for cell_type in selected_cell_types:
            mask = (
                group_meta["Processing_Cohort"].astype(str).eq(cohort)
                & group_meta["mapped_cell_type"].eq(cell_type)
                & group_meta["analysis_state"].isin(["healthy", "managed"])
            )
            if excluded_managed:
                mask &= ~(
                    group_meta["analysis_state"].eq("managed")
                    & group_meta["donor_id"].astype(str).isin(excluded_managed)
                )
            idx = group_meta.index[mask].to_numpy(dtype=int)
            meta = group_meta.loc[idx].reset_index(drop=True)
            if meta["analysis_state"].nunique() < 2:
                logging.warning("skip %s %s: missing disease group", analysis_name, cell_type)
                continue
            frame, diagnostics = fit_signature(sums[idx], meta, target_genes, observed)
            frame.insert(0, "cell_type", cell_type)
            frame.insert(0, "analysis_set", analysis_name)
            frame.to_csv(signatures_dir / f"{analysis_name}.{cell_type.replace(' ', '_')}.tsv.gz", sep="\t", index=False)
            diagnostics.update({
                "analysis_set": analysis_name,
                "cohort": cohort,
                "cell_type": cell_type,
                "n_excluded_overlapping_managed_donors": len(excluded_managed),
                "n_observed_genes": int(observed.sum()),
            })
            diagnostics_rows.append(diagnostics)

    diagnostics = pd.DataFrame(diagnostics_rows)
    diagnostics.to_csv(args.outdir / "signature_design_diagnostics.tsv", sep="\t", index=False)
    summary = {
        "source_h5ad": str(args.sle_h5ad),
        "gene_reference_h5ad": str(args.gene_reference_h5ad),
        "n_target_genes": len(target_genes),
        "n_observed_genes": int(observed.sum()),
        "n_pseudobulks": len(group_meta),
        "cell_types": selected_cell_types,
        "cohorts": selected_cohorts,
        "states": selected_states,
        "default_signatures_skipped": bool(args.skip_default_signatures),
        "minimum_cells_per_pseudobulk": args.min_cells_per_pseudobulk,
        "n_c2_c4_overlapping_managed_donors": len(overlap_managed),
        "overlapping_managed_donors_sha256": hashlib.sha256(("\n".join(overlap_managed) + "\n").encode()).hexdigest(),
        "formal_analysis_sets": ["c2_discovery", "c4_independent_replication"],
        "sensitivity_analysis_set": "c4_all_sensitivity",
        "statistical_method": "donor-level raw-count pseudobulk; OLS on log2 CPM with identifiable age, sex, and ancestry covariates",
        "important_limit": "Medication metadata was unavailable; this is not an edgeR/DESeq2 count-likelihood model.",
    }
    complete.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    logging.info("complete: %s", complete)


if __name__ == "__main__":
    main()
