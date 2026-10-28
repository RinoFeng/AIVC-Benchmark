#!/usr/bin/env python3
"""Audit SLE healthy versus Parse PBS by processing cohort and cell type."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import pearsonr, spearmanr

from sle_validation_utils import read_column, read_gene_list


def dense_rows_by_blocks(dataset: h5py.Dataset, rows: np.ndarray, block_size: int) -> np.ndarray:
    rows = np.asarray(sorted(set(map(int, rows))), dtype=np.int64)
    if len(rows) == 0:
        return np.empty((0, dataset.shape[1]), dtype=np.float32)
    pieces: list[np.ndarray] = []
    emitted: list[int] = []
    for block_id in np.unique(rows // block_size):
        start = int(block_id * block_size)
        end = min(start + block_size, dataset.shape[0])
        selected = rows[rows // block_size == block_id]
        block = np.asarray(dataset[start:end], dtype=np.float32)
        pieces.append(block[selected - start])
        emitted.extend(selected.tolist())
    values = np.vstack(pieces)
    return values[np.argsort(np.asarray(emitted))]


def safe_corr(x: np.ndarray, y: np.ndarray, method: str) -> float:
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    result = pearsonr(x, y) if method == "pearson" else spearmanr(x, y)
    return float(result.statistic)


def donor_balanced_rows(
    candidate_rows: np.ndarray,
    donor_labels: np.ndarray,
    max_donors: int,
    max_cells_per_donor: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, list[str]]:
    selected: list[int] = []
    donors = sorted(np.unique(donor_labels[candidate_rows].astype(str)))
    if max_donors > 0 and len(donors) > max_donors:
        donors = sorted(rng.choice(donors, size=max_donors, replace=False).tolist())
    for donor in donors:
        rows = candidate_rows[donor_labels[candidate_rows].astype(str) == donor]
        if max_cells_per_donor > 0 and len(rows) > max_cells_per_donor:
            rows = np.sort(rng.choice(rows, size=max_cells_per_donor, replace=False))
        selected.extend(rows.tolist())
    return np.asarray(sorted(selected), dtype=np.int64), donors


def donor_balanced_profile(
    values: np.ndarray,
    donor_labels: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, int]:
    donor_labels = donor_labels.astype(str)
    means = [values[donor_labels == donor].mean(axis=0) for donor in sorted(np.unique(donor_labels))]
    donor_means = np.stack(means)
    return donor_means.mean(axis=0), donor_means.std(axis=0), len(donor_means)


def metrics(
    sle_mean: np.ndarray,
    parse_mean: np.ndarray,
    parse_sd: np.ndarray,
    observed: np.ndarray,
) -> dict[str, float | bool]:
    x = sle_mean[observed]
    y = parse_mean[observed]
    sd = parse_sd[observed]
    pearson = safe_corr(x, y, "pearson")
    ratio = float(np.linalg.norm(x) / max(np.linalg.norm(y), 1e-12))
    return {
        "pearson_mean_profile": pearson,
        "spearman_mean_profile": safe_corr(x, y, "spearman"),
        "mean_profile_norm_ratio_sle_over_parse": ratio,
        "median_abs_mean_difference": float(np.median(np.abs(x - y))),
        "fraction_within_one_parse_donor_sd": float(
            np.mean(np.abs(x - y) <= np.maximum(sd, 1e-4))
        ),
        "stratum_pass": bool(pearson >= 0.80 and 0.75 <= ratio <= 1.25),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-reference", type=Path, required=True)
    parser.add_argument("--parse-h5ad", type=Path, required=True)
    parser.add_argument("--parse-profile-cache", type=Path)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--gene-mapping", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--cohort-col", default="Processing_Cohort")
    parser.add_argument("--sle-donor-col", default="donor_id")
    parser.add_argument("--parse-donor-col", default="donor")
    parser.add_argument("--parse-exclude-donors", default="")
    parser.add_argument("--max-parse-donors-per-celltype", type=int, default=0)
    parser.add_argument("--max-parse-cells-per-donor-celltype", type=int, default=128)
    parser.add_argument("--row-block-size", type=int, default=4096)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    genes = read_gene_list(args.gene_list)
    mapping = pd.read_csv(args.gene_mapping, sep="\t")
    observed = mapping["observed"].astype(bool).to_numpy()
    if len(observed) != len(genes):
        raise ValueError("gene mapping length does not match gene list")

    sle = ad.read_h5ad(args.sle_reference)
    if args.cohort_col not in sle.obs or args.sle_donor_col not in sle.obs:
        raise KeyError(f"SLE reference requires {args.cohort_col!r} and {args.sle_donor_col!r}")
    sle_x = sle.X.toarray() if sp.issparse(sle.X) else np.asarray(sle.X)
    sle_x = sle_x.astype(np.float32, copy=False)
    sle_obs = sle.obs.copy()
    healthy = sle_obs["analysis_state"].astype(str).eq("healthy").to_numpy()
    cell_types = sorted(sle_obs.loc[healthy, "mapped_cell_type"].astype(str).unique())
    cohorts = sorted(sle_obs.loc[healthy, args.cohort_col].astype(str).unique())
    rng = np.random.default_rng(args.seed)
    parse_excluded = {
        value.strip() for value in args.parse_exclude_donors.split(",") if value.strip()
    }

    parse_profiles: dict[str, tuple[np.ndarray, np.ndarray, int, int]] = {}
    if args.parse_profile_cache:
        cache = np.load(args.parse_profile_cache, allow_pickle=False)
        if not np.array_equal(cache["genes"].astype(str), np.asarray(genes, dtype=str)):
            raise ValueError("Parse profile cache gene list/order does not match")
        parse_profiles = {
            str(cell_type): (
                cache["mean"][idx], cache["sd"][idx],
                int(cache["n_donors"][idx]), int(cache["n_cells"][idx]),
            )
            for idx, cell_type in enumerate(cache["cell_type"])
        }
    else:
        with h5py.File(args.parse_h5ad, "r") as handle:
            cytokine = read_column(handle["obs"], "cytokine").astype(str)
            parse_cell_type = read_column(handle["obs"], "cell_type").astype(str)
            parse_donor = read_column(handle["obs"], args.parse_donor_col).astype(str)
            matrix = handle["obsm/X_hvg"]
            if not isinstance(matrix, h5py.Dataset):
                raise TypeError("compatibility audit currently expects dense Parse obsm/X_hvg")
            if matrix.shape[1] != len(genes):
                raise ValueError(f"Parse X_hvg has {matrix.shape[1]} columns, gene list has {len(genes)}")
            for cell_type in cell_types:
                candidates = np.flatnonzero(
                    (cytokine == "PBS") & (parse_cell_type == cell_type)
                    & ~np.isin(parse_donor, list(parse_excluded))
                )
                selected, _ = donor_balanced_rows(
                    candidates,
                    parse_donor,
                    args.max_parse_donors_per_celltype,
                    args.max_parse_cells_per_donor_celltype,
                    rng,
                )
                if len(selected) == 0:
                    continue
                values = dense_rows_by_blocks(matrix, selected, args.row_block_size)
                mean, sd, n_donors = donor_balanced_profile(values, parse_donor[selected])
                parse_profiles[cell_type] = (mean, sd, n_donors, len(selected))

    rows: list[dict] = []
    for cohort in cohorts:
        for cell_type in cell_types:
            mask = (
                healthy
                & sle_obs[args.cohort_col].astype(str).eq(cohort).to_numpy()
                & sle_obs["mapped_cell_type"].astype(str).eq(cell_type).to_numpy()
            )
            if not mask.any() or cell_type not in parse_profiles:
                continue
            sle_mean, _, n_sle_donors = donor_balanced_profile(
                sle_x[mask], sle_obs.loc[mask, args.sle_donor_col].astype(str).to_numpy()
            )
            parse_mean, parse_sd, n_parse_donors, n_parse_cells = parse_profiles[cell_type]
            row = {
                "processing_cohort": cohort,
                "cell_type": cell_type,
                "n_sle_healthy_cells": int(mask.sum()),
                "n_sle_healthy_donors": n_sle_donors,
                "n_parse_pbs_cells": n_parse_cells,
                "n_parse_pbs_donors": n_parse_donors,
            }
            row.update(metrics(sle_mean, parse_mean, parse_sd, observed))
            rows.append(row)

    qc = pd.DataFrame(rows)
    if qc.empty:
        raise RuntimeError("no cohort-by-cell-type compatibility strata were generated")
    qc.to_csv(args.outdir / "control_compatibility_by_cohort_celltype.tsv", sep="\t", index=False)

    numeric = [
        "pearson_mean_profile",
        "spearman_mean_profile",
        "mean_profile_norm_ratio_sle_over_parse",
        "median_abs_mean_difference",
        "fraction_within_one_parse_donor_sd",
    ]
    by_celltype = qc.groupby("cell_type", observed=True)[numeric].median().reset_index()
    by_celltype.to_csv(args.outdir / "control_compatibility_by_celltype.tsv", sep="\t", index=False)
    by_cohort = qc.groupby("processing_cohort", observed=True).agg(
        n_strata=("cell_type", "size"),
        median_pearson=("pearson_mean_profile", "median"),
        median_spearman=("spearman_mean_profile", "median"),
        median_norm_ratio=("mean_profile_norm_ratio_sle_over_parse", "median"),
        pass_fraction=("stratum_pass", "mean"),
    ).reset_index()
    by_cohort.to_csv(args.outdir / "control_compatibility_by_cohort.tsv", sep="\t", index=False)

    median_corr = float(qc["pearson_mean_profile"].median())
    median_ratio = float(qc["mean_profile_norm_ratio_sle_over_parse"].median())
    pass_fraction = float(qc["stratum_pass"].mean())
    advisory_pass = median_corr >= 0.80 and 0.75 <= median_ratio <= 1.25 and pass_fraction >= 0.5
    summary = {
        "n_observed_genes": int(observed.sum()),
        "n_processing_cohorts": int(qc["processing_cohort"].nunique()),
        "n_cohort_celltype_strata": len(qc),
        "median_pearson_mean_profile": median_corr,
        "median_norm_ratio_sle_over_parse": median_ratio,
        "stratum_pass_fraction": pass_fraction,
        "advisory_pass": advisory_pass,
        "advisory_rule": (
            "median Pearson >= 0.80, median profile norm ratio in [0.75, 1.25], "
            "and at least half of cohort-by-cell-type strata pass"
        ),
        "anchor_status": "not_fitted; this script performs diagnostics only",
        "if_failed": (
            "Inspect normalization and gene mapping first. If they are correct, fit a donor-held-out, "
            "cohort-by-cell-type healthy/PBS mean-shift anchor as a labeled sensitivity analysis."
        ),
    }
    (args.outdir / "control_compatibility_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
