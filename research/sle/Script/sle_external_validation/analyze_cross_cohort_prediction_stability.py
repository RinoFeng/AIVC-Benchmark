#!/usr/bin/env python3
"""Measure cross-cohort stability of predicted cytokine-minus-PBS responses."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr


def dense(matrix) -> np.ndarray:
    return matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)


def cosine(left: np.ndarray, right: np.ndarray) -> float:
    denom = np.linalg.norm(left) * np.linalg.norm(right)
    return float(np.dot(left, right) / denom) if denom > 0 else np.nan


def load_responses(
    path: Path,
    genes: list[str],
    matrix_gene_order: list[str] | None,
) -> tuple[dict[tuple[str, str], np.ndarray], pd.DataFrame]:
    data = ad.read_h5ad(path)
    missing_obs = {"donor", "cell_type", "cytokine"} - set(data.obs.columns)
    if missing_obs:
        raise KeyError(f"{path}: missing obs columns {sorted(missing_obs)}")
    var_names = list(map(str, data.var_names))
    if matrix_gene_order is not None:
        if len(matrix_gene_order) != data.n_vars:
            raise ValueError(
                f"{path}: matrix gene order has {len(matrix_gene_order)} entries, "
                f"but matrix has {data.n_vars} columns"
            )
        lookup = {gene: idx for idx, gene in enumerate(matrix_gene_order)}
    else:
        lookup = {gene: idx for idx, gene in enumerate(var_names)}
    missing_genes = [gene for gene in genes if gene not in lookup]
    if missing_genes:
        raise ValueError(f"{path}: missing {len(missing_genes)} requested genes")
    x = dense(data.X[:, [lookup[gene] for gene in genes]]).astype(np.float32)
    obs = data.obs[["donor", "cell_type", "cytokine"]].astype(str).reset_index(drop=True)
    donor_delta: dict[tuple[str, str, str], np.ndarray] = {}
    for (donor, cell_type), index in obs.groupby(["donor", "cell_type"], observed=True).groups.items():
        idx = np.asarray(list(index), dtype=np.int64)
        local = obs.iloc[idx]
        pbs_idx = idx[local["cytokine"].eq("PBS").to_numpy()]
        if len(pbs_idx) != 1:
            raise ValueError(f"{path}: expected one PBS row for {donor}/{cell_type}, found {len(pbs_idx)}")
        baseline = x[pbs_idx[0]]
        for row in idx:
            cytokine = obs.iloc[row]["cytokine"]
            if cytokine != "PBS":
                donor_delta[(donor, cell_type, cytokine)] = x[row] - baseline
    cohort_delta: dict[tuple[str, str], np.ndarray] = {}
    records = []
    keys = sorted({(cell_type, cytokine) for _, cell_type, cytokine in donor_delta})
    for cell_type, cytokine in keys:
        values = np.stack([
            value for (donor, ct, cy), value in donor_delta.items()
            if ct == cell_type and cy == cytokine
        ])
        cohort_delta[(cell_type, cytokine)] = np.median(values, axis=0)
        records.append({
            "cell_type": cell_type,
            "cytokine": cytokine,
            "n_donors": len(values),
            "median_effect_norm": float(np.median(np.linalg.norm(values, axis=1))),
            "donor_positive_pc1_fraction": np.nan,
        })
    return cohort_delta, pd.DataFrame(records)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument(
        "--matrix-gene-order",
        type=Path,
        help="Optional fixed gene order used when H5AD var_names are numeric column IDs.",
    )
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(args.manifest, sep="\t", dtype=str)
    required = {"model", "cohort", "adata_pred"}
    if missing := required - set(manifest.columns):
        raise KeyError(f"manifest missing columns {sorted(missing)}")
    genes = [line.strip() for line in args.gene_list.read_text().splitlines() if line.strip()]
    if len(genes) != len(set(genes)):
        raise ValueError("gene list contains duplicates")

    matrix_gene_order = None
    if args.matrix_gene_order:
        matrix_gene_order = [
            line.strip() for line in args.matrix_gene_order.read_text().splitlines() if line.strip()
        ]
    pair_rows = []
    rank_rows = []
    cytokine_rows = []
    for model, model_frame in manifest.groupby("model", observed=True):
        cohorts: dict[str, dict[tuple[str, str], np.ndarray]] = {}
        effects = {}
        for row in model_frame.itertuples(index=False):
            path = Path(row.adata_pred)
            if not path.exists():
                raise FileNotFoundError(path)
            cohorts[str(row.cohort)], local_effects = load_responses(path, genes, matrix_gene_order)
            effects[str(row.cohort)] = local_effects
        for left, right in itertools.combinations(sorted(cohorts), 2):
            common = sorted(set(cohorts[left]) & set(cohorts[right]))
            local = []
            for cell_type, cytokine in common:
                score = cosine(cohorts[left][(cell_type, cytokine)], cohorts[right][(cell_type, cytokine)])
                local.append(score)
                cytokine_rows.append({
                    "model": model, "cohort_left": left, "cohort_right": right,
                    "cell_type": cell_type, "cytokine": cytokine,
                    "delta_cosine": score,
                })
            pair_rows.append({
                "model": model, "cohort_left": left, "cohort_right": right,
                "n_contexts": len(local), "median_delta_cosine": float(np.nanmedian(local)),
                "p05_delta_cosine": float(np.nanquantile(local, 0.05)),
                "fraction_positive": float(np.nanmean(np.asarray(local) > 0)),
            })

            left_effect = effects[left].groupby("cytokine", observed=True)["median_effect_norm"].median()
            right_effect = effects[right].groupby("cytokine", observed=True)["median_effect_norm"].median()
            common_cytokines = left_effect.index.intersection(right_effect.index)
            rho = spearmanr(left_effect.loc[common_cytokines], right_effect.loc[common_cytokines]).statistic
            rank_rows.append({
                "model": model, "cohort_left": left, "cohort_right": right,
                "n_cytokines": len(common_cytokines), "effect_norm_rank_spearman": float(rho),
            })
    pairs = pd.DataFrame(pair_rows)
    ranks = pd.DataFrame(rank_rows)
    context = pd.DataFrame(cytokine_rows)
    pairs.to_csv(args.outdir / "cohort_pair_delta_stability.tsv", sep="\t", index=False)
    ranks.to_csv(args.outdir / "cohort_pair_effect_rank_stability.tsv", sep="\t", index=False)
    context.to_csv(args.outdir / "celltype_cytokine_pair_stability.tsv", sep="\t", index=False)
    c1 = pairs[(pairs.cohort_left.eq("C1")) | (pairs.cohort_right.eq("C1"))]
    summary = {
        "n_genes": len(genes),
        "models": sorted(manifest.model.unique()),
        "cohorts": sorted(manifest.cohort.unique()),
        "c1_pair_median_delta_cosine": (
            float(c1.median_delta_cosine.median()) if not c1.empty else None
        ),
        "c1_pair_worst_p05_delta_cosine": (
            float(c1.p05_delta_cosine.min()) if not c1.empty else None
        ),
        "interpretation": (
            "C1 is used only as a healthy-input transportability check; no C1 disease delta is constructed."
        ),
    }
    (args.outdir / "cross_cohort_stability_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(pairs.to_string(index=False))
    print(ranks.to_string(index=False))


if __name__ == "__main__":
    main()
