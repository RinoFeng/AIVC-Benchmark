#!/usr/bin/env python3
"""Quantify Healthy-only separation among SLE processing cohorts."""

from __future__ import annotations

import argparse
import json
from itertools import combinations
from pathlib import Path

import harmonypy as hm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import pearsonr
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, silhouette_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
import umap


CELL_TYPES = ("B Naive", "CD4 Memory", "CD4 Naive", "CD14 Mono", "CD16 Mono", "NK")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pseudobulk-dir", type=Path, required=True)
    parser.add_argument("--hvg-list", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--n-pcs", type=int, default=30)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def residualize_cell_type(x: np.ndarray, labels: np.ndarray) -> np.ndarray:
    result = x.copy()
    for label in np.unique(labels):
        idx = labels == label
        result[idx] -= result[idx].mean(axis=0, keepdims=True)
    return result


def pairwise_auc(x: np.ndarray, meta: pd.DataFrame, seed: int) -> pd.DataFrame:
    rows = []
    for left, right in combinations(sorted(meta.cohort.unique()), 2):
        idx = meta.cohort.isin([left, right]).to_numpy()
        local_x = x[idx]
        local = meta.loc[idx].reset_index(drop=True)
        y = local.cohort.eq(right).astype(int).to_numpy()
        groups = local.donor.to_numpy()
        splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
        scores = np.full(len(local), np.nan)
        for train, test in splitter.split(local_x, y, groups):
            model = LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced")
            model.fit(local_x[train], y[train])
            scores[test] = model.predict_proba(local_x[test])[:, 1]
        rows.append({
            "cohort_left": left,
            "cohort_right": right,
            "n_left_donors": local.loc[local.cohort.eq(left), "donor"].nunique(),
            "n_right_donors": local.loc[local.cohort.eq(right), "donor"].nunique(),
            "donor_heldout_auc": roc_auc_score(y, scores),
        })
    return pd.DataFrame(rows)


def profile_metrics(x: np.ndarray, meta: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for left, right in combinations(sorted(meta.cohort.unique()), 2):
        cell_rows = []
        for cell_type in CELL_TYPES:
            li = (meta.cohort.eq(left) & meta.cell_type.eq(cell_type)).to_numpy()
            ri = (meta.cohort.eq(right) & meta.cell_type.eq(cell_type)).to_numpy()
            if not li.any() or not ri.any():
                continue
            lm, rm = x[li].mean(axis=0), x[ri].mean(axis=0)
            corr = pearsonr(lm, rm).statistic
            cosine = float(lm @ rm / (np.linalg.norm(lm) * np.linalg.norm(rm) + 1e-12))
            cross = float(np.linalg.norm(lm - rm))
            within = []
            for mask in (li, ri):
                values = x[mask]
                if len(values) > 1:
                    centroid = values.mean(axis=0)
                    within.extend(np.linalg.norm(values - centroid, axis=1).tolist())
            cell_rows.append((cell_type, corr, cosine, cross, np.median(within)))
        for cell_type, corr, cosine, cross, within in cell_rows:
            rows.append({
                "cohort_left": left, "cohort_right": right, "cell_type": cell_type,
                "mean_profile_pearson": corr, "mean_profile_cosine": cosine,
                "cross_cohort_centroid_distance": cross,
                "within_cohort_donor_distance_median": within,
                "cross_to_within_distance_ratio": cross / (within + 1e-12),
            })
    return pd.DataFrame(rows)


def embedding_summary(x: np.ndarray, meta: pd.DataFrame, stage: str) -> dict:
    cohort_sil = []
    for cell_type in CELL_TYPES:
        idx = meta.cell_type.eq(cell_type).to_numpy()
        if idx.sum() > meta.loc[idx, "cohort"].nunique():
            cohort_sil.append(silhouette_score(x[idx], meta.loc[idx, "cohort"]))
    return {
        "stage": stage,
        "cohort_silhouette_celltype_macro": float(np.mean(cohort_sil)),
        "cell_type_silhouette": float(silhouette_score(x, meta.cell_type)),
    }


def plot_umap(raw: np.ndarray, harmony: np.ndarray, meta: pd.DataFrame, outdir: Path, seed: int) -> None:
    reducer = umap.UMAP(n_neighbors=25, min_dist=0.25, metric="euclidean", random_state=seed)
    coords = [("Cell-type residual PCA", reducer.fit_transform(raw))]
    reducer_h = umap.UMAP(n_neighbors=25, min_dist=0.25, metric="euclidean", random_state=seed)
    coords.append(("Harmony by cohort", reducer_h.fit_transform(harmony)))
    colors = {"1.0": "#0072B2", "2.0": "#E69F00", "3.0": "#009E73", "4.0": "#CC79A7"}
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), constrained_layout=True)
    for ax, (title, xy) in zip(axes, coords):
        for cohort in sorted(meta.cohort.unique()):
            idx = meta.cohort.eq(cohort).to_numpy()
            ax.scatter(xy[idx, 0], xy[idx, 1], s=18, alpha=0.72, color=colors[cohort], label=f"C{cohort[0]}")
        ax.set_title(title, fontsize=15, fontweight="bold")
        ax.set_xticks([]); ax.set_yticks([])
    axes[0].legend(frameon=False, ncol=2, fontsize=11)
    fig.suptitle("Healthy donor pseudobulks: processing-cohort separation", fontsize=18, fontweight="bold")
    fig.savefig(outdir / "healthy_cohort_umap.png", dpi=220)
    fig.savefig(outdir / "healthy_cohort_umap.pdf")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(args.pseudobulk_dir / "pseudobulk_sample_metadata.tsv", sep="\t")
    mapping = pd.read_csv(args.pseudobulk_dir / "gene_mapping.tsv", sep="\t")
    counts = sp.load_npz(args.pseudobulk_dir / "pseudobulk_raw_counts.npz").tocsr()
    hvg = pd.read_csv(args.hvg_list, sep="\t")["gene"].astype(str).tolist()
    lookup = pd.Series(mapping.index.to_numpy(), index=mapping.model_gene.astype(str))
    genes = [gene for gene in hvg if gene in lookup.index and bool(mapping.loc[lookup[gene], "observed"])]
    columns = lookup.loc[genes].to_numpy(int)

    keep = meta.analysis_state.eq("healthy") & meta.mapped_cell_type.isin(CELL_TYPES)
    meta = meta.loc[keep].copy().reset_index(drop=True)
    counts = counts[np.flatnonzero(keep.to_numpy())]
    observed_all = mapping.observed.astype(bool).to_numpy()
    library = np.asarray(counts[:, observed_all].sum(axis=1)).ravel()
    x = counts[:, columns].toarray().astype(np.float64)
    x = np.log1p(x / np.maximum(library[:, None], 1.0) * 1e4)
    meta = meta.rename(columns={"Processing_Cohort": "cohort", "donor_id": "donor", "mapped_cell_type": "cell_type"})
    meta["cohort"] = meta.cohort.astype(str)
    meta["donor"] = meta.donor.astype(str)

    scaled = StandardScaler().fit_transform(x)
    residual = residualize_cell_type(scaled, meta.cell_type.to_numpy())
    n_pcs = min(args.n_pcs, residual.shape[0] - 1, residual.shape[1])
    raw_pca = PCA(n_components=n_pcs, random_state=args.seed).fit_transform(residual)
    harmony = np.asarray(
        hm.run_harmony(raw_pca, meta, "cohort", random_state=args.seed, verbose=False).Z_corr
    )
    if harmony.shape[0] != len(meta) and harmony.shape[1] == len(meta):
        harmony = harmony.T
    if harmony.shape[0] != len(meta):
        raise ValueError(f"unexpected Harmony shape {harmony.shape} for {len(meta)} samples")

    raw_auc = pairwise_auc(raw_pca, meta, args.seed).assign(stage="celltype_residual_PCA")
    harmony_auc = pairwise_auc(harmony, meta, args.seed).assign(stage="Harmony_by_cohort")
    auc = pd.concat([raw_auc, harmony_auc], ignore_index=True)
    auc.to_csv(args.outdir / "healthy_cohort_pairwise_domain_auc.tsv", sep="\t", index=False)

    profile = profile_metrics(x, meta)
    profile.to_csv(args.outdir / "healthy_cohort_profile_metrics_by_celltype.tsv", sep="\t", index=False)
    profile.groupby(["cohort_left", "cohort_right"], as_index=False).agg(
        mean_profile_pearson_median=("mean_profile_pearson", "median"),
        mean_profile_cosine_median=("mean_profile_cosine", "median"),
        cross_to_within_distance_ratio_median=("cross_to_within_distance_ratio", "median"),
    ).to_csv(args.outdir / "healthy_cohort_profile_metrics_summary.tsv", sep="\t", index=False)

    embedding = pd.DataFrame([
        embedding_summary(raw_pca, meta, "celltype_residual_PCA"),
        embedding_summary(harmony, meta, "Harmony_by_cohort"),
    ])
    embedding.to_csv(args.outdir / "healthy_cohort_embedding_summary.tsv", sep="\t", index=False)
    meta.assign(**{f"PC{i+1}": raw_pca[:, i] for i in range(min(10, n_pcs))}).to_csv(
        args.outdir / "healthy_donor_pseudobulk_metadata_and_pcs.tsv", sep="\t", index=False
    )
    plot_umap(raw_pca, harmony, meta, args.outdir, args.seed)
    contract = {
        "status": "complete",
        "disease_samples_used": False,
        "n_healthy_donor_celltype_pseudobulks": len(meta),
        "n_healthy_donors_by_cohort": meta.groupby("cohort").donor.nunique().to_dict(),
        "n_hvg_requested": len(hvg),
        "n_hvg_observed": len(genes),
        "normalization": "donor-celltype raw-count pseudobulk -> library over observed 18,308-gene universe -> log1p(CP10K)",
        "classification": "cell-type residual PCA; 5-fold stratified donor-group holdout logistic regression",
        "harmony_warning": "Harmony uses cohort labels and is transductive; reduced separation is not independent proof of biological comparability.",
    }
    (args.outdir / "execution_contract.json").write_text(json.dumps(contract, indent=2, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
