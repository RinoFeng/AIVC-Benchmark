#!/usr/bin/env python3
"""Audit biological structure retained by SE within the SLE study domain."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial.distance import pdist
from scipy.stats import pearsonr, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-embedded-h5ad", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def build_centroids(adata: ad.AnnData) -> tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    columns = ["Processing_Cohort", "donor_id", "mapped_cell_type", "analysis_state"]
    obs = adata.obs[columns].copy().reset_index(drop=True)
    obs["Processing_Cohort"] = obs["Processing_Cohort"].astype(str)
    keys = pd.MultiIndex.from_frame(obs[columns])
    codes, uniques = pd.factorize(keys, sort=True)
    counts = np.bincount(codes)
    rows = np.arange(adata.n_obs)
    weights = 1.0 / counts[codes]
    averaging = sparse.csr_matrix((weights, (codes, rows)), shape=(len(uniques), adata.n_obs))
    gene = averaging @ adata.X
    gene = gene.toarray().astype(np.float32, copy=False) if sparse.issparse(gene) else np.asarray(gene, dtype=np.float32)
    latent = np.asarray(averaging @ np.asarray(adata.obsm["X_state"], dtype=np.float32), dtype=np.float32)
    meta = uniques.to_frame(index=False)
    meta.columns = columns
    meta["n_cells"] = counts
    meta["donor_context"] = meta["Processing_Cohort"].astype(str) + ":" + meta["donor_id"].astype(str)
    return gene, latent, meta


def donor_grouped_celltype_cv(x: np.ndarray, meta: pd.DataFrame) -> tuple[float, float, int]:
    local = meta[meta.analysis_state.eq("healthy")].copy()
    idx = local.index.to_numpy(int)
    encoder = LabelEncoder().fit(local.mapped_cell_type.astype(str))
    y = encoder.transform(local.mapped_cell_type.astype(str))
    groups = local.donor_context.astype(str).to_numpy()
    n_splits = min(5, len(np.unique(groups)))
    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(max_iter=5000, C=1.0, random_state=42),
    )
    prediction = cross_val_predict(model, x[idx], y, groups=groups, cv=GroupKFold(n_splits=n_splits))
    return float(accuracy_score(y, prediction)), float(f1_score(y, prediction, average="macro")), len(idx)


def safe_corr(x: np.ndarray, y: np.ndarray, method: str) -> float:
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 3 or np.std(x[mask]) == 0 or np.std(y[mask]) == 0:
        return float("nan")
    result = pearsonr(x[mask], y[mask]) if method == "pearson" else spearmanr(x[mask], y[mask])
    return float(result.statistic)


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(args.sle_embedded_h5ad)
    if "X_state" not in adata.obsm:
        raise KeyError("missing obsm['X_state']")
    gene, latent, meta = build_centroids(adata)
    slices = {"full2058": slice(None), "biological2048": slice(0, 2048), "dataset10": slice(2048, 2058)}

    classification_rows = []
    for cohort in sorted(meta.Processing_Cohort.unique()):
        cohort_meta = meta[meta.Processing_Cohort.eq(cohort)].copy()
        cohort_idx = cohort_meta.index.to_numpy(int)
        remapped = cohort_meta.reset_index(drop=True)
        for component, slc in slices.items():
            accuracy, macro_f1, n_centroids = donor_grouped_celltype_cv(latent[cohort_idx, slc], remapped)
            classification_rows.append({
                "cohort": cohort,
                "component": component,
                "n_healthy_donor_celltype_centroids": n_centroids,
                "donor_grouped_celltype_accuracy": accuracy,
                "donor_grouped_celltype_macro_f1": macro_f1,
            })
    classification = pd.DataFrame(classification_rows)
    classification.to_csv(args.outdir / "within_sle_celltype_preservation.tsv", sep="\t", index=False)

    geometry_rows = []
    for key, idx in meta.groupby(["Processing_Cohort", "analysis_state", "mapped_cell_type"], observed=True).indices.items():
        idx = np.asarray(idx, dtype=int)
        if len(idx) < 4:
            continue
        gene_cosine = pdist(gene[idx], metric="cosine")
        gene_euclidean = pdist(gene[idx], metric="euclidean")
        for component, slc in slices.items():
            latent_cosine = pdist(latent[idx, slc], metric="cosine")
            latent_euclidean = pdist(latent[idx, slc], metric="euclidean")
            geometry_rows.append({
                "cohort": key[0],
                "analysis_state": key[1],
                "cell_type": key[2],
                "component": component,
                "n_donors": len(idx),
                "gene_vs_latent_cosine_distance_pearson": safe_corr(gene_cosine, latent_cosine, "pearson"),
                "gene_vs_latent_cosine_distance_spearman": safe_corr(gene_cosine, latent_cosine, "spearman"),
                "gene_vs_latent_euclidean_distance_pearson": safe_corr(gene_euclidean, latent_euclidean, "pearson"),
                "gene_vs_latent_euclidean_distance_spearman": safe_corr(gene_euclidean, latent_euclidean, "spearman"),
            })
    geometry = pd.DataFrame(geometry_rows)
    geometry.to_csv(args.outdir / "within_sle_donor_geometry_preservation.tsv", sep="\t", index=False)

    full_classification = classification[classification.component.eq("full2058")]
    full_geometry = geometry[geometry.component.eq("full2058")]
    summary = {
        "sle_embedded_h5ad": str(args.sle_embedded_h5ad),
        "n_donor_celltype_state_centroids": int(len(meta)),
        "median_full_within_sle_celltype_macro_f1": float(full_classification.donor_grouped_celltype_macro_f1.median()),
        "median_full_gene_vs_latent_cosine_geometry_pearson": float(full_geometry.gene_vs_latent_cosine_distance_pearson.median()),
        "median_full_gene_vs_latent_euclidean_geometry_pearson": float(full_geometry.gene_vs_latent_euclidean_distance_pearson.median()),
        "note": "Cell-type CV holds out entire donors. Geometry compares donor-centroid pairwise distances in normalized gene space and raw SE latent space within cohort, disease state, and cell type.",
    }
    (args.outdir / "P0_SLE_SE_BIOLOGY_PRESERVATION_COMPLETE.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )


if __name__ == "__main__":
    main()
