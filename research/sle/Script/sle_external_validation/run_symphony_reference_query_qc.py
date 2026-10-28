#!/usr/bin/env python3
"""Build a frozen Parse ST+SE Symphony reference and map C2/C4 Healthy queries."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import anndata as ad
import joblib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import symphonypy as sp
import umap
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score, silhouette_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.neighbors import NearestNeighbors
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


CELL_TYPES = ("B Naive", "CD4 Memory", "CD4 Naive", "CD14 Mono", "CD16 Mono", "NK")
DOMAIN_COLORS = {"Parse PBS": "#2878B5", "SLE Healthy": "#D65F4A"}
TYPE_COLORS = {
    "B Naive": "#0077B6", "CD4 Memory": "#E69F00", "CD4 Naive": "#F0D629",
    "CD14 Mono": "#009E73", "CD16 Mono": "#CC79A7", "NK": "#56B4E9",
}


def log(message: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def balanced_positions(
    obs: pd.DataFrame,
    donor_col: str,
    celltype_col: str,
    mask: np.ndarray,
    cells_per_stratum: int,
    seed: int,
) -> tuple[np.ndarray, list[str]]:
    rng = np.random.default_rng(seed)
    positions = np.flatnonzero(mask)
    work = obs.iloc[positions][[donor_col, celltype_col]].copy()
    work["_position"] = positions
    work = work[work[celltype_col].astype(str).isin(CELL_TYPES)]
    coverage = work.groupby([donor_col, celltype_col], observed=True).size().unstack(fill_value=0)
    coverage = coverage.reindex(columns=CELL_TYPES, fill_value=0)
    donors = coverage.index[(coverage >= cells_per_stratum).all(axis=1)].astype(str).tolist()
    if not donors:
        raise RuntimeError(f"No complete donors for {donor_col}")
    selected: list[int] = []
    donor_values = work[donor_col].astype(str)
    type_values = work[celltype_col].astype(str)
    for donor in sorted(donors):
        for cell_type in CELL_TYPES:
            candidates = work.loc[
                donor_values.eq(donor) & type_values.eq(cell_type), "_position"
            ].to_numpy(int)
            selected.extend(rng.choice(candidates, cells_per_stratum, replace=False).tolist())
    # h5py requires monotonically increasing fancy indices; obs and X retain this same order.
    return np.sort(np.asarray(selected, dtype=int)), sorted(donors)


def load_reference(path: Path, cells_per_stratum: int, seed: int) -> tuple[ad.AnnData, list[str]]:
    source = ad.read_h5ad(path, backed="r")
    try:
        mask = source.obs["cytokine"].astype(str).eq("PBS").to_numpy()
        positions, donors = balanced_positions(
            source.obs, "donor", "cell_type", mask, cells_per_stratum, seed
        )
        values = np.asarray(source.X[positions], dtype=np.float32)
        obs = source.obs.iloc[positions][["donor", "cell_type"]].copy().reset_index(drop=True)
        var_names = source.var_names.astype(str).copy()
    finally:
        source.file.close()
    result = ad.AnnData(values, obs=obs, var=pd.DataFrame(index=var_names))
    result.obs["domain"] = "Parse PBS"
    result.obs_names = pd.Index([f"parse_{i:06d}" for i in range(result.n_obs)])
    result.uns["log1p"] = {"base": None}
    return result, donors


def load_query(path: Path) -> tuple[ad.AnnData, list[str]]:
    source = ad.read_h5ad(path, backed="r")
    try:
        keep = (
            source.obs["analysis_state"].astype(str).eq("healthy")
            & source.obs["mapped_cell_type"].astype(str).isin(CELL_TYPES)
        ).to_numpy()
        positions = np.flatnonzero(keep)
        values = np.asarray(source.obsm["X_state"])[positions].astype(np.float32, copy=False)
        obs = source.obs.iloc[positions][["donor_id", "mapped_cell_type", "Processing_Cohort"]].copy()
    finally:
        source.file.close()
    obs = obs.rename(columns={"donor_id": "donor", "mapped_cell_type": "cell_type"}).reset_index(drop=True)
    result = ad.AnnData(values, obs=obs)
    result.var_names = pd.Index([f"X_state_{i}" for i in range(result.n_vars)])
    result.obs["domain"] = "SLE Healthy"
    result.obs_names = pd.Index([f"query_{i:06d}" for i in range(result.n_obs)])
    result.uns["log1p"] = {"base": None}
    return result, sorted(result.obs["donor"].astype(str).unique())


def knn_metrics(
    reference_z: np.ndarray,
    reference_obs: pd.DataFrame,
    query_z: np.ndarray,
    query_obs: pd.DataFrame,
    k: int = 15,
) -> dict[str, float]:
    # Equal numbers of complete donors make the expected random cross-domain fraction close to 0.5.
    n_query_donors = query_obs["donor"].astype(str).nunique()
    metric_donors = sorted(reference_obs["donor"].astype(str).unique())[:n_query_donors]
    ref_keep = reference_obs["donor"].astype(str).isin(metric_donors).to_numpy()
    z = np.vstack([reference_z[ref_keep], query_z])
    domain = np.r_[np.repeat("Parse PBS", ref_keep.sum()), np.repeat("SLE Healthy", len(query_z))]
    cell_type = np.r_[reference_obs.loc[ref_keep, "cell_type"].astype(str), query_obs["cell_type"].astype(str)]
    indices = NearestNeighbors(n_neighbors=min(k + 1, len(z))).fit(z).kneighbors(z, return_distance=False)[:, 1:]
    result = {
        "cross_domain_neighbor_fraction": float(np.mean(domain[indices] != domain[:, None])),
        "cell_type_neighbor_purity": float(np.mean(cell_type[indices] == cell_type[:, None])),
        "domain_silhouette_abs": float(abs(silhouette_score(z, domain))),
        "cell_type_silhouette": float(silhouette_score(z, cell_type)),
        "n_metric_reference_cells": int(ref_keep.sum()),
        "n_metric_query_cells": int(len(query_z)),
    }
    return result


def donor_centroids(z: np.ndarray, obs: pd.DataFrame) -> pd.DataFrame:
    rows = []
    donor = obs["donor"].astype(str).to_numpy()
    cell_type = obs["cell_type"].astype(str).to_numpy()
    for key in sorted(set(zip(donor, cell_type))):
        keep = (donor == key[0]) & (cell_type == key[1])
        rows.append({"donor": key[0], "cell_type": key[1], "vector": z[keep].mean(0)})
    return pd.DataFrame(rows)


def domain_auc(
    reference_z: np.ndarray,
    reference_obs: pd.DataFrame,
    query_z: np.ndarray,
    query_obs: pd.DataFrame,
) -> float:
    ref = donor_centroids(reference_z, reference_obs).assign(domain=0)
    qry = donor_centroids(query_z, query_obs).assign(domain=1)
    frame = pd.concat([ref, qry], ignore_index=True)
    matrix = np.stack(frame["vector"])
    labels = frame["domain"].to_numpy(int)
    groups = frame["donor"].astype(str).to_numpy()
    predictions = np.full(len(frame), np.nan)
    for train, test in LeaveOneGroupOut().split(matrix, labels, groups):
        if len(np.unique(labels[train])) < 2:
            continue
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(C=0.1, max_iter=3000, class_weight="balanced", random_state=42),
        )
        model.fit(matrix[train], labels[train])
        predictions[test] = model.predict_proba(matrix[test])[:, 1]
    valid = np.isfinite(predictions)
    auc = roc_auc_score(labels[valid], predictions[valid])
    return float(max(auc, 1.0 - auc))


def plot_mapping(
    reference_xy: np.ndarray,
    reference_obs: pd.DataFrame,
    query_xy: np.ndarray,
    query_obs: pd.DataFrame,
    title: str,
    outpath: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.5))
    domain = pd.concat([reference_obs.assign(domain="Parse PBS"), query_obs.assign(domain="SLE Healthy")])
    xy = np.vstack([reference_xy, query_xy])
    for label, color in DOMAIN_COLORS.items():
        keep = domain["domain"].astype(str).eq(label).to_numpy()
        axes[0].scatter(xy[keep, 0], xy[keep, 1], s=8, alpha=0.62, c=color, label=label, linewidths=0)
    for label, color in TYPE_COLORS.items():
        keep = domain["cell_type"].astype(str).eq(label).to_numpy()
        axes[1].scatter(xy[keep, 0], xy[keep, 1], s=8, alpha=0.62, c=color, label=label, linewidths=0)
    axes[0].set_title("Study domain", fontsize=17, fontweight="bold")
    axes[1].set_title("Cell type", fontsize=17, fontweight="bold")
    for axis in axes:
        axis.set_xticks([]); axis.set_yticks([])
        for spine in axis.spines.values():
            spine.set_visible(False)
        axis.legend(frameon=False, fontsize=10, markerscale=1.7, loc="best")
    fig.suptitle(title, fontsize=21, fontweight="bold", y=0.98)
    fig.text(0.5, 0.02, "UMAP fitted on frozen Parse reference; SLE Healthy is transform-only.", ha="center", fontsize=11)
    fig.tight_layout(rect=(0.02, 0.06, 0.98, 0.93))
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    fig.savefig(outpath.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-reference", type=Path, required=True)
    parser.add_argument("--c2-query", type=Path, required=True)
    parser.add_argument("--c4-query", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--cells-per-stratum", type=int, default=64)
    parser.add_argument("--n-pcs", type=int, default=50)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    log("load balanced Parse PBS reference")
    reference, reference_donors = load_reference(args.parse_reference, args.cells_per_stratum, args.seed)
    reference.var["highly_variable"] = True
    sc.pp.scale(reference)
    sc.pp.pca(reference, n_comps=args.n_pcs, random_state=args.seed)
    raw_reference = np.asarray(reference.obsm["X_pca"], dtype=np.float32).copy()
    log("fit Parse-only Harmony/Symphony reference")
    sp.pp.harmony_integrate(
        reference, key="donor", max_iter_harmony=20,
        random_seed=args.seed, ncores=8, verbose=False,
    )
    adjusted_reference = np.asarray(reference.obsm["X_pca_harmony"], dtype=np.float32)
    reducer = umap.UMAP(n_neighbors=30, min_dist=0.25, random_state=args.seed).fit(adjusted_reference)
    reference_xy = reducer.embedding_

    summary_rows = []
    donor_rows = []
    query_contracts = []
    for cohort, path in (("C2", args.c2_query), ("C4", args.c4_query)):
        log(f"map {cohort} Healthy query to frozen reference")
        query, query_donors = load_query(path)
        sp.tl.map_embedding(query, reference, key="donor")
        sp.tl.transfer_labels_kNN(
            query, reference, ref_labels="cell_type", query_labels="predicted_cell_type", n_neighbors=15
        )
        sp.tl.per_cell_confidence(query, reference)
        raw_query = np.asarray(query.obsm["X_pca_reference"], dtype=np.float32)
        adjusted_query = np.asarray(query.obsm["X_pca_harmony"], dtype=np.float32)
        true = query.obs["cell_type"].astype(str).to_numpy()
        predicted = query.obs["predicted_cell_type"].astype(str).to_numpy()
        for stage, ref_z, qry_z in (
            ("reference_PCA", raw_reference, raw_query),
            ("Symphony", adjusted_reference, adjusted_query),
        ):
            metrics = knn_metrics(ref_z, reference.obs, qry_z, query.obs)
            metrics.update({
                "cohort": cohort,
                "stage": stage,
                "domain_auc_donor_heldout": domain_auc(ref_z, reference.obs, qry_z, query.obs),
                "cell_type_transfer_accuracy": float(np.mean(true == predicted)) if stage == "Symphony" else np.nan,
                "cell_type_transfer_macro_f1": f1_score(true, predicted, labels=list(CELL_TYPES), average="macro") if stage == "Symphony" else np.nan,
                "median_mapping_distance": float(np.median(query.obs["symphony_per_cell_dist"])) if stage == "Symphony" else np.nan,
                "p90_mapping_distance": float(np.quantile(query.obs["symphony_per_cell_dist"], 0.9)) if stage == "Symphony" else np.nan,
            })
            summary_rows.append(metrics)
        for donor, frame in query.obs.groupby("donor", observed=True):
            donor_rows.append({
                "cohort": cohort, "donor": str(donor), "n_cells": len(frame),
                "cell_type_accuracy": float(np.mean(frame["predicted_cell_type"].astype(str) == frame["cell_type"].astype(str))),
                "median_mapping_distance": float(frame["symphony_per_cell_dist"].median()),
                "p90_mapping_distance": float(frame["symphony_per_cell_dist"].quantile(0.9)),
            })
        query_xy = reducer.transform(adjusted_query)
        plot_mapping(reference_xy, reference.obs, query_xy, query.obs, f"Symphony mapping: {cohort} Healthy", args.outdir / f"symphony_{cohort.lower()}_mapping.png")
        query.obs["true_cell_type"] = query.obs["cell_type"].astype(str)
        query.write_h5ad(args.outdir / f"symphony_{cohort.lower()}_query_mapped.h5ad", compression="lzf")
        query_contracts.append({"cohort": cohort, "path": str(path), "donors": query_donors, "n_cells": query.n_obs})

    pd.DataFrame(summary_rows).to_csv(args.outdir / "symphony_mapping_qc.tsv", sep="\t", index=False)
    pd.DataFrame(donor_rows).to_csv(args.outdir / "symphony_mapping_qc_by_donor.tsv", sep="\t", index=False)
    joblib.dump(reference, args.outdir / "parse_stse_symphony_reference.joblib", compress=3)
    contract = {
        "status": "complete", "representation": "ST+SE X_state 2058",
        "reference_fit": "Parse PBS only; Harmony batch key is Parse donor",
        "query_rule": "C2 and C4 Healthy mapped separately to the same frozen reference; query donor is a mapping batch key",
        "disease_used": False, "state_checkpoint_used": False,
        "reference_path": str(args.parse_reference), "reference_donors": reference_donors,
        "n_reference_cells": reference.n_obs, "cells_per_donor_celltype": args.cells_per_stratum,
        "n_pcs": args.n_pcs, "queries": query_contracts,
        "interpretation": "mapping QC only; existing State checkpoint cannot consume Symphony coordinates",
    }
    (args.outdir / "execution_contract.json").write_text(json.dumps(contract, indent=2, ensure_ascii=False) + "\n")
    log(f"complete: {args.outdir}")


if __name__ == "__main__":
    main()
