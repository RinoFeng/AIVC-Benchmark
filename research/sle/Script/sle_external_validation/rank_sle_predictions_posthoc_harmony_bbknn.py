#!/usr/bin/env python3
"""Post-hoc Harmony/BBKNN sensitivity rankings for existing SLE State predictions.

This is deliberately not described as a new State prediction. Harmony is transductive
and sees all predicted/observed states; BBKNN changes only the neighbor graph.
"""

from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

import anndata as ad
import bbknn
import harmonypy
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


CONTEXT = re.compile(r"SLEEXT_C(?P<cohort>[^_]+)_(?P<state>healthy|managed|flare)_(?P<donor>.+?)__")
CELL_TYPES = ("B Naive", "CD4 Memory", "CD4 Naive", "CD14 Mono", "CD16 Mono", "NK")


def log(message: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def parse_context(value: str) -> tuple[str, str]:
    match = CONTEXT.match(str(value).split(".", 1)[-1])
    if not match:
        raise ValueError(f"Cannot parse prediction context: {value}")
    return f"{match.group('cohort')}.0", match.group("donor")


def dense(matrix) -> np.ndarray:
    return matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)


def load_prediction(path: Path, matrix_key: str, mask_path: Path | None) -> tuple[np.ndarray, pd.DataFrame]:
    obj = ad.read_h5ad(path, backed="r")
    try:
        features = np.arange(obj.n_vars)
        if mask_path:
            mapping = pd.read_csv(mask_path, sep="\t")
            if "observed" not in mapping or len(mapping) != obj.n_vars:
                raise ValueError(f"Invalid observed mask: {mask_path}")
            features = features[mapping["observed"].astype(bool).to_numpy()]
        if matrix_key == "X":
            values = dense(obj.X[:, features]).astype(np.float32, copy=False)
        else:
            values = np.asarray(obj.obsm[matrix_key], dtype=np.float32)
        obs = obj.obs.copy().reset_index(drop=True)
    finally:
        obj.file.close()
    context_col = "donor" if "donor" in obs else "pseudobulk_context"
    parsed = obs[context_col].astype(str).map(parse_context)
    obs["cohort"] = [item[0] for item in parsed]
    obs["external_donor"] = [item[1] for item in parsed]
    obs["cell_type_clean"] = obs["cell_type"].astype(str)
    obs["cytokine_clean"] = obs["cytokine"].astype(str)
    return values, obs


def load_real_centroids(
    path: Path,
    matrix_key: str,
    cohort: str,
    mask_path: Path | None,
    min_cells: int,
) -> tuple[np.ndarray, pd.DataFrame]:
    obj = ad.read_h5ad(path, backed="r")
    try:
        keep = (
            obj.obs["Processing_Cohort"].astype(str).eq(cohort)
            & obj.obs["analysis_state"].astype(str).isin(["healthy", "managed"])
            & obj.obs["mapped_cell_type"].astype(str).isin(CELL_TYPES)
        ).to_numpy()
        positions = np.flatnonzero(keep)
        obs = obj.obs.iloc[positions][["donor_id", "mapped_cell_type", "analysis_state"]].copy().reset_index(drop=True)
        if matrix_key == "X":
            features = np.arange(obj.n_vars)
            if mask_path:
                mapping = pd.read_csv(mask_path, sep="\t")
                features = features[mapping["observed"].astype(bool).to_numpy()]
            values = dense(obj.X[positions][:, features]).astype(np.float32, copy=False)
        else:
            values = np.asarray(obj.obsm[matrix_key], dtype=np.float32)[positions]
    finally:
        obj.file.close()
    centroids, rows = [], []
    for key, idx in obs.groupby(["donor_id", "mapped_cell_type", "analysis_state"], observed=True).indices.items():
        idx = np.asarray(idx, dtype=int)
        if len(idx) < min_cells:
            continue
        centroids.append(values[idx].mean(0))
        rows.append({"donor": str(key[0]), "cell_type": str(key[1]), "state": str(key[2]), "n_cells": len(idx)})
    if not centroids:
        raise RuntimeError(f"No real centroids from {path} cohort={cohort}")
    return np.stack(centroids).astype(np.float32), pd.DataFrame(rows)


def evaluation_pca(
    pred: np.ndarray,
    pred_obs: pd.DataFrame,
    real: np.ndarray,
    real_obs: pd.DataFrame,
    n_pcs: int,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, dict]:
    pbs = pred_obs["cytokine_clean"].eq("PBS").to_numpy()
    healthy = real_obs["state"].eq("healthy").to_numpy()
    base = np.vstack([pred[pbs], real[healthy]])
    scaler = StandardScaler().fit(base)
    n_components = min(n_pcs, base.shape[0] - 1, base.shape[1])
    pca = PCA(n_components=n_components, svd_solver="randomized", random_state=seed).fit(scaler.transform(base))
    return (
        pca.transform(scaler.transform(pred)).astype(np.float32),
        pca.transform(scaler.transform(real)).astype(np.float32),
        {"n_fit_predicted_pbs": int(pbs.sum()), "n_fit_real_healthy_centroids": int(healthy.sum()), "n_pcs": n_components},
    )


def cosine(left: np.ndarray, right: np.ndarray) -> float:
    denominator = np.linalg.norm(left) * np.linalg.norm(right)
    return float(np.dot(left, right) / denominator) if denominator else float("nan")


def vector_ranking(
    pred_z: np.ndarray,
    pred_obs: pd.DataFrame,
    real_z: np.ndarray,
    real_obs: pd.DataFrame,
    panel: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    disease = {}
    for cell_type in CELL_TYPES:
        local = real_obs["cell_type"].eq(cell_type)
        healthy = real_z[local & real_obs["state"].eq("healthy")]
        managed = real_z[local & real_obs["state"].eq("managed")]
        if len(healthy) and len(managed):
            disease[cell_type] = managed.mean(0) - healthy.mean(0)
    lookup = {}
    for i, row in pred_obs.iterrows():
        lookup[(row.external_donor, row.cell_type_clean, row.cytokine_clean)] = pred_z[i]
    rows = []
    for (donor, cell_type, cytokine), vector in lookup.items():
        if cytokine == "PBS" or cell_type not in disease:
            continue
        control = lookup.get((donor, cell_type, "PBS"))
        if control is None:
            continue
        predicted_delta = vector - control
        disease_delta = disease[cell_type]
        disease_norm = np.linalg.norm(disease_delta)
        pred_norm = np.linalg.norm(predicted_delta)
        rows.append({
            "panel": panel, "method": "Harmony_joint_posthoc", "donor": donor,
            "cell_type": cell_type, "cytokine": cytokine,
            "cosine_disease_delta": cosine(predicted_delta, disease_delta),
            "distance_gain": 1.0 - np.linalg.norm(predicted_delta - disease_delta) / max(disease_norm, 1e-12),
            "effect_norm_ratio": pred_norm / max(disease_norm, 1e-12),
        })
    context = pd.DataFrame(rows)
    by_type = context.groupby(["panel", "method", "cell_type", "cytokine"], observed=True).agg(
        n_donors=("donor", "nunique"), median_cosine=("cosine_disease_delta", "median"),
        median_distance_gain=("distance_gain", "median"), median_effect_norm_ratio=("effect_norm_ratio", "median"),
        donor_positive_cosine_fraction=("cosine_disease_delta", lambda x: float((x > 0).mean())),
        donor_positive_gain_fraction=("distance_gain", lambda x: float((x > 0).mean())),
    ).reset_index()
    overall = by_type.groupby(["panel", "method", "cytokine"], observed=True).agg(
        celltype_macro_cosine=("median_cosine", "mean"),
        celltype_macro_distance_gain=("median_distance_gain", "mean"),
        median_effect_norm_ratio=("median_effect_norm_ratio", "median"),
        median_donor_positive_fraction=("donor_positive_cosine_fraction", "median"),
        n_celltypes=("cell_type", "nunique"),
    ).reset_index()
    overall["rank"] = overall["celltype_macro_cosine"].rank(ascending=False, method="average")
    return context, by_type, overall.sort_values("rank")


def bbknn_ranking(
    pred_z: np.ndarray,
    pred_obs: pd.DataFrame,
    real_z: np.ndarray,
    real_obs: pd.DataFrame,
    panel: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    combined_obs = pd.concat([
        pd.DataFrame({
            "domain": "State prediction", "cell_type": pred_obs["cell_type_clean"].astype(str),
            "state": "predicted", "donor": pred_obs["external_donor"].astype(str),
        }),
        pd.DataFrame({
            "domain": "SLE observed", "cell_type": real_obs["cell_type"].astype(str),
            "state": real_obs["state"].astype(str), "donor": real_obs["donor"].astype(str),
        }),
    ], ignore_index=True)
    z = np.vstack([pred_z, real_z]).astype(np.float32)
    graph_obj = ad.AnnData(X=np.zeros((len(z), 1), dtype=np.float32), obs=combined_obs)
    graph_obj.obsm["X_eval"] = z
    bbknn.bbknn(
        graph_obj, batch_key="domain", use_rep="X_eval", neighbors_within_batch=10,
        n_pcs=z.shape[1], trim=0, annoy_n_trees=20,
    )
    graph = graph_obj.obsp["connectivities"].tocsr()
    n_pred = len(pred_z)
    real_types = real_obs["cell_type"].astype(str).to_numpy()
    real_states = real_obs["state"].astype(str).to_numpy()
    state_totals = real_obs.groupby(["cell_type", "state"], observed=True).size().to_dict()
    scores, coverage, same_type_fractions = [], [], []
    for i in range(n_pred):
        start, end = graph.indptr[i], graph.indptr[i + 1]
        indices, weights = graph.indices[start:end], graph.data[start:end]
        cross = indices >= n_pred
        real_indices, cross_weights = indices[cross] - n_pred, weights[cross]
        same = real_types[real_indices] == str(pred_obs.iloc[i]["cell_type_clean"])
        same_type_fractions.append(float(same.mean()) if len(same) else np.nan)
        real_indices, cross_weights = real_indices[same], cross_weights[same]
        cell_type = str(pred_obs.iloc[i]["cell_type_clean"])
        h = real_states[real_indices] == "healthy"
        m = real_states[real_indices] == "managed"
        h_aff = float(cross_weights[h].sum()) / max(int(state_totals.get((cell_type, "healthy"), 0)), 1)
        m_aff = float(cross_weights[m].sum()) / max(int(state_totals.get((cell_type, "managed"), 0)), 1)
        denom = h_aff + m_aff
        scores.append((m_aff - h_aff) / denom if denom > 0 else np.nan)
        coverage.append(bool(denom > 0))
    pred_scores = np.asarray(scores)
    lookup = {}
    for i, row in pred_obs.iterrows():
        lookup[(row.external_donor, row.cell_type_clean, row.cytokine_clean)] = pred_scores[i]
    rows = []
    for key, value in lookup.items():
        donor, cell_type, cytokine = key
        if cytokine == "PBS" or not np.isfinite(value):
            continue
        control = lookup.get((donor, cell_type, "PBS"), np.nan)
        if not np.isfinite(control):
            continue
        rows.append({
            "panel": panel, "method": "BBKNN_graph_posthoc", "donor": donor,
            "cell_type": cell_type, "cytokine": cytokine,
            "disease_affinity": value, "pbs_disease_affinity": control,
            "disease_affinity_gain": value - control,
        })
    context = pd.DataFrame(rows)
    by_type = context.groupby(["panel", "method", "cell_type", "cytokine"], observed=True).agg(
        n_donors=("donor", "nunique"), median_disease_affinity_gain=("disease_affinity_gain", "median"),
        mean_disease_affinity_gain=("disease_affinity_gain", "mean"),
        donor_positive_gain_fraction=("disease_affinity_gain", lambda x: float((x > 0).mean())),
    ).reset_index()
    overall = by_type.groupby(["panel", "method", "cytokine"], observed=True).agg(
        celltype_macro_affinity_gain=("median_disease_affinity_gain", "mean"),
        median_donor_positive_fraction=("donor_positive_gain_fraction", "median"),
        n_celltypes=("cell_type", "nunique"),
    ).reset_index()
    overall["rank"] = overall["celltype_macro_affinity_gain"].rank(ascending=False, method="average")
    graph_stats = {
        "prediction_state_score_coverage": float(np.mean(coverage)),
        "median_same_celltype_fraction_among_cross_domain_neighbors": float(np.nanmedian(same_type_fractions)),
        "n_prediction_rows": n_pred, "n_real_centroids": len(real_z),
        "neighbors_within_batch": 10,
    }
    return context, by_type, overall.sort_values("rank"), graph_stats


def plot_rank_heatmap(rankings: pd.DataFrame, outpath: Path) -> None:
    work = rankings.copy()
    work["column"] = work["panel"] + "\n" + work["method"].str.replace("_posthoc", "", regex=False)
    work["rank_percentile"] = 1.0 - (work["rank"] - 1.0) / 89.0
    pivot = work.pivot(index="cytokine", columns="column", values="rank_percentile")
    top = pivot.mean(axis=1).sort_values(ascending=False).head(25).index
    pivot = pivot.loc[top]
    fig, ax = plt.subplots(figsize=(12, 10))
    image = ax.imshow(pivot.to_numpy(), aspect="auto", cmap="YlGnBu", vmin=0, vmax=1)
    ax.set_xticks(range(pivot.shape[1]), pivot.columns, rotation=28, ha="right", fontsize=10)
    ax.set_yticks(range(pivot.shape[0]), pivot.index, fontsize=10)
    ax.set_title("Post-hoc integration sensitivity: top cytokine rank percentiles", fontsize=17, fontweight="bold", pad=14)
    colorbar = fig.colorbar(image, ax=ax, fraction=0.025, pad=0.02)
    colorbar.set_label("Rank percentile (higher = ranked earlier)", fontsize=11)
    fig.text(0.5, 0.015, "Harmony is joint/transductive; BBKNN is graph affinity. These are not new State predictions.", ha="center", fontsize=10)
    fig.tight_layout(rect=(0.02, 0.045, 0.98, 0.98))
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    fig.savefig(outpath.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_90_20260902"))
    parser.add_argument("--stse-real", type=Path, default=Path("/data/zyfeng/State/results/sle_external_validation_20260831/p0_delta_se_audit_20260901/st_se_raw_audit/sle_balanced_se_embedded.h5ad"))
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--n-pcs", type=int, default=30)
    parser.add_argument("--min-real-cells", type=int, default=10)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    hvg_base = args.root / "st_hvg/c2_pilot/unanchored"
    panels = [
        {
            "name": "ST+HVG C2", "cohort": "2.0", "matrix_key": "X",
            "pred": hvg_base / "state_external_run/eval_best.ckpt/adata_pred.h5ad",
            "real": hvg_base / "prepared/reference_real.h5ad",
            "mask": hvg_base / "prepared/gene_mapping.tsv",
            "original": hvg_base / "ranking/cytokine_overall_ranking.tsv",
        },
        {
            "name": "ST+SE C2", "cohort": "2.0", "matrix_key": "X_state",
            "pred": args.root / "st_se/c2_pilot/raw/state_external_run/eval_best.ckpt/adata_pred.h5ad",
            "real": args.stse_real, "mask": None,
            "original": args.root / "st_se/c2_pilot/raw/ranking/cytokine_overall_ranking.tsv",
        },
        {
            "name": "ST+SE C4", "cohort": "4.0", "matrix_key": "X_state",
            "pred": args.root / "st_se/c4_pilot/raw/state_external_run/eval_best.ckpt/adata_pred.h5ad",
            "real": args.stse_real, "mask": None,
            "original": args.root / "st_se/c4_pilot/raw/ranking/cytokine_overall_ranking.tsv",
        },
    ]
    all_rankings, correlations, contracts = [], [], []
    for panel in panels:
        log(f"load {panel['name']}")
        pred, pred_obs = load_prediction(panel["pred"], panel["matrix_key"], panel["mask"])
        real, real_obs = load_real_centroids(
            panel["real"], panel["matrix_key"], panel["cohort"], panel["mask"], args.min_real_cells
        )
        pred_pca, real_pca, pca_contract = evaluation_pca(pred, pred_obs, real, real_obs, args.n_pcs, args.seed)
        combined = np.vstack([pred_pca, real_pca])
        harmony_obs = pd.DataFrame({
            "domain": np.r_[np.repeat("State prediction", len(pred_pca)), np.repeat("SLE observed", len(real_pca))]
        })
        log(f"Harmony joint post-hoc: {panel['name']}")
        harmony = harmonypy.run_harmony(
            combined, harmony_obs, "domain", max_iter_harmony=20,
            random_state=args.seed, ncores=8, verbose=False,
        )
        corrected = np.asarray(harmony.Z_corr)
        if corrected.shape[0] != len(combined):
            corrected = corrected.T
        panel_dir = args.outdir / panel["name"].lower().replace("+", "_").replace(" ", "_")
        panel_dir.mkdir(parents=True, exist_ok=True)
        h_context, h_type, h_overall = vector_ranking(
            corrected[:len(pred_pca)], pred_obs, corrected[len(pred_pca):], real_obs, panel["name"]
        )
        h_context.to_csv(panel_dir / "harmony_scores_by_donor.tsv", sep="\t", index=False)
        h_type.to_csv(panel_dir / "harmony_scores_by_celltype.tsv", sep="\t", index=False)
        h_overall.to_csv(panel_dir / "harmony_cytokine_ranking.tsv", sep="\t", index=False)
        log(f"BBKNN graph post-hoc: {panel['name']}")
        b_context, b_type, b_overall, graph_stats = bbknn_ranking(
            pred_pca, pred_obs, real_pca, real_obs, panel["name"]
        )
        b_context.to_csv(panel_dir / "bbknn_scores_by_donor.tsv", sep="\t", index=False)
        b_type.to_csv(panel_dir / "bbknn_scores_by_celltype.tsv", sep="\t", index=False)
        b_overall.to_csv(panel_dir / "bbknn_cytokine_ranking.tsv", sep="\t", index=False)
        all_rankings.extend([h_overall, b_overall])
        original = pd.read_csv(panel["original"], sep="\t")
        original = original[["cytokine", "rank"]].rename(columns={"rank": "original_rank"})
        for method_frame in (h_overall, b_overall):
            merged = method_frame.merge(original, on="cytokine", how="inner")
            correlations.append({
                "panel": panel["name"], "method": method_frame["method"].iloc[0],
                "n_cytokines": len(merged),
                "spearman_vs_original_raw_ranking": float(spearmanr(merged["rank"], merged["original_rank"]).statistic),
            })
        contracts.append({
            "panel": panel["name"], "prediction": str(panel["pred"]), "real": str(panel["real"]),
            "matrix_key": panel["matrix_key"], "n_features": pred.shape[1],
            "n_prediction_pseudobulks": len(pred), "n_real_donor_celltype_state_centroids": len(real),
            "pca": pca_contract, "bbknn_graph": graph_stats,
        })
        del pred, real, pred_pca, real_pca, combined, corrected
    rankings = pd.concat(all_rankings, ignore_index=True)
    rankings.to_csv(args.outdir / "all_posthoc_cytokine_rankings.tsv", sep="\t", index=False)
    pd.DataFrame(correlations).to_csv(args.outdir / "rank_correlation_vs_original.tsv", sep="\t", index=False)
    plot_rank_heatmap(rankings, args.outdir / "posthoc_top25_rank_heatmap.png")
    contract = {
        "status": "complete", "analysis": "posthoc_transductive_sensitivity",
        "new_state_prediction_run": False,
        "harmony_warning": "Harmony jointly sees all predicted cytokines plus observed Healthy/Managed centroids; disease-state geometry participates in the correction.",
        "bbknn_warning": "BBKNN changes only the graph; ranking is PBS-relative managed-vs-healthy cross-domain graph affinity.",
        "formal_candidate_eligible": False,
        "reason": "Neither method provides a validated frozen transform compatible with the existing State checkpoints.",
        "panels": contracts,
    }
    (args.outdir / "execution_contract.json").write_text(json.dumps(contract, indent=2, ensure_ascii=False) + "\n")
    log(f"complete: {args.outdir}")


if __name__ == "__main__":
    main()
