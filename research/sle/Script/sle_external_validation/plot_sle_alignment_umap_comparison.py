#!/usr/bin/env python3
"""Compare existing SLE adapters with Harmony and BBKNN on balanced controls."""

from __future__ import annotations

import argparse
import gc
import json
import time
from pathlib import Path

import anndata as ad
import bbknn
import harmonypy
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

CELL_TYPES = ("B Naive", "CD4 Memory", "CD4 Naive", "CD14 Mono", "CD16 Mono", "NK")
DOMAIN_COLORS = {"Parse PBS": "#2166AC", "SLE Healthy": "#D6604D"}
CELLTYPE_COLORS = {
    "B Naive": "#0072B2", "CD4 Memory": "#E69F00", "CD4 Naive": "#F0E442",
    "CD14 Mono": "#009E73", "CD16 Mono": "#CC79A7", "NK": "#56B4E9",
}


def log(message: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def dense(matrix) -> np.ndarray:
    if sparse.issparse(matrix):
        return matrix.toarray().astype(np.float32)
    return np.asarray(matrix, dtype=np.float32)


def balanced_rows(obs, mask, donor_col, celltype_col, max_donors, n_per, seed):
    positions = np.flatnonzero(mask)
    frame = obs.iloc[positions][[donor_col, celltype_col]].copy()
    frame["_position"] = positions
    frame[donor_col] = frame[donor_col].astype(str)
    frame[celltype_col] = frame[celltype_col].astype(str)
    frame = frame[frame[celltype_col].isin(CELL_TYPES)]
    coverage = frame.groupby([donor_col, celltype_col], observed=True).size().unstack(fill_value=0)
    coverage = coverage.reindex(columns=CELL_TYPES, fill_value=0)
    coverage = coverage[(coverage >= n_per).all(axis=1)]
    if coverage.empty:
        raise RuntimeError(f"No donor has {n_per} cells in all six types: {donor_col}")
    donors = coverage.min(axis=1).sort_values(ascending=False).head(max_donors).index.astype(str).tolist()
    rng = np.random.default_rng(seed)
    selected = []
    for donor in donors:
        for cell_type in CELL_TYPES:
            candidates = frame.loc[
                frame[donor_col].eq(donor) & frame[celltype_col].eq(cell_type), "_position"
            ].to_numpy(dtype=int)
            selected.extend(rng.choice(candidates, n_per, replace=False).tolist())
    return np.asarray(selected, dtype=int), donors


def matrix_from_rows(path, positions, matrix_key, gene_names=None):
    obj = ad.read_h5ad(path, backed="r")
    try:
        if matrix_key == "X":
            if gene_names is None:
                gene_idx = np.arange(obj.n_vars)
            else:
                gene_idx = obj.var_names.astype(str).get_indexer(gene_names)
                if np.any(gene_idx < 0):
                    raise ValueError(f"Gene mismatch in {path}")
            return dense(obj[positions, gene_idx].to_memory().X)
        values = np.asarray(obj.obsm[matrix_key], dtype=np.float32)
        return values[positions].copy()
    finally:
        obj.file.close()


def make_sle_contract(base_path, baseline_mode, celltype_col, max_donors, n_per):
    obj = ad.read_h5ad(base_path, backed="r")
    try:
        if baseline_mode == "synthetic_false":
            mask = ~obj.obs["synthetic_target"].astype(bool).to_numpy()
        else:
            mask = obj.obs["cytokine"].astype(str).eq("PBS").to_numpy()
        positions, donors = balanced_rows(
            obj.obs, mask, "external_donor", celltype_col, max_donors, n_per, 101
        )
        rows = obj.obs.iloc[positions][["source_row", "external_donor", celltype_col]].copy()
    finally:
        obj.file.close()
    rows["source_row"] = rows["source_row"].astype(str)
    rows = rows.rename(columns={celltype_col: "cell_type"})
    rows = rows.sort_values("source_row", kind="stable").reset_index(drop=True)
    return {"rows": rows, "donors": donors}


def positions_for_contract(path, contract, baseline_mode, celltype_col):
    obj = ad.read_h5ad(path, backed="r")
    try:
        if baseline_mode == "synthetic_false":
            mask = ~obj.obs["synthetic_target"].astype(bool).to_numpy()
        else:
            mask = obj.obs["cytokine"].astype(str).eq("PBS").to_numpy()
        positions = np.flatnonzero(mask)
        frame = obj.obs.iloc[positions][["source_row", "external_donor", celltype_col]].copy()
        frame["_position"] = positions
        frame["source_row"] = frame["source_row"].astype(str)
        frame = frame[frame["source_row"].isin(set(contract["source_row"]))]
        if frame["source_row"].duplicated().any():
            raise RuntimeError(f"Duplicate source rows in {path}")
        aligned = contract[["source_row"]].merge(frame, on="source_row", how="left", validate="one_to_one")
        if aligned["_position"].isna().any():
            raise RuntimeError(f"Contract rows are missing from {path}")
        return aligned["_position"].to_numpy(dtype=int)
    finally:
        obj.file.close()


def select_reference(path, donor_col, max_donors, n_per):
    obj = ad.read_h5ad(path, backed="r")
    try:
        mask = obj.obs["cytokine"].astype(str).eq("PBS").to_numpy()
        positions, donors = balanced_rows(
            obj.obs, mask, donor_col, "cell_type", max_donors, n_per, 202
        )
        meta = obj.obs.iloc[positions][[donor_col, "cell_type"]].copy().reset_index(drop=True)
    finally:
        obj.file.close()
    meta.columns = ["donor", "cell_type"]
    return positions, meta, donors


def fit_projection(reference, n_pcs):
    scaler = StandardScaler().fit(reference)
    scaled = scaler.transform(reference).astype(np.float32)
    pca = PCA(n_components=min(n_pcs, reference.shape[0] - 1, reference.shape[1]), random_state=42)
    return scaler, pca, pca.fit_transform(scaled).astype(np.float32)


def project(values, scaler, pca):
    return pca.transform(scaler.transform(values)).astype(np.float32)


def knn_metrics(z, obs, k=15):
    domain = obs["domain"].astype(str).to_numpy()
    labels = obs["cell_type"].astype(str).to_numpy()
    neighbors = NearestNeighbors(n_neighbors=k + 1).fit(z).kneighbors(z, return_distance=False)[:, 1:]
    return {
        "cross_domain_neighbor_fraction": float(np.mean(domain[neighbors] != domain[:, None])),
        "cell_type_neighbor_purity": float(np.mean(labels[neighbors] == labels[:, None])),
        "domain_silhouette_abs": float(abs(silhouette_score(z, domain))),
        "cell_type_silhouette": float(silhouette_score(z, labels)),
        "metric_basis": "15NN in evaluation PCA coordinates",
    }


def graph_metrics(obj):
    graph = obj.obsp["distances"].tocsr()
    domain = obj.obs["domain"].astype(str).to_numpy()
    labels = obj.obs["cell_type"].astype(str).to_numpy()
    mixing, purity, degrees = [], [], []
    for i in range(obj.n_obs):
        idx = graph.indices[graph.indptr[i]:graph.indptr[i + 1]]
        idx = idx[idx != i]
        if len(idx):
            mixing.append(np.mean(domain[idx] != domain[i]))
            purity.append(np.mean(labels[idx] == labels[i]))
            degrees.append(len(idx))
    return {
        "cross_domain_neighbor_fraction": float(np.mean(mixing)),
        "cell_type_neighbor_purity": float(np.mean(purity)),
        "domain_silhouette_abs": np.nan,
        "cell_type_silhouette": np.nan,
        "median_graph_degree": float(np.median(degrees)),
        "metric_basis": "BBKNN distance graph",
    }


def scanpy_umap(z, obs):
    obj = ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs.copy())
    obj.obsm["X_eval"] = z
    sc.pp.neighbors(obj, n_neighbors=30, use_rep="X_eval", random_state=42)
    sc.tl.umap(obj, min_dist=0.25, spread=1.0, random_state=42)
    return np.asarray(obj.obsm["X_umap"]), knn_metrics(z, obs)


def harmony_umap(z, obs):
    result = harmonypy.run_harmony(
        z, obs, "domain", max_iter_harmony=20, random_state=42, ncores=8, verbose=False
    )
    corrected = np.asarray(result.Z_corr)
    if corrected.shape[0] != len(obs):
        corrected = corrected.T
    xy, metrics = scanpy_umap(corrected.astype(np.float32), obs)
    metrics["metric_basis"] = "15NN in Harmony-corrected evaluation PCA"
    return xy, metrics


def bbknn_umap(z, obs):
    obj = ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs.copy())
    obj.obsm["X_eval"] = z
    bbknn.bbknn(
        obj, batch_key="domain", use_rep="X_eval", neighbors_within_batch=10,
        n_pcs=z.shape[1], trim=0, annoy_n_trees=20,
    )
    sc.tl.umap(obj, min_dist=0.25, spread=1.0, random_state=42)
    return np.asarray(obj.obsm["X_umap"]), graph_metrics(obj)


def build_obs(reference_meta, sle_rows):
    left = reference_meta.copy()
    left["domain"] = "Parse PBS"
    right = pd.DataFrame({
        "donor": sle_rows["external_donor"].astype(str),
        "cell_type": sle_rows["cell_type"].astype(str),
        "domain": "SLE Healthy",
    })
    return pd.concat([left, right], ignore_index=True)


def plot_panels(embeddings, metrics, obs, output_prefix, title):
    methods = list(embeddings)
    ncols, nrows = 3, int(np.ceil(len(methods) / 3))
    point_order = np.random.default_rng(20260903).permutation(len(obs))
    for color_mode, palette, label in (
        ("domain", DOMAIN_COLORS, "Study domain"),
        ("cell_type", CELLTYPE_COLORS, "Cell type"),
    ):
        fig, axes = plt.subplots(nrows, ncols, figsize=(18, 5.2 * nrows), squeeze=False)
        values = obs[color_mode].astype(str).to_numpy()
        for axis, method in zip(axes.flat, methods):
            xy = embeddings[method]
            row = metrics.loc[metrics["method"].eq(method)].iloc[0]
            for value, color in palette.items():
                idx = point_order[values[point_order] == value]
                axis.scatter(xy[idx, 0], xy[idx, 1], s=7, alpha=0.55, color=color,
                             linewidths=0, rasterized=True)
            axis.set_title(
                f"{method}\nMix={row.cross_domain_neighbor_fraction:.3f} | "
                f"Type purity={row.cell_type_neighbor_purity:.3f}",
                fontsize=15, fontweight="bold", pad=9,
            )
            axis.set_xticks([]); axis.set_yticks([])
            for spine in axis.spines.values():
                spine.set_visible(False)
        for axis in axes.flat[len(methods):]:
            axis.axis("off")
        handles = [Line2D([0], [0], marker="o", linestyle="", markerfacecolor=color,
                          markeredgecolor="none", markersize=9, label=value)
                   for value, color in palette.items()]
        fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False,
                   fontsize=13, bbox_to_anchor=(0.5, 0.012))
        fig.suptitle(f"{title}: {label}", fontsize=22, fontweight="bold", y=0.985)
        fig.text(0.5, 0.943,
                 "Independent UMAP layout per panel: compare local mixing, not axis position.",
                 ha="center", fontsize=12, color="#555555")
        fig.tight_layout(rect=(0.02, 0.055, 0.98, 0.905), h_pad=2.2, w_pad=1.5)
        for ext in ("png", "pdf"):
            fig.savefig(output_prefix.with_name(f"{output_prefix.name}_{color_mode}.{ext}"),
                        dpi=300, bbox_inches="tight")
        plt.close(fig)


def plot_metrics(metrics, output_prefix, title):
    methods = metrics["method"].tolist()
    x = np.arange(len(methods))
    colors = ["#E45756" if value in {"Harmony", "BBKNN"} else "#4C78A8" for value in methods]
    fig, axes = plt.subplots(1, 2, figsize=(17, 6.5))
    specs = (
        ("cross_domain_neighbor_fraction", "Cross-domain neighbor fraction", "Higher = more mixing"),
        ("cell_type_neighbor_purity", "Cell-type neighbor purity", "Higher = better biology retention"),
    )
    for axis, (column, ylabel, subtitle) in zip(axes, specs):
        vals = metrics[column].to_numpy()
        axis.bar(x, vals, color=colors, edgecolor="white")
        axis.set_xticks(x, methods, rotation=34, ha="right", fontsize=11)
        axis.set_ylim(0, 1.03); axis.set_ylabel(ylabel, fontsize=13)
        axis.set_title(subtitle, fontsize=14, fontweight="bold"); axis.grid(axis="y", alpha=0.25)
        for i, value in enumerate(vals):
            axis.text(i, value + 0.018, f"{value:.2f}", ha="center", fontsize=9)
    fig.suptitle(title, fontsize=20, fontweight="bold")
    fig.text(0.5, 0.015,
             "BBKNN is evaluated on its forced graph; all other methods use 15NN in evaluation PCA.",
             ha="center", fontsize=11, color="#555555")
    fig.tight_layout(rect=(0.02, 0.07, 0.98, 0.92))
    for ext in ("png", "pdf"):
        fig.savefig(output_prefix.with_suffix(f".{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def run_representation(name, reference_path, reference_key, reference_donor_col,
                       method_specs, sle_contract, genes, outdir, max_donors, n_per, n_pcs):
    ref_pos, ref_meta, ref_donors = select_reference(
        reference_path, reference_donor_col, max_donors, n_per
    )
    reference = matrix_from_rows(reference_path, ref_pos, reference_key, genes)
    scaler, pca, ref_pca = fit_projection(reference, n_pcs)
    obs = build_obs(ref_meta, sle_contract["rows"])
    embeddings, metric_rows, coord_rows = {}, [], []
    unaligned = None
    for spec in method_specs:
        log(f"{name}: {spec['label']}")
        positions = positions_for_contract(
            spec["path"], sle_contract["rows"], spec["baseline"], spec["celltype_col"]
        )
        values = matrix_from_rows(spec["path"], positions, spec["matrix_key"], genes)
        z = np.vstack([ref_pca, project(values, scaler, pca)]).astype(np.float32)
        xy, metrics = scanpy_umap(z, obs)
        embeddings[spec["label"]] = xy
        metric_rows.append({"representation": name, "method": spec["label"], **metrics})
        if spec.get("unaligned"):
            unaligned = z.copy()
        del values, z
        gc.collect()
    if unaligned is None:
        raise RuntimeError("Unaligned input was not defined")
    for method, function in (("Harmony", harmony_umap), ("BBKNN", bbknn_umap)):
        log(f"{name}: {method}")
        xy, metrics = function(unaligned, obs)
        embeddings[method] = xy
        metric_rows.append({"representation": name, "method": method, **metrics})
    metrics = pd.DataFrame(metric_rows)
    for method, xy in embeddings.items():
        local = obs.copy()
        local.insert(0, "representation", name); local.insert(1, "method", method)
        local["UMAP1"] = xy[:, 0]; local["UMAP2"] = xy[:, 1]
        coord_rows.append(local)
    coords = pd.concat(coord_rows, ignore_index=True)
    stem = name.lower().replace("+", "_")
    plot_panels(embeddings, metrics, obs, outdir / f"{stem}_umap", name)
    plot_metrics(metrics, outdir / f"{stem}_alignment_metrics", f"{name}: alignment diagnostics")
    contract = {
        "representation": name, "reference_path": str(reference_path),
        "reference_donors": ref_donors, "sle_donors": sle_contract["donors"],
        "cells_per_donor_celltype": n_per, "n_reference_cells": len(ref_meta),
        "n_sle_cells": len(sle_contract["rows"]), "n_features": reference.shape[1],
        "n_evaluation_pcs": ref_pca.shape[1],
        "pca_fit_rule": "StandardScaler and PCA fitted on balanced Parse PBS only",
        "harmony_rule": "Joint Parse/SLE diagnostic; not frozen external mapping",
        "bbknn_rule": "Balanced graph only; no corrected State input",
    }
    return metrics, coords, contract


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--max-donors", type=int, default=4)
    parser.add_argument("--cells-per-stratum", type=int, default=64)
    parser.add_argument("--n-pcs", type=int, default=30)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    results = Path("/data/zyfeng/State/results/sle_external_validation_20260831")
    direct = results / "direct_cytokine_screen_20260902"
    old = results / "state_st_hvg_cohort_specific_se_protein_norm/c2_managed_vs_healthy"

    hvg_base = direct / "st_hvg/c2_pilot/unanchored/prepared/state_input/train_data.h5ad"
    hvg_contract = make_sle_contract(
        hvg_base, "synthetic_false", "mapped_cell_type", args.max_donors, args.cells_per_stratum
    )
    hvg_methods = [
        {"label": "Unaligned", "path": hvg_base, "baseline": "synthetic_false", "celltype_col": "mapped_cell_type", "matrix_key": "X", "unaligned": True},
        {"label": "Mean shift", "path": old / "failed_gate_sensitivity/mean_shift/state_input/train_data.h5ad", "baseline": "synthetic_false", "celltype_col": "mapped_cell_type", "matrix_key": "X"},
        {"label": "Detection-aware", "path": old / "failed_gate_sensitivity/detection_aware/state_input/train_data.h5ad", "baseline": "synthetic_false", "celltype_col": "mapped_cell_type", "matrix_key": "X"},
        {"label": "Hurdle thinning", "path": old / "failed_gate_sensitivity/conservative_hurdle/state_input/train_data.h5ad", "baseline": "synthetic_false", "celltype_col": "mapped_cell_type", "matrix_key": "X"},
        {"label": "Hurdle + quantile", "path": old / "failed_gate_sensitivity/hurdle_quantile/state_input/train_data.h5ad", "baseline": "synthetic_false", "celltype_col": "mapped_cell_type", "matrix_key": "X"},
        {"label": "PCA shift", "path": direct / "st_hvg/c2_pilot/pca_shift/prepared/state_input/train_data.h5ad", "baseline": "synthetic_false", "celltype_col": "mapped_cell_type", "matrix_key": "X"},
        {"label": "PCA-CORAL", "path": direct / "st_hvg/c2_pilot/pca_coral/prepared/state_input/train_data.h5ad", "baseline": "synthetic_false", "celltype_col": "mapped_cell_type", "matrix_key": "X"},
    ]
    gene_obj = ad.read_h5ad(old / "prepared/reference_real.h5ad", backed="r")
    try:
        genes = gene_obj.var_names[gene_obj.var["observed_in_sle"].astype(bool)].astype(str).to_numpy()
    finally:
        gene_obj.file.close()
    hvg_metrics, hvg_coords, hvg_run = run_representation(
        "ST+HVG", direct / "st_hvg/parse_model_stress/pca_shift/original/state_input/train_data.h5ad",
        "X", "external_donor", hvg_methods, hvg_contract, genes, args.outdir,
        args.max_donors, args.cells_per_stratum, args.n_pcs,
    )

    se_base = direct / "st_se/c2_pilot/raw/prepared/state_input/train_data.h5ad"
    se_contract = make_sle_contract(
        se_base, "pbs", "cell_type", args.max_donors, args.cells_per_stratum
    )
    se_methods = [
        {"label": "Raw latent", "path": se_base, "baseline": "pbs", "celltype_col": "cell_type", "matrix_key": "X_state", "unaligned": True},
        {"label": "Dataset-only", "path": direct / "st_se/c2_pilot/dataset_only/prepared/state_input/train_data.h5ad", "baseline": "pbs", "celltype_col": "cell_type", "matrix_key": "X_state"},
        {"label": "Diagonal", "path": direct / "st_se/c2_pilot/diagonal/prepared/state_input/train_data.h5ad", "baseline": "pbs", "celltype_col": "cell_type", "matrix_key": "X_state"},
        {"label": "Residual MLP", "path": direct / "st_se/c2_pilot/residual_mlp/prepared/state_input/train_data.h5ad", "baseline": "pbs", "celltype_col": "cell_type", "matrix_key": "X_state"},
    ]
    se_metrics, se_coords, se_run = run_representation(
        "ST+SE", direct / "st_se/parse_reference_split/parse_fit_donors.h5ad",
        "X", "donor", se_methods, se_contract, None, args.outdir,
        args.max_donors, args.cells_per_stratum, args.n_pcs,
    )

    metrics = pd.concat([hvg_metrics, se_metrics], ignore_index=True)
    coords = pd.concat([hvg_coords, se_coords], ignore_index=True)
    metrics.to_csv(args.outdir / "alignment_metrics.tsv", sep="\t", index=False)
    coords.to_csv(args.outdir / "umap_coordinates.tsv.gz", sep="\t", index=False, compression="gzip")
    (args.outdir / "execution_contract.json").write_text(
        json.dumps({"contracts": [hvg_run, se_run]}, indent=2, ensure_ascii=False) + "\n"
    )
    log(f"complete: {args.outdir}")


if __name__ == "__main__":
    main()
