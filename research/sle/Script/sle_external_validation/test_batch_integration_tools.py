#!/usr/bin/env python3
"""Smoke-test BBKNN, Harmony, and Symphonypy on synthetic and PBMC pilot data."""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import time
from pathlib import Path

import anndata as ad
import bbknn
import harmonypy
import numpy as np
import pandas as pd
import scanpy as sc
import symphonypy as sp
from sklearn.metrics import silhouette_score
from sklearn.neighbors import NearestNeighbors


TOOLS = ("bbknn", "harmonypy", "symphonypy")
CELL_TYPES = (
    "B Naive",
    "CD4 Memory",
    "CD4 Naive",
    "CD14 Mono",
    "CD16 Mono",
    "NK",
)


def log(message: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def knn_metrics(z: np.ndarray, batch: np.ndarray, label: np.ndarray, k: int = 15) -> dict:
    n_neighbors = min(k + 1, z.shape[0])
    indices = NearestNeighbors(n_neighbors=n_neighbors).fit(z).kneighbors(z, return_distance=False)
    indices = indices[:, 1:]
    batch_mixing = np.mean(batch[indices] != batch[:, None])
    label_purity = np.mean(label[indices] == label[:, None])
    result = {
        "cross_batch_neighbor_fraction": float(batch_mixing),
        "cell_type_neighbor_purity": float(label_purity),
    }
    if len(np.unique(batch)) > 1:
        result["batch_silhouette_abs"] = float(abs(silhouette_score(z, batch)))
    if len(np.unique(label)) > 1:
        result["cell_type_silhouette"] = float(silhouette_score(z, label))
    return result


def graph_metrics(adata: ad.AnnData, batch_key: str, label_key: str) -> dict:
    graph = adata.obsp["distances"].tocsr()
    batches = adata.obs[batch_key].astype(str).to_numpy()
    labels = adata.obs[label_key].astype(str).to_numpy()
    cross_batch = []
    same_label = []
    degrees = []
    for i in range(adata.n_obs):
        neighbors = graph.indices[graph.indptr[i] : graph.indptr[i + 1]]
        neighbors = neighbors[neighbors != i]
        if neighbors.size == 0:
            continue
        degrees.append(neighbors.size)
        cross_batch.append(np.mean(batches[neighbors] != batches[i]))
        same_label.append(np.mean(labels[neighbors] == labels[i]))
    return {
        "cross_batch_neighbor_fraction": float(np.mean(cross_batch)),
        "cell_type_neighbor_purity": float(np.mean(same_label)),
        "median_graph_degree": float(np.median(degrees)),
    }


def make_synthetic(seed: int = 42) -> tuple[ad.AnnData, ad.AnnData]:
    rng = np.random.default_rng(seed)
    n_genes = 90
    labels = np.array(["B", "T", "Mono"])
    ref_batches = np.array(["ref_a", "ref_b"])

    type_effects = np.zeros((3, n_genes), dtype=np.float32)
    for i in range(3):
        type_effects[i, i * 20 : (i + 1) * 20] = 2.5
    batch_effects = {
        "ref_a": np.r_[np.full(15, 1.2), np.zeros(n_genes - 15)],
        "ref_b": np.r_[np.zeros(15), np.full(15, 1.2), np.zeros(n_genes - 30)],
        "query": np.r_[np.zeros(30), np.full(15, 1.8), np.zeros(n_genes - 45)],
    }

    def generate(batch_values: np.ndarray, cells_per_type_batch: int) -> ad.AnnData:
        matrices = []
        obs = []
        for batch in batch_values:
            for label_idx, label in enumerate(labels):
                x = (
                    2.0
                    + type_effects[label_idx]
                    + batch_effects[str(batch)]
                    + rng.normal(0, 0.55, size=(cells_per_type_batch, n_genes))
                )
                matrices.append(np.clip(x, 0, None).astype(np.float32))
                obs.extend((str(batch), str(label)) for _ in range(cells_per_type_batch))
        result = ad.AnnData(
            X=np.vstack(matrices),
            obs=pd.DataFrame(obs, columns=["batch", "cell_type"]),
        )
        result.var_names = pd.Index([f"gene_{i:03d}" for i in range(n_genes)])
        result.obs_names = pd.Index([f"cell_{i:05d}" for i in range(result.n_obs)])
        result.uns["log1p"] = {"base": None}
        return result

    return generate(ref_batches, 80), generate(np.array(["query"]), 50)


def run_tool_suite(reference: ad.AnnData, query: ad.AnnData, batch_key: str) -> dict:
    output: dict[str, object] = {}
    combined = ad.concat(
        [reference, query],
        join="inner",
        merge="same",
        keys=["reference", "query"],
        index_unique="-",
    )
    combined.var_names_make_unique()
    sc.pp.scale(combined, max_value=10)
    sc.pp.pca(combined, n_comps=min(20, combined.n_vars - 1), random_state=42)
    output["uncorrected_pca"] = knn_metrics(
        combined.obsm["X_pca"],
        combined.obs[batch_key].astype(str).to_numpy(),
        combined.obs["cell_type"].astype(str).to_numpy(),
    )

    harmony = harmonypy.run_harmony(
        combined.obsm["X_pca"],
        combined.obs,
        batch_key,
        max_iter_harmony=10,
        random_state=42,
        ncores=4,
        verbose=False,
    )
    z_harmony = np.asarray(harmony.Z_corr)
    if z_harmony.shape[0] != combined.n_obs:
        z_harmony = z_harmony.T
    output["harmony"] = knn_metrics(
        z_harmony,
        combined.obs[batch_key].astype(str).to_numpy(),
        combined.obs["cell_type"].astype(str).to_numpy(),
    )
    output["harmony"]["shape"] = list(z_harmony.shape)

    bb = combined.copy()
    bbknn.bbknn(
        bb,
        batch_key=batch_key,
        use_rep="X_pca",
        neighbors_within_batch=5,
        n_pcs=bb.obsm["X_pca"].shape[1],
        trim=0,
        annoy_n_trees=10,
    )
    output["bbknn"] = graph_metrics(bb, batch_key=batch_key, label_key="cell_type")
    output["bbknn"]["connectivities_shape"] = list(bb.obsp["connectivities"].shape)

    ref = reference.copy()
    qry = query.copy()
    ref.var["highly_variable"] = True
    sc.pp.scale(ref, max_value=10)
    sc.pp.pca(ref, n_comps=min(20, ref.n_vars - 1), random_state=42)
    sp.pp.harmony_integrate(
        ref,
        key=batch_key,
        max_iter_harmony=10,
        random_seed=42,
        ncores=4,
        verbose=False,
    )
    sp.tl.map_embedding(
        adata_query=qry,
        adata_ref=ref,
        key=batch_key if qry.obs[batch_key].nunique() > 1 else None,
    )
    sp.tl.transfer_labels_kNN(
        adata_query=qry,
        adata_ref=ref,
        ref_labels="cell_type",
        query_labels="predicted_cell_type",
        n_neighbors=15,
    )
    sp.tl.per_cell_confidence(adata_query=qry, adata_ref=ref)
    output["symphonypy"] = {
        "query_embedding_shape": list(qry.obsm["X_pca_harmony"].shape),
        "cell_type_transfer_accuracy": float(
            np.mean(qry.obs["predicted_cell_type"].astype(str) == qry.obs["cell_type"].astype(str))
        ),
        "median_mapping_distance": float(np.median(qry.obs["symphony_per_cell_dist"])),
        "reference_harmony_converged": (
            None if ref.uns["harmony"]["converged"] is None else bool(ref.uns["harmony"]["converged"])
        ),
    }
    return output


def balanced_indices(
    obs: pd.DataFrame,
    donor_key: str,
    label_key: str,
    mask: np.ndarray,
    cells_per_stratum: int,
    max_donors: int,
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    positions = np.flatnonzero(mask)
    work = obs.iloc[positions][[donor_key, label_key]].copy()
    work["_position"] = positions
    work = work[work[label_key].astype(str).isin(CELL_TYPES)]
    coverage = work.groupby([donor_key, label_key], observed=True).size().unstack(fill_value=0)
    coverage = coverage.reindex(columns=CELL_TYPES, fill_value=0)
    eligible = coverage[(coverage > 0).all(axis=1)].copy()
    if eligible.empty:
        raise RuntimeError(f"No donor has all requested cell types for {donor_key}")
    donor_score = eligible.min(axis=1).sort_values(ascending=False)
    donors = donor_score.head(max_donors).index.astype(str)
    chosen = []
    donor_values = work[donor_key].astype(str)
    label_values = work[label_key].astype(str)
    for donor in donors:
        for label in CELL_TYPES:
            candidates = work.loc[
                (donor_values == donor) & (label_values == label), "_position"
            ].to_numpy(dtype=int)
            n = min(cells_per_stratum, len(candidates))
            chosen.extend(rng.choice(candidates, size=n, replace=False).tolist())
    return np.asarray(chosen, dtype=int)


def read_real_pilot(
    sle_path: Path,
    parse_path: Path,
    cells_per_stratum: int,
    max_donors: int,
) -> tuple[ad.AnnData, ad.AnnData, dict]:
    sle_backed = ad.read_h5ad(sle_path, backed="r")
    parse_backed = ad.read_h5ad(parse_path, backed="r")
    try:
        if not sle_backed.var_names.equals(parse_backed.var_names):
            raise RuntimeError("SLE and Parse gene order differs")
        observed = (
            sle_backed.var["observed_in_sle"].astype(bool).to_numpy()
            if "observed_in_sle" in sle_backed.var
            else np.ones(sle_backed.n_vars, dtype=bool)
        )
        sle_mask = sle_backed.obs["analysis_state"].astype(str).eq("healthy").to_numpy()
        parse_mask = parse_backed.obs["cytokine"].astype(str).eq("PBS").to_numpy()
        sle_idx = balanced_indices(
            sle_backed.obs,
            donor_key="donor_id",
            label_key="mapped_cell_type",
            mask=sle_mask,
            cells_per_stratum=cells_per_stratum,
            max_donors=max_donors,
            seed=42,
        )
        parse_idx = balanced_indices(
            parse_backed.obs,
            donor_key="external_donor",
            label_key="cell_type",
            mask=parse_mask,
            cells_per_stratum=cells_per_stratum,
            max_donors=max_donors,
            seed=43,
        )
        sle = sle_backed[sle_idx, observed].to_memory()
        parse = parse_backed[parse_idx, observed].to_memory()
    finally:
        sle_backed.file.close()
        parse_backed.file.close()

    sle.obs = pd.DataFrame(
        {
            "batch": "SLE_C2",
            "donor": sle.obs["donor_id"].astype(str).to_numpy(),
            "cell_type": sle.obs["mapped_cell_type"].astype(str).to_numpy(),
        },
        index=sle.obs_names,
    )
    parse.obs = pd.DataFrame(
        {
            "batch": "Parse_PBS",
            "donor": parse.obs["external_donor"].astype(str).to_numpy(),
            "cell_type": parse.obs["cell_type"].astype(str).to_numpy(),
        },
        index=parse.obs_names,
    )
    sle.uns["log1p"] = {"base": None}
    parse.uns["log1p"] = {"base": None}
    summary = {
        "n_sle_cells": sle.n_obs,
        "n_parse_cells": parse.n_obs,
        "n_genes": sle.n_vars,
        "sle_donors": sorted(sle.obs["donor"].unique().tolist()),
        "parse_donors": sorted(parse.obs["donor"].unique().tolist()),
        "cell_types": list(CELL_TYPES),
        "cells_per_stratum_cap": cells_per_stratum,
    }
    return parse, sle, summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--skip-real-pilot", action="store_true")
    parser.add_argument(
        "--sle-h5ad",
        type=Path,
        default=Path(
            "/data/zyfeng/State/results/sle_external_validation_20260831/"
            "direct_cytokine_screen_20260902/st_hvg/c2_pilot/pca_shift/prepared/reference_real.h5ad"
        ),
    )
    parser.add_argument(
        "--parse-h5ad",
        type=Path,
        default=Path(
            "/data/zyfeng/State/results/sle_external_validation_20260831/"
            "direct_cytokine_screen_20260902/st_hvg/parse_model_stress/"
            "pca_shift/original/state_input/train_data.h5ad"
        ),
    )
    parser.add_argument("--cells-per-stratum", type=int, default=32)
    parser.add_argument("--max-donors", type=int, default=4)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    results: dict[str, object] = {
        "package_versions": {name: importlib.metadata.version(name) for name in TOOLS},
        "interpretation": (
            "Software/API pilot only. Real-data integration is not validated for State input until "
            "biological-conservation and Parse stress-test gates are defined and passed."
        ),
    }

    log("synthetic test: start")
    synthetic_ref, synthetic_query = make_synthetic()
    results["synthetic"] = run_tool_suite(synthetic_ref, synthetic_query, batch_key="batch")
    log("synthetic test: complete")

    if not args.skip_real_pilot:
        log("Parse PBS vs SLE C2 Healthy pilot: sampling")
        parse, sle, sampling = read_real_pilot(
            args.sle_h5ad,
            args.parse_h5ad,
            cells_per_stratum=args.cells_per_stratum,
            max_donors=args.max_donors,
        )
        results["real_pilot_sampling"] = sampling
        log(f"real pilot: Parse={parse.shape}, SLE={sle.shape}")
        results["parse_pbs_vs_sle_c2_healthy"] = run_tool_suite(parse, sle, batch_key="batch")
        log("Parse PBS vs SLE C2 Healthy pilot: complete")

    output = args.outdir / "batch_integration_tool_test_results.json"
    output.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n")
    log(f"wrote {output}")


if __name__ == "__main__":
    main()
