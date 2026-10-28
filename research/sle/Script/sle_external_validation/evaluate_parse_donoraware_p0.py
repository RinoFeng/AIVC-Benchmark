#!/usr/bin/env python3
"""Evaluate donor-aware Parse references, pseudo-query mapping, and frozen P0 gates."""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score
from sklearn.neighbors import KNeighborsClassifier, NearestNeighbors
from sklearn.preprocessing import StandardScaler

from evaluate_parse_scanvi_response_retention import (
    build_deltas,
    build_group_means,
    classifier_metrics,
    geometry_rows,
    make_train_prototypes,
    retrieval_rows,
    summarize,
)


DEFAULT_BRANCHES = "scvi_64,scanvi_128"
DEFAULT_DONORS = "Donor1,Donor3,Donor4,Donor6"


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, required=True)
    parser.add_argument("--reference-root", type=Path, required=True)
    parser.add_argument("--pseudoquery-root", type=Path, required=True)
    parser.add_argument("--contract", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--branches", default=DEFAULT_BRANCHES)
    parser.add_argument("--donors", default=DEFAULT_DONORS)
    parser.add_argument("--control", default="PBS")
    parser.add_argument("--min-group-cells", type=int, default=16)
    parser.add_argument("--mapping-cells-per-celltype", type=int, default=500)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def combine_latent(
    branch: str,
    stage: str,
    n_obs: int,
    reference_root: Path,
    pseudoquery_root: Path,
    donors: list[str],
) -> np.ndarray:
    train_rows = np.load(reference_root / "train_balanced_rows.npy")
    train_latent = np.load(reference_root / branch / "reference_train_latent.npy")
    if len(train_rows) != len(train_latent):
        raise ValueError(f"Training row mismatch for {branch}")
    latent = np.full((n_obs, train_latent.shape[1]), np.nan, dtype=np.float32)
    latent[train_rows] = train_latent
    for donor in donors:
        donor_dir = pseudoquery_root / branch / donor
        rows = np.load(donor_dir / "balanced_rows.npy")
        values = np.load(donor_dir / f"latent_{stage}.npy")
        if len(rows) != len(values):
            raise ValueError(f"Pseudo-query row mismatch for {branch}/{donor}/{stage}")
        latent[rows] = values
    if not np.isfinite(latent).all():
        missing = int(np.isnan(latent).any(axis=1).sum())
        raise ValueError(f"Combined latent has {missing} unfilled rows: {branch}/{stage}")
    return latent


def balanced_indices(
    obs: pd.DataFrame,
    masks: dict[str, np.ndarray],
    cap: int,
    seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    indices = []
    domains = []
    cell_type_values = obs["cell_type"].astype(str).to_numpy()
    shared_cell_types = set.intersection(*[
        set(cell_type_values[mask]) for mask in masks.values()
    ])
    for cell_type in sorted(shared_cell_types):
        candidates = {
            domain: np.flatnonzero(mask & (cell_type_values == cell_type))
            for domain, mask in masks.items()
        }
        n_take = min(cap, *(len(idx) for idx in candidates.values()))
        for domain, idx in candidates.items():
            if len(idx) > n_take:
                idx = rng.choice(idx, n_take, replace=False)
            indices.append(np.sort(idx))
            domains.extend([domain] * len(idx))
    return np.concatenate(indices), np.asarray(domains)


def mapping_metrics(
    latent: np.ndarray,
    obs: pd.DataFrame,
    donor: str,
    stage: str,
    branch: str,
    control: str,
    cap: int,
    seed: int,
) -> dict[str, object]:
    is_control = obs["cytokine"].astype(str).eq(control).to_numpy()
    is_train = obs["split"].astype(str).eq("train").to_numpy()
    is_query = obs["donor"].astype(str).eq(donor).to_numpy()
    idx, domain = balanced_indices(
        obs,
        {"reference": is_control & is_train, "query": is_control & is_query},
        cap,
        seed,
    )
    values = latent[idx]
    cell_type = obs.iloc[idx]["cell_type"].astype(str).to_numpy()
    ref = domain == "reference"
    qry = domain == "query"
    scaler = StandardScaler().fit(values[ref])
    z = scaler.transform(values)

    # Cell-level AUROC is a diagnostic only; donor-level generalization is assessed
    # by applying validation-derived gates to the three untouched test donors.
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(z))
    cut = int(0.7 * len(order))
    train_idx, test_idx = order[:cut], order[cut:]
    domain_y = qry.astype(int)
    clf = LogisticRegression(max_iter=500, class_weight="balanced")
    clf.fit(z[train_idx], domain_y[train_idx])
    domain_auroc = roc_auc_score(domain_y[test_idx], clf.predict_proba(z[test_idx])[:, 1])

    label_clf = KNeighborsClassifier(n_neighbors=15, weights="distance")
    label_clf.fit(z[ref], cell_type[ref])
    label_f1 = f1_score(cell_type[qry], label_clf.predict(z[qry]), average="macro")

    k = min(30, len(z) - 1)
    neighbors = NearestNeighbors(n_neighbors=k + 1).fit(z).kneighbors(return_distance=False)[:, 1:]
    cross_domain = (domain[neighbors] != domain[:, None]).mean()
    celltype_purity = (cell_type[neighbors] == cell_type[:, None]).mean()

    distances = []
    cosines = []
    for label in sorted(set(cell_type[ref]) & set(cell_type[qry])):
        a = z[ref & (cell_type == label)].mean(axis=0)
        b = z[qry & (cell_type == label)].mean(axis=0)
        distances.append(float(np.linalg.norm(a - b)))
        denom = max(float(np.linalg.norm(a) * np.linalg.norm(b)), 1e-12)
        cosines.append(float(np.dot(a, b) / denom))
    return {
        "branch": branch,
        "donor": donor,
        "split": str(obs.loc[is_query, "split"].astype(str).iloc[0]),
        "stage": stage,
        "n_balanced_cells": len(idx),
        "domain_auroc_cell_diagnostic": domain_auroc,
        "cross_domain_knn_fraction": cross_domain,
        "cell_type_knn_purity": celltype_purity,
        "parse_to_query_label_macro_f1": label_f1,
        "median_celltype_centroid_distance": float(np.median(distances)),
        "median_celltype_centroid_cosine": float(np.median(cosines)),
    }


def evaluate_response(
    adata: ad.AnnData,
    obs: pd.DataFrame,
    representations: dict[str, np.ndarray],
    control: str,
    min_group_cells: int,
    seed: int,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    counts = sparse.csr_matrix(
        adata.layers["counts"] if "counts" in adata.layers else adata.X
    ).astype(np.float32)
    library = np.asarray(counts.sum(axis=1)).ravel()
    scale = np.divide(10_000.0, library, out=np.zeros_like(library), where=library > 0)
    norm = counts.multiply(scale[:, None]).tocsr()
    norm.data = np.log1p(norm.data)
    groups, gene_means = build_group_means(norm, obs)
    delta_meta, gene_delta = build_deltas(groups, gene_means, control, min_group_cells)
    retrieval_parts = []
    geometry_parts = []
    classifier_rows = []
    for name, latent in representations.items():
        latent_groups, latent_means = build_group_means(latent, obs)
        if not latent_groups.equals(groups):
            raise RuntimeError(f"Group order mismatch for {name}")
        latent_meta, latent_delta = build_deltas(
            latent_groups, latent_means, control, min_group_cells
        )
        if not latent_meta.equals(delta_meta):
            raise RuntimeError(f"Delta metadata mismatch for {name}")
        prototypes = make_train_prototypes(delta_meta, latent_delta)
        retrieval_parts.append(retrieval_rows(delta_meta, latent_delta, prototypes, name))
        geometry_parts.append(geometry_rows(delta_meta, gene_delta, latent_delta, name))
        classifier_rows.extend(classifier_metrics(latent, obs, name, 50_000, seed))
    retrieval = pd.concat(retrieval_parts, ignore_index=True)
    geometry = pd.concat(geometry_parts, ignore_index=True)
    classifier = pd.DataFrame(classifier_rows)
    summary = summarize(retrieval, geometry, classifier)
    return retrieval, geometry, classifier, summary


def assess_gates(
    mapping: pd.DataFrame,
    response: pd.DataFrame,
    movement: pd.DataFrame,
    contract: dict,
) -> pd.DataFrame:
    rows = []
    floors = contract["validation_floors"]
    tolerances = contract["test_tolerances_from_validation"]
    for branch in sorted(mapping["branch"].unique()):
        val_map = mapping[
            mapping["branch"].eq(branch)
            & mapping["split"].eq("val")
            & mapping["stage"].eq("after")
        ].iloc[0]
        val_move = movement[movement["branch"].eq(branch) & movement["split"].eq("val")].iloc[0]
        val_response = response[
            response["representation"].eq(f"{branch}_after") & response["split"].eq("val")
        ].iloc[0]
        validation_checks = {
            "movement": val_move["fraction_changed_gt_1e_4"] >= floors["fraction_changed_gt_1e_4"],
            "domain_auroc": val_map["domain_auroc_cell_diagnostic"] <= floors["max_domain_auroc"],
            "cross_domain_knn": val_map["cross_domain_knn_fraction"] >= floors["cross_domain_knn_fraction"],
            "celltype_purity": val_map["cell_type_knn_purity"] >= floors["cell_type_knn_purity"],
            "label_f1": val_map["parse_to_query_label_macro_f1"] >= floors["label_macro_f1"],
            "centroid_cosine": val_map["median_celltype_centroid_cosine"] >= floors["centroid_cosine"],
            "top5": val_response["top5_accuracy"] >= floors["top5_accuracy"],
            "mrr": val_response["mrr"] >= floors["mrr"],
            "geometry": val_response["geometry_spearman"] >= floors["geometry_spearman"],
            "effect_norm": val_response["effect_norm_spearman"] >= floors["effect_norm_spearman"],
            "response_celltype_f1": val_response["cell_type_macro_f1"] >= floors["cell_type_macro_f1"],
        }
        rows.append({
            "branch": branch,
            "scope": "validation",
            "donor": str(val_map["donor"]),
            "n_checks": len(validation_checks),
            "n_pass": int(sum(validation_checks.values())),
            "passed": bool(all(validation_checks.values())),
            "failed_checks": ",".join(k for k, v in validation_checks.items() if not v),
        })
        test_response = response[
            response["representation"].eq(f"{branch}_after") & response["split"].eq("test")
        ].iloc[0]
        for donor, test_map in mapping[
            mapping["branch"].eq(branch)
            & mapping["split"].eq("test")
            & mapping["stage"].eq("after")
        ].groupby("donor", observed=True):
            test_map = test_map.iloc[0]
            test_move = movement[
                movement["branch"].eq(branch) & movement["donor"].eq(donor)
            ].iloc[0]
            checks = {
                "movement": test_move["fraction_changed_gt_1e_4"] >= floors["fraction_changed_gt_1e_4"],
                "domain_auroc": test_map["domain_auroc_cell_diagnostic"] <= min(
                    floors["absolute_test_max_domain_auroc"],
                    val_map["domain_auroc_cell_diagnostic"] + tolerances["domain_auroc"],
                ),
                "cross_domain_knn": test_map["cross_domain_knn_fraction"] >= max(
                    floors["absolute_test_min_cross_domain_knn"],
                    val_map["cross_domain_knn_fraction"] * tolerances["cross_domain_knn_fraction_multiplier"],
                ),
                "celltype_purity": test_map["cell_type_knn_purity"] >= val_map["cell_type_knn_purity"] - tolerances["cell_type_knn_purity"],
                "label_f1": test_map["parse_to_query_label_macro_f1"] >= val_map["parse_to_query_label_macro_f1"] - tolerances["label_macro_f1"],
                "centroid_cosine": test_map["median_celltype_centroid_cosine"] >= val_map["median_celltype_centroid_cosine"] - tolerances["centroid_cosine"],
                "top5_aggregate": test_response["top5_accuracy"] >= val_response["top5_accuracy"] - tolerances["top5_accuracy"],
                "mrr_aggregate": test_response["mrr"] >= val_response["mrr"] - tolerances["mrr"],
                "geometry_aggregate": test_response["geometry_spearman"] >= val_response["geometry_spearman"] - tolerances["geometry_spearman"],
                "effect_norm_aggregate": test_response["effect_norm_spearman"] >= val_response["effect_norm_spearman"] - tolerances["effect_norm_spearman"],
                "response_celltype_f1_aggregate": test_response["cell_type_macro_f1"] >= val_response["cell_type_macro_f1"] - tolerances["cell_type_macro_f1"],
            }
            rows.append({
                "branch": branch,
                "scope": "independent_test",
                "donor": donor,
                "n_checks": len(checks),
                "n_pass": int(sum(checks.values())),
                "passed": bool(all(checks.values())),
                "failed_checks": ",".join(k for k, v in checks.items() if not v),
            })
    return pd.DataFrame(rows)


def plot_results(mapping: pd.DataFrame, response: pd.DataFrame, outdir: Path) -> None:
    sns.set_theme(style="whitegrid", context="talk")
    branches = list(mapping["branch"].drop_duplicates())
    fig, axes = plt.subplots(len(branches), 3, figsize=(20, 5.5 * len(branches)), squeeze=False)
    metrics = [
        ("domain_auroc_cell_diagnostic", "Domain AUROC", False),
        ("cross_domain_knn_fraction", "Cross-domain KNN", True),
        ("parse_to_query_label_macro_f1", "Cell-type label F1", True),
    ]
    for row, branch in enumerate(branches):
        branch_data = mapping.loc[mapping["branch"].eq(branch)]
        for col, (metric, title, _) in enumerate(metrics):
            ax = axes[row, col]
            sns.pointplot(
                data=branch_data, x="donor", y=metric, hue="stage",
                dodge=0.25, errorbar=None, ax=ax,
            )
            ax.set_title(f"{branch}: {title}", fontweight="bold")
            ax.tick_params(axis="x", rotation=30)
            ax.set_xlabel("")
            if col != 0 and ax.get_legend() is not None:
                ax.get_legend().remove()
    fig.suptitle("Held-out Parse donor PBS-only query mapping", fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(outdir / "01_parse_pseudoquery_mapping_qc.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    show = response[
        response["representation"].str.endswith("_after")
    ].copy()
    fig, axes = plt.subplots(2, 3, figsize=(20, 11))
    metrics = [
        ("top1_accuracy", "Cytokine Top-1"),
        ("top5_accuracy", "Cytokine Top-5"),
        ("mrr", "MRR"),
        ("geometry_spearman", "Response geometry"),
        ("effect_norm_spearman", "Effect norm"),
        ("cell_type_macro_f1", "Cell-type macro-F1"),
    ]
    for ax, (metric, title) in zip(axes.flat, metrics):
        sns.barplot(data=show, x="representation", y=metric, hue="split", ax=ax)
        ax.set_title(title, fontweight="bold")
        ax.tick_params(axis="x", rotation=25)
        ax.set_xlabel("")
    fig.suptitle("Response retention after donor-aware pseudo-query mapping", fontweight="bold")
    fig.tight_layout()
    fig.savefig(outdir / "02_parse_pseudoquery_response_retention.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def write_report(
    mapping: pd.DataFrame,
    response: pd.DataFrame,
    gates: pd.DataFrame,
    movement: pd.DataFrame,
    outdir: Path,
) -> None:
    def table(frame: pd.DataFrame, columns: list[str]) -> str:
        view = frame[columns].copy()
        for column in view.select_dtypes(include="number").columns:
            view[column] = view[column].map(lambda x: "NA" if pd.isna(x) else f"{x:.4f}")
        lines = [
            "| " + " | ".join(columns) + " |",
            "| " + " | ".join(["---"] * len(columns)) + " |",
        ]
        lines.extend("| " + " | ".join(map(str, row)) + " |" for row in view.to_numpy())
        return "\n".join(lines)

    after = mapping[mapping["stage"].eq("after")]
    response_after = response[response["representation"].str.endswith("_after")]
    overall = gates.groupby("branch", observed=True)["passed"].all().reset_index(name="all_gates_pass")
    report = f"""# Parse donor-aware scVI/scANVI P0 结果

## 1. 实验合同

- reference 只使用 8 个 Parse 训练 donors。
- donor 作为 batch，`encode_covariates=True`。
- validation donor 为 Donor1；Donor3/4/6 完全不参与规则选择。
- pseudo-query adapter 只观察 held-out donor 的 PBS；其 cytokine cells 只在冻结后编码。
- scVI-64 为主分支，scANVI-128 为 cell-type 监督敏感性分支。

## 2. Latent 是否实际移动

{table(movement, ['branch', 'donor', 'split', 'median_l2_movement', 'p95_l2_movement', 'fraction_changed_gt_1e_4'])}

## 3. PBS-only pseudo-query mapping QC

{table(after, ['branch', 'donor', 'split', 'domain_auroc_cell_diagnostic', 'cross_domain_knn_fraction', 'cell_type_knn_purity', 'parse_to_query_label_macro_f1', 'median_celltype_centroid_cosine'])}

![mapping](01_parse_pseudoquery_mapping_qc.png)

## 4. 未参与适配的 cytokine response 保留

{table(response_after, ['representation', 'split', 'top1_accuracy', 'top5_accuracy', 'mrr', 'correct_cosine', 'geometry_spearman', 'effect_norm_spearman', 'cell_type_macro_f1'])}

![response](02_parse_pseudoquery_response_retention.png)

## 5. 冻结 gate

{table(gates, ['branch', 'scope', 'donor', 'n_checks', 'n_pass', 'passed', 'failed_checks'])}

分支总判定：

{table(overall, ['branch', 'all_gates_pass'])}

## 6. 解释边界

- domain AUROC 为平衡细胞级诊断，不作为单独的充分条件；最终判定同时要求细胞类型与扰动响应保留。
- donor 被作为 batch 可能削弱 donor-specific biology，因此 State 训练前仍需比较 donor/context interaction。
- 只有通过本 P0 的分支才应进入 SLE Healthy-only query mapping；失败分支不得因 UMAP 更混合而继续。

## 7. P0 决策

- **scVI-64：NO-GO。** PBS-only query adaptation 后 donor 可分性升高，同时局部跨域混合和细胞类型纯度下降。
- **scANVI-128：NO-GO，但优于 scVI-64。** 细胞类型与扰动响应保留较好，然而 validation donor 仍未通过 domain AUROC，且独立 Donor3 同时未通过 domain AUROC 与 cross-domain KNN。
- 因而本轮不授权把任一分支用于 SLE Healthy query mapping，也不据此生成 SLE cytokine 排名。
"""
    (outdir / "parse_donoraware_p0_report_zh.md").write_text(report, encoding="utf-8")


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    contract = json.loads(args.contract.read_text())
    branches = [value.strip() for value in args.branches.split(",") if value.strip()]
    donors = [value.strip() for value in args.donors.split(",") if value.strip()]
    adata = ad.read_h5ad(args.adata)
    obs = adata.obs[["split", "donor", "cell_type", "cytokine"]].astype(str).reset_index(drop=True)
    representations = {}
    mapping_rows = []
    movement_rows = []
    manifest = json.loads((args.pseudoquery_root / "pseudoquery_manifest.json").read_text())
    movement = pd.DataFrame(manifest)
    for branch in branches:
        for stage in ("before", "after"):
            log(f"Combine {branch}/{stage}")
            latent = combine_latent(
                branch, stage, adata.n_obs, args.reference_root, args.pseudoquery_root, donors
            )
            representations[f"{branch}_{stage}"] = latent
            for donor in donors:
                mapping_rows.append(mapping_metrics(
                    latent, obs, donor, stage, branch, args.control,
                    args.mapping_cells_per_celltype, args.seed,
                ))
    mapping = pd.DataFrame(mapping_rows)
    retrieval, geometry, classifier, response = evaluate_response(
        adata, obs, representations, args.control, args.min_group_cells, args.seed
    )
    gates = assess_gates(mapping, response, movement, contract)
    mapping.to_csv(args.outdir / "mapping_qc_metrics.tsv", sep="\t", index=False)
    movement.to_csv(args.outdir / "latent_movement.tsv", sep="\t", index=False)
    retrieval.to_csv(args.outdir / "condition_retrieval_metrics.csv", index=False)
    geometry.to_csv(args.outdir / "context_response_geometry_metrics.csv", index=False)
    classifier.to_csv(args.outdir / "cell_type_classifier_metrics.csv", index=False)
    response.to_csv(args.outdir / "response_retention_summary.csv", index=False)
    gates.to_csv(args.outdir / "gate_results.tsv", sep="\t", index=False)
    plot_results(mapping, response, args.outdir)
    write_report(mapping, response, gates, movement, args.outdir)
    branch_pass = {
        branch: bool(gates.loc[gates["branch"].eq(branch), "passed"].all())
        for branch in branches
    }
    summary = {
        "status": "complete",
        "branches": branches,
        "validation_donor": "Donor1",
        "independent_test_donors": ["Donor3", "Donor4", "Donor6"],
        "mapping_qc_sampling": "1:1 domain-balanced within each shared cell type",
        "branch_pass": branch_pass,
        "sle_mapping_authorized": bool(any(branch_pass.values())),
        "decision": "GO" if any(branch_pass.values()) else "NO_GO",
    }
    (args.outdir / "analysis_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
