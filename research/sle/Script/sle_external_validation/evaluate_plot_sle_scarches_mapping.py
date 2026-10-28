#!/usr/bin/env python3
"""Evaluate Healthy-only scArches mapping and draw fixed-basis UMAP panels."""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import umap
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score, silhouette_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.neighbors import NearestNeighbors
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


BRANCHES = ("scvi_64", "scanvi_30", "scanvi_128")
STATE_COLORS = {
    "Parse PBS": "#161616", "Healthy": "#2f7d8c", "Managed": "#d8902f",
    "Flare": "#c94c4c", "Treated": "#6f63a7",
}
CELLTYPE_COLORS = {
    "B Naive": "#4c78a8", "CD14 Mono": "#e45756", "CD16 Mono": "#f2a541",
    "CD4 Memory": "#72b7b2", "CD4 Naive": "#54a24b", "NK": "#b279a2",
}


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mapping-root", type=Path, required=True)
    parser.add_argument("--reference-root", type=Path, required=True)
    parser.add_argument("--reference-metadata", type=Path, required=True)
    parser.add_argument("--query-adata", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--qc-cap", type=int, default=256)
    parser.add_argument("--umap-cap", type=int, default=100)
    parser.add_argument("--plot-cap", type=int, default=50)
    return parser.parse_args()


def sample_groups(frame: pd.DataFrame, columns: list[str], cap: int, seed: int) -> np.ndarray:
    chosen: list[np.ndarray] = []
    for number, (_, positions) in enumerate(frame.groupby(columns, observed=True, sort=True).groups.items()):
        values = np.asarray(list(positions), dtype=np.int64)
        if cap > 0 and len(values) > cap:
            values = np.random.default_rng(seed + number * 104729).choice(values, cap, replace=False)
        chosen.append(np.sort(values))
    return np.sort(np.concatenate(chosen)) if chosen else np.empty(0, dtype=np.int64)


def balanced_domain_indices(ref: pd.DataFrame, query: pd.DataFrame, cap: int, seed: int):
    ref_parts, query_parts = [], []
    for number, cell_type in enumerate(sorted(set(ref.cell_type) & set(query.cell_type))):
        left = ref.index[ref.cell_type.eq(cell_type)].to_numpy(dtype=np.int64)
        right = query.index[query.cell_type.eq(cell_type)].to_numpy(dtype=np.int64)
        take = min(len(left), len(right), cap)
        rng = np.random.default_rng(seed + number * 7919)
        ref_parts.append(rng.choice(left, take, replace=False))
        query_parts.append(rng.choice(right, take, replace=False))
    return np.concatenate(ref_parts), np.concatenate(query_parts)


def majority_vote(labels: np.ndarray, neighbors: np.ndarray) -> np.ndarray:
    return np.asarray([Counter(labels[row]).most_common(1)[0][0] for row in neighbors])


def mapping_metrics(
    ref_x: np.ndarray,
    ref_obs: pd.DataFrame,
    query_x: np.ndarray,
    query_obs: pd.DataFrame,
    cap: int,
    seed: int,
) -> dict[str, float]:
    healthy = query_obs.analysis_state.eq("Healthy")
    q_obs = query_obs.loc[healthy].reset_index(drop=True)
    q_x = query_x[healthy.to_numpy()]
    r_obs = ref_obs.reset_index(drop=True)
    r_idx, q_idx = balanced_domain_indices(r_obs, q_obs, cap, seed)
    rx, qx = ref_x[r_idx], q_x[q_idx]
    ro, qo = r_obs.iloc[r_idx].reset_index(drop=True), q_obs.iloc[q_idx].reset_index(drop=True)

    x = np.vstack([rx, qx])
    y = np.r_[np.zeros(len(rx), dtype=int), np.ones(len(qx), dtype=int)]
    groups = np.r_["Parse_" + ro.donor.astype(str), "SLE_" + qo.donor.astype(str)]
    cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    aucs = []
    for train, test in cv.split(x, y, groups):
        model = make_pipeline(
            StandardScaler(), LogisticRegression(max_iter=1000, class_weight="balanced")
        )
        model.fit(x[train], y[train])
        aucs.append(roc_auc_score(y[test], model.predict_proba(x[test])[:, 1]))

    k = min(30, len(x) - 1)
    neighbor = NearestNeighbors(n_neighbors=k + 1, metric="euclidean", n_jobs=-1).fit(x)
    nn = neighbor.kneighbors(x, return_distance=False)[:, 1:]
    domain = np.r_[np.repeat("Parse", len(rx)), np.repeat("SLE", len(qx))]
    cell_type = np.r_[ro.cell_type.astype(str), qo.cell_type.astype(str)]
    cross_domain = np.mean(domain[nn] != domain[:, None])
    type_purity = np.mean(cell_type[nn] == cell_type[:, None])

    transfer_k = min(15, len(rx))
    ref_nn = NearestNeighbors(n_neighbors=transfer_k, n_jobs=-1).fit(rx)
    transfer_neighbors = ref_nn.kneighbors(qx, return_distance=False)
    predicted = majority_vote(ro.cell_type.astype(str).to_numpy(), transfer_neighbors)
    label_f1 = f1_score(qo.cell_type.astype(str), predicted, average="macro")

    silhouette_n = min(10000, len(x))
    domain_silhouette = abs(
        silhouette_score(x, y, sample_size=silhouette_n, random_state=seed)
    )
    centroid_distances = []
    centroid_cosines = []
    for value in sorted(set(ro.cell_type) & set(qo.cell_type)):
        a = rx[ro.cell_type.eq(value)].mean(axis=0)
        b = qx[qo.cell_type.eq(value)].mean(axis=0)
        centroid_distances.append(float(np.linalg.norm(a - b)))
        denom = np.linalg.norm(a) * np.linalg.norm(b)
        centroid_cosines.append(float(np.dot(a, b) / denom) if denom else np.nan)
    return {
        "n_per_domain": int(len(rx)),
        "domain_auroc_group_cv": float(np.mean(aucs)),
        "domain_auroc_sd": float(np.std(aucs, ddof=1)),
        "cross_domain_knn_fraction": float(cross_domain),
        "cell_type_knn_purity": float(type_purity),
        "parse_to_sle_label_macro_f1": float(label_f1),
        "abs_domain_silhouette": float(domain_silhouette),
        "median_celltype_centroid_distance": float(np.median(centroid_distances)),
        "median_celltype_centroid_cosine": float(np.nanmedian(centroid_cosines)),
    }


def scatter(ax, coords: np.ndarray, labels: np.ndarray, palette: dict[str, str], title: str):
    order = [value for value in palette if value in set(labels)]
    order += [value for value in sorted(set(labels)) if value not in palette]
    fallback = sns.color_palette("husl", max(1, len(order)))
    for idx, value in enumerate(order):
        mask = labels == value
        ax.scatter(
            coords[mask, 0], coords[mask, 1], s=2.2, alpha=0.42,
            color=palette.get(value, fallback[idx]), label=value,
            linewidths=0, rasterized=True,
        )
    ax.set_title(title, fontsize=13, fontweight="bold")
    ax.set_xticks([]); ax.set_yticks([])
    ax.legend(markerscale=4, fontsize=8.5, frameon=True, loc="best")


def make_umap(
    branch: str,
    ref_x: np.ndarray,
    ref_obs: pd.DataFrame,
    pre_x: np.ndarray,
    post_x: np.ndarray,
    query_obs: pd.DataFrame,
    outdir: Path,
    umap_cap: int,
    plot_cap: int,
    seed: int,
) -> None:
    png = outdir / f"{branch}_mapping_umap.png"
    pdf = outdir / f"{branch}_mapping_umap.pdf"
    if png.exists() and pdf.exists():
        log(f"{branch}: reuse existing fixed-basis UMAP")
        return
    ref_local = ref_obs.reset_index(drop=True)
    query_local = query_obs.reset_index(drop=True)
    ref_indices = sample_groups(ref_local, ["donor", "cell_type"], umap_cap, seed)
    healthy_frame = query_local[query_local.analysis_state.eq("Healthy")].copy()
    healthy_frame.index = np.flatnonzero(query_local.analysis_state.eq("Healthy").to_numpy())
    healthy_indices = sample_groups(healthy_frame, ["donor", "cell_type"], umap_cap, seed + 1)
    fit_x = np.vstack([ref_x[ref_indices], post_x[healthy_indices]])
    log(f"{branch}: fit fixed UMAP on Parse PBS + post-map Healthy, n={len(fit_x):,}")
    reducer = umap.UMAP(
        n_neighbors=30, min_dist=0.25, metric="cosine", n_components=2,
        random_state=seed, transform_seed=seed, low_memory=True,
    )
    fit_coords = reducer.fit_transform(fit_x)
    ref_coords = fit_coords[: len(ref_indices)]

    plot_indices = sample_groups(
        query_local, ["analysis_state", "donor", "cell_type"], plot_cap, seed + 2
    )
    pre_coords = reducer.transform(pre_x[plot_indices])
    post_coords = reducer.transform(post_x[plot_indices])
    q_plot = query_local.iloc[plot_indices].copy()
    parse_plot = ref_local.iloc[ref_indices].copy()
    parse_plot["analysis_state"] = "Parse PBS"
    parse_plot["reference_batch"] = "Parse"
    before_coords = np.vstack([ref_coords, pre_coords])
    after_coords = np.vstack([ref_coords, post_coords])
    combined = pd.concat([parse_plot, q_plot], ignore_index=True)
    state = combined.analysis_state.astype(str).to_numpy()
    cell_type = combined.cell_type.astype(str).to_numpy()
    cohort = combined.reference_batch.astype(str).to_numpy()

    cohort_values = sorted(set(cohort))
    cohort_palette = {"Parse": "#161616"} | {
        value: color for value, color in zip(
            [v for v in cohort_values if v != "Parse"],
            sns.color_palette("Set2", max(1, len(cohort_values) - 1)),
        )
    }
    fig, axes = plt.subplots(2, 3, figsize=(20, 12), constrained_layout=True)
    scatter(axes[0, 0], before_coords, state, STATE_COLORS, "Before adaptation: dataset / disease state")
    scatter(axes[0, 1], before_coords, cell_type, CELLTYPE_COLORS, "Before adaptation: cell type")
    scatter(axes[0, 2], before_coords, cohort, cohort_palette, "Before adaptation: processing cohort")
    scatter(axes[1, 0], after_coords, state, STATE_COLORS, "After Healthy-only adaptation: state")
    scatter(axes[1, 1], after_coords, cell_type, CELLTYPE_COLORS, "After Healthy-only adaptation: cell type")
    scatter(axes[1, 2], after_coords, cohort, cohort_palette, "After Healthy-only adaptation: cohort")
    fig.suptitle(
        f"{branch}: frozen Parse reference with SLE Healthy-only query adaptation",
        fontsize=19, fontweight="bold",
    )
    fig.savefig(png, dpi=220, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)


def markdown_table(frame: pd.DataFrame) -> str:
    display = frame.copy()
    for column in display.select_dtypes(include=[np.number]).columns:
        display[column] = display[column].map(lambda value: f"{value:.4f}")
    columns = list(display.columns)
    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |",
    ]
    for row in display.itertuples(index=False, name=None):
        lines.append("| " + " | ".join(map(str, row)) + " |")
    return "\n".join(lines)


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="talk")
    query = ad.read_h5ad(args.query_adata, backed="r")
    query_obs = query.obs.copy().reset_index(drop=False)
    query.file.close()
    ref_obs_all = pd.read_csv(args.reference_metadata, sep="\t", index_col=0)
    ref_obs_all["cytokine"] = ref_obs_all["cytokine"].astype(str)
    ref_mask = ref_obs_all.cytokine.eq("PBS").to_numpy()
    ref_obs = ref_obs_all.loc[ref_mask].copy().reset_index(drop=True)

    rows: list[dict[str, object]] = []
    for branch in BRANCHES:
        family, dim_text = branch.split("_")
        dim = int(dim_text)
        latent_name = "latent_scvi.npy" if family == "scvi" else "latent_scanvi.npy"
        ref_all = np.load(args.reference_root / f"latent_{dim}" / latent_name, mmap_mode="r")
        ref_x = np.asarray(ref_all[ref_mask], dtype=np.float32)
        branch_dir = args.mapping_root / branch
        pre_x = np.load(branch_dir / "sle_latent_before.npy", mmap_mode="r")
        post_x = np.load(branch_dir / "sle_latent_after.npy", mmap_mode="r")
        for stage, values in (("before", pre_x), ("after", post_x)):
            metrics = mapping_metrics(
                ref_x, ref_obs, values, query_obs, args.qc_cap, args.seed
            )
            rows.append({"branch": branch, "stage": stage, **metrics})
            log(f"{branch} {stage}: {json.dumps(metrics)}")
        make_umap(
            branch, ref_x, ref_obs, pre_x, post_x, query_obs, args.outdir,
            args.umap_cap, args.plot_cap, args.seed,
        )

    metrics = pd.DataFrame(rows)
    metrics.to_csv(args.outdir / "mapping_qc_metrics.tsv", sep="\t", index=False)
    wide = metrics.pivot(index="branch", columns="stage")
    report = [
        "# SLE scVI/scANVI Healthy-only query mapping 结果",
        "",
        "## 分析合同",
        "",
        "- Parse reference 固定，不使用 SLE Disease 重新训练 reference。",
        "- query adapter 只使用 SLE Healthy；Managed/Flare/Treated 仅在冻结后编码。",
        "- UMAP 在 Parse PBS 与适配后的 SLE Healthy 上拟合；疾病状态仅 transform，不参与 UMAP 拟合。",
        "- before/after 使用同一 branch 的固定 UMAP 基底；不同 branch 的坐标轴不可直接比较。",
        "",
        "## Mapping QC",
        "",
        markdown_table(metrics),
        "",
        "指标方向：domain AUROC、绝对 domain silhouette、centroid distance 越低越好；跨域邻居比例、label-transfer F1、cell-type purity 和 centroid cosine 越高越好。domain AUROC 接近 0.5 才表示来源难以区分。",
        "",
        "## UMAP",
        "",
    ]
    for branch in BRANCHES:
        report += [f"### {branch}", "", f"![{branch}]({branch}_mapping_umap.png)", ""]
    report += [
        "## 解释限制",
        "",
        "UMAP 接近不等于可用于 State。必须同时检查来源 AUROC、细胞类型保持和 Parse 内部扰动 stress test。Healthy-only mapping 不使用疾病标签，因此避免了按疾病结局调参，但不能消除未观测临床混杂。",
    ]
    (args.outdir / "sle_scarches_mapping_report_zh.md").write_text("\n".join(report) + "\n")
    log(f"Evaluation complete: {args.outdir}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
