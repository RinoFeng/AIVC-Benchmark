#!/usr/bin/env python3
"""Evaluate whether scVI/scANVI dimensions preserve Parse cytokine responses."""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score
from sklearn.preprocessing import StandardScaler


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--adata", required=True)
    parser.add_argument("--latent-root", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--control", default="PBS")
    parser.add_argument("--min-group-cells", type=int, default=16)
    parser.add_argument("--selection-tolerance", type=float, default=0.02)
    parser.add_argument("--classifier-cells-per-split", type=int, default=50_000)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def cosine_rows(query: np.ndarray, reference: np.ndarray) -> np.ndarray:
    qn = np.linalg.norm(query, axis=1, keepdims=True)
    rn = np.linalg.norm(reference, axis=1, keepdims=True).T
    return (query @ reference.T) / np.maximum(qn * rn, 1e-12)


def safe_spearman(a: np.ndarray, b: np.ndarray) -> float:
    mask = np.isfinite(a) & np.isfinite(b)
    if mask.sum() < 3 or np.nanstd(a[mask]) == 0 or np.nanstd(b[mask]) == 0:
        return math.nan
    return float(spearmanr(a[mask], b[mask]).statistic)


def build_group_means(
    matrix: sparse.csr_matrix | np.ndarray, obs: pd.DataFrame
) -> tuple[pd.DataFrame, np.ndarray]:
    keys = pd.MultiIndex.from_frame(obs[["split", "donor", "cell_type", "cytokine"]])
    codes, uniques = pd.factorize(keys, sort=True)
    n_groups = len(uniques)
    indicator = sparse.csr_matrix(
        (np.ones(len(codes), dtype=np.float32), (codes, np.arange(len(codes)))),
        shape=(n_groups, len(codes)),
    )
    counts = np.bincount(codes, minlength=n_groups).astype(np.int64)
    means = indicator @ matrix
    if sparse.issparse(means):
        means = means.toarray()
    means = np.asarray(means, dtype=np.float32) / counts[:, None]
    groups = uniques.to_frame(index=False)
    groups.columns = ["split", "donor", "cell_type", "cytokine"]
    groups["n_cells"] = counts
    return groups, means


def build_deltas(
    groups: pd.DataFrame, means: np.ndarray, control: str, min_cells: int
) -> tuple[pd.DataFrame, np.ndarray]:
    lookup = {
        (row.split, row.donor, row.cell_type, row.cytokine): i
        for i, row in groups.iterrows()
    }
    rows: list[dict[str, object]] = []
    deltas: list[np.ndarray] = []
    for i, row in groups.iterrows():
        if row.cytokine == control or row.n_cells < min_cells:
            continue
        ctrl_idx = lookup.get((row.split, row.donor, row.cell_type, control))
        if ctrl_idx is None or groups.iloc[ctrl_idx].n_cells < min_cells:
            continue
        rows.append(row.to_dict())
        deltas.append(means[i] - means[ctrl_idx])
    if not deltas:
        raise RuntimeError("No treatment deltas had a matched control")
    return pd.DataFrame(rows).reset_index(drop=True), np.vstack(deltas).astype(np.float32)


def make_train_prototypes(meta: pd.DataFrame, delta: np.ndarray) -> dict[str, tuple[list[str], np.ndarray]]:
    prototypes: dict[str, tuple[list[str], np.ndarray]] = {}
    train = meta["split"].eq("train").to_numpy()
    for cell_type in sorted(meta.loc[train, "cell_type"].unique()):
        idx_ct = np.flatnonzero(train & meta["cell_type"].eq(cell_type).to_numpy())
        cytokines: list[str] = []
        vectors: list[np.ndarray] = []
        for cytokine in sorted(meta.iloc[idx_ct]["cytokine"].unique()):
            idx = idx_ct[meta.iloc[idx_ct]["cytokine"].eq(cytokine).to_numpy()]
            cytokines.append(str(cytokine))
            vectors.append(delta[idx].mean(axis=0))
        prototypes[cell_type] = (cytokines, np.vstack(vectors))
    return prototypes


def retrieval_rows(
    meta: pd.DataFrame, delta: np.ndarray, prototypes: dict[str, tuple[list[str], np.ndarray]],
    representation: str,
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for i, row in meta.iterrows():
        if row["split"] == "train" or row["cell_type"] not in prototypes:
            continue
        cytokines, reference = prototypes[row["cell_type"]]
        if row["cytokine"] not in cytokines:
            continue
        similarity = cosine_rows(delta[i:i + 1], reference)[0]
        order = np.argsort(-similarity)
        correct = cytokines.index(row["cytokine"])
        rank = int(np.flatnonzero(order == correct)[0]) + 1
        rows.append({
            "representation": representation, "split": row["split"], "donor": row["donor"],
            "cell_type": row["cell_type"], "cytokine": row["cytokine"],
            "rank": rank, "top1": float(rank == 1), "top5": float(rank <= 5),
            "reciprocal_rank": 1.0 / rank, "correct_cosine": float(similarity[correct]),
            "effect_norm": float(np.linalg.norm(delta[i])), "n_candidates": len(cytokines),
        })
    return pd.DataFrame(rows)


def geometry_rows(
    meta: pd.DataFrame, gene_delta: np.ndarray, latent_delta: np.ndarray,
    representation: str,
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for (split, donor, cell_type), labels in meta.groupby(
        ["split", "donor", "cell_type"], observed=True, sort=True
    ).groups.items():
        if split == "train":
            continue
        idx = np.asarray(labels, dtype=int)
        if len(idx) < 4:
            continue
        gene_sim = cosine_rows(gene_delta[idx], gene_delta[idx])
        latent_sim = cosine_rows(latent_delta[idx], latent_delta[idx])
        tri = np.triu_indices(len(idx), k=1)
        rows.append({
            "representation": representation, "split": split, "donor": donor,
            "cell_type": cell_type, "n_cytokines": len(idx),
            "geometry_spearman": safe_spearman(gene_sim[tri], latent_sim[tri]),
            "effect_norm_spearman": safe_spearman(
                np.linalg.norm(gene_delta[idx], axis=1),
                np.linalg.norm(latent_delta[idx], axis=1),
            ),
        })
    return pd.DataFrame(rows)


def classifier_metrics(
    latent: np.ndarray, obs: pd.DataFrame, representation: str, max_cells: int, seed: int
) -> list[dict[str, object]]:
    rng = np.random.default_rng(seed)
    train_idx = np.flatnonzero(obs["split"].eq("train").to_numpy())
    if len(train_idx) > max_cells:
        train_idx = rng.choice(train_idx, max_cells, replace=False)
    scaler = StandardScaler().fit(latent[train_idx])
    clf = LogisticRegression(max_iter=500, class_weight="balanced")
    clf.fit(scaler.transform(latent[train_idx]), obs.iloc[train_idx]["cell_type"])
    rows = []
    for split in ("val", "test"):
        idx = np.flatnonzero(obs["split"].eq(split).to_numpy())
        if len(idx) > max_cells:
            idx = rng.choice(idx, max_cells, replace=False)
        pred = clf.predict(scaler.transform(latent[idx]))
        truth = obs.iloc[idx]["cell_type"].to_numpy()
        rows.append({
            "representation": representation, "split": split,
            "cell_type_accuracy": accuracy_score(truth, pred),
            "cell_type_macro_f1": f1_score(truth, pred, average="macro"),
            "n_classifier_test": len(idx),
        })
    return rows


def summarize(
    retrieval: pd.DataFrame, geometry: pd.DataFrame, classifier: pd.DataFrame
) -> pd.DataFrame:
    base = retrieval.groupby(["representation", "split"], observed=True).agg(
        n_conditions=("rank", "size"), top1_accuracy=("top1", "mean"),
        top5_accuracy=("top5", "mean"), mrr=("reciprocal_rank", "mean"),
        correct_cosine=("correct_cosine", "mean"),
    ).reset_index()
    geo = geometry.groupby(["representation", "split"], observed=True).agg(
        n_contexts=("cell_type", "size"), geometry_spearman=("geometry_spearman", "mean"),
        effect_norm_spearman=("effect_norm_spearman", "mean"),
    ).reset_index()
    return base.merge(geo, on=["representation", "split"], how="left").merge(
        classifier, on=["representation", "split"], how="left"
    )


def add_selection(summary: pd.DataFrame, tolerance: float) -> tuple[pd.DataFrame, dict[str, object]]:
    result = summary.copy()
    latent = result[~result["representation"].eq("gene")].copy()
    val = latent[latent["split"].eq("val")].copy()
    val["response_score"] = (
        0.25 * val["top1_accuracy"]
        + 0.15 * val["top5_accuracy"]
        + 0.15 * val["mrr"]
        + 0.20 * val["geometry_spearman"].clip(lower=0)
        + 0.15 * val["effect_norm_spearman"].clip(lower=0)
        + 0.10 * ((val["correct_cosine"].clip(-1, 1) + 1) / 2)
    )
    result = result.merge(
        val[["representation", "response_score"]], on="representation", how="left"
    )
    scanvi = val[val["representation"].str.startswith("scanvi_")].copy()
    if scanvi.empty:
        return result, {"selected": None, "reason": "No scANVI validation rows"}
    best_score = float(scanvi["response_score"].max())
    best_f1 = float(scanvi["cell_type_macro_f1"].max())
    eligible = scanvi[
        scanvi["response_score"].ge(best_score - tolerance)
        & scanvi["cell_type_macro_f1"].ge(best_f1 - tolerance)
    ].copy()
    eligible["dimension"] = eligible["representation"].str.extract(r"(\d+)$").astype(int)
    chosen = eligible.sort_values("dimension").iloc[0]
    decision = {
        "selected": chosen["representation"], "selected_dimension": int(chosen["dimension"]),
        "validation_response_score": float(chosen["response_score"]),
        "best_validation_response_score": best_score, "tolerance": tolerance,
        "selection_data": "val donor only; test donors are confirmation only",
        "formula": "0.25*Top1 + 0.15*Top5 + 0.15*MRR + 0.20*max(geometry_rho,0) + 0.15*max(norm_rho,0) + 0.10*(correct_cosine+1)/2",
    }
    return result, decision


def plot_summary(summary: pd.DataFrame, outdir: Path) -> None:
    sns.set_theme(style="whitegrid", context="talk")
    metrics = [
        ("top1_accuracy", "Cytokine retrieval Top-1"),
        ("mrr", "Cytokine retrieval MRR"),
        ("correct_cosine", "Correct cytokine cosine"),
        ("geometry_spearman", "Response geometry Spearman"),
        ("effect_norm_spearman", "Effect-norm Spearman"),
        ("cell_type_macro_f1", "Cell-type macro-F1"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(21, 12), constrained_layout=True)
    for ax, (metric, title) in zip(axes.flat, metrics):
        data = summary[~summary["representation"].eq("gene")]
        sns.barplot(data=data, x="representation", y=metric, hue="split", ax=ax)
        ax.set_title(title, fontweight="bold")
        ax.tick_params(axis="x", rotation=45)
        ax.set_xlabel("")
        ax.legend(title="Split", fontsize=10, title_fontsize=11)
    fig.suptitle("Parse-PBMC scVI/scANVI latent response-retention ablation", fontsize=22, fontweight="bold")
    fig.savefig(outdir / "dimension_ablation_metrics.png", dpi=220)
    fig.savefig(outdir / "dimension_ablation_metrics.pdf")
    plt.close(fig)


def write_report(summary: pd.DataFrame, decision: dict[str, object], outdir: Path) -> None:
    display_cols = [
        "representation", "split", "n_conditions", "top1_accuracy", "top5_accuracy", "mrr",
        "correct_cosine", "geometry_spearman", "effect_norm_spearman", "cell_type_macro_f1",
        "response_score",
    ]
    table = summary[display_cols].copy()
    numeric = table.select_dtypes(include="number").columns
    table[numeric] = table[numeric].round(4)
    def markdown_table(frame: pd.DataFrame) -> str:
        values = frame.astype(object).where(pd.notna(frame), "NA").astype(str)
        values = values.apply(lambda col: col.str.replace("|", "\\|", regex=False))
        header = "| " + " | ".join(values.columns) + " |"
        separator = "| " + " | ".join(["---"] * len(values.columns)) + " |"
        body = ["| " + " | ".join(row) + " |" for row in values.to_numpy().tolist()]
        return "\n".join([header, separator, *body])

    lines = [
        "# Parse-PBMC scVI/scANVI维度消融与扰动保留报告", "",
        "## 判定结果", "", f"```json\n{json.dumps(decision, ensure_ascii=False, indent=2)}\n```", "",
        "维度只使用validation donor选择；Donor3/4/6仅用于冻结后的独立确认。", "",
        "## 汇总指标", "", markdown_table(table), "",
        "![dimension ablation](dimension_ablation_metrics.png)", "",
        "## 指标解释", "",
        "- Top-1/Top-5/MRR：held-out donor的latent delta能否从训练donor的cytokine response原型中找回正确cytokine。",
        "- Correct cosine：held-out donor delta与同cell type、同cytokine训练原型的方向一致性。",
        "- Response geometry Spearman：latent空间中90种cytokine两两关系与log-normalized gene空间的保留程度。",
        "- Effect-norm Spearman：latent response强弱排序是否保留gene-space排序。",
        "- Cell-type macro-F1：防止为了保留response而丢失基本细胞身份。",
        "- scVI与scANVI差异：若scVI明显优于同维scANVI，提示cell-type监督可能压缩了cell type内部的cytokine变化。",
    ]
    (outdir / "parse_scanvi_dimension_ablation_report_zh.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    log(f"Load sampled counts: {args.adata}")
    adata = ad.read_h5ad(args.adata)
    obs = adata.obs[["split", "donor", "cell_type", "cytokine"]].astype(str).reset_index(drop=True)
    x = sparse.csr_matrix(adata.layers["counts"] if "counts" in adata.layers else adata.X).astype(np.float32)
    library = np.asarray(x.sum(axis=1)).ravel()
    scale = np.divide(10_000.0, library, out=np.zeros_like(library), where=library > 0)
    x_norm = x.multiply(scale[:, None]).tocsr()
    x_norm.data = np.log1p(x_norm.data)
    groups, gene_means = build_group_means(x_norm, obs)
    delta_meta, gene_delta = build_deltas(groups, gene_means, args.control, args.min_group_cells)
    gene_prototypes = make_train_prototypes(delta_meta, gene_delta)
    retrieval_parts = [retrieval_rows(delta_meta, gene_delta, gene_prototypes, "gene")]
    geometry_parts: list[pd.DataFrame] = []
    classifier_rows: list[dict[str, object]] = []

    latent_root = Path(args.latent_root)
    latent_files = sorted(latent_root.glob("latent_*/latent_*.npy"))
    if not latent_files:
        raise FileNotFoundError(f"No latent arrays under {latent_root}")
    for path in latent_files:
        dim_match = re.search(r"latent_(\d+)", str(path.parent.name))
        kind_match = re.match(r"latent_(scvi|scanvi)\.npy", path.name)
        if not dim_match or not kind_match:
            continue
        representation = f"{kind_match.group(1)}_{dim_match.group(1)}"
        log(f"Evaluate {representation}: {path}")
        latent = np.load(path, mmap_mode="r")
        if latent.shape[0] != adata.n_obs:
            raise ValueError(f"Row mismatch for {path}: {latent.shape[0]} vs {adata.n_obs}")
        latent_groups, latent_means = build_group_means(latent, obs)
        if not latent_groups.equals(groups):
            raise RuntimeError(f"Group order mismatch for {representation}")
        latent_meta, latent_delta = build_deltas(
            latent_groups, latent_means, args.control, args.min_group_cells
        )
        if not latent_meta.equals(delta_meta):
            raise RuntimeError(f"Delta metadata mismatch for {representation}")
        prototypes = make_train_prototypes(delta_meta, latent_delta)
        retrieval_parts.append(retrieval_rows(delta_meta, latent_delta, prototypes, representation))
        geometry_parts.append(geometry_rows(delta_meta, gene_delta, latent_delta, representation))
        classifier_rows.extend(classifier_metrics(
            latent, obs, representation, args.classifier_cells_per_split, args.seed
        ))

    retrieval = pd.concat(retrieval_parts, ignore_index=True)
    geometry = pd.concat(geometry_parts, ignore_index=True)
    classifier = pd.DataFrame(classifier_rows)
    summary = summarize(retrieval, geometry, classifier)
    summary, decision = add_selection(summary, args.selection_tolerance)
    retrieval.to_csv(outdir / "condition_retrieval_metrics.csv", index=False)
    geometry.to_csv(outdir / "context_response_geometry_metrics.csv", index=False)
    classifier.to_csv(outdir / "cell_type_classifier_metrics.csv", index=False)
    summary.to_csv(outdir / "dimension_ablation_summary.csv", index=False)
    (outdir / "dimension_selection.json").write_text(
        json.dumps(decision, ensure_ascii=False, indent=2) + "\n"
    )
    plot_summary(summary, outdir)
    write_report(summary, decision, outdir)
    log(f"Evaluation complete: {outdir}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
