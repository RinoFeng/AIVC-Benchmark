#!/usr/bin/env python
"""Summarize Parse-PBMC donor-cytokine coverage State ST+HVG results."""
from __future__ import annotations

import json
import os
import re
from pathlib import Path

MPL_CACHE = Path("/data/zyfeng/State/tmp/matplotlib_cache")
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = Path("/data/zyfeng/State/results/state")
OUT = Path("/data/zyfeng/State/results/summary/parse_pbmc_donor_cytokine_coverage_state")
OUT.mkdir(parents=True, exist_ok=True)

TASK_GLOB = "parse_pbmc_donor_cytokine_coverage_global_k*/donor_cytokine_coverage/k*/seed_42/*"
SELECTED_METRICS = [
    "overlap_at_N",
    "precision_at_N",
    "pearson_delta",
    "de_direction_match",
    "mse",
    "mae",
    "discrimination_score_l1",
    "de_nsig_counts_pred",
]
HIGHER_BETTER = {
    "overlap_at_N": True,
    "precision_at_N": True,
    "pearson_delta": True,
    "de_direction_match": True,
    "mse": False,
    "mae": False,
    "discrimination_score_l1": True,
    "de_nsig_counts_pred": None,
}


def df_to_md(df: pd.DataFrame, floatfmt: str = ".4g") -> str:
    if df.empty:
        return ""
    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in df.iterrows():
        vals = []
        for col in cols:
            v = row[col]
            if pd.isna(v):
                vals.append("")
            elif isinstance(v, (float, np.floating)):
                vals.append(format(float(v), floatfmt))
            else:
                vals.append(str(v))
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def infer_k(path: Path) -> int:
    for part in path.parts:
        if re.fullmatch(r"k\d+", part):
            return int(part[1:])
    m = re.search(r"_k(\d+)", str(path))
    if m:
        return int(m.group(1))
    raise ValueError(f"Cannot infer k from {path}")


def load_metadata(task_dir: Path) -> dict:
    meta_path = task_dir / "run_metadata.json"
    if meta_path.exists():
        with meta_path.open() as f:
            return json.load(f)
    return {}


def find_eval_dir(task_dir: Path) -> tuple[Path | None, str]:
    candidates = [
        (task_dir / task_dir.name / "eval_best.ckpt", "best"),
        (task_dir / task_dir.name / "eval_last.ckpt", "last"),
    ]
    for p, label in candidates:
        if p.exists():
            return p, label
    nested = sorted((task_dir / task_dir.name).glob("eval_*.ckpt")) if (task_dir / task_dir.name).exists() else []
    if nested:
        p = nested[0]
        return p, p.name.replace("eval_", "").replace(".ckpt", "")
    return None, "missing"


def load_training_summary(task_dir: Path, k: int, meta: dict, ckpt_label: str) -> dict:
    metrics_path = task_dir / task_dir.name / "version_0" / "metrics.csv"
    row = {
        "coverage_k": k,
        "source_donors": meta.get("source_donors", ""),
        "test_donors": meta.get("test_donors", ""),
        "checkpoint_used": ckpt_label,
        "metrics_path": str(metrics_path) if metrics_path.exists() else "",
    }
    if not metrics_path.exists():
        return row
    df = pd.read_csv(metrics_path)
    row["n_metric_rows"] = len(df)
    if "step" in df.columns:
        row["last_step"] = int(pd.to_numeric(df["step"], errors="coerce").dropna().max())
    train = df.dropna(subset=["train_loss"]) if "train_loss" in df.columns else pd.DataFrame()
    val = df.dropna(subset=["val_loss"]) if "val_loss" in df.columns else pd.DataFrame()
    if len(train):
        row["last_train_loss"] = float(train.iloc[-1]["train_loss"])
        row["min_train_loss"] = float(train["train_loss"].min())
    if len(val):
        row["last_val_loss"] = float(val.iloc[-1]["val_loss"])
        row["min_val_loss"] = float(val["val_loss"].min())
        row["best_val_step"] = int(val.loc[val["val_loss"].idxmin(), "step"])
    return row


def main() -> None:
    agg_rows = []
    perturbation_rows = []
    train_rows = []
    status_rows = []

    task_dirs = sorted(p for p in BASE.glob(TASK_GLOB) if p.is_dir())
    for task_dir in task_dirs:
        try:
            k = infer_k(task_dir)
        except ValueError:
            continue
        meta = load_metadata(task_dir)
        eval_dir, ckpt_label = find_eval_dir(task_dir)
        status = {
            "coverage_k": k,
            "task_dir": str(task_dir),
            "source_donors": meta.get("source_donors", ""),
            "test_donors": meta.get("test_donors", ""),
            "eval_dir": str(eval_dir) if eval_dir else "",
            "checkpoint_used": ckpt_label,
        }
        if eval_dir is None:
            status["status"] = "missing_eval_dir"
            status_rows.append(status)
            continue

        agg_files = sorted(eval_dir.glob("Donor*_agg_results.csv"))
        result_files = sorted(eval_dir.glob("Donor*_results.csv"))
        status["n_agg_files"] = len(agg_files)
        status["n_result_files"] = len(result_files)
        status["status"] = "ok" if agg_files and result_files else "missing_result_files"
        status_rows.append(status)

        train_rows.append(load_training_summary(task_dir, k, meta, ckpt_label))

        for agg_path in agg_files:
            donor = agg_path.name.replace("_agg_results.csv", "")
            df = pd.read_csv(agg_path)
            if "statistic" not in df.columns:
                continue
            mean_rows = df[df["statistic"].astype(str).str.lower() == "mean"]
            if mean_rows.empty:
                continue
            row = mean_rows.iloc[0].to_dict()
            row.update({
                "coverage_k": k,
                "test_donor": donor,
                "checkpoint_used": ckpt_label,
                "source_donors": meta.get("source_donors", ""),
                "eval_dir": str(eval_dir),
                "agg_path": str(agg_path),
            })
            agg_rows.append(row)

        for res_path in result_files:
            donor = res_path.name.replace("_results.csv", "")
            df = pd.read_csv(res_path)
            df.insert(0, "coverage_k", k)
            df.insert(1, "test_donor", donor)
            df.insert(2, "checkpoint_used", ckpt_label)
            df.insert(3, "source_donors", meta.get("source_donors", ""))
            df["results_path"] = str(res_path)
            perturbation_rows.append(df)

    status_df = pd.DataFrame(status_rows).sort_values(["coverage_k", "task_dir"])
    train_df = pd.DataFrame(train_rows).sort_values("coverage_k") if train_rows else pd.DataFrame()
    agg_df = pd.DataFrame(agg_rows).sort_values(["coverage_k", "test_donor"]) if agg_rows else pd.DataFrame()
    pert_df = pd.concat(perturbation_rows, ignore_index=True) if perturbation_rows else pd.DataFrame()

    status_df.to_csv(OUT / "input_status.csv", index=False)
    train_df.to_csv(OUT / "training_summary.csv", index=False)
    agg_df.to_csv(OUT / "donor_agg_mean_metrics.csv", index=False)
    pert_df.to_csv(OUT / "per_perturbation_metrics.csv", index=False)

    if not agg_df.empty:
        long_rows = []
        for metric in SELECTED_METRICS:
            if metric not in agg_df.columns:
                continue
            tmp = agg_df[["coverage_k", "test_donor", "checkpoint_used", "source_donors", metric]].copy()
            tmp = tmp.rename(columns={metric: "value"})
            tmp.insert(4, "metric", metric)
            tmp["higher_better"] = HIGHER_BETTER.get(metric)
            long_rows.append(tmp)
        long_df = pd.concat(long_rows, ignore_index=True) if long_rows else pd.DataFrame()
        long_df.to_csv(OUT / "selected_metrics_long.csv", index=False)

        summary = agg_df.groupby("coverage_k")[[m for m in SELECTED_METRICS if m in agg_df.columns]].agg(["mean", "std", "min", "max"])
        summary.columns = ["_".join(c) for c in summary.columns]
        summary = summary.reset_index()
        summary.to_csv(OUT / "selected_metrics_by_k_summary.csv", index=False)

        # Metric grid by k, donor points + mean line.
        metrics = [m for m in SELECTED_METRICS if m in agg_df.columns]
        ncols = 4
        nrows = int(np.ceil(len(metrics) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(4.2 * ncols, 3.3 * nrows), squeeze=False)
        for ax, metric in zip(axes.ravel(), metrics):
            for donor, g in agg_df.groupby("test_donor"):
                ax.plot(g["coverage_k"], g[metric], marker="o", alpha=0.55, linewidth=1, label=donor)
            mean_g = agg_df.groupby("coverage_k")[metric].mean().reset_index()
            ax.plot(mean_g["coverage_k"], mean_g[metric], marker="D", color="black", linewidth=2.2, label="mean")
            ax.set_title(metric)
            ax.set_xlabel("visible donor count k")
            ax.grid(alpha=0.25)
        for ax in axes.ravel()[len(metrics):]:
            ax.axis("off")
        handles, labels = axes.ravel()[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", ncol=5, frameon=False)
        fig.suptitle("State ST+HVG donor-cytokine coverage: k1 vs k2", y=1.02, fontsize=14)
        fig.tight_layout()
        fig.savefig(OUT / "selected_metrics_by_k_donor_grid.png", dpi=200, bbox_inches="tight")
        plt.close(fig)

        # k2 - k1 delta by donor for selected directional metrics.
        if set(agg_df["coverage_k"]) >= {1, 2}:
            piv = agg_df.pivot_table(index="test_donor", columns="coverage_k", values=[m for m in metrics if m != "de_nsig_counts_pred"])
            delta_rows = []
            for metric in [m for m in metrics if m != "de_nsig_counts_pred"]:
                if (metric, 1) in piv.columns and (metric, 2) in piv.columns:
                    delta = piv[(metric, 2)] - piv[(metric, 1)]
                    hb = HIGHER_BETTER.get(metric)
                    if hb is False:
                        delta_for_direction = -delta
                    else:
                        delta_for_direction = delta
                    for donor, value in delta.items():
                        delta_rows.append({
                            "test_donor": donor,
                            "metric": metric,
                            "k2_minus_k1": float(value),
                            "directional_improvement_k2_vs_k1": float(delta_for_direction.loc[donor]),
                            "higher_better": hb,
                        })
            delta_df = pd.DataFrame(delta_rows)
            delta_df.to_csv(OUT / "k2_minus_k1_metric_deltas.csv", index=False)

            heat = delta_df.pivot(index="metric", columns="test_donor", values="directional_improvement_k2_vs_k1")
            fig, ax = plt.subplots(figsize=(7.2, max(3.5, 0.42 * len(heat))))
            vmax = np.nanmax(np.abs(heat.values)) if heat.size else 1
            im = ax.imshow(heat.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
            ax.set_xticks(np.arange(len(heat.columns)))
            ax.set_xticklabels(heat.columns)
            ax.set_yticks(np.arange(len(heat.index)))
            ax.set_yticklabels(heat.index)
            ax.set_title("Directional delta: k2 vs k1 (positive = k2 better)")
            for i in range(heat.shape[0]):
                for j in range(heat.shape[1]):
                    val = heat.values[i, j]
                    ax.text(j, i, f"{val:.3g}", ha="center", va="center", fontsize=8)
            fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03)
            fig.tight_layout()
            fig.savefig(OUT / "k2_vs_k1_directional_delta_heatmap.png", dpi=200)
            plt.close(fig)

    if not train_df.empty:
        # Training curves.
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharex=False)
        for _, row in train_df.iterrows():
            p = row.get("metrics_path", "")
            if not p:
                continue
            df = pd.read_csv(p)
            k = row["coverage_k"]
            tr = df.dropna(subset=["train_loss"])
            va = df.dropna(subset=["val_loss"])
            if len(tr):
                axes[0].plot(tr["step"], tr["train_loss"], label=f"k{k}", linewidth=1)
            if len(va):
                axes[1].plot(va["step"], va["val_loss"], marker="o", label=f"k{k}", linewidth=1)
        axes[0].set_title("train_loss")
        axes[1].set_title("val_loss")
        for ax in axes:
            ax.set_xlabel("step")
            ax.grid(alpha=0.25)
            ax.legend(frameon=False)
        fig.suptitle("State ST+HVG donor-cytokine coverage training curves")
        fig.tight_layout()
        fig.savefig(OUT / "training_curves_k1_k2.png", dpi=200)
        plt.close(fig)

    report = OUT / "parse_pbmc_donor_cytokine_coverage_state_summary_zh.md"
    with report.open("w") as f:
        f.write("# Parse-PBMC donor-cytokine coverage State ST+HVG 结果汇总\n\n")
        f.write("## 1. 任务定义\n\n")
        f.write("本汇总针对 global donor coverage 设定，seed=42，当前已整理 `k=1` 和 `k=2`。训练目标是：给定不同数量的可见 donor，评估模型对新 donor 中 cytokine perturbation 效应的预测能力。\n\n")
        f.write("| k | source donors | test donors | checkpoint | 训练状态 |\n")
        f.write("|---:|---|---|---|---|\n")
        for _, r in train_df.iterrows():
            status = "完整 80k" if r.get("last_step", 0) >= 79999 else f"中途停止，last step={int(r.get('last_step', -1))}"
            f.write(f"| {int(r['coverage_k'])} | {r.get('source_donors','')} | {r.get('test_donors','')} | {r.get('checkpoint_used','')} | {status} |\n")
        f.write("\n## 2. 训练曲线\n\n")
        f.write("![training curves](training_curves_k1_k2.png)\n\n")
        if not train_df.empty:
            cols = [c for c in ["coverage_k", "last_step", "last_train_loss", "last_val_loss", "min_val_loss", "best_val_step", "checkpoint_used"] if c in train_df.columns]
            f.write(df_to_md(train_df[cols]))
            f.write("\n\n")
        f.write("## 3. Cell-eval 指标\n\n")
        f.write("每个 donor 的 `_agg_results.csv` 使用 `mean` 行汇总；per-perturbation 明细保存在 `per_perturbation_metrics.csv`。\n\n")
        f.write("![selected metrics](selected_metrics_by_k_donor_grid.png)\n\n")
        if (OUT / "k2_vs_k1_directional_delta_heatmap.png").exists():
            f.write("## 4. k2 相对 k1 的方向性变化\n\n")
            f.write("热图中正值表示 k2 优于 k1；对于 `mse`/`mae`，已自动取反，因此正值仍表示误差降低。\n\n")
            f.write("![k2 vs k1](k2_vs_k1_directional_delta_heatmap.png)\n\n")
        if not agg_df.empty:
            cols = ["coverage_k", "test_donor"] + [m for m in ["overlap_at_N", "precision_at_N", "pearson_delta", "mse", "mae", "discrimination_score_l1"] if m in agg_df.columns]
            f.write("## 5. donor-level mean 指标表\n\n")
            f.write(df_to_md(agg_df[cols], floatfmt=".4g"))
            f.write("\n\n")
        f.write("## 6. 输出文件\n\n")
        f.write("- `input_status.csv`：输入结果文件是否完整。\n")
        f.write("- `training_summary.csv`：训练步数、train/val loss 摘要。\n")
        f.write("- `donor_agg_mean_metrics.csv`：每个 k、每个 test donor 的 aggregate mean 指标。\n")
        f.write("- `per_perturbation_metrics.csv`：每个 k、每个 donor、每个 perturbation 的完整 cell-eval 指标。\n")
        f.write("- `selected_metrics_by_k_summary.csv`：按 k 聚合的 mean/std/min/max。\n")
        f.write("- `k2_minus_k1_metric_deltas.csv`：k2-k1 的 donor-level 差异。\n")
        f.write("\n## 7. 注意事项\n\n")
        f.write("当前 k2 使用的是 `eval_last.ckpt`，且训练只到约 47k step；因此 k1/k2 比较可以作为阶段性结果，但不能作为完整 80k coverage scaling 的最终结论。\n")

    print(f"Wrote summary to {OUT}")


if __name__ == "__main__":
    main()
