#!/usr/bin/env python3
"""Select a scANVI query contract using Parse Donor1 validation data only."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import torch

from scanvi_query_contract_utils import (
    VALIDATION_FLOORS,
    build_evaluation_subset,
    build_gene_response,
    clear_model,
    configure_full_adata,
    evaluate_contract,
    markdown_table,
    response_score,
    run_query_contract,
    save_history,
    validation_checks,
)


GRID = [
    {"name": "no_adapt", "epochs": 0, "learning_rate": 0.0, "freeze_batchnorm_encoder": True},
    {"name": "bnf_e5_lr1e4", "epochs": 5, "learning_rate": 1e-4, "freeze_batchnorm_encoder": True},
    {"name": "bnf_e15_lr1e4", "epochs": 15, "learning_rate": 1e-4, "freeze_batchnorm_encoder": True},
    {"name": "bnf_e30_lr1e4", "epochs": 30, "learning_rate": 1e-4, "freeze_batchnorm_encoder": True},
    {"name": "bnf_e15_lr3e4", "epochs": 15, "learning_rate": 3e-4, "freeze_batchnorm_encoder": True},
    {"name": "bnf_e15_lr1e3", "epochs": 15, "learning_rate": 1e-3, "freeze_batchnorm_encoder": True},
    {"name": "bnt_e5_lr1e4", "epochs": 5, "learning_rate": 1e-4, "freeze_batchnorm_encoder": False},
    {"name": "bnt_e15_lr1e4", "epochs": 15, "learning_rate": 1e-4, "freeze_batchnorm_encoder": False},
    {"name": "bnt_e30_lr1e4", "epochs": 30, "learning_rate": 1e-4, "freeze_batchnorm_encoder": False},
    {"name": "bnt_e15_lr3e4", "epochs": 15, "learning_rate": 3e-4, "freeze_batchnorm_encoder": False},
    {"name": "current_e60_lr1e3", "epochs": 60, "learning_rate": 1e-3, "freeze_batchnorm_encoder": False},
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, required=True)
    parser.add_argument("--reference-root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--donor", default="Donor1")
    parser.add_argument("--control", default="PBS")
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--min-group-cells", type=int, default=16)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def make_plot(metrics: pd.DataFrame, selected: str | None, outdir: Path) -> None:
    sns.set_theme(style="whitegrid", context="talk")
    panels = [
        ("domain_auroc_cell_diagnostic", "Domain AUROC", 0.98),
        ("cross_domain_knn_fraction", "Cross-domain KNN", None),
        ("cell_type_knn_purity", "Cell-type KNN purity", 0.80),
        ("parse_to_query_label_macro_f1", "Label-transfer F1", 0.80),
        ("top5_accuracy", "Cytokine Top-5", 0.20),
        ("mrr", "Cytokine MRR", 0.15),
        ("geometry_spearman", "Response geometry", 0.70),
        ("effect_norm_spearman", "Effect norm", 0.75),
    ]
    fig, axes = plt.subplots(2, 4, figsize=(25, 12), constrained_layout=True)
    colors = ["#C84C3A" if name == selected else "#52789C" for name in metrics["config"]]
    for ax, (metric, title, threshold) in zip(axes.flat, panels):
        sns.barplot(data=metrics, x="config", y=metric, hue="config", palette=colors,
                    legend=False, ax=ax)
        if threshold is not None:
            ax.axhline(threshold, color="black", linestyle="--", linewidth=1.5)
        ax.set_title(title, fontweight="bold")
        ax.tick_params(axis="x", rotation=65, labelsize=10)
        ax.set_xlabel("")
    fig.suptitle("Donor1-only scANVI query-contract optimization", fontweight="bold")
    fig.savefig(outdir / "01_donor1_query_contract_grid.png", dpi=220)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    os.environ.setdefault("PYTHONHASHSEED", str(args.seed))
    args.outdir.mkdir(parents=True, exist_ok=True)
    contract_path = args.outdir / "frozen_query_contract.json"
    if contract_path.exists() and not args.force:
        required = [
            args.outdir / "donor1_validation_grid_metrics.tsv",
            args.outdir / "01_donor1_query_contract_grid.png",
            args.outdir / "donor1_query_contract_optimization_report_zh.md",
        ]
        missing = [str(path) for path in required if not path.is_file() or path.stat().st_size == 0]
        if missing:
            raise FileNotFoundError(
                f"Frozen contract exists but finalized outputs are missing: {missing}"
            )
        frozen = json.loads(contract_path.read_text())
        print(json.dumps({
            "status": "already_complete",
            "selected": frozen.get("selected_config", {}).get("name"),
            "contract": str(contract_path),
        }, indent=2))
        return
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        raise RuntimeError("GPU requested but unavailable")
    accelerator = "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    devices: int | str = int(args.devices) if args.devices.isdigit() else args.devices
    reference_model = args.reference_root / "scanvi_128" / "reference_model"
    train_rows = np.load(args.reference_root / "train_balanced_rows.npy")
    train_latent = np.load(args.reference_root / "scanvi_128" / "reference_train_latent.npy")
    full = ad.read_h5ad(args.adata)
    configure_full_adata(full)
    query_rows = np.flatnonzero(full.obs["donor"].astype(str).eq(args.donor).to_numpy())

    # Gene-space response targets are computed once and shared by every validation contract.
    placeholder = np.zeros((len(query_rows), train_latent.shape[1]), dtype=np.float32)
    subset, obs, _ = build_evaluation_subset(full, train_rows, query_rows, train_latent, placeholder)
    groups, delta_meta, gene_delta = build_gene_response(
        subset, obs, args.control, args.min_group_cells
    )

    rows = []
    for config in GRID:
        run_dir = args.outdir / "grid" / str(config["name"])
        run_dir.mkdir(parents=True, exist_ok=True)
        run_config = {
            **config,
            "control": args.control,
            "freeze_dropout": True,
            "freeze_batchnorm_decoder": False,
            "freeze_expression": True,
            "freeze_decoder_first_layer": True,
            "freeze_classifier": True,
            "transfer_batch": True,
        }
        print(f"[{time.strftime('%F %T')}] RUN {config['name']}: {run_config}", flush=True)
        donor_rows, before, after, model, elapsed = run_query_contract(
            full, args.donor, reference_model, run_config, args.batch_size,
            accelerator, devices, args.seed,
        )
        if not np.array_equal(donor_rows, query_rows):
            raise RuntimeError("Donor row order changed")
        _, _, latent = build_evaluation_subset(
            full, train_rows, query_rows, train_latent, after
        )
        result = evaluate_contract(
            subset, obs, latent, args.donor, str(config["name"]), groups,
            delta_meta, gene_delta, args.control, args.min_group_cells, args.seed,
        )
        movement = np.linalg.norm(after - before, axis=1)
        result.update({
            "config": config["name"],
            "epochs": config["epochs"],
            "learning_rate": config["learning_rate"],
            "freeze_batchnorm_encoder": config["freeze_batchnorm_encoder"],
            "median_l2_movement": float(np.median(movement)),
            "fraction_changed_gt_1e_4": float((movement > 1e-4).mean()),
            "elapsed_seconds": elapsed,
        })
        checks = validation_checks(result)
        result["n_checks"] = len(checks)
        result["n_pass"] = int(sum(checks.values()))
        result["passed"] = bool(all(checks.values()))
        result["failed_checks"] = ",".join(k for k, passed in checks.items() if not passed)
        result["response_score"] = response_score(result)
        rows.append(result)
        np.save(run_dir / "latent_after.npy", after)
        save_history(model, run_dir / "query_training_history.csv")
        (run_dir / "config.json").write_text(json.dumps(run_config, indent=2) + "\n")
        clear_model(model)

    metrics = pd.DataFrame(rows)
    metrics_path = args.outdir / "donor1_validation_grid_metrics.tsv"
    metrics.to_csv(metrics_path, sep="\t", index=False)
    eligible = metrics.loc[metrics["passed"]].copy()
    if eligible.empty:
        selected = None
    else:
        selected = str(eligible.sort_values(
            ["domain_auroc_cell_diagnostic", "cross_domain_knn_fraction", "response_score", "epochs"],
            ascending=[True, False, False, True],
        ).iloc[0]["config"])
    selected_config = next((item for item in GRID if item["name"] == selected), None)
    validation_row = (
        metrics.loc[metrics["config"].eq(selected)].iloc[0].to_dict()
        if selected is not None else None
    )
    frozen = {
        "status": "frozen" if selected is not None else "blocked_no_validation_contract_passed",
        "frozen_at": time.strftime("%F %T %z"),
        "selection_data": "Parse Donor1 only",
        "test_donors_not_read_by_selection": ["Donor3", "Donor4", "Donor6"],
        "independence_caveat": "These donors were observed in the preceding P0 run; this is frozen-setting confirmation, not a pristine first test.",
        "reference_model": str(reference_model),
        "input_adata": str(args.adata),
        "input_sha256": file_sha256(args.adata),
        "grid_metrics": str(metrics_path),
        "grid_metrics_sha256": file_sha256(metrics_path),
        "selection_rule": "Pass all Donor1 floors; then minimize domain AUROC, maximize cross-domain KNN and response score, then prefer fewer epochs.",
        "validation_floors": VALIDATION_FLOORS,
        "selected_config": selected_config,
        "selected_validation_metrics": validation_row,
    }
    contract_path.write_text(json.dumps(frozen, indent=2, default=str) + "\n")
    make_plot(metrics, selected, args.outdir)
    report = [
        "# Donor1-only scANVI query合同优化", "",
        f"- 状态：`{frozen['status']}`", f"- 冻结配置：`{selected}`", "",
        "选择只读取 Donor1；Donor3/4/6 不参与网格排名。", "",
        "## 网格结果", "", markdown_table(metrics[[
            "config", "epochs", "learning_rate", "freeze_batchnorm_encoder",
            "domain_auroc_cell_diagnostic", "cross_domain_knn_fraction",
            "cell_type_knn_purity", "top5_accuracy", "mrr",
            "geometry_spearman", "effect_norm_spearman", "passed", "failed_checks",
        ]]), "",
        "![grid](01_donor1_query_contract_grid.png)", "",
        "## 独立性边界", "",
        "Donor3/4/6 在上一轮 P0 已被查看，因此后续只能称为冻结配置确认，不能称为完全未见测试。",
    ]
    (args.outdir / "donor1_query_contract_optimization_report_zh.md").write_text(
        "\n".join(report) + "\n", encoding="utf-8"
    )
    print(json.dumps({"status": frozen["status"], "selected": selected}, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
