#!/usr/bin/env python3
"""Apply a Donor1-frozen scANVI query contract once to Parse Donor3/4/6."""

from __future__ import annotations

import argparse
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
    build_evaluation_subset,
    build_gene_response,
    clear_model,
    configure_full_adata,
    evaluate_contract,
    markdown_table,
    run_query_contract,
    save_history,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, required=True)
    parser.add_argument("--reference-root", type=Path, required=True)
    parser.add_argument("--frozen-contract", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--donors", default="Donor3,Donor4,Donor6")
    parser.add_argument("--control", default="PBS")
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--min-group-cells", type=int, default=16)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def confirmation_checks(row: dict[str, object], val: dict[str, object]) -> dict[str, bool]:
    return {
        "domain_auroc": float(row["domain_auroc_cell_diagnostic"]) <= min(
            0.99, float(val["domain_auroc_cell_diagnostic"]) + 0.05
        ),
        "cross_domain_knn": float(row["cross_domain_knn_fraction"]) >= max(
            0.01, float(val["cross_domain_knn_fraction"]) * 0.5
        ),
        "celltype_purity": float(row["cell_type_knn_purity"]) >= float(val["cell_type_knn_purity"]) - 0.10,
        "label_f1": float(row["parse_to_query_label_macro_f1"]) >= float(val["parse_to_query_label_macro_f1"]) - 0.10,
        "centroid_cosine": float(row["median_celltype_centroid_cosine"]) >= float(val["median_celltype_centroid_cosine"]) - 0.15,
        "top5": float(row["top5_accuracy"]) >= float(val["top5_accuracy"]) - 0.10,
        "mrr": float(row["mrr"]) >= float(val["mrr"]) - 0.08,
        "geometry": float(row["geometry_spearman"]) >= float(val["geometry_spearman"]) - 0.15,
        "effect_norm": float(row["effect_norm_spearman"]) >= float(val["effect_norm_spearman"]) - 0.15,
        "response_celltype_f1": float(row["cell_type_macro_f1"]) >= float(val["cell_type_macro_f1"]) - 0.10,
    }


def plot_results(metrics: pd.DataFrame, val: dict[str, object], outdir: Path) -> None:
    sns.set_theme(style="whitegrid", context="talk")
    panels = [
        ("domain_auroc_cell_diagnostic", "Domain AUROC"),
        ("cross_domain_knn_fraction", "Cross-domain KNN"),
        ("cell_type_knn_purity", "Cell-type purity"),
        ("parse_to_query_label_macro_f1", "Label F1"),
        ("top5_accuracy", "Cytokine Top-5"),
        ("mrr", "Cytokine MRR"),
        ("geometry_spearman", "Response geometry"),
        ("effect_norm_spearman", "Effect norm"),
    ]
    fig, axes = plt.subplots(2, 4, figsize=(23, 11), constrained_layout=True)
    for ax, (metric, title) in zip(axes.flat, panels):
        sns.barplot(data=metrics, x="donor", y=metric, color="#52789C", ax=ax)
        ax.axhline(float(val[metric]), color="#C84C3A", linestyle="--", label="Donor1 validation")
        ax.set_title(title, fontweight="bold")
        ax.set_xlabel("")
    axes[0, 0].legend(fontsize=10)
    fig.suptitle("Frozen scANVI query contract: Donor3/4/6 confirmation", fontweight="bold")
    fig.savefig(outdir / "01_frozen_contract_confirmation.png", dpi=220)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    os.environ.setdefault("PYTHONHASHSEED", str(args.seed))
    args.outdir.mkdir(parents=True, exist_ok=True)
    final_path = args.outdir / "confirmation_summary.json"
    if final_path.exists() and not args.force:
        raise FileExistsError(f"Confirmation already exists: {final_path}")
    frozen = json.loads(args.frozen_contract.read_text())
    if frozen["status"] != "frozen" or frozen["selected_config"] is None:
        raise RuntimeError("No validation-passing frozen contract")
    config = {
        **frozen["selected_config"],
        "control": args.control,
        "freeze_dropout": True,
        "freeze_batchnorm_decoder": False,
        "freeze_expression": True,
        "freeze_decoder_first_layer": True,
        "freeze_classifier": True,
        "transfer_batch": True,
    }
    val = frozen["selected_validation_metrics"]
    donors = [value.strip() for value in args.donors.split(",") if value.strip()]
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        raise RuntimeError("GPU requested but unavailable")
    accelerator = "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    devices: int | str = int(args.devices) if args.devices.isdigit() else args.devices
    reference_model = args.reference_root / "scanvi_128" / "reference_model"
    train_rows = np.load(args.reference_root / "train_balanced_rows.npy")
    train_latent = np.load(args.reference_root / "scanvi_128" / "reference_train_latent.npy")
    full = ad.read_h5ad(args.adata)
    configure_full_adata(full)

    rows = []
    for donor in donors:
        print(f"[{time.strftime('%F %T')}] CONFIRM {donor} with {config['name']}", flush=True)
        query_rows, before, after, model, elapsed = run_query_contract(
            full, donor, reference_model, config, args.batch_size,
            accelerator, devices, args.seed,
        )
        subset, obs, latent = build_evaluation_subset(
            full, train_rows, query_rows, train_latent, after
        )
        groups, delta_meta, gene_delta = build_gene_response(
            subset, obs, args.control, args.min_group_cells
        )
        result = evaluate_contract(
            subset, obs, latent, donor, str(config["name"]), groups,
            delta_meta, gene_delta, args.control, args.min_group_cells, args.seed,
        )
        movement = np.linalg.norm(after - before, axis=1)
        result.update({
            "config": config["name"],
            "median_l2_movement": float(np.median(movement)),
            "fraction_changed_gt_1e_4": float((movement > 1e-4).mean()),
            "elapsed_seconds": elapsed,
        })
        checks = confirmation_checks(result, val)
        result["n_checks"] = len(checks)
        result["n_pass"] = int(sum(checks.values()))
        result["passed"] = bool(all(checks.values()))
        result["failed_checks"] = ",".join(k for k, passed in checks.items() if not passed)
        rows.append(result)
        donor_dir = args.outdir / donor
        donor_dir.mkdir(parents=True, exist_ok=True)
        np.save(donor_dir / "latent_after.npy", after)
        save_history(model, donor_dir / "query_training_history.csv")
        (donor_dir / "result.json").write_text(json.dumps(result, indent=2, default=str) + "\n")
        clear_model(model)

    metrics = pd.DataFrame(rows)
    metrics.to_csv(args.outdir / "test_confirmation_metrics.tsv", sep="\t", index=False)
    all_pass = bool(metrics["passed"].all())
    summary = {
        "status": "complete",
        "selected_config": config,
        "validation_donor": "Donor1",
        "confirmation_donors": donors,
        "all_confirmation_donors_pass": all_pass,
        "sle_mapping_authorized": all_pass,
        "decision": "GO" if all_pass else "NO_GO",
        "independence_caveat": frozen["independence_caveat"],
    }
    final_path.write_text(json.dumps(summary, indent=2) + "\n")
    plot_results(metrics, val, args.outdir)
    report = [
        "# Donor1冻结 scANVI query合同：Donor3/4/6 确认", "",
        f"- 冻结配置：`{config['name']}`", f"- 最终判定：**{summary['decision']}**", "",
        "## 确认结果", "", markdown_table(metrics[[
            "donor", "domain_auroc_cell_diagnostic", "cross_domain_knn_fraction",
            "cell_type_knn_purity", "parse_to_query_label_macro_f1",
            "top5_accuracy", "mrr", "geometry_spearman", "effect_norm_spearman",
            "passed", "failed_checks",
        ]]), "",
        "![confirmation](01_frozen_contract_confirmation.png)", "",
        "## 解释边界", "",
        frozen["independence_caveat"],
        "只有三个 confirmation donors 全部通过时，才授权进入 SLE Healthy-only mapping。",
    ]
    (args.outdir / "frozen_contract_confirmation_report_zh.md").write_text(
        "\n".join(report) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
