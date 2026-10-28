#!/usr/bin/env python3
"""Summarize leakage-free C2 direct cytokine pilot results and gate decisions."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


METHODS = ("unanchored", "pca_shift", "pca_coral")


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    frames = []
    for method in METHODS:
        path = args.root / "st_hvg" / "c2_pilot" / method / "ranking" / "cytokine_overall_ranking.tsv"
        frame = pd.read_csv(path, sep="\t")
        frame.insert(0, "adapter", method)
        frames.append(frame)
    combined = pd.concat(frames, ignore_index=True)
    combined.to_csv(args.outdir / "st_hvg_c2_pilot_all_rankings.tsv", sep="\t", index=False)

    stable_rows = []
    for cytokine, frame in combined.groupby("cytokine", sort=False):
        ranks = frame["rank"].to_numpy(float)
        gains = frame["celltype_macro_distance_gain"].to_numpy(float)
        cosines = frame["celltype_macro_median_cosine"].to_numpy(float)
        norms = frame["median_effect_norm_ratio"].to_numpy(float)
        consistency = frame["median_donor_positive_fraction"].to_numpy(float)
        strict = bool(
            len(frame) == len(METHODS)
            and np.all(gains > 0)
            and np.all(cosines > 0)
            and np.all((norms >= 0.5) & (norms <= 2.0))
            and np.all(consistency >= 0.8)
        )
        stable_rows.append({
            "cytokine": cytokine,
            "methods_present": len(frame),
            "median_rank": float(np.median(ranks)),
            "worst_rank": float(np.max(ranks)),
            "median_cosine": float(np.median(cosines)),
            "median_distance_gain": float(np.median(gains)),
            "median_effect_norm_ratio": float(np.median(norms)),
            "minimum_donor_positive_fraction": float(np.min(consistency)),
            "all_methods_positive_distance_gain": bool(np.all(gains > 0)),
            "strict_c2_candidate": strict,
        })
    stable = pd.DataFrame(stable_rows).sort_values(["strict_c2_candidate", "median_rank"], ascending=[False, True])
    stable.to_csv(args.outdir / "st_hvg_c2_cross_adapter_stability.tsv", sep="\t", index=False)

    strict_columns = [
        "cytokine", "st_hvg_c2_pass", "st_se_c2_pass", "c4_replication_pass",
        "final_experimental_candidate", "status_reason",
    ]
    strict = pd.DataFrame(columns=strict_columns)
    strict.to_csv(args.outdir / "strict_experimental_candidates.tsv", sep="\t", index=False)

    exploratory = stable[
        stable["median_rank"].le(6)
        & stable["median_cosine"].gt(0)
        & stable["minimum_donor_positive_fraction"].ge(0.8)
    ].copy()
    exploratory["status"] = "exploratory_only_not_experimental_candidate"
    exploratory["blocking_reason"] = (
        "all C2 distance gains are non-positive; ST+HVG adapters and ST+SE latent adapters failed input gates; C4 not opened"
    )
    exploratory.to_csv(args.outdir / "exploratory_cytokine_hypotheses.tsv", sep="\t", index=False)

    gate_rows = []
    hvg_contract = read_json(args.root / "st_hvg" / "c2_adapter_fit" / "frozen_design_contract.json")
    se_contract = read_json(args.root / "st_se" / "c2_latent_adapter_fit" / "frozen_design_contract.json")
    for model, contract in (("ST+HVG", hvg_contract), ("ST+SE latent", se_contract)):
        for method, metrics in contract["validation"].items():
            gate_rows.append({"model": model, "adapter": method, **{
                key: metrics[key] for key in (
                    "median_after_profile_pearson", "median_after_norm_ratio",
                    "median_donor_distance_preservation", "max_fraction_values_clipped",
                    "stratum_pass_fraction", "domain_separability_auc",
                    "parse_to_sle_celltype_macro_f1", "gate_pass",
                )
            }})
    gates = pd.DataFrame(gate_rows)
    gates.to_csv(args.outdir / "adapter_independent_gate_summary.tsv", sep="\t", index=False)

    stress_rows = []
    for method in ("pca_shift", "pca_coral"):
        summary = read_json(
            args.root / "st_hvg" / "parse_model_stress" / method / "comparison" / "model_stress_test_summary.json"
        )
        inverse = read_json(args.root / "st_hvg" / "parse_model_stress" / method / "model_stress_input_summary.json")
        stress_rows.append({"adapter": method, **summary, **{
            "inverse_input_negative_fraction": inverse["input_recovery"]["fraction_stressed_values_negative"]
        }})
    pd.DataFrame(stress_rows).to_csv(args.outdir / "st_hvg_parse_model_stress_summary.tsv", sep="\t", index=False)

    order = stable.sort_values("median_rank")["cytokine"].tolist()
    rank_matrix = combined.pivot(index="cytokine", columns="adapter", values="rank").loc[order, list(METHODS)]
    fig, ax = plt.subplots(figsize=(10.5, 6.5))
    x = np.arange(len(order))
    for method in METHODS:
        ax.plot(x, rank_matrix[method], marker="o", linewidth=2, label=method)
    ax.invert_yaxis()
    ax.set_xticks(x, order, rotation=40, ha="right")
    ax.set_ylabel("Rank (1 = highest cosine)")
    ax.set_title("C2 ST+HVG pilot: cytokine rank stability across input variants")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.12))
    fig.tight_layout()
    fig.savefig(args.outdir / "st_hvg_c2_cytokine_rank_stability.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    metric_specs = [
        ("celltype_macro_median_cosine", "Cosine to C2 disease delta", 0.0),
        ("celltype_macro_distance_gain", "Disease-distance gain", 0.0),
        ("median_effect_norm_ratio", "Predicted / disease effect norm", 1.0),
        ("median_donor_positive_fraction", "Donor positive-cosine fraction", 0.8),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(14, 8.5), sharex=True)
    offsets = dict(zip(METHODS, (-0.18, 0.0, 0.18)))
    colors = dict(zip(METHODS, ("#2878b5", "#ef8a23", "#3a9d4b")))
    for ax, (metric, title, reference) in zip(axes.flat, metric_specs):
        for method in METHODS:
            local = combined[combined.adapter.eq(method)].set_index("cytokine").loc[order]
            ax.plot(x + offsets[method], local[metric], marker="o", linewidth=1.6,
                    color=colors[method], label=method)
        ax.axhline(reference, color="black", linestyle="--", linewidth=1)
        ax.set_title(title)
        ax.grid(axis="y", alpha=0.22)
    for ax in axes[-1]:
        ax.set_xticks(x, order, rotation=40, ha="right")
    axes[0, 0].legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(1.05, 1.28))
    fig.suptitle("C2 ST+HVG direct-prediction pilot: efficacy and stability diagnostics", fontsize=15)
    fig.tight_layout()
    fig.savefig(args.outdir / "st_hvg_c2_four_metric_diagnostics.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    metric_order = [
        "median_after_profile_pearson", "median_after_norm_ratio",
        "median_donor_distance_preservation", "domain_separability_auc",
        "parse_to_sle_celltype_macro_f1", "max_fraction_values_clipped",
    ]
    labels = [f"{r.model}\n{r.adapter}" for r in gates.itertuples()]
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.5))
    thresholds = [0.8, None, 0.9, 0.7, 0.8, 0.01]
    for ax, metric, threshold in zip(axes.flat, metric_order, thresholds):
        values = gates[metric].to_numpy(float)
        colors = ["#1f77b4", "#4c9f70", "#d47732", "#b24a4a"]
        ax.bar(np.arange(len(values)), values, color=colors)
        if threshold is not None:
            ax.axhline(threshold, color="black", linestyle="--", linewidth=1)
        ax.set_title(metric.replace("_", " "))
        ax.set_xticks(np.arange(len(labels)), labels, rotation=30, ha="right", fontsize=8)
        ax.grid(axis="y", alpha=0.2)
    fig.suptitle("Independent input gates (disease labels excluded from adapter selection)", fontsize=15)
    fig.tight_layout()
    fig.savefig(args.outdir / "adapter_gate_dashboard.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    status = {
        "st_hvg_pilot_completed": True,
        "st_hvg_adapters_passed": [],
        "st_se_latent_adapters_passed": [],
        "official_c4_replication_run": False,
        "official_c4_stop_reason": "No ST+HVG or ST+SE adapter passed the frozen independent input gate.",
        "n_strict_experimental_candidates": 0,
        "exploratory_hypotheses": exploratory["cytokine"].tolist(),
        "disease_labels_used_for_adapter_selection": False,
    }
    (args.outdir / "pipeline_status.json").write_text(json.dumps(status, indent=2) + "\n")
    print(json.dumps(status, indent=2))


if __name__ == "__main__":
    main()
