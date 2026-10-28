#!/usr/bin/env python3
"""Compare failed-gate SLE sensitivity predictions without treating them as validated."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import pearsonr, spearmanr


MODES = [
    "unanchored",
    "mean_shift",
    "detection_aware",
    "conservative_hurdle",
    "hurdle_quantile",
]

RISK_ROWS = [
    {
        "mode": "unanchored",
        "risk_level": "critical",
        "main_risk": "Healthy SLE input is strongly out of the Parse-PBMC control domain.",
        "interpretation_limit": "Use only as an OOD failure reference; absolute state and disease ranking are not credible.",
    },
    {
        "mode": "mean_shift",
        "risk_level": "critical",
        "main_risk": "Mean alignment creates near-perfect control correlation while clipping many values at zero.",
        "interpretation_limit": "A high post-anchor Pearson is constructed; clipping can create artificial DE and erase SLE biology.",
    },
    {
        "mode": "detection_aware",
        "risk_level": "high",
        "main_risk": "No clipping, but the healthy input remains far from Parse-PBMC and only a minority of genes are adjusted.",
        "interpretation_limit": "Less destructive than mean-shift, but residual OOD shift dominates absolute predictions.",
    },
    {
        "mode": "conservative_hurdle",
        "risk_level": "high",
        "main_risk": "Deterministic thinning irreversibly converts observed positives to zero and has no valid inverse.",
        "interpretation_limit": "Evaluate only against the identically mapped disease reference; information loss can alter cytokine ranks.",
    },
    {
        "mode": "hurdle_quantile",
        "risk_level": "high",
        "main_risk": "Nonlinear positive-value mapping improves marginal compatibility but distorts donor geometry and model deltas.",
        "interpretation_limit": "Mapping stress passed, frozen-model stress failed; only cross-treatment-stable signals are exploratory.",
    },
]


def dense(matrix) -> np.ndarray:
    return matrix.toarray() if sp.issparse(matrix) else np.asarray(matrix)


def corr(x: np.ndarray, y: np.ndarray, method: str) -> float:
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    result = pearsonr(x, y) if method == "pearson" else spearmanr(x, y)
    return float(result.statistic)


def cosine(x: np.ndarray, y: np.ndarray) -> float:
    denominator = np.linalg.norm(x) * np.linalg.norm(y)
    return float(np.dot(x, y) / denominator) if denominator else float("nan")


def clean_context(value: str) -> str:
    return str(value).split(".", 1)[-1]


def prediction_deltas(path: Path, observed: np.ndarray) -> dict[tuple[str, str], np.ndarray]:
    adata = ad.read_h5ad(path)
    matrix = dense(adata.X).astype(np.float32, copy=False)[:, observed]
    context_col = "donor" if "donor" in adata.obs else "pseudobulk_context"
    frame = adata.obs.copy()
    frame["context_clean"] = frame[context_col].astype(str).map(clean_context)
    means: dict[tuple[str, str], np.ndarray] = {}
    for (context, cytokine), indices in frame.groupby(
        ["context_clean", "cytokine"], observed=True
    ).indices.items():
        means[(str(context), str(cytokine))] = matrix[np.asarray(indices)].mean(axis=0)
    deltas: dict[tuple[str, str], np.ndarray] = {}
    for (context, cytokine), vector in means.items():
        if cytokine == "PBS" or (context, "PBS") not in means:
            continue
        deltas[(context, cytokine)] = vector - means[(context, "PBS")]
    return deltas


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sensitivity-root", type=Path, required=True)
    parser.add_argument("--gene-mapping", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    mapping = pd.read_csv(args.gene_mapping, sep="\t")
    observed = mapping["observed"].astype(bool).to_numpy()
    risk = pd.DataFrame(RISK_ROWS)
    risk.to_csv(args.outdir / "treatment_risk_register.tsv", sep="\t", index=False)

    all_scores = []
    mode_summaries = []
    deltas = {}
    for mode in MODES:
        root = args.sensitivity_root / mode
        scores_path = root / "disease_direction" / "cytokine_scores_by_context.tsv"
        summary_path = root / "disease_direction" / "evaluation_summary.json"
        raw_path_file = root / "raw_prediction_path.txt"
        if not (scores_path.exists() and summary_path.exists() and raw_path_file.exists()):
            continue
        scores = pd.read_csv(scores_path, sep="\t")
        scores["mode"] = mode
        scores["evaluation_coordinate"] = (root / "evaluation_coordinate.txt").read_text().strip()
        all_scores.append(scores)
        evaluation = json.loads(summary_path.read_text())
        mode_summaries.append({
            "mode": mode,
            "evaluation_coordinate": scores["evaluation_coordinate"].iloc[0],
            "n_context_scores": evaluation["n_context_scores"],
            "positive_control_passed": evaluation["positive_control_passed"],
            "cosine_disease_delta_median": scores["cosine_disease_delta"].median(),
            "pearson_disease_delta_median": scores["pearson_disease_delta"].median(),
            "spearman_disease_delta_median": scores["spearman_disease_delta"].median(),
            "signed_recovery_at_100_median": scores["signed_recovery_at_100"].median(),
            "signed_recovery_at_500_median": scores["signed_recovery_at_500"].median(),
            "pred_delta_norm_median": scores["pred_delta_norm"].median(),
        })
        raw_pred = Path(raw_path_file.read_text().strip())
        deltas[mode] = prediction_deltas(raw_pred, observed)

    if not all_scores:
        raise RuntimeError("no completed sensitivity evaluations were found")
    scores = pd.concat(all_scores, ignore_index=True)
    scores.to_csv(args.outdir / "all_treatment_disease_direction_scores.tsv", sep="\t", index=False)
    summaries = pd.DataFrame(mode_summaries).merge(risk, on="mode", how="left")
    summaries.to_csv(args.outdir / "treatment_summary.tsv", sep="\t", index=False)

    rank_base = scores.groupby(
        ["mode", "comparison", "processing_cohort", "cell_type", "cytokine"], observed=True
    )["cosine_disease_delta"].mean().reset_index()
    rank_base["rank_within_celltype"] = rank_base.groupby(
        ["mode", "comparison", "processing_cohort", "cell_type"], observed=True
    )["cosine_disease_delta"].rank(ascending=False, method="average")
    rank_base.to_csv(args.outdir / "cytokine_rank_by_treatment.tsv", sep="\t", index=False)

    rank_wide = rank_base.pivot_table(
        index=["comparison", "processing_cohort", "cell_type", "cytokine"],
        columns="mode", values="rank_within_celltype",
    )
    rank_rows = []
    for left, right in itertools.combinations(rank_wide.columns, 2):
        matched = rank_wide[[left, right]].dropna()
        rank_rows.append({
            "mode_left": left,
            "mode_right": right,
            "n_rank_entries": len(matched),
            "spearman_cytokine_rank": corr(
                matched[left].to_numpy(), matched[right].to_numpy(), "spearman"
            ),
        })
    rank_stability = pd.DataFrame(rank_rows)
    rank_stability.to_csv(args.outdir / "pairwise_cytokine_rank_stability.tsv", sep="\t", index=False)

    delta_rows = []
    for left, right in itertools.combinations(deltas, 2):
        keys = sorted(set(deltas[left]).intersection(deltas[right]))
        for context, cytokine in keys:
            x, y = deltas[left][(context, cytokine)], deltas[right][(context, cytokine)]
            delta_rows.append({
                "mode_left": left,
                "mode_right": right,
                "context": context,
                "cytokine": cytokine,
                "pearson_raw_model_delta": corr(x, y, "pearson"),
                "spearman_raw_model_delta": corr(x, y, "spearman"),
                "cosine_raw_model_delta": cosine(x, y),
                "norm_ratio_right_over_left": float(
                    np.linalg.norm(y) / max(np.linalg.norm(x), 1e-12)
                ),
            })
    delta_frame = pd.DataFrame(delta_rows)
    delta_frame.to_csv(args.outdir / "pairwise_raw_prediction_delta_by_context.tsv", sep="\t", index=False)
    delta_summary = delta_frame.groupby(["mode_left", "mode_right"], observed=True).agg(
        n_context_cytokine=("context", "size"),
        median_pearson_raw_delta=("pearson_raw_model_delta", "median"),
        median_spearman_raw_delta=("spearman_raw_model_delta", "median"),
        median_cosine_raw_delta=("cosine_raw_model_delta", "median"),
        median_norm_ratio=("norm_ratio_right_over_left", "median"),
    ).reset_index()
    delta_summary.to_csv(args.outdir / "pairwise_raw_prediction_delta_summary.tsv", sep="\t", index=False)

    top = rank_base[rank_base["rank_within_celltype"] <= 3].copy()
    consensus = top.groupby(["comparison", "processing_cohort", "cell_type", "cytokine"], observed=True).agg(
        n_treatments_top3=("mode", "nunique"),
        treatments=("mode", lambda values: ",".join(sorted(set(values)))),
        median_rank=("rank_within_celltype", "median"),
    ).reset_index().sort_values(
        ["n_treatments_top3", "median_rank"], ascending=[False, True]
    )
    consensus.to_csv(args.outdir / "cross_treatment_top3_cytokine_consensus.tsv", sep="\t", index=False)

    result = {
        "analysis_status": "failed_gate_sensitivity_only",
        "n_completed_treatments": int(summaries["mode"].nunique()),
        "n_observed_genes": int(observed.sum()),
        "n_context_cytokine_scores": int(len(scores)),
        "all_positive_control_pass": bool(summaries["positive_control_passed"].all()),
        "warning": "Disease-direction values from SLE-original and Parse-like mapped coordinates are not a common leaderboard.",
        "recommended_use": "Retain only cytokine signals stable across treatments as hypotheses for wet-lab validation.",
    }
    (args.outdir / "comparison_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
