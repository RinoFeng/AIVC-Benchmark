#!/usr/bin/env python3
"""Add frozen ranking controls and Parse-donor sensitivity checks to ST+HVG P0."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delta-dir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--n-permutations", type=int, default=20000)
    return parser.parse_args()


def corr(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(spearmanr(x, y).statistic)


def overlap(a: pd.Series, b: pd.Series, k: int) -> int:
    return len(set(a.nlargest(k).index) & set(b.nlargest(k).index))


def permutation_null_spearman(
    x: np.ndarray, y: np.ndarray, n_permutations: int, rng: np.random.Generator
) -> np.ndarray:
    x_rank = rankdata(x).astype(np.float64)
    y_rank = rankdata(y).astype(np.float64)
    x_rank -= x_rank.mean()
    y_rank -= y_rank.mean()
    permutations = np.vstack([rng.permutation(x_rank) for _ in range(n_permutations)])
    denominator = np.linalg.norm(x_rank) * np.linalg.norm(y_rank)
    return permutations @ y_rank / denominator


def main() -> None:
    args = parse_args()
    ranking = pd.read_csv(args.delta_dir / "cytokine_ranking_by_cohort.tsv", sep="\t")
    donor = pd.read_csv(args.delta_dir / "cytokine_disease_scores_by_parse_donor.tsv", sep="\t")
    rng = np.random.default_rng(args.seed)

    comparison_rows = []
    for (analysis_set, cell_type), group in ranking.groupby(["analysis_set", "cell_type"], observed=True):
        reference = group[group.source.eq("parse_real")].set_index("cytokine").cosine_mean.sort_index()
        for source in ["state_pred", "perturbation_mean"]:
            values = group[group.source.eq(source)].set_index("cytokine").cosine_mean.reindex(reference.index)
            observed = corr(values.to_numpy(), reference.to_numpy())
            null = permutation_null_spearman(
                values.to_numpy(), reference.to_numpy(), args.n_permutations, rng
            )
            comparison_rows.append({
                "analysis_set": analysis_set,
                "cell_type": cell_type,
                "source": source,
                "n_cytokines": len(reference),
                "rank_spearman_vs_parse_real": observed,
                "top3_overlap_vs_parse_real": overlap(values, reference, 3),
                "top5_overlap_vs_parse_real": overlap(values, reference, 5),
                "permutation_two_sided_p": float((1 + np.sum(np.abs(null) >= abs(observed))) / (args.n_permutations + 1)),
            })
    comparison = pd.DataFrame(comparison_rows)
    comparison.to_csv(args.delta_dir / "source_ranking_vs_parse_real_with_permutation.tsv", sep="\t", index=False)

    loo_rows = []
    for (analysis_set, source, cell_type), group in donor.groupby(
        ["analysis_set", "source", "cell_type"], observed=True
    ):
        matrix = group.pivot(index="cytokine", columns="parse_donor", values="cosine")
        full = matrix.mean(axis=1)
        for left_out in matrix.columns:
            loo = matrix.drop(columns=left_out).mean(axis=1)
            loo_rows.append({
                "analysis_set": analysis_set,
                "source": source,
                "cell_type": cell_type,
                "left_out_parse_donor": left_out,
                "n_remaining_parse_donors": matrix.shape[1] - 1,
                "full_vs_leave_one_parse_donor_out_rank_spearman": corr(full.to_numpy(), loo.to_numpy()),
                "top3_overlap": overlap(full, loo, 3),
                "top5_overlap": overlap(full, loo, 5),
            })
    loo = pd.DataFrame(loo_rows)
    loo.to_csv(args.delta_dir / "parse_donor_leave_one_out_ranking_stability.tsv", sep="\t", index=False)

    identity = pd.DataFrame([{
        "control": "identity_no_response",
        "delta_norm": 0.0,
        "cosine_vs_disease": np.nan,
        "cytokine_ranking": "undefined_all_ties",
        "use": "negative control only; cannot be included in a numeric cytokine ranking",
    }])
    identity.to_csv(args.delta_dir / "identity_no_response_control.tsv", sep="\t", index=False)

    summary = {
        "n_permutations": args.n_permutations,
        "median_rank_spearman_vs_parse_real": comparison.groupby("source").rank_spearman_vs_parse_real.median().to_dict(),
        "fraction_permutation_p_lt_0_05": comparison.groupby("source").permutation_two_sided_p.apply(lambda x: float((x < 0.05).mean())).to_dict(),
        "median_parse_donor_loo_spearman": loo.groupby("source").full_vs_leave_one_parse_donor_out_rank_spearman.median().to_dict(),
        "identity_control": "zero delta; cosine and cytokine rank are mathematically undefined",
    }
    (args.delta_dir / "P0_ST_HVG_CONTROL_AUDIT_COMPLETE.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )


if __name__ == "__main__":
    main()
