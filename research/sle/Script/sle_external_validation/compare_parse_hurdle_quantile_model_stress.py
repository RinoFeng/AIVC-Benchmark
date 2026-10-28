#!/usr/bin/env python3
"""Compare frozen ST+HVG predictions from original versus recovered Parse inputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp

from assess_sle_parse_control_compatibility import safe_corr
from stress_test_parse_hurdle_quantile_mapping import cosine, delta_metrics


def dense(x) -> np.ndarray:
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def group_means(adata: ad.AnnData) -> dict[tuple[str, str], np.ndarray]:
    donor = adata.obs["donor"].astype(str).to_numpy()
    cytokine = adata.obs["cytokine"].astype(str).to_numpy()
    values = dense(adata.X).astype(np.float32)
    return {
        (context, condition): values[(donor == context) & (cytokine == condition)].mean(axis=0)
        for context, condition in sorted(set(zip(donor, cytokine)))
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original-pred", type=Path, required=True)
    parser.add_argument("--recovered-pred", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--min-median-delta-pearson", type=float, default=0.80)
    parser.add_argument("--min-median-delta-cosine", type=float, default=0.80)
    parser.add_argument("--min-rank-spearman", type=float, default=0.80)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    original = ad.read_h5ad(args.original_pred)
    recovered = ad.read_h5ad(args.recovered_pred)
    if not np.array_equal(original.var_names, recovered.var_names):
        raise ValueError("prediction gene order differs")
    left = group_means(original)
    right = group_means(recovered)
    if set(left) != set(right):
        raise ValueError("prediction group sets differ")
    contexts = sorted({key[0] for key in left})
    rows = []
    rank_rows = []
    for context in contexts:
        base_left = left[(context, "PBS")]
        base_right = right[(context, "PBS")]
        local = []
        for condition in sorted({key[1] for key in left if key[0] == context} - {"PBS"}):
            delta_left = left[(context, condition)] - base_left
            delta_right = right[(context, condition)] - base_right
            metric = delta_metrics(delta_left, delta_right)
            row = {
                "context": context, "cytokine": condition,
                "original_predicted_delta_norm": float(np.linalg.norm(delta_left)),
                "recovered_predicted_delta_norm": float(np.linalg.norm(delta_right)),
                **metric,
            }
            rows.append(row); local.append(row)
        frame = pd.DataFrame(local)
        rank_rows.append({
            "context": context, "n_cytokines": len(frame),
            "predicted_effect_norm_rank_spearman": safe_corr(
                frame["original_predicted_delta_norm"].to_numpy(),
                frame["recovered_predicted_delta_norm"].to_numpy(), "spearman",
            ),
        })
    results = pd.DataFrame(rows)
    ranks = pd.DataFrame(rank_rows)
    results.to_csv(args.outdir / "model_predicted_delta_stability.tsv", sep="\t", index=False)
    ranks.to_csv(args.outdir / "model_cytokine_rank_stability.tsv", sep="\t", index=False)
    summary = {
        "test": "frozen State original-vs-recovered Parse input prediction stability",
        "n_contexts": len(contexts), "n_delta_comparisons": len(results),
        "median_predicted_delta_pearson": float(results["delta_pearson"].median()),
        "median_predicted_delta_cosine": float(results["delta_cosine"].median()),
        "median_predicted_delta_spearman": float(results["delta_spearman"].median()),
        "median_predicted_top100_sign_match": float(
            results["delta_sign_match_real_top100"].median()
        ),
        "median_cytokine_rank_spearman": float(
            ranks["predicted_effect_norm_rank_spearman"].median()
        ),
    }
    summary["model_stress_test_pass"] = bool(
        summary["median_predicted_delta_pearson"] >= args.min_median_delta_pearson
        and summary["median_predicted_delta_cosine"] >= args.min_median_delta_cosine
        and summary["median_cytokine_rank_spearman"] >= args.min_rank_spearman
    )
    (args.outdir / "model_stress_test_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
