#!/usr/bin/env python3
"""Rank virtual cytokines by agreement with observed SLE disease-state deltas."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import pearsonr, spearmanr

from sle_validation_utils import read_gene_list


def dense(x) -> np.ndarray:
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def safe_corr(x: np.ndarray, y: np.ndarray, method: str) -> float:
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(pearsonr(x, y).statistic if method == "pearson" else spearmanr(x, y).statistic)


def cosine(x: np.ndarray, y: np.ndarray) -> float:
    denom = np.linalg.norm(x) * np.linalg.norm(y)
    return float(np.dot(x, y) / denom) if denom > 0 else float("nan")


def signed_recovery(pred: np.ndarray, real: np.ndarray, k: int) -> float:
    k = min(k, len(real))
    real_top = np.argpartition(np.abs(real), -k)[-k:]
    pred_top = set(np.argpartition(np.abs(pred), -k)[-k:].tolist())
    recovered = [idx for idx in real_top if idx in pred_top and np.sign(pred[idx]) == np.sign(real[idx])]
    return len(recovered) / k


def context_name(value: str) -> str:
    value = str(value)
    return value.split(".", 1)[-1]


CONTEXT_PATTERN = re.compile(
    r"^SLEEXT_(?:C(?P<cohort>[^_]+)_)?(?P<state>healthy|managed|flare)_(?P<donor>.+?)__"
)


def parse_context(value: str) -> tuple[str, str, str | None]:
    clean = context_name(value).removeprefix("SLEEXT_")
    match = CONTEXT_PATTERN.match("SLEEXT_" + clean)
    if not match:
        raise ValueError(f"cannot parse external context: {value}")
    cohort = match.group("cohort")
    return match.group("state"), match.group("donor"), (f"{cohort}.0" if cohort else None)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata-pred", type=Path, required=True)
    parser.add_argument("--reference-real", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--gene-mapping", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--control-pert", default="PBS")
    parser.add_argument("--bootstrap-repeats", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    pred = ad.read_h5ad(args.adata_pred)
    reference = ad.read_h5ad(args.reference_real)
    genes = read_gene_list(args.gene_list)
    if pred.n_vars != len(genes) or reference.n_vars != len(genes):
        raise ValueError(
            f"gene dimension mismatch: pred={pred.n_vars}, reference={reference.n_vars}, list={len(genes)}"
        )
    mapping = pd.read_csv(args.gene_mapping, sep="\t")
    observed = mapping["observed"].astype(bool).to_numpy()
    if observed.sum() < 100:
        raise ValueError("fewer than 100 observed genes remain after mapping")

    pert_col = "cytokine"
    context_col = "donor" if "donor" in pred.obs else "pseudobulk_context"
    batch_col = "cell_type"
    pred_obs = pred.obs.copy()
    pred_obs["context_clean"] = pred_obs[context_col].astype(str).map(context_name)
    parsed = pred_obs["context_clean"].map(parse_context)
    pred_obs["source_state"] = [x[0] for x in parsed]
    pred_obs["external_donor"] = [x[1] for x in parsed]
    pred_obs["processing_cohort"] = [x[2] for x in parsed]
    pred_obs["mapped_cell_type"] = pred_obs[batch_col].astype(str)
    pred_x = dense(pred.X).astype(np.float32, copy=False)

    ref_obs = reference.obs.copy()
    ref_x = dense(reference.X).astype(np.float32, copy=False)
    if "Processing_Cohort" not in ref_obs:
        raise KeyError("reference_real.obs must contain Processing_Cohort")
    donor_cohorts = (
        ref_obs[["donor_id", "Processing_Cohort"]]
        .astype(str)
        .drop_duplicates()
        .groupby("donor_id", observed=True)["Processing_Cohort"]
        .agg(lambda values: sorted(set(values)))
        .to_dict()
    )
    missing_context_cohort = pred_obs["processing_cohort"].isna()
    if missing_context_cohort.any():
        inferred = []
        for donor in pred_obs.loc[missing_context_cohort, "external_donor"].astype(str):
            cohorts = donor_cohorts.get(donor, [])
            if len(cohorts) != 1:
                raise ValueError(f"cannot uniquely infer processing cohort for donor {donor}: {cohorts}")
            inferred.append(cohorts[0])
        pred_obs.loc[missing_context_cohort, "processing_cohort"] = inferred

    donor_means: dict[tuple[str, str, str, str], np.ndarray] = {}
    for (state, cohort, donor, cell_type), idx in ref_obs.groupby(
        ["analysis_state", "Processing_Cohort", "donor_id", "mapped_cell_type"], observed=True
    ).indices.items():
        donor_means[(str(state), str(cohort), str(donor), str(cell_type))] = ref_x[np.asarray(idx)].mean(axis=0)

    state_means: dict[tuple[str, str, str], np.ndarray] = {}
    for cohort in sorted(ref_obs["Processing_Cohort"].astype(str).unique()):
        for cell_type in sorted(ref_obs["mapped_cell_type"].astype(str).unique()):
            for state in ("healthy", "managed", "flare"):
                vectors = [
                    vector
                    for (s, c, _, ct), vector in donor_means.items()
                    if s == state and c == cohort and ct == cell_type
                ]
                if vectors:
                    state_means[(state, cohort, cell_type)] = np.stack(vectors).mean(axis=0)

    pred_lookup: dict[tuple[str, str], np.ndarray] = {}
    for (context, pert), idx in pred_obs.groupby(["context_clean", pert_col], observed=True).indices.items():
        pred_lookup[(str(context), str(pert))] = pred_x[np.asarray(idx)].mean(axis=0)

    rows: list[dict] = []
    comparisons = (("managed_vs_healthy", "healthy", "managed"), ("flare_vs_managed", "managed", "flare"))
    for context in sorted(pred_obs["context_clean"].unique()):
        context_rows = pred_obs[pred_obs["context_clean"].eq(context)]
        cell_type = str(context_rows["mapped_cell_type"].iloc[0])
        source_for_context = str(context_rows["source_state"].iloc[0])
        cohort = str(context_rows["processing_cohort"].iloc[0])
        control = pred_lookup.get((context, args.control_pert))
        if control is None:
            continue
        perts = sorted(context_rows[pert_col].astype(str).unique())
        for label, source_state, target_state in comparisons:
            if source_state != source_for_context:
                continue
            if (
                (source_state, cohort, cell_type) not in state_means
                or (target_state, cohort, cell_type) not in state_means
            ):
                continue
            real_delta = (
                state_means[(target_state, cohort, cell_type)]
                - state_means[(source_state, cohort, cell_type)]
            )
            real_delta = real_delta[observed]
            for pert in perts:
                if pert == args.control_pert:
                    continue
                pred_delta = (pred_lookup[(context, pert)] - control)[observed]
                rows.append({
                    "comparison": label,
                    "context": context,
                    "external_donor": str(context_rows["external_donor"].iloc[0]),
                    "processing_cohort": cohort,
                    "cell_type": cell_type,
                    "cytokine": pert,
                    "cosine_disease_delta": cosine(pred_delta, real_delta),
                    "pearson_disease_delta": safe_corr(pred_delta, real_delta, "pearson"),
                    "spearman_disease_delta": safe_corr(pred_delta, real_delta, "spearman"),
                    "signed_recovery_at_100": signed_recovery(pred_delta, real_delta, 100),
                    "signed_recovery_at_500": signed_recovery(pred_delta, real_delta, 500),
                    "pred_delta_norm": float(np.linalg.norm(pred_delta)),
                    "real_delta_norm": float(np.linalg.norm(real_delta)),
                })
    scores = pd.DataFrame(rows)
    if scores.empty:
        raise RuntimeError("no comparable context/cytokine rows were generated")
    scores.to_csv(args.outdir / "cytokine_scores_by_context.tsv", sep="\t", index=False)

    metric_cols = [
        "cosine_disease_delta", "pearson_disease_delta", "spearman_disease_delta",
        "signed_recovery_at_100", "signed_recovery_at_500", "pred_delta_norm", "real_delta_norm",
    ]
    rank = scores.groupby(
        ["comparison", "processing_cohort", "cell_type", "cytokine"], observed=True
    )[metric_cols].agg(
        ["mean", "median", "count"]
    )
    rank.columns = ["_".join(col) for col in rank.columns]
    rank = rank.reset_index()
    rank["cosine_rank_within_celltype"] = rank.groupby(
        ["comparison", "processing_cohort", "cell_type"], observed=True
    )["cosine_disease_delta_mean"].rank(ascending=False, method="min")
    rank.to_csv(args.outdir / "cytokine_rank_summary.tsv", sep="\t", index=False)

    rng = np.random.default_rng(args.seed)
    boot_rows = []
    for keys, frame in scores.groupby(
        ["comparison", "processing_cohort", "cell_type", "cytokine"], observed=True
    ):
        donor_values = frame.groupby("external_donor", observed=True)["cosine_disease_delta"].mean().dropna().to_numpy()
        if len(donor_values) == 0:
            continue
        means = np.asarray([
            rng.choice(donor_values, size=len(donor_values), replace=True).mean()
            for _ in range(args.bootstrap_repeats)
        ])
        boot_rows.append({
            "comparison": keys[0], "processing_cohort": keys[1],
            "cell_type": keys[2], "cytokine": keys[3],
            "n_donors": len(donor_values), "cosine_mean": donor_values.mean(),
            "cosine_ci_low": np.quantile(means, 0.025), "cosine_ci_high": np.quantile(means, 0.975),
        })
    bootstrap = pd.DataFrame(boot_rows)
    bootstrap.to_csv(args.outdir / "cytokine_cosine_bootstrap.tsv", sep="\t", index=False)

    ifn_names = {"IFN-alpha1", "IFN-beta", "IFN-omega"}
    mono = rank[
        rank["comparison"].eq("managed_vs_healthy")
        & rank["cell_type"].isin(["CD14 Mono", "CD16 Mono"])
    ].copy()
    mono["top_quartile"] = mono.groupby(
        ["processing_cohort", "cell_type"], observed=True
    )["cosine_rank_within_celltype"].transform(
        lambda x: x <= max(1, int(np.ceil(x.max() * 0.25)))
    )
    ifn_check = mono[mono["cytokine"].isin(ifn_names)][
        ["processing_cohort", "cell_type", "cytokine", "cosine_disease_delta_mean",
         "cosine_rank_within_celltype", "top_quartile"]
    ]
    ifn_check.to_csv(args.outdir / "ifn_positive_control_check.tsv", sep="\t", index=False)
    passed = bool(len(ifn_check) >= 3 and ifn_check["top_quartile"].mean() >= 0.5)
    summary = {
        "n_context_scores": len(scores),
        "n_cytokines": int(scores["cytokine"].nunique()),
        "n_cell_types": int(scores["cell_type"].nunique()),
        "n_observed_genes_used": int(observed.sum()),
        "positive_control_rule": "at least half of available IFN-alpha1/IFN-beta/IFN-omega monocyte entries are top quartile",
        "positive_control_passed": passed,
        "important_limit": "This is disease-direction agreement, not standard perturbation ground-truth accuracy.",
    }
    (args.outdir / "evaluation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
