#!/usr/bin/env python3
"""Rank SLE-conditioned cytokine predictions in delta space with donor uncertainty."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import spearmanr


CONTEXT = re.compile(r"SLEEXT_C(?P<cohort>[^_]+)_(?P<state>healthy|managed|flare|treated)_(?P<donor>.+?)__")


def dense(matrix) -> np.ndarray:
    return matrix.toarray() if sp.issparse(matrix) else np.asarray(matrix)


def cosine(left: np.ndarray, right: np.ndarray) -> float:
    denominator = np.linalg.norm(left) * np.linalg.norm(right)
    return float(np.dot(left, right) / denominator) if denominator else float("nan")


def parse_context(value: str) -> tuple[str, str]:
    clean = str(value).split(".", 1)[-1]
    match = CONTEXT.match(clean)
    if not match:
        raise ValueError(f"cannot parse context {value!r}")
    return f"{match.group('cohort')}.0", match.group("donor")


def bootstrap(values: np.ndarray, repeats: int, rng: np.random.Generator) -> tuple[float, float]:
    values = values[np.isfinite(values)]
    if len(values) == 0:
        return float("nan"), float("nan")
    draws = rng.choice(values, size=(repeats, len(values)), replace=True).mean(axis=1)
    return float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))


def feature_hash(features: np.ndarray) -> str:
    return hashlib.sha256(np.asarray(features, dtype=np.int64).tobytes()).hexdigest()


def matrix_mean(matrix, rows: np.ndarray, features: np.ndarray) -> np.ndarray:
    block = matrix[rows][:, features]
    value = block.mean(axis=0)
    return np.asarray(value).ravel().astype(np.float32)


def build_disease_deltas(
    reference, features: np.ndarray, baseline_state: str, target_state: str
) -> dict[tuple[str, str], np.ndarray]:
    ref_obs = reference.obs.copy()
    ref_obs["cohort_clean"] = ref_obs["Processing_Cohort"].astype(str)
    ref_obs["state_clean"] = ref_obs["analysis_state"].astype(str)
    ref_obs["cell_type_clean"] = ref_obs["mapped_cell_type"].astype(str)
    disease_deltas: dict[tuple[str, str], np.ndarray] = {}
    for (cohort, cell_type), indices in ref_obs.groupby(
        ["cohort_clean", "cell_type_clean"], observed=True
    ).indices.items():
        group_rows = np.asarray(indices, dtype=np.int64)
        local = ref_obs.iloc[group_rows]
        state_means = {}
        for state in (baseline_state, target_state):
            state_mask = local.state_clean.eq(state).to_numpy()
            if not state_mask.any():
                continue
            state_rows = group_rows[state_mask]
            state_donors = local.loc[state_mask, "donor_id"].astype(str).to_numpy()
            donor_means = [
                matrix_mean(reference.X, state_rows[state_donors == donor], features)
                for donor in sorted(set(state_donors))
            ]
            state_means[state] = np.stack(donor_means).mean(axis=0)
        if set(state_means) == {baseline_state, target_state}:
            disease_deltas[(str(cohort), str(cell_type))] = (
                state_means[target_state] - state_means[baseline_state]
            )
    return disease_deltas


def load_or_build_disease_deltas(
    reference,
    features: np.ndarray,
    cache: Path | None,
    baseline_state: str,
    target_state: str,
) -> dict[tuple[str, str], np.ndarray]:
    expected_hash = feature_hash(features)
    if cache and cache.exists():
        payload = np.load(cache, allow_pickle=False)
        if str(payload["feature_hash"].item()) != expected_hash:
            raise ValueError(f"disease signature cache feature mismatch: {cache}")
        if "baseline_state" in payload.files:
            cached_contrast = (str(payload["baseline_state"].item()), str(payload["target_state"].item()))
            if cached_contrast != (baseline_state, target_state):
                raise ValueError(
                    f"disease signature cache contrast mismatch: cached={cached_contrast}, "
                    f"requested={(baseline_state, target_state)}"
                )
        elif (baseline_state, target_state) != ("healthy", "managed"):
            raise ValueError("legacy disease signature cache is valid only for managed-minus-healthy")
        keys = payload["keys"].astype(str)
        values = payload["deltas"].astype(np.float32)
        return {
            tuple(key.split("\t", 1)): values[index]
            for index, key in enumerate(keys)
        }
    result = build_disease_deltas(reference, features, baseline_state, target_state)
    if cache:
        cache.parent.mkdir(parents=True, exist_ok=True)
        keys = sorted(result)
        np.savez_compressed(
            cache,
            keys=np.asarray(["\t".join(key) for key in keys]),
            deltas=np.stack([result[key] for key in keys]).astype(np.float32),
            feature_hash=np.asarray(expected_hash),
            n_features=np.asarray(len(features), dtype=np.int64),
            baseline_state=np.asarray(baseline_state),
            target_state=np.asarray(target_state),
        )
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata-pred", type=Path, required=True)
    parser.add_argument("--reference-real", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--matrix-key", default="X")
    parser.add_argument("--observed-mask-tsv", type=Path)
    parser.add_argument("--control-pert", default="PBS")
    parser.add_argument("--bootstrap-repeats", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--analysis-label", required=True)
    parser.add_argument("--disease-baseline-state", default="healthy")
    parser.add_argument("--disease-target-state", default="managed")
    parser.add_argument(
        "--disease-signature-cache",
        type=Path,
        help="Reuse or create donor-balanced managed-minus-healthy signatures.",
    )
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    pred = ad.read_h5ad(args.adata_pred)
    reference = ad.read_h5ad(args.reference_real)
    pred_values = dense(pred.X if args.matrix_key == "X" else pred.obsm[args.matrix_key]).astype(np.float32)
    if args.matrix_key != "X":
        raise ValueError("reference cache optimization currently requires --matrix-key X")
    if pred_values.shape[1] != reference.n_vars:
        raise ValueError("prediction/reference dimensions differ")
    features = np.arange(pred_values.shape[1])
    if args.observed_mask_tsv:
        mapping = pd.read_csv(args.observed_mask_tsv, sep="\t")
        observed = mapping.observed.astype(bool).to_numpy()
        if len(observed) != pred_values.shape[1]:
            raise ValueError("observed mask length differs from prediction dimension")
        features = features[observed]
    pred_values = pred_values[:, features]
    disease_deltas = load_or_build_disease_deltas(
        reference,
        features,
        args.disease_signature_cache,
        args.disease_baseline_state,
        args.disease_target_state,
    )

    context_col = "donor" if "donor" in pred.obs else "pseudobulk_context"
    pred_obs = pred.obs.copy()
    parsed = pred_obs[context_col].astype(str).map(parse_context)
    pred_obs["processing_cohort"] = [item[0] for item in parsed]
    pred_obs["external_donor"] = [item[1] for item in parsed]
    pred_obs["cell_type_clean"] = pred_obs["cell_type"].astype(str)
    pred_obs["cytokine_clean"] = pred_obs["cytokine"].astype(str)

    means = {}
    for key, indices in pred_obs.groupby(
        ["processing_cohort", "external_donor", "cell_type_clean", "cytokine_clean"], observed=True
    ).indices.items():
        means[tuple(map(str, key))] = pred_values[np.asarray(indices)].mean(axis=0)
    rows = []
    for (cohort, donor, cell_type, cytokine), vector in means.items():
        if cytokine == args.control_pert:
            continue
        control_key = (cohort, donor, cell_type, args.control_pert)
        disease_key = (cohort, cell_type)
        if control_key not in means or disease_key not in disease_deltas:
            continue
        predicted_delta = vector - means[control_key]
        disease_delta = disease_deltas[disease_key]
        disease_norm = float(np.linalg.norm(disease_delta))
        predicted_norm = float(np.linalg.norm(predicted_delta))
        error = float(np.linalg.norm(predicted_delta - disease_delta))
        gain = 1.0 - error / max(disease_norm, 1e-12)
        reversal_error = float(np.linalg.norm(predicted_delta + disease_delta))
        reversal_gain = 1.0 - reversal_error / max(disease_norm, 1e-12)
        rows.append({
            "analysis": args.analysis_label, "processing_cohort": cohort,
            "external_donor": donor, "cell_type": cell_type, "cytokine": cytokine,
            "cosine_disease_delta": cosine(predicted_delta, disease_delta),
            "disease_distance_gain_delta_space": gain,
            "cosine_reversal_delta": -cosine(predicted_delta, disease_delta),
            "reversal_distance_gain_delta_space": reversal_gain,
            "pred_delta_norm": predicted_norm, "disease_delta_norm": disease_norm,
            "effect_norm_ratio": predicted_norm / max(disease_norm, 1e-12),
        })
    context = pd.DataFrame(rows)
    if context.empty:
        raise RuntimeError("no context-level cytokine scores were produced")
    context.to_csv(args.outdir / "cytokine_scores_by_donor.tsv", sep="\t", index=False)

    rng = np.random.default_rng(args.seed)
    aggregate_rows = []
    for key, frame in context.groupby(["processing_cohort", "cell_type", "cytokine"], observed=True):
        cosine_low, cosine_high = bootstrap(frame.cosine_disease_delta.to_numpy(), args.bootstrap_repeats, rng)
        gain_low, gain_high = bootstrap(frame.disease_distance_gain_delta_space.to_numpy(), args.bootstrap_repeats, rng)
        reversal_low, reversal_high = bootstrap(frame.reversal_distance_gain_delta_space.to_numpy(), args.bootstrap_repeats, rng)
        aggregate_rows.append({
            "processing_cohort": key[0], "cell_type": key[1], "cytokine": key[2],
            "n_donors": frame.external_donor.nunique(),
            "median_cosine": frame.cosine_disease_delta.median(),
            "mean_cosine": frame.cosine_disease_delta.mean(),
            "cosine_bootstrap_low": cosine_low, "cosine_bootstrap_high": cosine_high,
            "median_distance_gain": frame.disease_distance_gain_delta_space.median(),
            "mean_distance_gain": frame.disease_distance_gain_delta_space.mean(),
            "gain_bootstrap_low": gain_low, "gain_bootstrap_high": gain_high,
            "median_reversal_cosine": frame.cosine_reversal_delta.median(),
            "median_reversal_distance_gain": frame.reversal_distance_gain_delta_space.median(),
            "reversal_gain_bootstrap_low": reversal_low,
            "reversal_gain_bootstrap_high": reversal_high,
            "median_effect_norm": frame.pred_delta_norm.median(),
            "median_effect_norm_ratio": frame.effect_norm_ratio.median(),
            "donor_positive_cosine_fraction": float((frame.cosine_disease_delta > 0).mean()),
            "donor_positive_gain_fraction": float((frame.disease_distance_gain_delta_space > 0).mean()),
            "donor_positive_reversal_fraction": float((frame.cosine_reversal_delta > 0).mean()),
            "donor_positive_reversal_gain_fraction": float((frame.reversal_distance_gain_delta_space > 0).mean()),
        })
    aggregate = pd.DataFrame(aggregate_rows)
    aggregate["rank_within_celltype"] = aggregate.groupby(
        ["processing_cohort", "cell_type"], observed=True
    )["median_cosine"].rank(ascending=False, method="average")
    aggregate["candidate_gate"] = (
        aggregate.median_cosine.gt(0)
        & aggregate.median_distance_gain.gt(0)
        & aggregate.donor_positive_cosine_fraction.ge(0.70)
        & aggregate.donor_positive_gain_fraction.ge(0.70)
        & aggregate.median_effect_norm_ratio.between(0.10, 10.0)
    )
    aggregate["reversal_candidate_gate"] = (
        aggregate.median_reversal_cosine.gt(0)
        & aggregate.median_reversal_distance_gain.gt(0)
        & aggregate.donor_positive_reversal_fraction.ge(0.70)
        & aggregate.donor_positive_reversal_gain_fraction.ge(0.70)
        & aggregate.median_effect_norm_ratio.between(0.10, 10.0)
    )
    aggregate.to_csv(args.outdir / "cytokine_scores_by_celltype.tsv", sep="\t", index=False)

    overall = aggregate.groupby(["processing_cohort", "cytokine"], observed=True).agg(
        celltype_macro_median_cosine=("median_cosine", "mean"),
        celltype_macro_distance_gain=("median_distance_gain", "mean"),
        median_effect_norm_ratio=("median_effect_norm_ratio", "median"),
        celltype_macro_reversal_cosine=("median_reversal_cosine", "mean"),
        celltype_macro_reversal_distance_gain=("median_reversal_distance_gain", "mean"),
        n_celltypes_candidate_gate=("candidate_gate", "sum"),
        n_celltypes_reversal_gate=("reversal_candidate_gate", "sum"),
        n_celltypes=("cell_type", "nunique"),
        median_donor_positive_fraction=("donor_positive_cosine_fraction", "median"),
    ).reset_index()
    overall["rank"] = overall.groupby("processing_cohort", observed=True)[
        "celltype_macro_median_cosine"
    ].rank(ascending=False, method="average")
    overall["experimental_candidate"] = (
        overall.n_celltypes_candidate_gate.ge(3)
        & overall.celltype_macro_median_cosine.gt(0)
        & overall.celltype_macro_distance_gain.gt(0)
    )
    overall["reversal_rank"] = overall.groupby("processing_cohort", observed=True)[
        "celltype_macro_reversal_cosine"
    ].rank(ascending=False, method="average")
    overall["reversal_candidate"] = (
        overall.n_celltypes_reversal_gate.ge(3)
        & overall.celltype_macro_reversal_cosine.gt(0)
        & overall.celltype_macro_reversal_distance_gain.gt(0)
    )
    overall = overall.sort_values(["processing_cohort", "rank"])
    overall.to_csv(args.outdir / "cytokine_overall_ranking.tsv", sep="\t", index=False)
    overall.sort_values(["processing_cohort", "rank"]).to_csv(
        args.outdir / "disease_simulating_cytokines.tsv", sep="\t", index=False
    )
    overall.sort_values(["processing_cohort", "reversal_rank"]).to_csv(
        args.outdir / "potential_reversing_cytokines.tsv", sep="\t", index=False
    )
    summary = {
        "analysis": args.analysis_label, "n_features": int(len(features)),
        "n_context_scores": int(len(context)), "n_donors": int(context.external_donor.nunique()),
        "n_cell_types": int(context.cell_type.nunique()), "n_cytokines": int(context.cytokine.nunique()),
        "disease_contrast": f"{args.disease_target_state}-minus-{args.disease_baseline_state}",
        "ranking_primary": "donor-median cosine to donor-balanced target-minus-baseline delta",
        "distance_gain": "1 - ||predicted_delta - disease_delta|| / ||disease_delta||",
        "reversal_distance_gain": "1 - ||predicted_delta + disease_delta|| / ||disease_delta||",
        "warning": "Candidate status is a virtual-screening hypothesis, not external perturbation validation.",
    }
    (args.outdir / "ranking_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
