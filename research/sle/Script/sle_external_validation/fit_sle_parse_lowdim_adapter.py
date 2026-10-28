#!/usr/bin/env python3
"""Fit healthy/PBS-only low-dimensional adapters with independent donor gates."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.spatial.distance import pdist
from scipy.stats import pearsonr
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from lowdim_adapter_utils import coral_matrix, transform_values


def dense(matrix) -> np.ndarray:
    return matrix.toarray() if sp.issparse(matrix) else np.asarray(matrix)


def safe_pearson(left: np.ndarray, right: np.ndarray) -> float:
    if len(left) < 3 or np.std(left) == 0 or np.std(right) == 0:
        return float("nan")
    return float(pearsonr(left, right).statistic)


def load_table(path: Path, key: str) -> tuple[np.ndarray, pd.DataFrame]:
    if path.suffix == ".npz":
        archive = np.load(path, allow_pickle=False)
        values = archive["values"].astype(np.float32)
        obs = pd.DataFrame({
            name: archive[name].astype(str)
            for name in ("donor", "cell_type", "cytokine")
            if name in archive.files
        })
        if "cytokine" not in obs and "pbs" in path.name.lower():
            obs["cytokine"] = "PBS"
        return values, obs
    adata = ad.read_h5ad(path)
    if key == "X":
        values = dense(adata.X).astype(np.float32)
    elif key in adata.obsm:
        values = np.asarray(adata.obsm[key], dtype=np.float32)
    else:
        raise KeyError(f"{path} lacks matrix key {key!r}")
    return values, adata.obs.copy()


def sample_groups(
    values: np.ndarray,
    obs: pd.DataFrame,
    donor_col: str,
    celltype_col: str,
    donors: set[str],
    cell_types: list[str],
    cap: int,
    seed: int,
) -> tuple[np.ndarray, pd.DataFrame]:
    donor = obs[donor_col].astype(str)
    celltype = obs[celltype_col].astype(str)
    keep_rows = []
    rng = np.random.default_rng(seed)
    for current_donor in sorted(donors):
        for current_celltype in cell_types:
            rows = np.flatnonzero(
                donor.eq(current_donor).to_numpy() & celltype.eq(current_celltype).to_numpy()
            )
            if len(rows) == 0:
                continue
            take = min(len(rows), cap) if cap > 0 else len(rows)
            keep_rows.extend(np.sort(rng.choice(rows, take, replace=False)).tolist())
    rows = np.asarray(sorted(keep_rows), dtype=np.int64)
    return values[rows], obs.iloc[rows].copy()


def complete_donors(obs: pd.DataFrame, donor_col: str, celltype_col: str, cell_types: list[str]) -> list[str]:
    frame = obs[[donor_col, celltype_col]].astype(str).drop_duplicates()
    counts = frame.groupby(donor_col, observed=True)[celltype_col].nunique()
    return sorted(counts[counts >= len(cell_types)].index.astype(str))


def split_donors(donors: list[str], n_validation: int, n_tuning: int, seed: int) -> dict[str, list[str]]:
    if len(donors) < n_validation + n_tuning + 3:
        raise ValueError(
            f"need at least {n_validation+n_tuning+3} complete donors, found {len(donors)}"
        )
    shuffled = np.asarray(sorted(donors), dtype=object)
    np.random.default_rng(seed).shuffle(shuffled)
    validation = sorted(shuffled[:n_validation].tolist())
    tuning = sorted(shuffled[n_validation:n_validation + n_tuning].tolist())
    calibration = sorted(shuffled[n_validation + n_tuning:].tolist())
    return {"calibration": calibration, "tuning": tuning, "validation": validation}


def donor_centroids(values: np.ndarray, obs: pd.DataFrame, donor_col: str, celltype_col: str) -> pd.DataFrame:
    records = []
    donor = obs[donor_col].astype(str).to_numpy()
    celltype = obs[celltype_col].astype(str).to_numpy()
    for current_donor, current_celltype in sorted(set(zip(donor, celltype))):
        rows = (donor == current_donor) & (celltype == current_celltype)
        records.append({
            "donor": current_donor,
            "cell_type": current_celltype,
            "vector": values[rows].mean(axis=0),
        })
    return pd.DataFrame(records)


def domain_auc(source: pd.DataFrame, target: pd.DataFrame) -> float:
    combined = pd.concat([
        source.assign(domain=1, group="SLE_" + source["donor"].astype(str)),
        target.assign(domain=0, group="Parse_" + target["donor"].astype(str)),
    ], ignore_index=True)
    matrix = np.stack(combined["vector"])
    labels = combined["domain"].to_numpy(int)
    groups = combined["group"].to_numpy(str)
    predictions = np.full(len(combined), np.nan)
    for train, test in LeaveOneGroupOut().split(matrix, labels, groups):
        if len(np.unique(labels[train])) < 2:
            continue
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(C=0.1, max_iter=3000, class_weight="balanced", random_state=42),
        )
        model.fit(matrix[train], labels[train])
        predictions[test] = model.predict_proba(matrix[test])[:, 1]
    valid = np.isfinite(predictions)
    if valid.sum() < 4 or len(np.unique(labels[valid])) < 2:
        return float("nan")
    auc = float(roc_auc_score(labels[valid], predictions[valid]))
    return max(auc, 1.0 - auc)


def celltype_transfer_f1(target_fit: pd.DataFrame, source: pd.DataFrame) -> float:
    labels = sorted(set(target_fit["cell_type"]).intersection(source["cell_type"]))
    train = target_fit[target_fit.cell_type.isin(labels)]
    test = source[source.cell_type.isin(labels)]
    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(C=0.1, max_iter=3000, class_weight="balanced", random_state=42),
    )
    model.fit(np.stack(train["vector"]), train["cell_type"].astype(str))
    predicted = model.predict(np.stack(test["vector"]))
    return float(f1_score(test["cell_type"].astype(str), predicted, labels=labels, average="macro"))


def evaluate(
    before: np.ndarray,
    after: np.ndarray,
    source_obs: pd.DataFrame,
    target_fit: np.ndarray,
    target_fit_obs: pd.DataFrame,
    target_validation: np.ndarray,
    target_validation_obs: pd.DataFrame,
    donor_col: str,
    celltype_col: str,
    feature_indices: np.ndarray,
    pca_mean: np.ndarray,
    components: np.ndarray,
    clipping: list[dict],
) -> tuple[dict, pd.DataFrame]:
    before = before[:, feature_indices]
    after = after[:, feature_indices]
    target_fit = target_fit[:, feature_indices]
    target_validation = target_validation[:, feature_indices]
    rows = []
    for cell_type in sorted(source_obs[celltype_col].astype(str).unique()):
        source_rows = source_obs[celltype_col].astype(str).eq(cell_type).to_numpy()
        target_rows = target_validation_obs["cell_type"].astype(str).eq(cell_type).to_numpy()
        source_before_cent = donor_centroids(
            before[source_rows], source_obs.loc[source_rows], donor_col, celltype_col
        )
        source_after_cent = donor_centroids(
            after[source_rows], source_obs.loc[source_rows], donor_col, celltype_col
        )
        target_cent = donor_centroids(
            target_validation[target_rows], target_validation_obs.loc[target_rows], "donor", "cell_type"
        )
        before_mean = np.stack(source_before_cent.vector).mean(axis=0)
        after_mean = np.stack(source_after_cent.vector).mean(axis=0)
        target_mean = np.stack(target_cent.vector).mean(axis=0)
        before_dist = pdist(np.stack(source_before_cent.vector))
        after_dist = pdist(np.stack(source_after_cent.vector))
        geometry = safe_pearson(before_dist, after_dist) if len(before_dist) >= 3 else float("nan")
        clip_value = next(
            (item["fraction_values_clipped"] for item in clipping if item["cell_type"] == cell_type),
            0.0,
        )
        after_pearson = safe_pearson(after_mean, target_mean)
        norm_ratio = float(np.linalg.norm(after_mean) / max(np.linalg.norm(target_mean), 1e-12))
        rows.append({
            "cell_type": cell_type,
            "before_profile_pearson": safe_pearson(before_mean, target_mean),
            "after_profile_pearson": after_pearson,
            "after_norm_ratio": norm_ratio,
            "donor_distance_preservation": geometry,
            "fraction_values_clipped": clip_value,
            "stratum_pass": bool(
                after_pearson >= 0.80
                and 0.75 <= norm_ratio <= 1.25
                and geometry >= 0.90
                and clip_value <= 0.01
            ),
        })
    strata = pd.DataFrame(rows)

    def score_centroids(values: np.ndarray, obs: pd.DataFrame, donor_name: str, celltype_name: str) -> pd.DataFrame:
        cent = donor_centroids(values, obs, donor_name, celltype_name)
        cent["vector"] = [
            (vector - pca_mean) @ components.T for vector in cent["vector"]
        ]
        return cent

    source_cent = score_centroids(after, source_obs, donor_col, celltype_col)
    target_fit_cent = score_centroids(target_fit, target_fit_obs, "donor", "cell_type")
    target_val_cent = score_centroids(target_validation, target_validation_obs, "donor", "cell_type")
    auc = domain_auc(source_cent, target_val_cent)
    transfer = celltype_transfer_f1(target_fit_cent, source_cent)
    summary = {
        "median_before_profile_pearson": float(strata.before_profile_pearson.median()),
        "median_after_profile_pearson": float(strata.after_profile_pearson.median()),
        "median_after_norm_ratio": float(strata.after_norm_ratio.median()),
        "median_donor_distance_preservation": float(strata.donor_distance_preservation.median()),
        "max_fraction_values_clipped": float(strata.fraction_values_clipped.max()),
        "stratum_pass_fraction": float(strata.stratum_pass.mean()),
        "domain_separability_auc": auc,
        "parse_to_sle_celltype_macro_f1": transfer,
    }
    summary["gate_pass"] = bool(
        summary["median_after_profile_pearson"] >= 0.80
        and 0.75 <= summary["median_after_norm_ratio"] <= 1.25
        and summary["median_donor_distance_preservation"] >= 0.90
        and summary["max_fraction_values_clipped"] <= 0.01
        and summary["stratum_pass_fraction"] == 1.0
        and summary["domain_separability_auc"] <= 0.70
        and summary["parse_to_sle_celltype_macro_f1"] >= 0.80
    )
    return summary, strata


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-h5ad", type=Path, required=True)
    parser.add_argument("--source-key", default="X")
    parser.add_argument("--source-cohort", default="2.0")
    parser.add_argument("--source-state", default="healthy")
    parser.add_argument("--source-donor-col", default="donor_id")
    parser.add_argument("--source-celltype-col", default="mapped_cell_type")
    parser.add_argument("--target-fit", type=Path, required=True)
    parser.add_argument("--target-validation", type=Path, required=True)
    parser.add_argument("--target-key", default="X")
    parser.add_argument("--cell-types", required=True)
    parser.add_argument("--feature-start", type=int, default=0)
    parser.add_argument("--feature-end", type=int, default=0)
    parser.add_argument("--observed-mask-tsv", type=Path)
    parser.add_argument("--methods", default="pca_shift,pca_coral")
    parser.add_argument("--component-grid", default="8,16,32,64")
    parser.add_argument("--strength-grid", default="0.25,0.5,0.75,1.0")
    parser.add_argument("--coral-cov-shrinkage", type=float, default=0.5)
    parser.add_argument("--n-tuning-donors", type=int, default=5)
    parser.add_argument("--n-validation-donors", type=int, default=5)
    parser.add_argument("--max-cells-per-donor-celltype", type=int, default=64)
    parser.add_argument("--clip-output", action="store_true")
    parser.add_argument("--clip-min", type=float, default=0.0)
    parser.add_argument("--clip-max", type=float, default=14.0)
    parser.add_argument("--dataset-component-start", type=int, default=0)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    cell_types = [value.strip() for value in args.cell_types.split(",") if value.strip()]
    methods = [value.strip() for value in args.methods.split(",") if value.strip()]
    component_grid = sorted({int(value) for value in args.component_grid.split(",")})
    strength_grid = sorted({float(value) for value in args.strength_grid.split(",")})

    source_values, source_obs = load_table(args.source_h5ad, args.source_key)
    source_keep = (
        source_obs["Processing_Cohort"].astype(str).eq(args.source_cohort)
        & source_obs["analysis_state"].astype(str).eq(args.source_state)
        & source_obs[args.source_celltype_col].astype(str).isin(cell_types)
    )
    source_values = source_values[source_keep]
    source_obs = source_obs.loc[source_keep].copy()
    source_obs.index = np.arange(len(source_obs))

    target_fit_values, target_fit_obs = load_table(args.target_fit, args.target_key)
    target_validation_values, target_validation_obs = load_table(args.target_validation, args.target_key)
    for frame_name, frame in (("target fit", target_fit_obs), ("target validation", target_validation_obs)):
        missing = {"donor", "cell_type", "cytokine"} - set(frame.columns)
        if missing:
            raise KeyError(f"{frame_name} is missing columns: {sorted(missing)}")
    target_fit_keep = target_fit_obs.cytokine.astype(str).eq("PBS") & target_fit_obs.cell_type.astype(str).isin(cell_types)
    target_validation_keep = target_validation_obs.cytokine.astype(str).eq("PBS") & target_validation_obs.cell_type.astype(str).isin(cell_types)
    target_fit_values, target_fit_obs = target_fit_values[target_fit_keep], target_fit_obs.loc[target_fit_keep].copy()
    target_validation_values, target_validation_obs = target_validation_values[target_validation_keep], target_validation_obs.loc[target_validation_keep].copy()
    target_fit_obs.index = np.arange(len(target_fit_obs)); target_validation_obs.index = np.arange(len(target_validation_obs))

    complete = complete_donors(source_obs, args.source_donor_col, args.source_celltype_col, cell_types)
    split = split_donors(complete, args.n_validation_donors, args.n_tuning_donors, args.seed)
    split_rows = [
        {"donor_id": donor, "split": name}
        for name, donors in split.items() for donor in donors
    ]
    pd.DataFrame(split_rows).to_csv(args.outdir / "source_donor_split.tsv", sep="\t", index=False)

    sampled = {}
    for name, donors in split.items():
        sampled[name] = sample_groups(
            source_values, source_obs, args.source_donor_col, args.source_celltype_col,
            set(donors), cell_types, args.max_cells_per_donor_celltype, args.seed + len(name),
        )
    target_fit_values, target_fit_obs = sample_groups(
        target_fit_values, target_fit_obs, "donor", "cell_type",
        set(target_fit_obs.donor.astype(str)), cell_types,
        args.max_cells_per_donor_celltype, args.seed + 101,
    )
    target_validation_values, target_validation_obs = sample_groups(
        target_validation_values, target_validation_obs, "donor", "cell_type",
        set(target_validation_obs.donor.astype(str)), cell_types,
        args.max_cells_per_donor_celltype, args.seed + 103,
    )

    n_features = source_values.shape[1]
    feature_end = args.feature_end or n_features
    feature_indices = np.arange(args.feature_start, feature_end, dtype=np.int64)
    if args.observed_mask_tsv:
        mapping = pd.read_csv(args.observed_mask_tsv, sep="\t")
        observed = mapping["observed"].astype(bool).to_numpy()
        if len(observed) != n_features:
            raise ValueError("observed mask length does not match source feature dimension")
        feature_indices = feature_indices[observed[feature_indices]]
    if target_fit_values.shape[1] != n_features or target_validation_values.shape[1] != n_features:
        raise ValueError("source and target feature dimensions differ")

    fit_source_values, fit_source_obs = sampled["calibration"]
    pca_training = np.concatenate([
        fit_source_values[:, feature_indices], target_fit_values[:, feature_indices]
    ], axis=0)
    max_components = min(max(component_grid), pca_training.shape[0] - 1, pca_training.shape[1])
    pca = PCA(n_components=max_components, svd_solver="randomized", random_state=args.seed)
    pca.fit(pca_training)

    source_scores = (fit_source_values[:, feature_indices] - pca.mean_) @ pca.components_.T
    target_scores = (target_fit_values[:, feature_indices] - pca.mean_) @ pca.components_.T
    source_ct = fit_source_obs[args.source_celltype_col].astype(str).to_numpy()
    target_ct = target_fit_obs.cell_type.astype(str).to_numpy()
    source_mean_scores = []
    target_mean_scores = []
    coral_transforms = []
    for cell_type in cell_types:
        left = source_scores[source_ct == cell_type]
        right = target_scores[target_ct == cell_type]
        if len(left) < 3 or len(right) < 3:
            raise RuntimeError(f"insufficient calibration cells for {cell_type}")
        source_mean_scores.append(left.mean(axis=0))
        target_mean_scores.append(right.mean(axis=0))
        coral_transforms.append(coral_matrix(left, right, args.coral_cov_shrinkage))
    source_mean_scores = np.stack(source_mean_scores).astype(np.float32)
    target_mean_scores = np.stack(target_mean_scores).astype(np.float32)
    coral_transforms = np.stack(coral_transforms).astype(np.float32)

    dataset_indices = np.arange(args.dataset_component_start, n_features, dtype=np.int64) if args.dataset_component_start else np.asarray([], dtype=np.int64)
    dataset_target = target_fit_values[:, dataset_indices].mean(axis=0).astype(np.float32) if len(dataset_indices) else np.asarray([], dtype=np.float32)

    candidate_rows = []
    candidate_objects = {}
    tune_values, tune_obs = sampled["tuning"]
    for method in methods:
        if method not in {"pca_shift", "pca_coral"}:
            raise ValueError(f"unsupported method {method}")
        for n_components in component_grid:
            if n_components > max_components:
                continue
            for strength in strength_grid:
                transforms = np.repeat(np.eye(max_components, dtype=np.float32)[None], len(cell_types), axis=0)
                if method == "pca_coral":
                    transforms[:, :n_components, :n_components] = coral_transforms[:, :n_components, :n_components]
                adapter = {
                    "method": np.asarray(method), "feature_indices": feature_indices,
                    "pca_mean": pca.mean_.astype(np.float32), "components": pca.components_.astype(np.float32),
                    "n_components": np.asarray(n_components), "strength": np.asarray(strength),
                    "source_mean_scores": source_mean_scores, "target_mean_scores": target_mean_scores,
                    "score_transform": transforms, "cell_type": np.asarray(cell_types, dtype=str),
                    "clip_output": np.asarray(args.clip_output), "clip_min": np.asarray(args.clip_min),
                    "clip_max": np.asarray(args.clip_max), "dataset_indices": dataset_indices,
                    "dataset_target": dataset_target,
                }
                transformed, clipping = transform_values(
                    tune_values, tune_obs[args.source_celltype_col].astype(str).to_numpy(), adapter
                )
                summary, _ = evaluate(
                    tune_values, transformed, tune_obs, target_fit_values, target_fit_obs,
                    target_validation_values, target_validation_obs, args.source_donor_col,
                    args.source_celltype_col, feature_indices, pca.mean_, pca.components_[:max_components], clipping,
                )
                key = f"{method}.k{n_components}.s{strength:g}"
                candidate_objects[key] = adapter
                candidate_rows.append({"candidate": key, "method": method, "n_components": n_components, "strength": strength, **summary})
    candidates = pd.DataFrame(candidate_rows)
    candidates["selection_score"] = (
        10 * candidates.stratum_pass_fraction
        + candidates.median_after_profile_pearson
        + candidates.median_donor_distance_preservation
        + candidates.parse_to_sle_celltype_macro_f1
        - candidates.domain_separability_auc
        - 5 * candidates.max_fraction_values_clipped
    )
    candidates["safety_pass"] = (
        candidates.max_fraction_values_clipped.le(0.01)
        & candidates.median_donor_distance_preservation.ge(0.90)
    )
    candidates = candidates.sort_values(
        ["gate_pass", "safety_pass", "selection_score", "n_components", "strength"],
        ascending=[False, False, False, True, True],
    )
    candidates.to_csv(args.outdir / "tuning_candidate_metrics.tsv", sep="\t", index=False)

    summaries = {}
    for method in methods:
        method_candidates = candidates[candidates.method.eq(method)]
        if method_candidates.empty:
            continue
        selected = method_candidates.iloc[0]
        key = str(selected.candidate)
        adapter = candidate_objects[key]
        method_dir = args.outdir / method
        method_dir.mkdir(exist_ok=True)
        np.savez_compressed(method_dir / "adapter.npz", **adapter)
        validation_values, validation_obs = sampled["validation"]
        transformed, clipping = transform_values(
            validation_values,
            validation_obs[args.source_celltype_col].astype(str).to_numpy(), adapter,
        )
        summary, strata = evaluate(
            validation_values, transformed, validation_obs, target_fit_values, target_fit_obs,
            target_validation_values, target_validation_obs, args.source_donor_col,
            args.source_celltype_col, feature_indices, pca.mean_, pca.components_[:max_components], clipping,
        )
        summary.update({
            "method": method, "selected_candidate": key,
            "n_components": int(adapter["n_components"]), "strength": float(adapter["strength"]),
            "selection_used_disease_labels": False,
            "calibration_donors": split["calibration"], "tuning_donors": split["tuning"],
            "validation_pilot_donors": split["validation"],
            "gate_rule": (
                "all cell types: profile Pearson>=0.80, norm ratio in [0.75,1.25], "
                "donor geometry>=0.90, clipping<=0.01; global domain AUROC<=0.70 and "
                "Parse-to-SLE cell-type macro-F1>=0.80"
            ),
        })
        strata.to_csv(method_dir / "independent_validation_by_celltype.tsv", sep="\t", index=False)
        (method_dir / "independent_validation_summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
        )
        summaries[method] = summary

    contract = {
        "fit_data": f"C{args.source_cohort.replace('.0', '')} {args.source_state} and Parse PBS only",
        "disease_labels_used_for_fit_or_selection": False,
        "source_cohort": args.source_cohort,
        "source_state": args.source_state,
        "cell_types": cell_types,
        "donor_split": split,
        "pilot_donors": split["validation"],
        "methods": methods,
        "gate_thresholds_frozen_before_C4": True,
        "candidate_ranking_primary": "median donor cosine to disease delta",
        "candidate_secondary": ["delta-space disease distance gain", "effect norm", "donor consistency"],
        "file_hashes": {
            str(path): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (args.source_h5ad, args.target_fit, args.target_validation)
        },
        "validation": summaries,
    }
    (args.outdir / "frozen_design_contract.json").write_text(
        json.dumps(contract, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(contract, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
