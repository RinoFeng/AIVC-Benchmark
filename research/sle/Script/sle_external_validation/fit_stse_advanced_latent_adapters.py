#!/usr/bin/env python3
"""Fit leakage-free diagonal and near-identity residual ST+SE latent adapters."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from sklearn.decomposition import PCA

from fit_sle_parse_lowdim_adapter import (
    complete_donors,
    donor_centroids,
    domain_auc,
    evaluate,
    load_table,
    sample_groups,
)
from stse_latent_adapter_utils import apply_adapter


def parse_csv(value: str) -> list[str]:
    return [item.strip() for item in value.split(",") if item.strip()]


def save_adapter(path: Path, adapter: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **adapter)


def full_domain_auc(values: np.ndarray, obs: pd.DataFrame, target: np.ndarray, target_obs: pd.DataFrame) -> float:
    source = donor_centroids(values, obs, "donor_id", "mapped_cell_type")
    target_frame = donor_centroids(target, target_obs, "donor", "cell_type")
    return domain_auc(source, target_frame)


def evaluate_adapter(
    before: np.ndarray,
    after: np.ndarray,
    obs: pd.DataFrame,
    target_fit: np.ndarray,
    target_fit_obs: pd.DataFrame,
    target_val: np.ndarray,
    target_val_obs: pd.DataFrame,
    feature_indices: np.ndarray,
    eval_pca: PCA,
    domain_auc_upper: float,
) -> tuple[dict, pd.DataFrame]:
    summary, strata = evaluate(
        before, after, obs, target_fit, target_fit_obs, target_val, target_val_obs,
        "donor_id", "mapped_cell_type", feature_indices,
        eval_pca.mean_, eval_pca.components_, [],
    )
    summary["full2058_domain_separability_auc"] = full_domain_auc(after, obs, target_val, target_val_obs)
    summary["domain_auc_upper"] = float(domain_auc_upper)
    summary["gate_pass"] = bool(
        summary["gate_pass"]
        and summary["full2058_domain_separability_auc"] <= domain_auc_upper
    )
    return summary, strata


def train_residual(
    source_values: np.ndarray,
    source_obs: pd.DataFrame,
    target_values: np.ndarray,
    target_obs: pd.DataFrame,
    feature_indices: np.ndarray,
    cell_types: list[str],
    pca: PCA,
    steps: int,
    seed: int,
) -> tuple[dict, pd.DataFrame]:
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    source_scores = (source_values[:, feature_indices] - pca.mean_) @ pca.components_.T
    target_scores = (target_values[:, feature_indices] - pca.mean_) @ pca.components_.T
    pooled = np.concatenate([source_scores, target_scores], axis=0)
    score_mean = pooled.mean(axis=0).astype(np.float32)
    score_scale = np.maximum(pooled.std(axis=0), 1e-3).astype(np.float32)
    source_norm = ((source_scores - score_mean) / score_scale).astype(np.float32)
    target_norm = ((target_scores - score_mean) / score_scale).astype(np.float32)
    source_ct = source_obs["mapped_cell_type"].astype(str).to_numpy()
    target_ct = target_obs["cell_type"].astype(str).to_numpy()
    dim = source_norm.shape[1]
    hidden_dim = 32
    model = torch.nn.Sequential(
        torch.nn.Linear(dim + len(cell_types), hidden_dim),
        torch.nn.Tanh(),
        torch.nn.Linear(hidden_dim, dim),
        torch.nn.Tanh(),
    )
    torch.nn.init.zeros_(model[2].weight)
    torch.nn.init.zeros_(model[2].bias)
    optimizer = torch.optim.Adam(model.parameters(), lr=2e-3, weight_decay=1e-4)
    target_tensors = {
        label: torch.from_numpy(target_norm[target_ct == label]) for label in cell_types
    }
    target_centroids = torch.stack([target_tensors[label].mean(0) for label in cell_types])
    eye = torch.eye(len(cell_types), dtype=torch.float32)
    history = []
    for step in range(steps):
        optimizer.zero_grad()
        losses = []
        parts = {"mean": 0.0, "std": 0.0, "cov": 0.0, "identity": 0.0, "celltype": 0.0}
        for label_idx, label in enumerate(cell_types):
            source_rows = np.flatnonzero(source_ct == label)
            target_rows = np.arange(len(target_tensors[label]))
            n = min(128, len(source_rows), len(target_rows))
            s_idx = rng.choice(source_rows, size=n, replace=False)
            t_idx = rng.choice(target_rows, size=n, replace=False)
            source_batch = torch.from_numpy(source_norm[s_idx])
            target_batch = target_tensors[label][t_idx]
            onehot = eye[label_idx].expand(n, -1)
            residual = model(torch.cat([source_batch, onehot], dim=1))
            mapped = source_batch + residual
            mean_loss = F.mse_loss(mapped.mean(0), target_batch.mean(0))
            std_loss = F.mse_loss(mapped.std(0, unbiased=False), target_batch.std(0, unbiased=False))
            mc = mapped - mapped.mean(0)
            tc = target_batch - target_batch.mean(0)
            cov_loss = F.mse_loss(mc.T @ mc / n, tc.T @ tc / n)
            identity_loss = residual.square().mean()
            distances = torch.cdist(mapped, target_centroids).square()
            labels = torch.full((n,), label_idx, dtype=torch.long)
            celltype_loss = F.cross_entropy(-distances / dim, labels)
            loss = 2.0 * mean_loss + 0.5 * std_loss + 0.05 * cov_loss + 0.2 * identity_loss + 0.1 * celltype_loss
            losses.append(loss)
            for key, value in (("mean", mean_loss), ("std", std_loss), ("cov", cov_loss),
                               ("identity", identity_loss), ("celltype", celltype_loss)):
                parts[key] += float(value.detach()) / len(cell_types)
        total = torch.stack(losses).mean()
        total.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
        optimizer.step()
        if step % 10 == 0 or step == steps - 1:
            history.append({"step": step, "total_loss": float(total.detach()), **parts})
            print(f"residual_step={step}/{steps} loss={float(total.detach()):.6f}", flush=True)
    first, _, second, _ = model
    adapter = {
        "method": np.asarray("residual_mlp"),
        "feature_indices": feature_indices,
        "cell_type": np.asarray(cell_types),
        "pca_mean": pca.mean_.astype(np.float32),
        "components": pca.components_.astype(np.float32),
        "score_mean": score_mean,
        "score_scale": score_scale,
        "w1": first.weight.detach().numpy().T.astype(np.float32),
        "b1": first.bias.detach().numpy().astype(np.float32),
        "w2": second.weight.detach().numpy().T.astype(np.float32),
        "b2": second.bias.detach().numpy().astype(np.float32),
        "delta_scale": score_scale,
        "strength": np.asarray(1.0),
    }
    return adapter, pd.DataFrame(history)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-h5ad", type=Path, required=True)
    parser.add_argument("--target-fit", type=Path, required=True)
    parser.add_argument("--target-validation", type=Path, required=True)
    parser.add_argument("--pilot-donors", required=True)
    parser.add_argument("--cell-types", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--source-cohort", default="2.0")
    parser.add_argument("--n-tuning-donors", type=int, default=5)
    parser.add_argument("--max-cells-per-donor-celltype", type=int, default=64)
    parser.add_argument("--scale-min", type=float, default=0.5)
    parser.add_argument("--scale-max", type=float, default=2.0)
    parser.add_argument("--strength-grid", default="0.1,0.25,0.5,0.75,1.0")
    parser.add_argument("--residual-components", type=int, default=64)
    parser.add_argument("--residual-steps", type=int, default=300)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--domain-auc-upper", type=float, default=0.70)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    cell_types = parse_csv(args.cell_types)
    pilot_donors = parse_csv(args.pilot_donors)
    strengths = [float(value) for value in parse_csv(args.strength_grid)]

    source, source_obs = load_table(args.source_h5ad, "X_state")
    keep = (
        source_obs["Processing_Cohort"].astype(str).eq(args.source_cohort)
        & source_obs["analysis_state"].astype(str).eq("healthy")
        & source_obs["mapped_cell_type"].astype(str).isin(cell_types)
    )
    source, source_obs = source[keep], source_obs.loc[keep].copy()
    source_obs.index = np.arange(len(source_obs))
    complete = complete_donors(source_obs, "donor_id", "mapped_cell_type", cell_types)
    missing = sorted(set(pilot_donors) - set(complete))
    if missing:
        raise ValueError(f"pilot donors lack all required cell types: {missing}")
    remaining = sorted(set(complete) - set(pilot_donors))
    rng = np.random.default_rng(args.seed)
    shuffled = rng.permutation(remaining).tolist()
    tuning_donors = sorted(shuffled[:args.n_tuning_donors])
    calibration_donors = sorted(shuffled[args.n_tuning_donors:])
    if len(calibration_donors) < 3:
        raise RuntimeError("insufficient calibration donors")
    split = {"calibration": calibration_donors, "tuning": tuning_donors, "validation": pilot_donors}
    pd.DataFrame([{"donor_id": d, "split": s} for s, ds in split.items() for d in ds]).to_csv(
        args.outdir / "source_donor_split.tsv", sep="\t", index=False
    )
    sampled = {
        name: sample_groups(source, source_obs, "donor_id", "mapped_cell_type", set(donors), cell_types,
                            args.max_cells_per_donor_celltype, args.seed + idx)
        for idx, (name, donors) in enumerate(split.items())
    }

    target_fit, target_fit_obs = load_table(args.target_fit, "X")
    target_val, target_val_obs = load_table(args.target_validation, "X")
    for values_name, values, obs in (("fit", target_fit, target_fit_obs), ("validation", target_val, target_val_obs)):
        if values.shape[1] != source.shape[1]:
            raise ValueError(f"target {values_name} dimension mismatch")
    fit_keep = target_fit_obs.cytokine.astype(str).eq("PBS") & target_fit_obs.cell_type.astype(str).isin(cell_types)
    val_keep = target_val_obs.cytokine.astype(str).eq("PBS") & target_val_obs.cell_type.astype(str).isin(cell_types)
    target_fit, target_fit_obs = target_fit[fit_keep], target_fit_obs.loc[fit_keep].copy()
    target_val, target_val_obs = target_val[val_keep], target_val_obs.loc[val_keep].copy()
    target_fit_obs.index = np.arange(len(target_fit_obs)); target_val_obs.index = np.arange(len(target_val_obs))
    target_fit, target_fit_obs = sample_groups(target_fit, target_fit_obs, "donor", "cell_type",
                                                set(target_fit_obs.donor.astype(str)), cell_types,
                                                args.max_cells_per_donor_celltype, args.seed + 100)
    target_val, target_val_obs = sample_groups(target_val, target_val_obs, "donor", "cell_type",
                                                set(target_val_obs.donor.astype(str)), cell_types,
                                                args.max_cells_per_donor_celltype, args.seed + 101)

    feature_indices = np.arange(2048, dtype=np.int64)
    dataset_indices = np.arange(2048, source.shape[1], dtype=np.int64)
    dataset_target = target_fit[:, dataset_indices].mean(0).astype(np.float32)
    cal_values, cal_obs = sampled["calibration"]
    eval_pca = PCA(n_components=64, svd_solver="randomized", random_state=args.seed).fit(
        np.concatenate([cal_values[:, feature_indices], target_fit[:, feature_indices]], axis=0)
    )

    base_adapters = {
        "raw": {"method": np.asarray("raw"), "dataset_indices": dataset_indices,
                "dataset_target": dataset_target},
        "dataset_only": {"method": np.asarray("dataset_only"), "dataset_indices": dataset_indices,
                         "dataset_target": dataset_target},
    }
    for name, adapter in base_adapters.items():
        save_adapter(args.outdir / name / "adapter.npz", adapter)

    source_ct = cal_obs.mapped_cell_type.astype(str).to_numpy()
    target_ct = target_fit_obs.cell_type.astype(str).to_numpy()
    source_mean=[]; target_mean=[]; scales=[]
    for label in cell_types:
        left=cal_values[source_ct == label][:, feature_indices]
        right=target_fit[target_ct == label][:, feature_indices]
        source_mean.append(left.mean(0)); target_mean.append(right.mean(0))
        ratio=right.std(0)/np.maximum(left.std(0),1e-3)
        scales.append(np.clip(ratio,args.scale_min,args.scale_max))
    diagonal_base={
        "method":np.asarray("diagonal"), "feature_indices":feature_indices,
        "dataset_indices":dataset_indices,"dataset_target":dataset_target,
        "cell_type":np.asarray(cell_types),"source_mean":np.asarray(source_mean,dtype=np.float32),
        "target_mean":np.asarray(target_mean,dtype=np.float32),"scale":np.asarray(scales,dtype=np.float32),
    }

    residual_base, history = train_residual(
        cal_values, cal_obs, target_fit, target_fit_obs, feature_indices, cell_types, eval_pca,
        args.residual_steps, args.seed,
    )
    residual_base.update({"dataset_indices":dataset_indices,"dataset_target":dataset_target})
    history.to_csv(args.outdir / "residual_training_loss.tsv",sep="\t",index=False)

    tune_values,tune_obs=sampled["tuning"]
    candidate_rows=[]; candidate_objects={}
    for method,base in (("diagonal",diagonal_base),("residual_mlp",residual_base)):
        for strength in strengths:
            adapter={**base,"strength":np.asarray(strength)}
            mapped=apply_adapter(tune_values,tune_obs.mapped_cell_type.astype(str).to_numpy(),adapter)
            summary,_=evaluate_adapter(
                tune_values, mapped, tune_obs, target_fit, target_fit_obs,
                target_val, target_val_obs, feature_indices, eval_pca,
                args.domain_auc_upper,
            )
            key=f"{method}.s{strength:g}"; candidate_objects[key]=adapter
            candidate_rows.append({"candidate":key,"method":method,"strength":strength,**summary})
    candidates=pd.DataFrame(candidate_rows)
    candidates["selection_score"]=(
        10*candidates.stratum_pass_fraction+candidates.median_after_profile_pearson
        +candidates.median_donor_distance_preservation+candidates.parse_to_sle_celltype_macro_f1
        -candidates.domain_separability_auc-candidates.full2058_domain_separability_auc
    )
    candidates=candidates.sort_values(["gate_pass","selection_score","strength"],ascending=[False,False,True])
    candidates.to_csv(args.outdir/"tuning_candidate_metrics.tsv",sep="\t",index=False)

    validation_values,validation_obs=sampled["validation"]
    validation={}
    for name,adapter in base_adapters.items():
        mapped=apply_adapter(validation_values,validation_obs.mapped_cell_type.astype(str).to_numpy(),adapter)
        summary,strata=evaluate_adapter(
            validation_values, mapped, validation_obs, target_fit, target_fit_obs,
            target_val, target_val_obs, feature_indices, eval_pca,
            args.domain_auc_upper,
        )
        summary.update({"method":name,"selection_used_disease_labels":False,"validation_donors":pilot_donors})
        strata.to_csv(args.outdir/name/"independent_validation_by_celltype.tsv",sep="\t",index=False)
        (args.outdir/name/"independent_validation_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        validation[name]=summary
    for method in ("diagonal","residual_mlp"):
        chosen=candidates[candidates.method.eq(method)].iloc[0]
        adapter=candidate_objects[str(chosen.candidate)]
        save_adapter(args.outdir/method/"adapter.npz",adapter)
        mapped=apply_adapter(validation_values,validation_obs.mapped_cell_type.astype(str).to_numpy(),adapter)
        summary,strata=evaluate_adapter(
            validation_values, mapped, validation_obs, target_fit, target_fit_obs,
            target_val, target_val_obs, feature_indices, eval_pca,
            args.domain_auc_upper,
        )
        summary.update({"method":method,"selected_candidate":str(chosen.candidate),"strength":float(adapter["strength"]),
                        "selection_used_disease_labels":False,"validation_donors":pilot_donors})
        strata.to_csv(args.outdir/method/"independent_validation_by_celltype.tsv",sep="\t",index=False)
        (args.outdir/method/"independent_validation_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        validation[method]=summary
    contract={
        "fit_data":f"C{args.source_cohort.replace('.0', '')} healthy and Parse PBS only","disease_labels_used":False,
        "source_split":split,"target_fit":str(args.target_fit),"target_validation":str(args.target_validation),
        "cell_types":cell_types,
        "gate_rule":f"biological and full domain AUROC<={args.domain_auc_upper:g} plus prior profile/norm/geometry/cell-type gates",
        "validation":validation,
    }
    (args.outdir/"frozen_advanced_latent_contract.json").write_text(json.dumps(contract,indent=2)+"\n")
    print(json.dumps(contract,indent=2))


if __name__ == "__main__":
    main()
