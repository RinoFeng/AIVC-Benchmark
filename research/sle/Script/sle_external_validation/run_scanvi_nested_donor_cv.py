#!/usr/bin/env python3
"""Nested donor CV for standard and donor-adversarial Parse scANVI references."""

from __future__ import annotations

import argparse
import gc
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
import scvi
import seaborn as sns
import torch
from scvi.train import SemiSupervisedAdversarialTrainingPlan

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


FOLDS = [
    {
        "fold": "fold1",
        "train": ["Donor3", "Donor4", "Donor6", "Donor7", "Donor8", "Donor10", "Donor11", "Donor12"],
        "validation": "Donor2",
        "test": ["Donor1", "Donor5", "Donor9"],
    },
    {
        "fold": "fold2",
        "train": ["Donor1", "Donor4", "Donor5", "Donor7", "Donor8", "Donor9", "Donor11", "Donor12"],
        "validation": "Donor3",
        "test": ["Donor2", "Donor6", "Donor10"],
    },
    {
        "fold": "fold3",
        "train": ["Donor1", "Donor2", "Donor5", "Donor6", "Donor8", "Donor9", "Donor10", "Donor12"],
        "validation": "Donor4",
        "test": ["Donor3", "Donor7", "Donor11"],
    },
    {
        "fold": "fold4",
        "train": ["Donor2", "Donor3", "Donor5", "Donor6", "Donor7", "Donor9", "Donor10", "Donor11"],
        "validation": "Donor1",
        "test": ["Donor4", "Donor8", "Donor12"],
    },
]

OBJECTIVES = {
    "standard": {"adversarial_classifier": False, "scale_adversarial_loss": None},
    "donor_adversarial_auto": {
        "adversarial_classifier": True,
        "scale_adversarial_loss": "auto",
    },
}

QUERY_GRID = [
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


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--latent-dim", type=int, default=128)
    parser.add_argument("--scvi-epochs", type=int, default=100)
    parser.add_argument("--scanvi-epochs", type=int, default=30)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--min-group-cells", type=int, default=16)
    parser.add_argument("--control", default="PBS")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def json_dump(path: Path, payload: object) -> None:
    path.write_text(json.dumps(payload, indent=2, default=str) + "\n", encoding="utf-8")


def query_config(config: dict[str, object], control: str) -> dict[str, object]:
    return {
        **config,
        "control": control,
        "freeze_dropout": True,
        "freeze_batchnorm_decoder": False,
        "freeze_expression": True,
        "freeze_decoder_first_layer": True,
        "freeze_classifier": True,
        "transfer_batch": True,
    }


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


def prepare_fold(full: ad.AnnData, fold: dict[str, object]) -> tuple[np.ndarray, ad.AnnData]:
    donor = full.obs["donor"].astype(str)
    split = np.full(full.n_obs, "excluded", dtype=object)
    split[donor.isin(fold["train"]).to_numpy()] = "train"
    split[donor.eq(str(fold["validation"])).to_numpy()] = "validation"
    split[donor.isin(fold["test"]).to_numpy()] = "test"
    full.obs["split"] = pd.Categorical(split, categories=["train", "validation", "test", "excluded"])
    train_rows = np.flatnonzero(split == "train")
    train = full[train_rows].copy()
    train.obs["reference_batch"] = pd.Categorical(train.obs["donor"].astype(str))
    labels = train.obs["cell_type"].astype(str)
    train.obs["scanvi_label"] = pd.Categorical(
        labels, categories=sorted(full.obs["cell_type"].astype(str).unique()) + ["Unknown"]
    )
    return train_rows, train


def train_reference(
    train: ad.AnnData,
    train_rows: np.ndarray,
    objective: str,
    run_dir: Path,
    args: argparse.Namespace,
    accelerator: str,
    devices: int | str,
) -> tuple[Path, np.ndarray]:
    complete = run_dir / "COMPLETE.json"
    latent_path = run_dir / "reference_train_latent.npy"
    rows_path = run_dir / "train_rows.npy"
    model_path = run_dir / "reference_model"
    if complete.exists() and latent_path.exists() and rows_path.exists():
        saved_rows = np.load(rows_path)
        if not np.array_equal(saved_rows, train_rows):
            raise RuntimeError(f"Train rows changed for {run_dir}")
        log(f"Reuse completed reference: {run_dir.name}")
        return model_path, np.load(latent_path)

    run_dir.mkdir(parents=True, exist_ok=True)
    np.save(rows_path, train_rows)
    scvi.settings.seed = args.seed
    scvi.model.SCVI.setup_anndata(
        train, layer="counts", batch_key="reference_batch", labels_key="scanvi_label"
    )
    started = time.time()
    precursor_path = run_dir / "scvi_precursor_model"
    if (precursor_path / "model.pt").exists():
        log(f"Reuse scVI precursor: {run_dir.parent.name}/{objective}")
        vae = scvi.model.SCVI.load(
            precursor_path, adata=train, accelerator=accelerator, device=devices
        )
    else:
        vae = scvi.model.SCVI(
            train,
            n_hidden=256,
            n_latent=args.latent_dim,
            n_layers=2,
            dropout_rate=0.1,
            dispersion="gene",
            gene_likelihood="nb",
            encode_covariates=True,
            deeply_inject_covariates=True,
        )
        log(f"Train {run_dir.parent.name}/{objective}: scVI precursor")
        vae.train(
            max_epochs=args.scvi_epochs,
            batch_size=args.batch_size,
            accelerator=accelerator,
            devices=devices,
            early_stopping=True,
            check_val_every_n_epoch=1,
        )
        vae.save(precursor_path, save_anndata=False, overwrite=True)
    model = scvi.model.SCANVI.from_scvi_model(
        vae, labels_key="scanvi_label", unlabeled_category="Unknown"
    )
    objective_config = OBJECTIVES[objective]
    plan_config: dict[str, object] = {}
    if bool(objective_config["adversarial_classifier"]):
        # SCANVI.train does not activate this plan itself in scvi-tools 1.5.1.
        model._training_plan_cls = SemiSupervisedAdversarialTrainingPlan
        plan_config = {
            "adversarial_classifier": True,
            "key_adversarial": "batch",
            "scale_adversarial_loss": objective_config["scale_adversarial_loss"],
        }
    log(
        f"Train {run_dir.parent.name}/{objective}: scANVI "
        f"adversarial={objective_config['adversarial_classifier']}"
    )
    model.train(
        max_epochs=args.scanvi_epochs,
        batch_size=args.batch_size,
        accelerator=accelerator,
        devices=devices,
        early_stopping=True,
        check_val_every_n_epoch=1,
        plan_config=plan_config,
    )
    model.save(model_path, save_anndata=False, overwrite=True)
    save_history(model, run_dir / "training_history.csv")
    latent = np.asarray(
        model.get_latent_representation(adata=train, batch_size=args.batch_size),
        dtype=np.float32,
    )
    if not np.isfinite(latent).all():
        raise ValueError(f"Non-finite reference latent: {run_dir}")
    np.save(latent_path, latent)
    json_dump(
        complete,
        {
            "objective": objective,
            "adversarial_classifier": objective_config["adversarial_classifier"],
            "scale_adversarial_loss": objective_config["scale_adversarial_loss"],
            "n_train": train.n_obs,
            "n_genes": train.n_vars,
            "donors": sorted(train.obs["donor"].astype(str).unique()),
            "latent_dim": args.latent_dim,
            "scvi_epochs": args.scvi_epochs,
            "scanvi_epochs": args.scanvi_epochs,
            "elapsed_seconds": time.time() - started,
        },
    )
    del model, vae
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return model_path, latent


def evaluate_validation_grid(
    full: ad.AnnData,
    fold: dict[str, object],
    train_rows: np.ndarray,
    references: dict[str, tuple[Path, np.ndarray]],
    fold_dir: Path,
    args: argparse.Namespace,
    accelerator: str,
    devices: int | str,
) -> pd.DataFrame:
    metrics_path = fold_dir / "inner_validation_grid.tsv"
    if metrics_path.exists():
        log(f"Reuse inner grid: {metrics_path}")
        return pd.read_csv(metrics_path, sep="\t")
    donor = str(fold["validation"])
    query_rows = np.flatnonzero(full.obs["donor"].astype(str).eq(donor).to_numpy())
    rows: list[dict[str, object]] = []
    for objective, (reference_model, train_latent) in references.items():
        placeholder = np.zeros((len(query_rows), train_latent.shape[1]), dtype=np.float32)
        subset, obs, _ = build_evaluation_subset(
            full, train_rows, query_rows, train_latent, placeholder
        )
        groups, delta_meta, gene_delta = build_gene_response(
            subset, obs, args.control, args.min_group_cells
        )
        for config in QUERY_GRID:
            run_config = query_config(config, args.control)
            log(f"INNER {fold['fold']} {objective} {donor} {config['name']}")
            donor_rows, before, after, model, elapsed = run_query_contract(
                full,
                donor,
                reference_model,
                run_config,
                args.batch_size,
                accelerator,
                devices,
                args.seed,
            )
            if not np.array_equal(query_rows, donor_rows):
                raise RuntimeError("Validation donor row order changed")
            _, _, latent = build_evaluation_subset(
                full, train_rows, query_rows, train_latent, after
            )
            result = evaluate_contract(
                subset,
                obs,
                latent,
                donor,
                f"{objective}:{config['name']}",
                groups,
                delta_meta,
                gene_delta,
                args.control,
                args.min_group_cells,
                args.seed,
            )
            movement = np.linalg.norm(after - before, axis=1)
            result.update(
                {
                    "fold": fold["fold"],
                    "objective": objective,
                    "config": config["name"],
                    "epochs": config["epochs"],
                    "learning_rate": config["learning_rate"],
                    "freeze_batchnorm_encoder": config["freeze_batchnorm_encoder"],
                    "median_l2_movement": float(np.median(movement)),
                    "fraction_changed_gt_1e_4": float((movement > 1e-4).mean()),
                    "elapsed_seconds": elapsed,
                }
            )
            checks = validation_checks(result)
            result["n_checks"] = len(checks)
            result["n_pass"] = int(sum(checks.values()))
            result["passed"] = bool(all(checks.values()))
            result["failed_checks"] = ",".join(k for k, passed in checks.items() if not passed)
            result["response_score"] = response_score(result)
            rows.append(result)
            clear_model(model)
    metrics = pd.DataFrame(rows)
    metrics.to_csv(metrics_path, sep="\t", index=False)
    return metrics


def select_inner_contract(metrics: pd.DataFrame) -> pd.Series | None:
    eligible = metrics.loc[metrics["passed"].astype(bool)].copy()
    if eligible.empty:
        return None
    # Pre-registered lexicographic rule. All outer donors remain unread here.
    eligible = eligible.sort_values(
        ["domain_auroc_cell_diagnostic", "cross_domain_knn_fraction", "response_score", "epochs", "objective"],
        ascending=[True, False, False, True, True],
    )
    return eligible.iloc[0]


def freeze_contract(
    fold: dict[str, object], metrics: pd.DataFrame, fold_dir: Path
) -> dict[str, object]:
    path = fold_dir / "FROZEN_INNER_CONTRACT.json"
    if path.exists():
        return json.loads(path.read_text())
    selected = select_inner_contract(metrics)
    if selected is None:
        payload = {
            "status": "blocked_no_inner_contract_passed",
            "fold": fold["fold"],
            "validation_donor": fold["validation"],
            "outer_test_donors_unread": fold["test"],
        }
    else:
        config = next(item for item in QUERY_GRID if item["name"] == selected["config"])
        payload = {
            "status": "frozen",
            "frozen_at": time.strftime("%F %T %z"),
            "fold": fold["fold"],
            "train_donors": fold["train"],
            "validation_donor": fold["validation"],
            "outer_test_donors_unread": fold["test"],
            "selected_objective": selected["objective"],
            "selected_query_config": config,
            "selected_validation_metrics": selected.to_dict(),
            "selection_rule": (
                "Pass all inner floors; then minimize domain AUROC, maximize cross-domain KNN "
                "and response score, prefer fewer query epochs, then objective name."
            ),
        }
    json_dump(path, payload)
    log(f"FROZEN {fold['fold']}: {payload['status']} objective={payload.get('selected_objective')}")
    return payload


def evaluate_outer_donor(
    full: ad.AnnData,
    donor: str,
    fold: dict[str, object],
    train_rows: np.ndarray,
    reference_model: Path,
    train_latent: np.ndarray,
    contract: dict[str, object],
    fold_dir: Path,
    args: argparse.Namespace,
    accelerator: str,
    devices: int | str,
) -> dict[str, object]:
    donor_dir = fold_dir / "outer_test" / donor
    donor_dir.mkdir(parents=True, exist_ok=True)
    result_path = donor_dir / "result.json"
    if result_path.exists():
        log(f"Reuse outer result: {fold['fold']} {donor}")
        return json.loads(result_path.read_text())
    config = query_config(contract["selected_query_config"], args.control)
    log(
        f"OUTER {fold['fold']} {donor} objective={contract['selected_objective']} "
        f"query={config['name']}"
    )
    query_rows, before, after, model, elapsed = run_query_contract(
        full,
        donor,
        reference_model,
        config,
        args.batch_size,
        accelerator,
        devices,
        args.seed,
    )
    subset, obs, latent = build_evaluation_subset(
        full, train_rows, query_rows, train_latent, after
    )
    groups, delta_meta, gene_delta = build_gene_response(
        subset, obs, args.control, args.min_group_cells
    )
    result = evaluate_contract(
        subset,
        obs,
        latent,
        donor,
        f"outer:{contract['selected_objective']}:{config['name']}",
        groups,
        delta_meta,
        gene_delta,
        args.control,
        args.min_group_cells,
        args.seed,
    )
    movement = np.linalg.norm(after - before, axis=1)
    result.update(
        {
            "fold": fold["fold"],
            "donor": donor,
            "objective": contract["selected_objective"],
            "config": config["name"],
            "median_l2_movement": float(np.median(movement)),
            "fraction_changed_gt_1e_4": float((movement > 1e-4).mean()),
            "elapsed_seconds": elapsed,
        }
    )
    checks = confirmation_checks(result, contract["selected_validation_metrics"])
    result["n_checks"] = len(checks)
    result["n_pass"] = int(sum(checks.values()))
    result["passed"] = bool(all(checks.values()))
    result["failed_checks"] = ",".join(k for k, passed in checks.items() if not passed)
    result["check_details"] = checks
    np.save(donor_dir / "latent_after.npy", after)
    save_history(model, donor_dir / "query_training_history.csv")
    json_dump(result_path, result)
    clear_model(model)
    return result


def plot_results(metrics: pd.DataFrame, outdir: Path) -> None:
    sns.set_theme(style="whitegrid", context="talk")
    panels = [
        ("domain_auroc_cell_diagnostic", "Domain AUROC", 0.99, "max"),
        ("cross_domain_knn_fraction", "Cross-domain KNN", 0.01, "min"),
        ("cell_type_knn_purity", "Cell-type purity", 0.80, "min"),
        ("parse_to_query_label_macro_f1", "Label-transfer F1", 0.80, "min"),
        ("top5_accuracy", "Cytokine Top-5", 0.20, "min"),
        ("mrr", "Cytokine MRR", 0.15, "min"),
        ("geometry_spearman", "Response geometry", 0.70, "min"),
        ("effect_norm_spearman", "Effect norm", 0.75, "min"),
    ]
    order = [f"Donor{i}" for i in range(1, 13)]
    fig, axes = plt.subplots(2, 4, figsize=(25, 12), constrained_layout=True)
    for ax, (metric, title, threshold, _) in zip(axes.flat, panels):
        sns.barplot(
            data=metrics,
            x="donor",
            y=metric,
            hue="objective",
            order=order,
            dodge=False,
            palette={"standard": "#52789C", "donor_adversarial_auto": "#C66B3D"},
            ax=ax,
        )
        ax.axhline(threshold, color="black", linestyle="--", linewidth=1.3)
        ax.set_title(title, fontweight="bold")
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=60, labelsize=10)
        if ax is not axes[0, 0] and ax.legend_ is not None:
            ax.legend_.remove()
    axes[0, 0].legend(fontsize=9, title="Inner-selected objective")
    fig.suptitle("Nested donor CV: frozen outer-donor confirmation", fontweight="bold")
    fig.savefig(outdir / "01_nested_cv_outer_metrics.png", dpi=220)
    plt.close(fig)

    checks = [
        "domain_auroc", "cross_domain_knn", "celltype_purity", "label_f1",
        "centroid_cosine", "top5", "mrr", "geometry", "effect_norm",
        "response_celltype_f1",
    ]
    matrix = pd.DataFrame(
        [{key: bool(row["check_details"].get(key, False)) for key in checks} for row in metrics.to_dict("records")],
        index=metrics["donor"],
    )
    fig, ax = plt.subplots(figsize=(15, 7), constrained_layout=True)
    sns.heatmap(matrix.astype(int), vmin=0, vmax=1, cmap=["#C84C3A", "#4C8A68"],
                annot=True, fmt="d", cbar=False, linewidths=0.7, ax=ax)
    ax.set_title("Outer-donor gate matrix (1=pass, 0=fail)", fontweight="bold")
    ax.set_xlabel("Gate")
    ax.set_ylabel("Held-out donor")
    fig.savefig(outdir / "02_nested_cv_outer_gate_matrix.png", dpi=220)
    plt.close(fig)


def finalize(outdir: Path, outer: list[dict[str, object]], folds: list[dict[str, object]]) -> None:
    metrics = pd.DataFrame(outer)
    metrics = metrics.sort_values("donor", key=lambda s: s.str.extract(r"(\d+)")[0].astype(int))
    metrics.to_csv(outdir / "outer_donor_metrics.tsv", sep="\t", index=False)
    plot_results(metrics, outdir)
    pass_rate = float(metrics["passed"].astype(bool).mean())
    fold_pass = metrics.groupby("fold")["passed"].agg(["sum", "count"])
    objective_counts = metrics.groupby("fold")["objective"].first().value_counts().to_dict()
    expected_donors = {f"Donor{i}" for i in range(1, 13)}
    observed_donors = set(metrics["donor"].astype(str))
    not_tested = sorted(
        expected_donors - observed_donors,
        key=lambda value: int(value.replace("Donor", "")),
    )
    blocked_folds = [
        str(fold["fold"])
        for fold in folds
        if json.loads((outdir / str(fold["fold"]) / "FROZEN_INNER_CONTRACT.json").read_text())["status"]
        != "frozen"
    ]
    decision = (
        "GO"
        if len(metrics) == 12 and bool(metrics["passed"].astype(bool).all()) and not blocked_folds
        else "NO_GO"
    )
    summary = {
        "status": "complete",
        "decision": decision,
        "sle_mapping_authorized": decision == "GO",
        "n_outer_donors": int(len(metrics)),
        "n_outer_pass": int(metrics["passed"].astype(bool).sum()),
        "outer_pass_fraction": pass_rate,
        "fold_pass_counts": fold_pass.reset_index().to_dict("records"),
        "selected_objective_fold_counts": objective_counts,
        "failed_donors": metrics.loc[~metrics["passed"].astype(bool), "donor"].tolist(),
        "outer_donors_not_tested_due_to_blocked_inner_fold": not_tested,
        "blocked_inner_folds": blocked_folds,
        "independence_caveat": (
            "本轮运行前已冻结 fold 协议，但这些 Parse donors 在更早的探索分析中已被查看；"
            "因此这是 nested 稳定性估计，不是完全未接触样本上的首次检验。"
        ),
    }
    json_dump(outdir / "FINAL_SUMMARY.json", summary)
    inner_rows = []
    for fold in folds:
        grid = pd.read_csv(outdir / str(fold["fold"]) / "inner_validation_grid.tsv", sep="\t")
        frozen = json.loads(
            (outdir / str(fold["fold"]) / "FROZEN_INNER_CONTRACT.json").read_text()
        )
        for objective, group in grid.groupby("objective"):
            best = group.sort_values(
                ["n_pass", "domain_auroc_cell_diagnostic", "cross_domain_knn_fraction"],
                ascending=[False, True, False],
            ).iloc[0]
            inner_rows.append(
                {
                    "fold": fold["fold"],
                    "validation_donor": fold["validation"],
                    "objective": objective,
                    "best_query": best["config"],
                    "checks_passed": f"{int(best['n_pass'])}/10",
                    "failed_checks": best["failed_checks"],
                    "domain_auroc": best["domain_auroc_cell_diagnostic"],
                    "cross_domain_knn": best["cross_domain_knn_fraction"],
                    "top5": best["top5_accuracy"],
                    "geometry": best["geometry_spearman"],
                    "fold_status": frozen["status"],
                    "fold_selected": objective == frozen.get("selected_objective"),
                }
            )
    inner_summary = pd.DataFrame(inner_rows)
    inner_summary.to_csv(outdir / "inner_objective_best_by_fold.tsv", sep="\t", index=False)
    metric_summary = metrics[[
        "domain_auroc_cell_diagnostic", "cross_domain_knn_fraction",
        "cell_type_knn_purity", "parse_to_query_label_macro_f1", "top5_accuracy",
        "mrr", "geometry_spearman", "effect_norm_spearman",
    ]].agg(["median", "min", "max"]).T.reset_index().rename(columns={"index": "metric"})
    metric_summary.to_csv(outdir / "outer_metric_summary.tsv", sep="\t", index=False)
    columns = [
        "fold", "donor", "objective", "config", "domain_auroc_cell_diagnostic",
        "cross_domain_knn_fraction", "cell_type_knn_purity",
        "parse_to_query_label_macro_f1", "top5_accuracy", "mrr",
        "geometry_spearman", "effect_norm_spearman", "passed", "failed_checks",
    ]
    report = [
        "# Parse scANVI donor-robust objective 与 nested donor CV", "",
        f"- 最终判定：**{decision}**",
        f"- 外层 donor：`{len(metrics)}`；通过：`{summary['n_outer_pass']}`；通过率：`{pass_rate:.1%}`",
        f"- 外层失败 donor：`{', '.join(summary['failed_donors']) or '无'}`",
        f"- 因内层无合格合同而未读取的外层 donor：`{', '.join(not_tested) or '无'}`",
        f"- 内层 blocked folds：`{', '.join(blocked_folds) or '无'}`",
        f"- fold 选择的 objective：`{objective_counts}`", "",
        "## 设计", "",
        "每个 fold 使用 8 个 donor 训练 reference、1 个 donor 选择 objective/query 合同、3 个 donor 仅作一次冻结确认。",
        "内层候选包含普通 scANVI 和以 donor batch 为目标的 adversarial scANVI；后者尝试降低技术 donor 可识别性，",
        "但仍必须通过 cell-type、cytokine retrieval、response geometry 和 effect-norm 保留门槛。", "",
        "## 外层结果", "", markdown_table(metrics[columns]), "",
        "![outer metrics](01_nested_cv_outer_metrics.png)", "",
        "![gate matrix](02_nested_cv_outer_gate_matrix.png)", "",
        "## 内层 objective 比较", "",
        markdown_table(inner_summary[[
            "fold", "validation_donor", "objective", "best_query", "checks_passed",
            "failed_checks", "domain_auroc", "cross_domain_knn", "top5", "geometry",
            "fold_status", "fold_selected",
        ]]), "",
        "3 个未阻断 fold 都由 donor-adversarial objective 以词典序规则胜出，但差异很小；普通 scANVI 在这 3 个 fold",
        "同样通过 10/10 gate。因此结果只支持‘对抗 objective 有轻微选择优势’，不支持‘显著优于普通 scANVI’。", "",
        "## 跨 donor 数值范围", "", markdown_table(metric_summary), "",
        "## 判读", "",
        "- 9 个实际读取的外层 donor 中 8 个通过，但这不是 12-donor 通过率；Donor2/6/10 因 fold2 内层已阻断而按协议未读。",
        "- Donor3 在 fold2 作为内层 donor 时，最佳 standard 合同通过 9/10，仅 domain AUROC 失败（0.9966 > 0.98）；",
        "  donor-adversarial 最佳合同通过 8/10，另有 Top-5 失败。",
        "- Donor3 在 fold3 又作为外层 donor 失败：cross-domain KNN=0.114，低于冻结的验证相对阈值",
        "  0.5 × 0.265=0.133，尽管高于绝对底线 0.01。这说明 Donor3 是重复出现的难 donor。",
        "- 只有 12/12 外层 donor 全部通过，才授权进入 SLE Healthy-only mapping；本轮维持 NO-GO。",
        "  当前模型可作为敏感性分支，但不能把 SLE 排名描述为已验证预测。", "",
        "## 独立性边界", "", summary["independence_caveat"], "",
        "## 文件", "",
        "- `nested_cv_contract.json`：运行前冻结的 folds、候选 objective、query 网格与 gate。",
        "- `fold*/FROZEN_INNER_CONTRACT.json`：每个 fold 在读取外层 donor 前冻结的选择。",
        "- `outer_donor_metrics.tsv`：内层合同获准后实际读取的 9 个外层 donor 确认结果；blocked fold 的 3 个 donor 未读取。",
        "- `FINAL_SUMMARY.json`：机器可读最终判定。",
    ]
    (outdir / "Parse_scANVI_nested_donor_CV_donor_robust_report_zh.md").write_text(
        "\n".join(report) + "\n", encoding="utf-8"
    )


def main() -> None:
    args = parse_args()
    os.environ.setdefault("PYTHONHASHSEED", str(args.seed))
    args.outdir.mkdir(parents=True, exist_ok=True)
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        raise RuntimeError("GPU requested but unavailable")
    accelerator = "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    devices: int | str = int(args.devices) if args.devices.isdigit() else args.devices
    contract_path = args.outdir / "nested_cv_contract.json"
    protocol = {
        "created_at": time.strftime("%F %T %z"),
        "input_adata": str(args.adata),
        "input_sha256": sha256(args.adata),
        "folds": FOLDS,
        "objectives": OBJECTIVES,
        "query_grid": QUERY_GRID,
        "validation_floors": VALIDATION_FLOORS,
        "outer_confirmation_rule": "Validation-relative confirmation_checks frozen in source before run.",
        "authorization_rule": "GO only if all 12 outer donors pass all confirmation checks.",
        "latent_dim": args.latent_dim,
        "scvi_epochs": args.scvi_epochs,
        "scanvi_epochs": args.scanvi_epochs,
        "seed": args.seed,
    }
    if contract_path.exists():
        existing = json.loads(contract_path.read_text())
        comparable = {k: existing[k] for k in protocol if k != "created_at"}
        # Compare the JSON representation so tuples in Python match lists read from JSON.
        current = json.loads(json.dumps(
            {k: protocol[k] for k in protocol if k != "created_at"}
        ))
        if comparable != current:
            raise RuntimeError("Existing nested_cv_contract.json differs from current protocol")
    else:
        json_dump(contract_path, protocol)
    log(f"Protocol frozen: {contract_path}")
    log(f"scvi={scvi.__version__} torch={torch.__version__} CUDA={torch.cuda.is_available()}")
    full = ad.read_h5ad(args.adata)
    configure_full_adata(full)
    donors = sorted(full.obs["donor"].astype(str).unique())
    expected = [f"Donor{i}" for i in range(1, 13)]
    if sorted(donors, key=lambda x: int(x.replace("Donor", ""))) != expected:
        raise ValueError(f"Unexpected donors: {donors}")

    outer: list[dict[str, object]] = []
    for fold in FOLDS:
        fold_dir = args.outdir / str(fold["fold"])
        fold_dir.mkdir(parents=True, exist_ok=True)
        log(f"START {fold['fold']} train={fold['train']} val={fold['validation']} test={fold['test']}")
        train_rows, train = prepare_fold(full, fold)
        references: dict[str, tuple[Path, np.ndarray]] = {}
        for objective in OBJECTIVES:
            ref_dir = fold_dir / "references" / objective
            references[objective] = train_reference(
                train, train_rows, objective, ref_dir, args, accelerator, devices
            )
        metrics = evaluate_validation_grid(
            full, fold, train_rows, references, fold_dir, args, accelerator, devices
        )
        contract = freeze_contract(fold, metrics, fold_dir)
        if contract["status"] != "frozen":
            json_dump(
                fold_dir / "FOLD_COMPLETE.json",
                {
                    "fold": fold["fold"],
                    "status": "blocked_no_inner_contract_passed",
                    "validation_donor": fold["validation"],
                    "outer_test_donors_not_read": fold["test"],
                },
            )
            log(
                f"BLOCKED {fold['fold']}: no inner contract passed; "
                f"outer donors remain unread: {fold['test']}"
            )
            del train
            gc.collect()
            continue
        objective = str(contract["selected_objective"])
        reference_model, train_latent = references[objective]
        for donor in fold["test"]:
            outer.append(
                evaluate_outer_donor(
                    full,
                    str(donor),
                    fold,
                    train_rows,
                    reference_model,
                    train_latent,
                    contract,
                    fold_dir,
                    args,
                    accelerator,
                    devices,
                )
            )
        json_dump(fold_dir / "FOLD_COMPLETE.json", {"fold": fold["fold"], "n_outer": 3})
        del train
        gc.collect()
        log(f"COMPLETE {fold['fold']}")
    finalize(args.outdir, outer, FOLDS)
    log(f"ALL COMPLETE: {args.outdir / 'FINAL_SUMMARY.json'}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
