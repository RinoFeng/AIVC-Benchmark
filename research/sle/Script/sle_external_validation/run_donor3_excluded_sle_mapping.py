#!/usr/bin/env python3
"""Train an 11-donor Parse reference (excluding Donor3) and map SLE Healthy."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scvi
import seaborn as sns
import torch
import umap
from scvi.train import SemiSupervisedAdversarialTrainingPlan

from evaluate_plot_sle_scarches_mapping import (
    balanced_domain_indices,
    mapping_metrics,
    sample_groups,
)
from scanvi_query_contract_utils import configure_full_adata, save_history


EXCLUDED_DONOR = "Donor3"
QUERY_CONFIG = {
    "name": "bnf_e30_lr1e4",
    "epochs": 30,
    "learning_rate": 1e-4,
    "freeze_batchnorm_encoder": True,
    "freeze_batchnorm_decoder": False,
    "freeze_dropout": True,
    "freeze_expression": True,
    "freeze_decoder_first_layer": True,
    "freeze_classifier": True,
    "transfer_batch": True,
}
CELLTYPE_COLORS = {
    "B Naive": "#4C78A8", "CD14 Mono": "#E45756", "CD16 Mono": "#F2A541",
    "CD4 Memory": "#72B7B2", "CD4 Naive": "#54A24B", "NK": "#B279A2",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-adata", type=Path, required=True)
    parser.add_argument("--sle-query", type=Path, required=True)
    parser.add_argument("--confirmation-summary", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--latent-dim", type=int, default=128)
    parser.add_argument("--scvi-epochs", type=int, default=100)
    parser.add_argument("--scanvi-epochs", type=int, default=30)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--ref-cap-per-donor-type", type=int, default=500)
    parser.add_argument("--query-cap-per-donor-type", type=int, default=100)
    parser.add_argument("--qc-cap-per-type", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    return parser.parse_args()


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def dump_json(path: Path, payload: object) -> None:
    path.write_text(json.dumps(payload, indent=2, default=str) + "\n", encoding="utf-8")


def encode(model: object, data: ad.AnnData, batch_size: int) -> np.ndarray:
    values = np.asarray(
        model.get_latent_representation(adata=data, batch_size=batch_size),
        dtype=np.float32,
    )
    if not np.isfinite(values).all():
        raise ValueError("Non-finite latent values")
    return values


def train_reference(
    full: ad.AnnData,
    outdir: Path,
    args: argparse.Namespace,
    accelerator: str,
    devices: int | str,
) -> tuple[Path, np.ndarray, pd.DataFrame]:
    complete = outdir / "COMPLETE.json"
    model_path = outdir / "reference_model"
    latent_path = outdir / "reference_latent.npy"
    metadata_path = outdir / "reference_metadata.tsv.gz"
    donor = full.obs["donor"].astype(str)
    rows = np.flatnonzero(donor.ne(EXCLUDED_DONOR).to_numpy())
    if complete.exists() and model_path.exists() and latent_path.exists() and metadata_path.exists():
        log("Reuse completed 11-donor reference")
        return model_path, np.load(latent_path, mmap_mode="r"), pd.read_csv(metadata_path, sep="\t")

    outdir.mkdir(parents=True, exist_ok=True)
    train = full[rows].copy()
    train.obs["reference_batch"] = pd.Categorical(train.obs["donor"].astype(str))
    labels = train.obs["cell_type"].astype(str)
    train.obs["scanvi_label"] = pd.Categorical(
        labels, categories=sorted(labels.unique()) + ["Unknown"]
    )
    np.save(outdir / "reference_rows.npy", rows)
    train.obs.reset_index(drop=False).to_csv(metadata_path, sep="\t", index=False)
    scvi.settings.seed = args.seed
    scvi.model.SCVI.setup_anndata(
        train, layer="counts", batch_key="reference_batch", labels_key="scanvi_label"
    )
    log(f"Train 11-donor scVI precursor: n={train.n_obs:,}, genes={train.n_vars:,}")
    vae = scvi.model.SCVI(
        train, n_hidden=256, n_latent=args.latent_dim, n_layers=2,
        dropout_rate=0.1, dispersion="gene", gene_likelihood="nb",
        encode_covariates=True, deeply_inject_covariates=True,
    )
    vae.train(
        max_epochs=args.scvi_epochs, batch_size=args.batch_size,
        accelerator=accelerator, devices=devices, early_stopping=True,
        check_val_every_n_epoch=1,
    )
    vae.save(outdir / "scvi_precursor_model", save_anndata=False, overwrite=True)
    model = scvi.model.SCANVI.from_scvi_model(
        vae, labels_key="scanvi_label", unlabeled_category="Unknown"
    )
    model._training_plan_cls = SemiSupervisedAdversarialTrainingPlan
    log("Train donor-adversarial scANVI reference")
    model.train(
        max_epochs=args.scanvi_epochs, batch_size=args.batch_size,
        accelerator=accelerator, devices=devices, early_stopping=True,
        check_val_every_n_epoch=1,
        plan_config={
            "adversarial_classifier": True,
            "key_adversarial": "batch",
            "scale_adversarial_loss": "auto",
        },
    )
    model.save(model_path, save_anndata=False, overwrite=True)
    save_history(model, outdir / "training_history.csv")
    latent = encode(model, train, args.batch_size)
    np.save(latent_path, latent)
    payload = {
        "status": "complete",
        "analysis_role": "exploratory Donor3-excluded sensitivity reference",
        "excluded_donor": EXCLUDED_DONOR,
        "included_donors": sorted(train.obs["donor"].astype(str).unique()),
        "n_cells": int(train.n_obs),
        "n_genes": int(train.n_vars),
        "latent_dim": args.latent_dim,
        "objective": "donor_adversarial_auto",
        "scvi_epochs": args.scvi_epochs,
        "scanvi_epochs": args.scanvi_epochs,
    }
    dump_json(complete, payload)
    return model_path, latent, pd.read_csv(metadata_path, sep="\t")


def map_query(
    query: ad.AnnData,
    reference_model: Path,
    outdir: Path,
    args: argparse.Namespace,
    accelerator: str,
    devices: int | str,
) -> tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    complete = outdir / "COMPLETE.json"
    before_path = outdir / "sle_latent_before.npy"
    after_path = outdir / "sle_latent_after.npy"
    metadata_path = outdir / "sle_metadata.tsv.gz"
    if complete.exists() and before_path.exists() and after_path.exists() and metadata_path.exists():
        log("Reuse completed SLE mapping")
        return (
            np.load(before_path, mmap_mode="r"),
            np.load(after_path, mmap_mode="r"),
            pd.read_csv(metadata_path, sep="\t"),
        )
    outdir.mkdir(parents=True, exist_ok=True)
    if "counts" not in query.layers:
        query.layers["counts"] = query.X
    healthy_mask = query.obs["analysis_state"].astype(str).eq("Healthy").to_numpy()
    healthy = query[healthy_mask].copy()
    query.obs.reset_index(drop=False).to_csv(metadata_path, sep="\t", index=False)
    reference_arg = str(reference_model)
    log(f"Prepare SLE Healthy-only query: n={healthy.n_obs:,}")
    scvi.model.SCANVI.prepare_query_anndata(healthy, reference_arg, inplace=True)
    adapted_path = outdir / "adapted_query_model"
    if (adapted_path / "model.pt").exists() and before_path.exists():
        log("Resume from saved adapted query model; skip adapter retraining")
        model = scvi.model.SCANVI.load(
            adapted_path, adata=healthy, accelerator=accelerator, device=devices
        )
        before = np.load(before_path, mmap_mode="r")
        log("Encode all SLE cells after resumed Healthy-only adaptation")
        after = encode(model, query, args.batch_size)
        np.save(after_path, after)
        movement = np.linalg.norm(after - before, axis=1)
        dump_json(complete, {
            "status": "complete",
            "query_contract": QUERY_CONFIG,
            "n_all_cells": int(query.n_obs),
            "n_healthy_fit_cells": int(healthy.n_obs),
            "n_disease_held_out": int(query.n_obs - healthy.n_obs),
            "median_l2_movement": float(np.median(movement)),
            "fraction_changed_gt_1e_4": float((movement > 1e-4).mean()),
            "resumed_from_saved_adapter": True,
        })
        return before, after, pd.read_csv(metadata_path, sep="\t")
    model = scvi.model.SCANVI.load_query_data(
        healthy, reference_arg, accelerator=accelerator, device=devices,
        unfrozen=False,
        freeze_dropout=QUERY_CONFIG["freeze_dropout"],
        freeze_expression=QUERY_CONFIG["freeze_expression"],
        freeze_decoder_first_layer=QUERY_CONFIG["freeze_decoder_first_layer"],
        freeze_batchnorm_encoder=QUERY_CONFIG["freeze_batchnorm_encoder"],
        freeze_batchnorm_decoder=QUERY_CONFIG["freeze_batchnorm_decoder"],
        freeze_classifier=QUERY_CONFIG["freeze_classifier"],
        transfer_batch=QUERY_CONFIG["transfer_batch"],
    )
    model.is_trained_ = True
    log("Encode all SLE cells before query adaptation")
    before = encode(model, query, args.batch_size)
    np.save(before_path, before)
    log("Adapt on Healthy only with frozen query contract")
    model.train(
        max_epochs=QUERY_CONFIG["epochs"], batch_size=args.batch_size,
        accelerator=accelerator, devices=devices, early_stopping=False,
        check_val_every_n_epoch=1,
        plan_kwargs={"lr": QUERY_CONFIG["learning_rate"], "weight_decay": 0.0},
    )
    save_history(model, outdir / "query_training_history.csv")
    model.save(adapted_path, save_anndata=False, overwrite=True)
    log("Encode all SLE cells after Healthy-only adaptation")
    after = encode(model, query, args.batch_size)
    np.save(after_path, after)
    movement = np.linalg.norm(after - before, axis=1)
    dump_json(complete, {
        "status": "complete",
        "query_contract": QUERY_CONFIG,
        "n_all_cells": int(query.n_obs),
        "n_healthy_fit_cells": int(healthy.n_obs),
        "n_disease_held_out": int(query.n_obs - healthy.n_obs),
        "median_l2_movement": float(np.median(movement)),
        "fraction_changed_gt_1e_4": float((movement > 1e-4).mean()),
    })
    return before, after, pd.read_csv(metadata_path, sep="\t")


def sampled_domain(
    x: np.ndarray,
    obs: pd.DataFrame,
    cap: int,
    seed: int,
) -> tuple[np.ndarray, pd.DataFrame]:
    indices = sample_groups(obs.reset_index(drop=True), ["donor", "cell_type"], cap, seed)
    return np.asarray(x[indices], dtype=np.float32), obs.iloc[indices].reset_index(drop=True)


def plot_umap(
    ref_x: np.ndarray,
    ref_obs: pd.DataFrame,
    before: np.ndarray,
    after: np.ndarray,
    query_obs: pd.DataFrame,
    outdir: Path,
    cap: int,
    seed: int,
) -> None:
    healthy = query_obs["analysis_state"].astype(str).eq("Healthy").to_numpy()
    q_obs = query_obs.loc[healthy].reset_index(drop=True)
    pre = np.asarray(before[healthy], dtype=np.float32)
    post = np.asarray(after[healthy], dtype=np.float32)
    r_idx, q_idx = balanced_domain_indices(ref_obs, q_obs, cap, seed)
    rx, pre_x, post_x = ref_x[r_idx], pre[q_idx], post[q_idx]
    ro, qo = ref_obs.iloc[r_idx].reset_index(drop=True), q_obs.iloc[q_idx].reset_index(drop=True)
    fit = np.vstack([rx, post_x])
    log(f"Fit fixed UMAP basis: n={len(fit):,}")
    reducer = umap.UMAP(
        n_neighbors=30, min_dist=0.25, metric="cosine", n_components=2,
        random_state=seed, transform_seed=seed, low_memory=True,
    )
    fit_xy = reducer.fit_transform(fit)
    before_xy = np.vstack([fit_xy[:len(rx)], reducer.transform(pre_x)])
    after_xy = fit_xy
    domain = np.r_[np.repeat("Parse PBS", len(rx)), np.repeat("SLE Healthy", len(post_x))]
    celltype = np.r_[ro["cell_type"].astype(str), qo["cell_type"].astype(str)]

    sns.set_theme(style="white", context="talk")
    fig, axes = plt.subplots(2, 2, figsize=(17, 14), constrained_layout=True)
    panels = [
        (before_xy, domain, {"Parse PBS": "#1F4E79", "SLE Healthy": "#D95F59"}, "Before: dataset"),
        (before_xy, celltype, CELLTYPE_COLORS, "Before: cell type"),
        (after_xy, domain, {"Parse PBS": "#1F4E79", "SLE Healthy": "#D95F59"}, "After: dataset"),
        (after_xy, celltype, CELLTYPE_COLORS, "After: cell type"),
    ]
    for ax, (xy, labels, palette, title) in zip(axes.ravel(), panels):
        labels = np.asarray(labels)
        for value in sorted(set(labels)):
            mask = labels == value
            ax.scatter(
                xy[mask, 0], xy[mask, 1], s=3, alpha=0.38,
                color=palette.get(value, "#777777"), label=value,
                linewidths=0, rasterized=True,
            )
        ax.set_title(title, fontsize=18, fontweight="bold")
        ax.set_xticks([]); ax.set_yticks([])
        ax.legend(fontsize=11, markerscale=4, frameon=False, loc="best")
    fig.suptitle(
        "Donor3-excluded scANVI-128: Parse PBS vs SLE Healthy",
        fontsize=22, fontweight="bold",
    )
    fig.savefig(outdir / "donor3_excluded_mapping_umap.png", dpi=220, bbox_inches="tight")
    fig.savefig(outdir / "donor3_excluded_mapping_umap.pdf", bbox_inches="tight")
    plt.close(fig)


def markdown_table(frame: pd.DataFrame) -> str:
    view = frame.copy()
    for column in view.select_dtypes(include="number").columns:
        view[column] = view[column].map(lambda value: f"{value:.4f}")
    lines = [
        "| " + " | ".join(view.columns) + " |",
        "| " + " | ".join(["---"] * len(view.columns)) + " |",
    ]
    lines += ["| " + " | ".join(map(str, row)) + " |" for row in view.itertuples(index=False, name=None)]
    return "\n".join(lines)


def evaluate(
    ref_latent: np.ndarray,
    ref_obs_all: pd.DataFrame,
    before: np.ndarray,
    after: np.ndarray,
    query_obs_all: pd.DataFrame,
    outdir: Path,
    args: argparse.Namespace,
) -> pd.DataFrame:
    outdir.mkdir(parents=True, exist_ok=True)
    ref_mask = ref_obs_all["cytokine"].astype(str).eq("PBS").to_numpy()
    ref_x, ref_obs = sampled_domain(
        np.asarray(ref_latent[ref_mask], dtype=np.float32),
        ref_obs_all.loc[ref_mask].reset_index(drop=True),
        args.ref_cap_per_donor_type, args.seed,
    )
    rows = []
    scopes = [("all_healthy", query_obs_all.index.to_numpy())]
    for cohort in sorted(query_obs_all.loc[
        query_obs_all["analysis_state"].astype(str).eq("Healthy"), "reference_batch"
    ].astype(str).unique()):
        scopes.append((cohort, np.flatnonzero(query_obs_all["reference_batch"].astype(str).eq(cohort).to_numpy())))
    for scope, indices in scopes:
        local_obs = query_obs_all.iloc[indices].reset_index(drop=True)
        local_before = np.asarray(before[indices], dtype=np.float32)
        local_after = np.asarray(after[indices], dtype=np.float32)
        healthy = local_obs["analysis_state"].astype(str).eq("Healthy").to_numpy()
        healthy_indices = np.flatnonzero(healthy)
        sampled = sample_groups(
            local_obs.iloc[healthy_indices].reset_index(drop=True),
            ["donor", "cell_type"], args.query_cap_per_donor_type, args.seed + 1,
        )
        selected = healthy_indices[sampled]
        q_obs = local_obs.iloc[selected].reset_index(drop=True)
        for stage, values in (("before", local_before[selected]), ("after", local_after[selected])):
            metrics = mapping_metrics(
                ref_x, ref_obs, values, q_obs, args.qc_cap_per_type, args.seed
            )
            rows.append({"scope": scope, "stage": stage, **metrics})
            log(f"QC {scope} {stage}: {json.dumps(metrics)}")
    frame = pd.DataFrame(rows)
    frame.to_csv(outdir / "mapping_qc_metrics.tsv", sep="\t", index=False)
    plot_umap(
        ref_x, ref_obs, before, after, query_obs_all, outdir,
        args.qc_cap_per_type, args.seed,
    )
    confirmation = json.loads(args.confirmation_summary.read_text())
    movement = json.loads((outdir.parent / "mapping" / "COMPLETE.json").read_text())
    report = [
        "# 排除 Donor3 后的 SLE scANVI mapping 敏感性分析",
        "",
        "## 结论边界",
        "",
        "本分析是探索性敏感性分支，不替代 12-donor nested CV 的严格 `NO_GO` 主结论。",
        f"补测 Donor2/6/10 后通过 {confirmation['n_passed']}/{confirmation['n_tested']}；"
        f"失败 donor 为 {', '.join(confirmation['failed_donors']) or '无'}。",
        "Donor2 通过全部绝对门槛，但未通过相对于 Donor1/4 验证表现冻结的 geometry 相对门槛。",
        "",
        "## 固定合同",
        "",
        "- Parse reference：排除 Donor3，其余 11 donors；scANVI-128 donor-adversarial objective。",
        "- SLE adapter：仅 Healthy 参与拟合；Managed/Flare/Treated 不参与参数选择或训练。",
        "- query 合同：30 epochs、lr=1e-4、encoder batch norm 冻结。",
        f"- 全体 SLE latent 中位移动：{movement['median_l2_movement']:.6f}。",
        "- QC 抽样：Parse 每 donor×cell type 最多 500，SLE 每 donor×cell type 最多 100；最终每 cell type 每域最多 2,000。",
        "",
        "## Mapping QC",
        "",
        markdown_table(frame),
        "",
        "方向：domain AUROC、domain silhouette、centroid distance 越低越好；cross-domain KNN、label-transfer F1、cell-type purity、centroid cosine 越高越好。",
        "",
        "![UMAP](donor3_excluded_mapping_umap.png)",
        "",
        "## 风险",
        "",
        "即便 UMAP 视觉上更接近，若 domain AUROC 仍接近 1 或跨域 KNN 接近 0，仍说明数据来源高度可区分。"
        "该分支只能回答移除 Donor3 是否改善 mapping，不能证明 mapped SLE latent 已可安全输入 State。",
    ]
    (outdir / "Donor3_excluded_SLE_mapping_report_zh.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    return frame


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    confirmation = json.loads(args.confirmation_summary.read_text())
    protocol = {
        "analysis": "Exploratory Donor3-excluded SLE mapping sensitivity",
        "warning": "The 11-donor branch did not meet the preregistered strict rule because Donor2 failed one relative geometry check.",
        "confirmation_summary": confirmation,
        "excluded_parse_donor": EXCLUDED_DONOR,
        "reference_objective": "donor_adversarial_auto",
        "latent_dim": args.latent_dim,
        "query_contract": QUERY_CONFIG,
        "disease_cells_used_for_training_or_selection": False,
    }
    dump_json(args.outdir / "FROZEN_EXPLORATORY_PROTOCOL.json", protocol)
    accelerator = "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    if accelerator == "auto":
        accelerator = "cpu"
    devices: int | str = int(args.devices) if str(args.devices).isdigit() else args.devices
    log(f"scvi={scvi.__version__} torch={torch.__version__} accelerator={accelerator}")

    parse = ad.read_h5ad(args.parse_adata)
    configure_full_adata(parse)
    model_path, ref_latent, ref_obs = train_reference(
        parse, args.outdir / "reference", args, accelerator, devices
    )
    del parse
    query = ad.read_h5ad(args.sle_query)
    before, after, query_obs = map_query(
        query, model_path, args.outdir / "mapping", args, accelerator, devices
    )
    del query
    evaluate(
        ref_latent, ref_obs, before, after, query_obs,
        args.outdir / "evaluation", args,
    )
    dump_json(args.outdir / "COMPLETE.json", {"status": "complete", **protocol})
    log("ALL COMPLETE")


if __name__ == "__main__":
    main()
