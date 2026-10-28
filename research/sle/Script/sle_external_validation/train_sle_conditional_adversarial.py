#!/usr/bin/env python3
"""Conditionally adversarial scANVI: remove domain signal within each cell type."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scvi
import torch
from scvi import REGISTRY_KEYS
from scvi.module import Classifier
from scvi.train import SemiSupervisedAdversarialTrainingPlan
from torch.nn import functional as F

from train_sle_joint_reference import stratified_sample


class ConditionalBatchAdversarialPlan(SemiSupervisedAdversarialTrainingPlan):
    """Adversarial domain classifier sees cell type; only z can be changed."""

    def __init__(self, module, n_classes, *, scale_adversarial_loss=1.0, **kwargs):
        classifier = Classifier(
            n_input=module.n_latent + module.n_labels, n_hidden=32,
            n_labels=module.n_batch, n_layers=2, logits=True,
        )
        super().__init__(
            module, n_classes, adversarial_classifier=classifier,
            scale_adversarial_loss=scale_adversarial_loss, **kwargs,
        )
        self.n_output_classifier = module.n_batch
        if module.n_batch != 2:
            raise ValueError("This objective requires exactly two domains")

    def training_step(self, batch, batch_idx):
        full = batch[0] if len(batch) == 2 else batch
        self._condition_labels = full[REGISTRY_KEYS.LABELS_KEY].long().flatten()
        return super().training_step(batch, batch_idx)

    def loss_adversarial_classifier(self, z, batch_index, predict_true_class=True):
        labels = F.one_hot(self._condition_labels, num_classes=self.module.n_labels).to(z.dtype)
        logits = self.adversarial_classifier(torch.cat([z, labels], dim=1))
        target = batch_index.long().flatten()
        if not predict_true_class:
            target = 1 - target
        return F.cross_entropy(logits, target)


def sample_balanced_domain_celltype(obs: pd.DataFrame, eligible: np.ndarray, cap: int, seed: int) -> np.ndarray:
    parts = []
    for number, cell_type in enumerate(sorted(obs.loc[eligible, "cell_type"].astype(str).unique())):
        candidates = np.flatnonzero(eligible & obs.cell_type.astype(str).eq(cell_type).to_numpy())
        local = stratified_sample(obs.iloc[candidates], min(cap, len(candidates)), seed + number * 7919)
        parts.append(candidates[local])
    return np.sort(np.concatenate(parts))


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-adata", type=Path, required=True)
    parser.add_argument("--sle-adata", type=Path, required=True)
    parser.add_argument("--scvi-init-model", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--cap-per-domain-celltype", type=int, default=9000)
    parser.add_argument("--adversarial-scale", type=float, required=True)
    parser.add_argument("--scanvi-epochs", type=int, default=30)
    parser.add_argument("--batch-size", type=int, default=1024)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.adversarial_scale <= 0:
        raise ValueError("adversarial scale must be positive")
    args.outdir.mkdir(parents=True, exist_ok=True)
    complete = args.outdir / "COMPLETE.json"
    if complete.exists():
        raise FileExistsError(f"Refusing to overwrite {complete}")
    scvi.settings.seed = args.seed
    if not torch.cuda.is_available():
        raise RuntimeError("GPU required")
    parse = ad.read_h5ad(args.parse_adata)
    sle = ad.read_h5ad(args.sle_adata)
    if not parse.var_names.equals(sle.var_names):
        raise ValueError("Frozen gene order differs")
    cell_types = sorted(set(parse.obs.cell_type.astype(str)) | set(sle.obs.cell_type.astype(str)))
    if len(cell_types) != 6:
        raise ValueError(f"Expected six shared cell types, got {cell_types}")
    for data, domain in ((parse, "Parse"), (sle, "SLE")):
        data.obs["reference_batch"] = pd.Categorical([domain] * data.n_obs, categories=["Parse", "SLE"])
        data.obs["scanvi_label"] = pd.Categorical(data.obs.cell_type.astype(str), categories=cell_types + ["Unknown"])
        data.layers["counts"] = data.X
    p_ok = parse.obs.split.astype(str).eq("train").to_numpy()
    cohort = sle.obs.Processing_Cohort.astype(str).str.removesuffix(".0")
    s_ok = (sle.obs.analysis_state.astype(str).eq("Healthy") & cohort.isin(["1", "2", "3"])).to_numpy()
    pi = sample_balanced_domain_celltype(parse.obs, p_ok, args.cap_per_domain_celltype, args.seed)
    si = sample_balanced_domain_celltype(sle.obs, s_ok, args.cap_per_domain_celltype, args.seed)
    parse.obs.iloc[pi][["donor", "cell_type", "cytokine", "split", "source_row"]].to_csv(
        args.outdir / "parse_fit_selected_cells.tsv.gz", sep="\t")
    sle.obs.iloc[si][["donor", "cell_type", "Processing_Cohort", "analysis_state", "source_row"]].to_csv(
        args.outdir / "sle_fit_selected_cells.tsv.gz", sep="\t")
    fit = ad.concat([parse[pi].copy(), sle[si].copy()], join="inner", merge="same", index_unique="-")
    fit.obs["reference_batch"] = pd.Categorical(fit.obs.reference_batch.astype(str), categories=["Parse", "SLE"])
    fit.obs["scanvi_label"] = pd.Categorical(fit.obs.scanvi_label.astype(str), categories=cell_types + ["Unknown"])
    fit.layers["counts"] = fit.X
    log(f"Balanced fit: Parse={len(pi):,}, SLE={len(si):,}, SLE donors={sle.obs.iloc[si].donor.nunique()}")
    log(f"Load pre-trained 6k scVI from {args.scvi_init_model}")
    vae = scvi.model.SCVI.load(str(args.scvi_init_model), adata=fit, accelerator="gpu", device=1)
    scanvi = scvi.model.SCANVI.from_scvi_model(vae, labels_key="scanvi_label", unlabeled_category="Unknown")
    scanvi._training_plan_cls = ConditionalBatchAdversarialPlan
    log(f"Train conditional domain-adversarial scANVI: scale={args.adversarial_scale}")
    scanvi.train(
        max_epochs=args.scanvi_epochs, batch_size=args.batch_size, accelerator="gpu", devices=1,
        check_val_every_n_epoch=1, early_stopping=True,
        plan_kwargs={"scale_adversarial_loss": args.adversarial_scale},
    )
    scanvi.save(args.outdir / "scanvi_model", save_anndata=False, overwrite=True)
    log("Encode all Parse cells")
    np.save(args.outdir / "parse_latent_scanvi.npy", np.asarray(
        scanvi.get_latent_representation(adata=parse, batch_size=args.batch_size), dtype=np.float32))
    parse.obs[["split", "donor", "cell_type", "cytokine", "source_row"]].to_csv(
        args.outdir / "parse_metadata.tsv.gz", sep="\t")
    log("Encode SLE C1-C4 Healthy only")
    healthy = sle[sle.obs.analysis_state.astype(str).eq("Healthy").to_numpy()].copy()
    np.save(args.outdir / "sle_healthy_latent_scanvi.npy", np.asarray(
        scanvi.get_latent_representation(adata=healthy, batch_size=args.batch_size), dtype=np.float32))
    healthy.obs[["donor", "cell_type", "Processing_Cohort", "analysis_state", "source_row"]].to_csv(
        args.outdir / "sle_healthy_metadata.tsv.gz", sep="\t")
    manifest = {
        "contract": "Balanced Parse train-donor all cytokines + SLE C1-C3 Healthy; no held-out Parse, C4 or disease in training",
        "objective": "scANVI NB/ELBO + cell-type classification + cell-type-conditional domain adversary",
        "adversarial_scale": args.adversarial_scale,
        "cap_per_domain_celltype": args.cap_per_domain_celltype,
        "n_parse_fit": len(pi), "n_sle_fit": len(si),
        "n_sle_fit_donors": int(sle.obs.iloc[si].donor.nunique()),
        "gene_count": int(parse.n_vars), "seed": args.seed,
        "scanvi_epochs_requested": args.scanvi_epochs, "scvi_init_model": str(args.scvi_init_model),
        "scvi_version": scvi.__version__, "torch_version": torch.__version__,
    }
    complete.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    log(f"COMPLETE: {complete}")


if __name__ == "__main__":
    main()
