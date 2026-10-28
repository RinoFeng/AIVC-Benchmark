#!/usr/bin/env python3
"""Fit a control-only Parse/SLE joint reference and encode held-out cells."""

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


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def stratified_sample(obs: pd.DataFrame, target: int, seed: int) -> np.ndarray:
    """Allocate samples proportionally while retaining every donor/cell-type stratum."""
    groups = obs.groupby(["donor", "cell_type"], observed=True, sort=True).indices
    if target < len(groups):
        raise ValueError("target is smaller than the number of donor/cell-type strata")
    keys = list(groups)
    sizes = np.asarray([len(groups[key]) for key in keys])
    raw = sizes * min(target, len(obs)) / len(obs)
    quotas = np.maximum(1, np.floor(raw).astype(int))
    quotas = np.minimum(quotas, sizes)
    while quotas.sum() < min(target, len(obs)):
        eligible = np.flatnonzero(quotas < sizes)
        scores = raw[eligible] - quotas[eligible]
        quotas[eligible[np.argmax(scores)]] += 1
    while quotas.sum() > min(target, len(obs)):
        eligible = np.flatnonzero(quotas > 1)
        scores = quotas[eligible] - raw[eligible]
        quotas[eligible[np.argmax(scores)]] -= 1
    rng = np.random.default_rng(seed)
    return np.sort(np.concatenate([
        rng.choice(groups[key], int(n), replace=False) for key, n in zip(keys, quotas)
    ]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-adata", type=Path, required=True)
    parser.add_argument("--sle-adata", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--sle-to-parse-ratio", type=float, default=3.0)
    parser.add_argument("--parse-fit", choices=("pbs", "all"), default="pbs")
    parser.add_argument("--latent-dim", type=int, default=128)
    parser.add_argument("--scvi-epochs", type=int, default=100)
    parser.add_argument("--scanvi-epochs", type=int, default=30)
    parser.add_argument("--batch-size", type=int, default=1024)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.sle_to_parse_ratio <= 0:
        raise ValueError("--sle-to-parse-ratio must be positive")
    args.outdir.mkdir(parents=True, exist_ok=True)
    complete = args.outdir / "COMPLETE.json"
    if complete.exists():
        raise FileExistsError(f"Existing completed run; refusing to overwrite: {complete}")
    scvi.settings.seed = args.seed
    if not torch.cuda.is_available():
        raise RuntimeError("GPU required for joint-reference training")

    log("Read frozen 6k-gene Parse and SLE datasets")
    parse = ad.read_h5ad(args.parse_adata)
    sle = ad.read_h5ad(args.sle_adata)
    if not parse.var_names.equals(sle.var_names):
        raise ValueError("Parse/SLE gene names or order differ")
    parse.obs["reference_batch"] = pd.Categorical(["Parse"] * parse.n_obs, categories=["Parse", "SLE"])
    sle.obs["reference_batch"] = pd.Categorical(["SLE"] * sle.n_obs, categories=["Parse", "SLE"])
    cell_types = sorted(set(parse.obs.cell_type.astype(str)) | set(sle.obs.cell_type.astype(str)))
    if len(cell_types) != 6:
        raise ValueError(f"Expected the six shared cell types, got {cell_types}")
    for data in (parse, sle):
        data.obs["scanvi_label"] = pd.Categorical(data.obs.cell_type.astype(str), categories=cell_types + ["Unknown"])
        data.layers["counts"] = data.X

    parse_fit_mask = parse.obs.split.astype(str).eq("train").to_numpy()
    if args.parse_fit == "pbs":
        parse_fit_mask &= parse.obs.cytokine.astype(str).eq("PBS").to_numpy()
    cohort = sle.obs.Processing_Cohort.astype(str).str.removesuffix(".0")
    sle_healthy_mask = (sle.obs.analysis_state.astype(str).eq("Healthy") & cohort.isin(["1", "2", "3"])).to_numpy()
    sle_healthy = sle[sle_healthy_mask]
    target = round(parse_fit_mask.sum() * args.sle_to_parse_ratio)
    selected_local = stratified_sample(sle_healthy.obs, target, args.seed)
    selected_global = np.flatnonzero(sle_healthy_mask)[selected_local]
    parse_fit = parse[parse_fit_mask].copy()
    sle_fit = sle[selected_global].copy()
    fit = ad.concat([parse_fit, sle_fit], join="inner", merge="same", index_unique="-")
    fit.obs["reference_batch"] = pd.Categorical(fit.obs.reference_batch.astype(str), categories=["Parse", "SLE"])
    fit.obs["scanvi_label"] = pd.Categorical(fit.obs.scanvi_label.astype(str), categories=cell_types + ["Unknown"])
    fit.layers["counts"] = fit.X
    selected = sle.obs.iloc[selected_global][["donor", "cell_type", "Processing_Cohort", "analysis_state", "source_row"]]
    selected.to_csv(args.outdir / "sle_fit_selected_cells.tsv.gz", sep="\t")
    log(f"Fit cells: Parse {args.parse_fit}={parse_fit.n_obs:,}, SLE C1-C3 Healthy={sle_fit.n_obs:,}, SLE donors={selected.donor.nunique()}")

    scvi.model.SCVI.setup_anndata(fit, layer="counts", batch_key="reference_batch", labels_key="scanvi_label")
    vae = scvi.model.SCVI(fit, n_hidden=256, n_latent=args.latent_dim, n_layers=2,
                          dropout_rate=0.1, dispersion="gene", gene_likelihood="nb")
    log("Train scVI")
    vae.train(max_epochs=args.scvi_epochs, batch_size=args.batch_size, accelerator="gpu", devices=1,
              early_stopping=True, check_val_every_n_epoch=1)
    vae.save(args.outdir / "scvi_model", save_anndata=False, overwrite=True)
    log("Train scANVI")
    scanvi = scvi.model.SCANVI.from_scvi_model(vae, labels_key="scanvi_label", unlabeled_category="Unknown")
    scanvi.train(max_epochs=args.scanvi_epochs, batch_size=args.batch_size, accelerator="gpu", devices=1,
                 early_stopping=True, check_val_every_n_epoch=1)
    scanvi.save(args.outdir / "scanvi_model", save_anndata=False, overwrite=True)
    log("Encode all Parse cells, including held-out donors")
    parse_latent = scanvi.get_latent_representation(adata=parse, batch_size=args.batch_size)
    np.save(args.outdir / "parse_latent_scanvi.npy", np.asarray(parse_latent, dtype=np.float32))
    parse.obs[["split", "donor", "cell_type", "cytokine", "source_row"]].to_csv(
        args.outdir / "parse_metadata.tsv.gz", sep="\t")
    log("Encode SLE Healthy from C1-C4; no disease cells encoded for gate")
    healthy_mask = sle.obs.analysis_state.astype(str).eq("Healthy").to_numpy()
    healthy = sle[healthy_mask].copy()
    healthy_latent = scanvi.get_latent_representation(adata=healthy, batch_size=args.batch_size)
    np.save(args.outdir / "sle_healthy_latent_scanvi.npy", np.asarray(healthy_latent, dtype=np.float32))
    healthy.obs[["donor", "cell_type", "Processing_Cohort", "analysis_state", "source_row"]].to_csv(
        args.outdir / "sle_healthy_metadata.tsv.gz", sep="\t")
    manifest = {
        "contract": f"Parse train-donor {args.parse_fit} + SLE C1-C3 Healthy only; no Parse val/test, C4 or disease in training",
        "gene_count": int(parse.n_vars), "gene_order": "frozen balanced6000 gene order",
        "n_parse_fit": int(parse_fit.n_obs), "n_sle_fit": int(sle_fit.n_obs),
        "n_sle_fit_donors": int(selected.donor.nunique()),
        "n_parse_encoded": int(parse.n_obs), "n_sle_healthy_encoded": int(healthy.n_obs),
        "sle_to_parse_ratio": args.sle_to_parse_ratio,
        "parse_fit": args.parse_fit,
        "seed": args.seed, "scvi_epochs_requested": args.scvi_epochs,
        "scanvi_epochs_requested": args.scanvi_epochs,
        "batch_size": args.batch_size,
        "scvi_version": scvi.__version__, "torch_version": torch.__version__,
    }
    complete.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    log(f"COMPLETE: {complete}")


if __name__ == "__main__":
    main()
