#!/usr/bin/env python3
"""Train donor-aware Parse scVI-64 and scANVI-128 reference models."""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scvi
import torch


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--scvi-dimension", type=int, default=64)
    parser.add_argument("--scanvi-dimension", type=int, default=128)
    parser.add_argument("--scvi-epochs", type=int, default=100)
    parser.add_argument("--scanvi-epochs", type=int, default=30)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--n-hidden", type=int, default=256)
    parser.add_argument("--n-layers", type=int, default=2)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def save_history(model: object, path: Path) -> None:
    history = getattr(model, "history", None)
    if history is None:
        return
    pieces = []
    for name, values in history.items():
        frame = pd.DataFrame(values).reset_index().rename(columns={"index": "epoch"})
        value_cols = [column for column in frame.columns if column != "epoch"]
        if len(value_cols) == 1:
            frame = frame.rename(columns={value_cols[0]: name})
        pieces.append(frame.set_index("epoch"))
    if pieces:
        pd.concat(pieces, axis=1).reset_index().to_csv(path, index=False)


def train_scvi(
    train: ad.AnnData,
    dimension: int,
    run_dir: Path,
    args: argparse.Namespace,
    accelerator: str,
    devices: int | str,
) -> scvi.model.SCVI:
    scvi.model.SCVI.setup_anndata(
        train,
        layer="counts",
        batch_key="reference_batch",
        labels_key="scanvi_label",
    )
    model = scvi.model.SCVI(
        train,
        n_hidden=args.n_hidden,
        n_latent=dimension,
        n_layers=args.n_layers,
        dropout_rate=0.1,
        dispersion="gene",
        gene_likelihood="nb",
        encode_covariates=True,
        deeply_inject_covariates=True,
    )
    model.train(
        max_epochs=args.scvi_epochs,
        batch_size=args.batch_size,
        accelerator=accelerator,
        devices=devices,
        early_stopping=True,
        check_val_every_n_epoch=1,
    )
    model.save(run_dir / "reference_model", save_anndata=False, overwrite=True)
    save_history(model, run_dir / "training_history.csv")
    return model


def main() -> None:
    args = parse_args()
    os.environ.setdefault("PYTHONHASHSEED", str(args.seed))
    scvi.settings.seed = args.seed
    args.outdir.mkdir(parents=True, exist_ok=True)
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        raise RuntimeError("GPU requested but torch cannot see CUDA")
    accelerator = (
        "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    )
    devices: int | str = int(args.devices) if args.devices.isdigit() else args.devices
    log(
        f"scvi={scvi.__version__} torch={torch.__version__} CUDA={torch.cuda.is_available()} "
        f"accelerator={accelerator}"
    )

    full = ad.read_h5ad(args.adata)
    if "counts" not in full.layers:
        full.layers["counts"] = full.X
    full.obs["reference_batch"] = full.obs["donor"].astype(str)
    labels = full.obs["cell_type"].astype(str)
    full.obs["scanvi_label"] = pd.Categorical(
        labels, categories=sorted(labels.unique()) + ["Unknown"]
    )
    train_rows = np.flatnonzero(full.obs["split"].astype(str).eq("train").to_numpy())
    train = full[train_rows].copy()
    train.obs["reference_batch"] = pd.Categorical(train.obs["donor"].astype(str))
    train_labels = train.obs["cell_type"].astype(str)
    train.obs["scanvi_label"] = pd.Categorical(
        train_labels, categories=sorted(train_labels.unique()) + ["Unknown"]
    )
    np.save(args.outdir / "train_balanced_rows.npy", train_rows)
    train.obs[["split", "donor", "cell_type", "cytokine", "source_row"]].to_csv(
        args.outdir / "train_cell_metadata.tsv.gz", sep="\t"
    )
    log(
        f"Prepared train reference: cells={train.n_obs:,}, genes={train.n_vars:,}, "
        f"donor batches={train.obs['reference_batch'].nunique()}"
    )

    manifest = []
    for family, dimension in (("scvi", args.scvi_dimension), ("scanvi", args.scanvi_dimension)):
        run_dir = args.outdir / f"{family}_{dimension}"
        complete = run_dir / "COMPLETE.json"
        if complete.exists() and not args.force:
            log(f"Skip completed branch: {family}_{dimension}")
            manifest.append(json.loads(complete.read_text()))
            continue
        run_dir.mkdir(parents=True, exist_ok=True)
        started = time.time()
        log(f"Train {family}_{dimension}: donor batch + encode_covariates=True")
        vae = train_scvi(train, dimension, run_dir, args, accelerator, devices)
        if family == "scvi":
            model = vae
        else:
            # Keep the precursor separately for audit; the branch reference is scANVI.
            vae.save(run_dir / "scvi_precursor_model", save_anndata=False, overwrite=True)
            model = scvi.model.SCANVI.from_scvi_model(
                vae, labels_key="scanvi_label", unlabeled_category="Unknown"
            )
            model.train(
                max_epochs=args.scanvi_epochs,
                batch_size=args.batch_size,
                accelerator=accelerator,
                devices=devices,
                early_stopping=True,
                check_val_every_n_epoch=1,
            )
            model.save(run_dir / "reference_model", save_anndata=False, overwrite=True)
            save_history(model, run_dir / "training_history.csv")
        latent = np.asarray(
            model.get_latent_representation(adata=train, batch_size=args.batch_size),
            dtype=np.float32,
        )
        if not np.isfinite(latent).all():
            raise ValueError(f"Non-finite training latent for {family}_{dimension}")
        np.save(run_dir / "reference_train_latent.npy", latent)
        payload = {
            "branch": f"{family}_{dimension}",
            "family": family,
            "dimension": dimension,
            "n_train": int(train.n_obs),
            "n_genes": int(train.n_vars),
            "n_reference_batches": int(train.obs["reference_batch"].nunique()),
            "reference_batches": sorted(train.obs["reference_batch"].astype(str).unique()),
            "batch_key": "donor",
            "encode_covariates": True,
            "deeply_inject_covariates": True,
            "scvi_epochs_requested": args.scvi_epochs,
            "scanvi_epochs_requested": args.scanvi_epochs if family == "scanvi" else 0,
            "batch_size": args.batch_size,
            "accelerator": accelerator,
            "elapsed_seconds": time.time() - started,
        }
        complete.write_text(json.dumps(payload, indent=2) + "\n")
        manifest.append(payload)
        log(f"Complete {family}_{dimension} in {payload['elapsed_seconds']:.1f}s")
        del model, vae
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    (args.outdir / "training_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    log("All donor-aware references complete")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
