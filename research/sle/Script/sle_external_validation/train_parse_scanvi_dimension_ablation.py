#!/usr/bin/env python3
"""Train scVI/scANVI references at several latent dimensions and export latents."""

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
    parser = argparse.ArgumentParser()
    parser.add_argument("--adata", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--dimensions", default="30,64,128,256")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--scvi-epochs", type=int, default=100)
    parser.add_argument("--scanvi-epochs", type=int, default=30)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--n-hidden", type=int, default=256)
    parser.add_argument("--n-layers", type=int, default=2)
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
        value_cols = [c for c in frame.columns if c != "epoch"]
        if len(value_cols) == 1:
            frame = frame.rename(columns={value_cols[0]: name})
        pieces.append(frame.set_index("epoch"))
    if pieces:
        pd.concat(pieces, axis=1).reset_index().to_csv(path, index=False)


def encode(model: object, adata: ad.AnnData, batch_size: int) -> np.ndarray:
    latent = model.get_latent_representation(adata=adata, batch_size=batch_size)
    return np.asarray(latent, dtype=np.float32)


def main() -> None:
    args = parse_args()
    os.environ.setdefault("PYTHONHASHSEED", str(args.seed))
    scvi.settings.seed = args.seed
    dims = [int(v) for v in args.dimensions.split(",") if v.strip()]
    if any(v <= 0 for v in dims) or len(set(dims)) != len(dims):
        raise ValueError(f"Invalid dimensions: {dims}")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    log(f"Versions: scvi={scvi.__version__}, torch={torch.__version__}, CUDA={torch.version.cuda}")
    log(f"CUDA available={torch.cuda.is_available()}, devices={torch.cuda.device_count()}")
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        raise RuntimeError("--accelerator gpu requested but torch cannot see a CUDA device")
    accelerator = "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    devices: int | str = int(args.devices) if args.devices.isdigit() else args.devices

    log(f"Load sampled data: {args.adata}")
    full = ad.read_h5ad(args.adata)
    if "counts" not in full.layers:
        full.layers["counts"] = full.X
    full.obs["reference_batch"] = pd.Categorical(full.obs["reference_batch"].astype(str))
    labels = full.obs["scanvi_label"].astype(str)
    full.obs["scanvi_label"] = pd.Categorical(labels, categories=sorted(labels.unique()) + ["Unknown"])
    train_mask = full.obs["split"].astype(str).eq("train").to_numpy()
    train = full[train_mask].copy()
    train_labels = train.obs["scanvi_label"].astype(str)
    train.obs["scanvi_label"] = pd.Categorical(
        train_labels, categories=sorted(train_labels.unique()) + ["Unknown"]
    )
    metadata_cols = ["split", "donor", "cell_type", "cytokine", "source_row"]
    full.obs[metadata_cols].to_csv(outdir / "latent_cell_metadata.tsv.gz", sep="\t")

    run_manifest: list[dict[str, object]] = []
    for dim in dims:
        run_dir = outdir / f"latent_{dim}"
        complete = run_dir / "COMPLETE.json"
        if complete.exists() and not args.force:
            log(f"Skip completed dimension {dim}: {complete}")
            continue
        run_dir.mkdir(parents=True, exist_ok=True)
        started = time.time()
        log(f"Dimension {dim}: setup and train scVI on {train.n_obs:,} cells")
        scvi.model.SCVI.setup_anndata(
            train, layer="counts", batch_key="reference_batch", labels_key="scanvi_label"
        )
        vae = scvi.model.SCVI(
            train, n_hidden=args.n_hidden, n_latent=dim, n_layers=args.n_layers,
            dropout_rate=0.1, dispersion="gene", gene_likelihood="nb",
        )
        vae.train(
            max_epochs=args.scvi_epochs, batch_size=args.batch_size,
            accelerator=accelerator, devices=devices, early_stopping=True,
            check_val_every_n_epoch=1,
        )
        vae.save(run_dir / "scvi_model", save_anndata=False, overwrite=True)
        save_history(vae, run_dir / "scvi_history.csv")
        log(f"Dimension {dim}: encode scVI latent")
        np.save(run_dir / "latent_scvi.npy", encode(vae, full, args.batch_size))

        log(f"Dimension {dim}: train scANVI")
        scanvi = scvi.model.SCANVI.from_scvi_model(
            vae, labels_key="scanvi_label", unlabeled_category="Unknown"
        )
        scanvi.train(
            max_epochs=args.scanvi_epochs, batch_size=args.batch_size,
            accelerator=accelerator, devices=devices, early_stopping=True,
            check_val_every_n_epoch=1,
        )
        scanvi.save(run_dir / "scanvi_model", save_anndata=False, overwrite=True)
        save_history(scanvi, run_dir / "scanvi_history.csv")
        log(f"Dimension {dim}: encode scANVI latent")
        np.save(run_dir / "latent_scanvi.npy", encode(scanvi, full, args.batch_size))
        payload = {
            "dimension": dim, "n_train": int(train.n_obs), "n_all": int(full.n_obs),
            "scvi_epochs_requested": args.scvi_epochs,
            "scanvi_epochs_requested": args.scanvi_epochs,
            "batch_size": args.batch_size, "accelerator": accelerator,
            "elapsed_seconds": time.time() - started,
        }
        complete.write_text(json.dumps(payload, indent=2) + "\n")
        run_manifest.append(payload)
        del scanvi, vae
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    (outdir / "training_manifest.json").write_text(json.dumps(run_manifest, indent=2) + "\n")
    log("All requested dimensions complete")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
