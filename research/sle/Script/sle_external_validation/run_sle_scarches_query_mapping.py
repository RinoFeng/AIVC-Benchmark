#!/usr/bin/env python3
"""Adapt frozen Parse scVI/scANVI references on SLE Healthy cells only."""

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


DEFAULT_BRANCHES = "scvi_64,scanvi_30,scanvi_128"


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--query-adata", type=Path, required=True)
    parser.add_argument("--reference-root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--branches", default=DEFAULT_BRANCHES)
    parser.add_argument("--epochs", type=int, default=60)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def encode(model: object, adata: ad.AnnData, batch_size: int) -> np.ndarray:
    values = model.get_latent_representation(adata=adata, batch_size=batch_size)
    values = np.asarray(values, dtype=np.float32)
    if not np.isfinite(values).all():
        raise ValueError("Non-finite query latent values")
    return values


def main() -> None:
    args = parse_args()
    os.environ.setdefault("PYTHONHASHSEED", str(args.seed))
    scvi.settings.seed = args.seed
    args.outdir.mkdir(parents=True, exist_ok=True)
    log(f"Versions scvi={scvi.__version__}, torch={torch.__version__}, CUDA={torch.version.cuda}")
    log(f"CUDA available={torch.cuda.is_available()}, devices={torch.cuda.device_count()}")
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        raise RuntimeError("GPU requested but torch cannot see CUDA")
    accelerator = (
        "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    )
    devices: int | str = int(args.devices) if args.devices.isdigit() else args.devices

    log(f"Load SLE query: {args.query_adata}")
    full = ad.read_h5ad(args.query_adata)
    if "counts" not in full.layers:
        full.layers["counts"] = full.X
    healthy_mask = full.obs["analysis_state"].astype(str).eq("Healthy").to_numpy()
    healthy = full[healthy_mask].copy()
    if healthy.n_obs == 0:
        raise ValueError("No Healthy query cells")
    full.obs.to_csv(args.outdir / "sle_query_cell_metadata.tsv.gz", sep="\t")
    log(
        f"Query cells all={full.n_obs:,}, Healthy adaptation={healthy.n_obs:,}, "
        f"disease held out={full.n_obs-healthy.n_obs:,}"
    )

    results: list[dict[str, object]] = []
    for branch in [value.strip() for value in args.branches.split(",") if value.strip()]:
        family, dim_text = branch.split("_", 1)
        dim = int(dim_text)
        if family not in {"scvi", "scanvi"}:
            raise ValueError(f"Unknown branch: {branch}")
        branch_dir = args.outdir / branch
        complete = branch_dir / "COMPLETE.json"
        if complete.exists() and not args.force:
            log(f"Skip completed branch: {branch}")
            results.append(json.loads(complete.read_text()))
            continue
        branch_dir.mkdir(parents=True, exist_ok=True)
        reference = args.reference_root / f"latent_{dim}" / f"{family}_model"
        if not reference.is_dir():
            raise FileNotFoundError(reference)
        model_class = scvi.model.SCVI if family == "scvi" else scvi.model.SCANVI
        query = healthy.copy()
        log(f"{branch}: prepare Healthy-only query against {reference}")
        # scvi-tools 1.5.1 annotates this as str | model but does not dispatch PathLike.
        reference_arg = str(reference)
        model_class.prepare_query_anndata(query, reference_arg, inplace=True)
        model = model_class.load_query_data(
            query,
            reference_arg,
            accelerator=accelerator,
            device=devices,
            freeze_expression=True,
            freeze_decoder_first_layer=True,
            freeze_batchnorm_encoder=True,
            freeze_batchnorm_decoder=False,
            freeze_classifier=True,
            transfer_batch=True,
        )
        started = time.time()
        log(f"{branch}: encode before adaptation")
        # load_query_data transfers reference weights but marks the newly built query
        # object as untrained. Temporarily lifting only this inference guard gives the
        # genuine zero-step baseline; no optimizer update has occurred yet.
        model.is_trained_ = True
        np.save(branch_dir / "sle_latent_before.npy", encode(model, full, args.batch_size))
        log(f"{branch}: train query adapter on Healthy only for up to {args.epochs} epochs")
        train_kwargs = dict(
            max_epochs=args.epochs,
            batch_size=args.batch_size,
            accelerator=accelerator,
            devices=devices,
            early_stopping=True,
            check_val_every_n_epoch=1,
            plan_kwargs={"weight_decay": 0.0},
        )
        model.train(**train_kwargs)
        save_history(model, branch_dir / "query_training_history.csv")
        model.save(branch_dir / "adapted_query_model", save_anndata=False, overwrite=True)
        log(f"{branch}: encode all Healthy/Managed/Flare/Treated after frozen adaptation")
        np.save(branch_dir / "sle_latent_after.npy", encode(model, full, args.batch_size))
        payload = {
            "branch": branch,
            "family": family,
            "dimension": dim,
            "reference_model": str(reference),
            "query_adata": str(args.query_adata),
            "n_query_all": int(full.n_obs),
            "n_adapter_train_healthy": int(healthy.n_obs),
            "n_disease_not_seen_during_training": int(full.n_obs - healthy.n_obs),
            "epochs_requested": args.epochs,
            "batch_size": args.batch_size,
            "accelerator": accelerator,
            "freeze_contract": {
                "freeze_expression": True,
                "freeze_decoder_first_layer": True,
                "freeze_batchnorm_encoder": True,
                "freeze_batchnorm_decoder": False,
                "freeze_classifier": True,
                "transfer_batch": True,
                "weight_decay": 0.0,
            },
            "elapsed_seconds": time.time() - started,
        }
        complete.write_text(json.dumps(payload, indent=2) + "\n")
        results.append(payload)
        log(f"{branch}: complete in {payload['elapsed_seconds']:.1f}s")
        del model, query
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    (args.outdir / "mapping_manifest.json").write_text(json.dumps(results, indent=2) + "\n")
    log("All query mapping branches complete")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
