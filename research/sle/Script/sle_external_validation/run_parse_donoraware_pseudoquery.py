#!/usr/bin/env python3
"""Map held-out Parse donors using PBS-only query adaptation."""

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


DEFAULT_BRANCHES = "scvi_64,scanvi_128"
DEFAULT_DONORS = "Donor1,Donor3,Donor4,Donor6"


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, required=True)
    parser.add_argument("--reference-root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--branches", default=DEFAULT_BRANCHES)
    parser.add_argument("--donors", default=DEFAULT_DONORS)
    parser.add_argument("--control", default="PBS")
    parser.add_argument("--epochs", type=int, default=60)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def encode(model: object, adata: ad.AnnData, batch_size: int) -> np.ndarray:
    latent = np.asarray(
        model.get_latent_representation(adata=adata, batch_size=batch_size),
        dtype=np.float32,
    )
    if not np.isfinite(latent).all():
        raise ValueError("Non-finite query latent")
    return latent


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
    full = ad.read_h5ad(args.adata)
    if "counts" not in full.layers:
        full.layers["counts"] = full.X
    full.obs["reference_batch"] = full.obs["donor"].astype(str)
    labels = full.obs["cell_type"].astype(str)
    full.obs["scanvi_label"] = pd.Categorical(
        labels, categories=sorted(labels.unique()) + ["Unknown"]
    )
    branches = [value.strip() for value in args.branches.split(",") if value.strip()]
    donors = [value.strip() for value in args.donors.split(",") if value.strip()]
    log(
        f"scvi={scvi.__version__} CUDA={torch.cuda.is_available()} accelerator={accelerator}; "
        f"branches={branches}; held-out donors={donors}"
    )

    manifest = []
    for branch in branches:
        family, dim_text = branch.split("_", 1)
        if family not in {"scvi", "scanvi"}:
            raise ValueError(f"Unknown branch: {branch}")
        reference = args.reference_root / branch / "reference_model"
        if not reference.is_dir():
            raise FileNotFoundError(reference)
        model_class = scvi.model.SCVI if family == "scvi" else scvi.model.SCANVI
        for donor in donors:
            run_dir = args.outdir / branch / donor
            complete = run_dir / "COMPLETE.json"
            if complete.exists() and not args.force:
                log(f"Skip completed pseudo-query: {branch}/{donor}")
                manifest.append(json.loads(complete.read_text()))
                continue
            run_dir.mkdir(parents=True, exist_ok=True)
            donor_rows = np.flatnonzero(full.obs["donor"].astype(str).eq(donor).to_numpy())
            if not len(donor_rows):
                raise ValueError(f"Donor absent from balanced data: {donor}")
            donor_full = full[donor_rows].copy()
            donor_full.obs["reference_batch"] = pd.Categorical(
                donor_full.obs["donor"].astype(str)
            )
            donor_labels = donor_full.obs["cell_type"].astype(str)
            donor_full.obs["scanvi_label"] = pd.Categorical(
                donor_labels, categories=sorted(labels.unique()) + ["Unknown"]
            )
            control_mask = donor_full.obs["cytokine"].astype(str).eq(args.control).to_numpy()
            query_control = donor_full[control_mask].copy()
            if query_control.n_obs == 0:
                raise ValueError(f"No {args.control} cells for {donor}")
            np.save(run_dir / "balanced_rows.npy", donor_rows)
            donor_full.obs[["split", "donor", "cell_type", "cytokine", "source_row"]].to_csv(
                run_dir / "cell_metadata.tsv.gz", sep="\t"
            )
            log(
                f"{branch}/{donor}: prepare query from {query_control.n_obs:,} PBS cells; "
                f"hold out {donor_full.n_obs-query_control.n_obs:,} perturbed cells"
            )
            reference_arg = str(reference)
            model_class.prepare_query_anndata(query_control, reference_arg, inplace=True)
            model = model_class.load_query_data(
                query_control,
                reference_arg,
                accelerator=accelerator,
                device=devices,
                freeze_expression=True,
                freeze_decoder_first_layer=True,
                freeze_batchnorm_encoder=False,
                freeze_batchnorm_decoder=False,
                freeze_classifier=True,
                transfer_batch=True,
            )
            started = time.time()
            model.is_trained_ = True
            before = encode(model, donor_full, args.batch_size)
            np.save(run_dir / "latent_before.npy", before)
            log(f"{branch}/{donor}: adapt on PBS only")
            model.train(
                max_epochs=args.epochs,
                batch_size=args.batch_size,
                accelerator=accelerator,
                devices=devices,
                early_stopping=True,
                check_val_every_n_epoch=1,
                plan_kwargs={"weight_decay": 0.0},
            )
            after = encode(model, donor_full, args.batch_size)
            np.save(run_dir / "latent_after.npy", after)
            save_history(model, run_dir / "query_training_history.csv")
            model.save(run_dir / "adapted_query_model", save_anndata=False, overwrite=True)
            movement = np.linalg.norm(after - before, axis=1)
            payload = {
                "branch": branch,
                "donor": donor,
                "split": str(donor_full.obs["split"].astype(str).iloc[0]),
                "reference_model": str(reference),
                "n_query_all": int(donor_full.n_obs),
                "n_adapter_train_control": int(query_control.n_obs),
                "n_perturbed_not_seen_during_adaptation": int(
                    donor_full.n_obs - query_control.n_obs
                ),
                "median_l2_movement": float(np.median(movement)),
                "p95_l2_movement": float(np.quantile(movement, 0.95)),
                "fraction_changed_gt_1e_4": float((movement > 1e-4).mean()),
                "freeze_contract": {
                    "freeze_expression": True,
                    "freeze_decoder_first_layer": True,
                    "freeze_batchnorm_encoder": False,
                    "freeze_batchnorm_decoder": False,
                    "freeze_classifier": True,
                    "transfer_batch": True,
                    "adaptation_cells": "PBS only",
                },
                "elapsed_seconds": time.time() - started,
            }
            complete.write_text(json.dumps(payload, indent=2) + "\n")
            manifest.append(payload)
            log(
                f"{branch}/{donor}: complete; median movement={payload['median_l2_movement']:.4g}"
            )
            del model, query_control, donor_full, before, after
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
    (args.outdir / "pseudoquery_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    log("All held-out donor pseudo-queries complete")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
