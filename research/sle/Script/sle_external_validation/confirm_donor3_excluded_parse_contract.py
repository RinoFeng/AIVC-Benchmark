#!/usr/bin/env python3
"""Confirm the frozen Donor3-excluded scANVI query contract on Donor2/6/10."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch

from scanvi_query_contract_utils import (
    build_evaluation_subset,
    build_gene_response,
    clear_model,
    configure_full_adata,
    evaluate_contract,
    run_query_contract,
    save_history,
    validation_checks,
)


DONORS = ("Donor2", "Donor6", "Donor10")
QUERY_CONFIG = {
    "name": "bnf_e30_lr1e4",
    "epochs": 30,
    "learning_rate": 1e-4,
    "freeze_batchnorm_encoder": True,
    "freeze_dropout": True,
    "freeze_batchnorm_decoder": False,
    "freeze_expression": True,
    "freeze_decoder_first_layer": True,
    "freeze_classifier": True,
    "transfer_batch": True,
    "control": "PBS",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata", type=Path, required=True)
    parser.add_argument("--nested-root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--min-group-cells", type=int, default=16)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    return parser.parse_args()


def dump_json(path: Path, payload: object) -> None:
    path.write_text(json.dumps(payload, indent=2, default=str) + "\n", encoding="utf-8")


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def consensus_validation(root: Path) -> dict[str, float]:
    rows = []
    for fold in ("fold3", "fold4"):
        payload = json.loads((root / fold / "FROZEN_INNER_CONTRACT.json").read_text())
        selected = payload["selected_validation_metrics"]
        if payload["selected_objective"] != "donor_adversarial_auto":
            raise RuntimeError(f"Unexpected objective in {fold}")
        if payload["selected_query_config"]["name"] != QUERY_CONFIG["name"]:
            raise RuntimeError(f"Unexpected query config in {fold}")
        rows.append(selected)
    metrics = set(rows[0]) & set(rows[1])
    return {
        metric: float(np.median([float(row[metric]) for row in rows]))
        for metric in metrics
        if isinstance(rows[0][metric], (int, float)) and isinstance(rows[1][metric], (int, float))
    }


def relative_checks(row: dict[str, object], val: dict[str, float]) -> dict[str, bool]:
    return {
        "domain_auroc": float(row["domain_auroc_cell_diagnostic"]) <= min(
            0.99, val["domain_auroc_cell_diagnostic"] + 0.05
        ),
        "cross_domain_knn": float(row["cross_domain_knn_fraction"]) >= max(
            0.01, val["cross_domain_knn_fraction"] * 0.5
        ),
        "celltype_purity": float(row["cell_type_knn_purity"]) >= val["cell_type_knn_purity"] - 0.10,
        "label_f1": float(row["parse_to_query_label_macro_f1"]) >= val["parse_to_query_label_macro_f1"] - 0.10,
        "centroid_cosine": float(row["median_celltype_centroid_cosine"]) >= val["median_celltype_centroid_cosine"] - 0.15,
        "top5": float(row["top5_accuracy"]) >= val["top5_accuracy"] - 0.10,
        "mrr": float(row["mrr"]) >= val["mrr"] - 0.08,
        "geometry": float(row["geometry_spearman"]) >= val["geometry_spearman"] - 0.15,
        "effect_norm": float(row["effect_norm_spearman"]) >= val["effect_norm_spearman"] - 0.15,
        "response_celltype_f1": float(row["cell_type_macro_f1"]) >= val["cell_type_macro_f1"] - 0.10,
    }


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    reference_dir = args.nested_root / "fold2" / "references" / "donor_adversarial_auto"
    reference_model = reference_dir / "reference_model"
    train_rows = np.load(reference_dir / "train_rows.npy")
    train_latent = np.load(reference_dir / "reference_train_latent.npy")
    consensus = consensus_validation(args.nested_root)
    protocol = {
        "analysis": "Donor3-excluded sensitivity confirmation",
        "interpretation": "Sensitivity only; does not replace the strict 12-donor primary result.",
        "reference": str(reference_model),
        "reference_training_donors": [
            "Donor1", "Donor4", "Donor5", "Donor7",
            "Donor8", "Donor9", "Donor11", "Donor12",
        ],
        "held_out_donors": list(DONORS),
        "query_config_frozen_before_reading_heldout_results": QUERY_CONFIG,
        "relative_baseline": "Median of fold3/Donor4 and fold4/Donor1 validation metrics selected with the identical contract.",
        "consensus_validation_metrics": consensus,
        "pass_rule": "All original absolute validation floors AND all consensus-relative checks must pass.",
    }
    dump_json(args.outdir / "FROZEN_SENSITIVITY_PROTOCOL.json", protocol)

    log(f"Read {args.adata}")
    full = ad.read_h5ad(args.adata)
    configure_full_adata(full)
    donor_series = full.obs["donor"].astype(str)
    split = np.full(full.n_obs, "excluded", dtype=object)
    split[train_rows] = "train"
    full.obs["split"] = pd.Categorical(split, categories=["train", "test", "excluded"])
    accelerator = "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    if accelerator == "auto":
        accelerator = "cpu"
    devices: int | str = int(args.devices) if str(args.devices).isdigit() else args.devices

    rows = []
    for donor in DONORS:
        log(f"Confirm {donor} with frozen {QUERY_CONFIG['name']}")
        donor_mask = donor_series.eq(donor).to_numpy()
        full.obs.loc[donor_mask, "split"] = "test"
        donor_rows, before, after, model, elapsed = run_query_contract(
            full, donor, reference_model, QUERY_CONFIG,
            args.batch_size, accelerator, devices, args.seed,
        )
        subset, obs, latent = build_evaluation_subset(
            full, train_rows, donor_rows, train_latent, after
        )
        groups, delta_meta, gene_delta = build_gene_response(
            subset, obs, "PBS", args.min_group_cells
        )
        result = evaluate_contract(
            subset, obs, latent, donor,
            f"donor3_excluded:{QUERY_CONFIG['name']}",
            groups, delta_meta, gene_delta, "PBS", args.min_group_cells, args.seed,
        )
        absolute = validation_checks(result)
        relative = relative_checks(result, consensus)
        movement = np.linalg.norm(after - before, axis=1)
        result.update({
            "donor": donor,
            "elapsed_seconds": elapsed,
            "median_l2_movement": float(np.median(movement)),
            "absolute_pass": bool(all(absolute.values())),
            "absolute_failed_checks": ",".join(k for k, value in absolute.items() if not value),
            "relative_pass": bool(all(relative.values())),
            "relative_failed_checks": ",".join(k for k, value in relative.items() if not value),
            "passed": bool(all(absolute.values()) and all(relative.values())),
            "absolute_check_details": json.dumps(absolute, sort_keys=True),
            "relative_check_details": json.dumps(relative, sort_keys=True),
        })
        donor_dir = args.outdir / donor
        donor_dir.mkdir(exist_ok=True)
        np.save(donor_dir / "latent_after.npy", after)
        save_history(model, donor_dir / "query_training_history.csv")
        dump_json(donor_dir / "result.json", result)
        rows.append(result)
        clear_model(model)
        full.obs.loc[donor_mask, "split"] = "excluded"

    frame = pd.DataFrame(rows)
    frame.to_csv(args.outdir / "donor_confirmation_metrics.tsv", sep="\t", index=False)
    summary = {
        "n_tested": len(frame),
        "n_passed": int(frame["passed"].sum()),
        "passed_donors": frame.loc[frame["passed"], "donor"].tolist(),
        "failed_donors": frame.loc[~frame["passed"], "donor"].tolist(),
        "eligible_for_11_donor_reference": bool(frame["passed"].all()),
    }
    dump_json(args.outdir / "CONFIRMATION_SUMMARY.json", summary)
    log(f"COMPLETE {summary}")


if __name__ == "__main__":
    main()
