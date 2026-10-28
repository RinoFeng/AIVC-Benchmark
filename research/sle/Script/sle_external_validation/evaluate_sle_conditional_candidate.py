#!/usr/bin/env python3
"""Evaluate only Parse validation donor and C1-C3 Healthy for model selection."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from map_scanvi_gene_space_frozen_c4 import metrics


METRICS = ("top5_accuracy", "mrr", "geometry_spearman", "effect_norm_spearman", "cell_type_macro_f1")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-dir", type=Path, required=True)
    parser.add_argument("--parse-evaluation", type=Path, required=True)
    parser.add_argument("--baseline-evaluation", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    baseline = pd.read_csv(args.baseline_evaluation / "dimension_ablation_summary.csv")
    candidate = pd.read_csv(args.parse_evaluation / "dimension_ablation_summary.csv")
    def select(frame):
        row = frame[(frame.representation == "scanvi_128") & (frame.split == "val")]
        if len(row) != 1:
            raise ValueError("Missing unique scanvi_128/val row")
        return row.iloc[0]
    b, c = select(baseline), select(candidate)
    floors = {metric: 0.9 * float(b[metric]) for metric in METRICS}
    checks = {metric: bool(float(c[metric]) >= floors[metric]) for metric in METRICS}

    parse_meta = pd.read_csv(args.model_dir / "parse_metadata.tsv.gz", sep="\t", index_col=0)
    sle_meta = pd.read_csv(args.model_dir / "sle_healthy_metadata.tsv.gz", sep="\t", index_col=0)
    parse_latent = np.load(args.model_dir / "parse_latent_scanvi.npy", mmap_mode="r")
    sle_latent = np.load(args.model_dir / "sle_healthy_latent_scanvi.npy", mmap_mode="r")
    p_mask = (parse_meta.split.astype(str).eq("train") & parse_meta.cytokine.astype(str).eq("PBS")).to_numpy()
    cohort = sle_meta.Processing_Cohort.astype(str).str.removesuffix(".0")
    s_mask = cohort.isin(["1", "2", "3"]).to_numpy()
    if len(parse_latent) != len(parse_meta) or len(sle_latent) != len(sle_meta):
        raise ValueError("Latent/metadata row mismatch")
    qc = metrics(np.asarray(parse_latent[p_mask]), parse_meta.loc[p_mask].reset_index(drop=True),
                 np.asarray(sle_latent[s_mask]), sle_meta.loc[s_mask].reset_index(drop=True), 1500, args.seed)
    payload = {
        "selection_contract": "Parse validation donor vs 90% Parse-only validation metrics, then C1-C3 Healthy fit-domain QC; no Parse test/C4 used for selection",
        "validation_thresholds": floors,
        "validation_observed": {metric: float(c[metric]) for metric in METRICS},
        "validation_checks": checks,
        "validation_pass": all(checks.values()),
        "c1_c3_fit_qc": qc,
    }
    (args.outdir / "candidate_selection_metrics.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(payload, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
