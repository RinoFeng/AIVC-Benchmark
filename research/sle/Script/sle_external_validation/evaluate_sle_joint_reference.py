#!/usr/bin/env python3
"""Apply frozen Parse-response and C4 cross-domain gates to a joint reference."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from decide_scanvi_gene_space_internal_gate import BASELINE
from map_scanvi_gene_space_frozen_c4 import metrics


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-dir", type=Path, required=True)
    parser.add_argument("--parse-evaluation", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--qc-cap-per-celltype", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    summary = pd.read_csv(args.parse_evaluation / "dimension_ablation_summary.csv")
    matched = summary[(summary.representation == "scanvi_128") & (summary.split == "test")]
    if len(matched) != 1:
        raise ValueError("Expected exactly one scanvi_128/test evaluation row")
    row = matched.iloc[0]
    thresholds = {key: value * 0.9 for key, value in BASELINE.items()}
    check = {key: bool(float(row[key]) >= floor) for key, floor in thresholds.items()}
    internal = {
        "rule": "All five historical 2000-HVG Parse test-donor metrics >=90% baseline",
        "thresholds": thresholds,
        "observed": {key: float(row[key]) for key in thresholds},
        "checks": check, "pass": all(check.values()),
    }
    (args.outdir / "parse_internal_gate.json").write_text(json.dumps(internal, indent=2) + "\n")
    print(json.dumps(internal, indent=2), flush=True)
    if not internal["pass"]:
        (args.outdir / "FINAL_DECISION.json").write_text(json.dumps({
            "status": "stopped_at_parse_internal_gate", "state_retraining": "not_allowed",
            "cytokine_prediction": "not_allowed", "parse_internal": internal,
        }, indent=2) + "\n")
        return

    parse_meta = pd.read_csv(args.model_dir / "parse_metadata.tsv.gz", sep="\t", index_col=0)
    sle_meta = pd.read_csv(args.model_dir / "sle_healthy_metadata.tsv.gz", sep="\t", index_col=0)
    parse_latent = np.load(args.model_dir / "parse_latent_scanvi.npy", mmap_mode="r")
    sle_latent = np.load(args.model_dir / "sle_healthy_latent_scanvi.npy", mmap_mode="r")
    if len(parse_meta) != len(parse_latent) or len(sle_meta) != len(sle_latent):
        raise ValueError("Latent/metadata row count mismatch")
    ref_mask = parse_meta.cytokine.astype(str).eq("PBS").to_numpy()
    ref_obs = parse_meta.loc[ref_mask].reset_index(drop=True)
    ref_x = np.asarray(parse_latent[ref_mask])
    cohort = sle_meta.Processing_Cohort.astype(str).str.removesuffix(".0")
    rows = []
    for name, mask in (("C1-C3_fit", cohort.isin(["1", "2", "3"]).to_numpy()),
                       ("C4_frozen", cohort.eq("4").to_numpy())):
        print(f"Evaluate {name}: n={int(mask.sum())}", flush=True)
        record = {"cohort_group": name, "stage": "joint_direct", **metrics(
            ref_x, ref_obs, np.asarray(sle_latent[mask]),
            sle_meta.loc[mask].reset_index(drop=True), args.qc_cap_per_celltype, args.seed)}
        rows.append(record)
    frame = pd.DataFrame(rows)
    frame.to_csv(args.outdir / "mapping_qc.tsv", sep="\t", index=False)
    c4 = frame[frame.cohort_group.eq("C4_frozen")].iloc[0]
    gate = {
        "domain_auroc_at_most_0.85": bool(c4.domain_auroc <= 0.85),
        "cross_domain_knn_at_least_0.01": bool(c4.cross_domain_knn >= 0.01),
        "label_transfer_f1_at_least_0.80": bool(c4.label_transfer_macro_f1 >= 0.80),
        "cell_type_purity_at_least_0.85": bool(c4.cell_type_knn_purity >= 0.85),
    }
    training_manifest = json.loads((args.model_dir / "COMPLETE.json").read_text())
    decision = {
        "status": "complete", "reference_contract": training_manifest["contract"],
        "c4_training_leakage": False, "disease_training_leakage": False,
        "parse_internal": internal, "c4_gate": gate,
        "all_mapping_gates_pass": all(gate.values()),
        "state_retraining": "eligible_for_separate_design" if all(gate.values()) else "not_allowed",
        "cytokine_prediction": "not_run",
        "qualification": "C4 was inspected in previous experiments; independent external cohort still required for final clinical claims",
    }
    (args.outdir / "FINAL_DECISION.json").write_text(json.dumps(decision, ensure_ascii=False, indent=2) + "\n")
    print(frame.to_string(index=False), flush=True)
    print(json.dumps(decision, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
