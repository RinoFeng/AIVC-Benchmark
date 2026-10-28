#!/usr/bin/env python3
"""Compare gene-space branches and freeze the Parse response-retention gate."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


BASELINE = {
    "top5_accuracy": 0.2637430512662137,
    "mrr": 0.20576356777428464,
    "geometry_spearman": 0.8294564121389881,
    "effect_norm_spearman": 0.8874587958857622,
    "cell_type_macro_f1": 0.9447909073502361,
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--branches", required=True)
    parser.add_argument("--minimum-baseline-fraction", type=float, default=0.90)
    return parser.parse_args()


def markdown(frame: pd.DataFrame) -> str:
    values = frame.copy()
    for column in values.select_dtypes("number").columns:
        values[column] = values[column].map(lambda value: f"{value:.4f}")
    lines = [
        "| " + " | ".join(values.columns) + " |",
        "| " + " | ".join(["---"] * len(values.columns)) + " |",
    ]
    lines += ["| " + " | ".join(map(str, row)) + " |" for row in values.itertuples(index=False, name=None)]
    return "\n".join(lines)


def main() -> None:
    args = parse_args()
    branches = [v.strip() for v in args.branches.split(",") if v.strip()]
    thresholds = {key: value * args.minimum_baseline_fraction for key, value in BASELINE.items()}
    rows: list[dict[str, object]] = []
    for branch in branches:
        path = args.root / branch / "evaluation" / "dimension_ablation_summary.csv"
        table = pd.read_csv(path)
        match = table[
            table["representation"].eq("scanvi_128") & table["split"].eq("test")
        ]
        if len(match) != 1:
            raise ValueError(f"Expected one scanvi_128/test row in {path}, found {len(match)}")
        row = match.iloc[0]
        failed = [metric for metric, floor in thresholds.items() if float(row[metric]) < floor]
        rows.append({
            "branch": branch,
            **{metric: float(row[metric]) for metric in thresholds},
            "n_gates_passed": len(thresholds) - len(failed),
            "n_gates_total": len(thresholds),
            "internal_gate_pass": not failed,
            "failed_metrics": ",".join(failed),
        })
    result = pd.DataFrame(rows)
    result.to_csv(args.root / "parse_internal_gate.tsv", sep="\t", index=False)
    decision = {
        "baseline": "historical 2000-HVG scANVI-128 independent Parse test donors",
        "minimum_baseline_fraction": args.minimum_baseline_fraction,
        "baseline_metrics": BASELINE,
        "frozen_thresholds": thresholds,
        "passed_branches": result.loc[result.internal_gate_pass, "branch"].tolist(),
        "rule": "all five held-out Parse response/cell-identity metrics must reach >=90% of the historical 2000-HVG baseline",
    }
    (args.root / "parse_internal_gate.json").write_text(
        json.dumps(decision, ensure_ascii=False, indent=2) + "\n"
    )
    report = [
        "# scANVI gene-space Parse内部扰动保留 gate", "",
        "三个分支使用完全相同的Parse细胞；只改变gene space。阈值在读取本轮结果前冻结为历史2000-HVG scANVI-128独立test donor指标的90%。", "",
        "## 冻结阈值", "", markdown(pd.DataFrame([thresholds])), "",
        "## 本轮结果", "", markdown(result), "",
        "只有 `internal_gate_pass=True` 的分支允许进入SLE Healthy mapping。", "",
    ]
    (args.root / "parse_internal_gate_report_zh.md").write_text("\n".join(report))
    print(json.dumps(decision, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
