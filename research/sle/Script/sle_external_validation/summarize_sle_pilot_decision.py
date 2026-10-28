#!/usr/bin/env python3
"""Combine SLE pilot gates into a machine-readable and Markdown decision report."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def load(path: Path) -> dict:
    if not path.exists():
        raise FileNotFoundError(path)
    return json.loads(path.read_text())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot-root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    prepare = load(args.pilot_root / "prepared/prepare_summary.json")
    control = load(args.pilot_root / "control_qc/control_compatibility_summary.json")
    evaluation = load(args.pilot_root / "disease_direction/evaluation_summary.json")

    gene_pass = float(prepare["gene_coverage"]) >= 0.90
    control_pass = bool(control["advisory_pass"])
    positive_pass = bool(evaluation["positive_control_passed"])
    if not gene_pass:
        decision = "STOP_GENE_MAPPING"
        action = "停止生物学解释；先补 gene alias/版本映射，覆盖率达到 90% 后重建输入。"
    elif not control_pass:
        decision = "STOP_DOMAIN_SHIFT"
        action = "停止 cytokine 排名解释；先排查预处理，并做仅由健康 PBS 拟合的校正敏感性分析。"
    elif not positive_pass:
        decision = "HOLD_POSITIVE_CONTROL_FAILED"
        action = "保留为工程结果，不扩展 90 cytokines；检查 IFN 基因缺失、单核细胞映射和模型域外失效。"
    else:
        decision = "PASS_EXPAND_WITH_VALIDATION"
        action = "可扩展更多 donor/cytokine，并增加独立 donor bootstrap、通路与第二模型一致性验证。"

    result = {
        "decision": decision,
        "recommended_action": action,
        "gates": {
            "gene_coverage_at_least_0.90": gene_pass,
            "healthy_control_compatibility": control_pass,
            "ifn_monocyte_positive_control": positive_pass,
        },
        "gene_coverage": prepare["gene_coverage"],
        "control_qc": control,
        "evaluation": evaluation,
    }
    (args.outdir / "pilot_decision.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    )
    lines = [
        "# SLE AIVC pilot 自动判定",
        "",
        f"- 最终状态：`{decision}`",
        f"- 建议动作：{action}",
        f"- Gene coverage：{float(prepare['gene_coverage']):.1%}",
        f"- 健康对照域兼容：{'通过' if control_pass else '未通过'}",
        f"- IFN 单核细胞阳性参照：{'通过' if positive_pass else '未通过'}",
        "",
        "该判定只说明是否值得继续外部探索，不等于模型已获得临床有效性或因果证据。",
    ]
    (args.outdir / "pilot_decision.md").write_text("\n".join(lines) + "\n")
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

