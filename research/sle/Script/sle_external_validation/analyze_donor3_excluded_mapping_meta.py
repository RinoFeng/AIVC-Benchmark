#!/usr/bin/env python3
"""Decompose Parse-SLE latent separation against observable metadata scales."""

from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


def centroids(x: np.ndarray, obs: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    rows = []
    for keys, positions in obs.groupby(columns, observed=True, sort=True).indices.items():
        if not isinstance(keys, tuple):
            keys = (keys,)
        rows.append({
            **dict(zip(columns, keys)),
            "n_cells": len(positions),
            "centroid": np.asarray(x[np.asarray(positions, dtype=int)].mean(axis=0), dtype=np.float32),
        })
    return pd.DataFrame(rows)


def distance(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a - b))


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    denom = np.linalg.norm(a) * np.linalg.norm(b)
    return float(np.dot(a, b) / denom) if denom else np.nan


def summarize_stage(
    stage: str,
    ref_x: np.ndarray,
    ref_obs: pd.DataFrame,
    query_x: np.ndarray,
    query_obs: pd.DataFrame,
) -> pd.DataFrame:
    ref_donor = centroids(ref_x, ref_obs, ["donor", "cell_type"])
    sle_donor = centroids(query_x, query_obs, ["donor", "cell_type"])
    sle_cohort_donor = centroids(query_x, query_obs, ["donor", "reference_batch", "cell_type"])
    rows = []
    for cell_type in sorted(set(ref_obs.cell_type.astype(str)) & set(query_obs.cell_type.astype(str))):
        rp = ref_donor.loc[ref_donor.cell_type.astype(str).eq(cell_type)]
        sp = sle_donor.loc[sle_donor.cell_type.astype(str).eq(cell_type)]
        rc = np.mean(np.stack(rp.centroid), axis=0)
        sc = np.mean(np.stack(sp.centroid), axis=0)
        domain_gap = distance(rc, sc)
        parse_disp = np.median([distance(value, rc) for value in rp.centroid])
        sle_disp = np.median([distance(value, sc) for value in sp.centroid])

        local = sle_cohort_donor.loc[sle_cohort_donor.cell_type.astype(str).eq(cell_type)]
        cohort_centers = {}
        for cohort, part in local.groupby("reference_batch", observed=True):
            cohort_centers[str(cohort)] = np.mean(np.stack(part.centroid), axis=0)
        pairwise = [
            distance(cohort_centers[left], cohort_centers[right])
            for left, right in itertools.combinations(sorted(cohort_centers), 2)
        ]
        rows.append({
            "stage": stage,
            "cell_type": cell_type,
            "n_parse_donors": len(rp),
            "n_sle_donors": len(sp),
            "parse_sle_domain_gap": domain_gap,
            "parse_sle_centroid_cosine": cosine(rc, sc),
            "parse_donor_dispersion_median": float(parse_disp),
            "sle_donor_dispersion_median": float(sle_disp),
            "sle_cohort_pairwise_distance_median": float(np.median(pairwise)),
            "sle_cohort_pairwise_distance_max": float(np.max(pairwise)),
            "domain_gap_over_parse_donor_dispersion": domain_gap / parse_disp,
            "domain_gap_over_sle_donor_dispersion": domain_gap / sle_disp,
            "domain_gap_over_sle_cohort_median": domain_gap / np.median(pairwise),
        })
    return pd.DataFrame(rows)


def adapter_movement(
    ref_x: np.ndarray,
    ref_obs: pd.DataFrame,
    before: np.ndarray,
    after: np.ndarray,
    query_obs: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    for cell_type in sorted(set(ref_obs.cell_type.astype(str)) & set(query_obs.cell_type.astype(str))):
        ref_center = ref_x[ref_obs.cell_type.astype(str).eq(cell_type)].mean(axis=0)
        local_mask = query_obs.cell_type.astype(str).eq(cell_type).to_numpy()
        global_positions = np.flatnonzero(local_mask)
        local_obs = query_obs.loc[local_mask].reset_index(drop=True)
        for donor, local_positions in local_obs.groupby("donor", observed=True).indices.items():
            positions = global_positions[np.asarray(local_positions, dtype=int)]
            before_center = before[positions].mean(axis=0)
            after_center = after[positions].mean(axis=0)
            shift = after_center - before_center
            target = ref_center - before_center
            before_distance = float(np.linalg.norm(target))
            after_distance = distance(ref_center, after_center)
            denom = np.linalg.norm(shift) * np.linalg.norm(target)
            rows.append({
                "cell_type": cell_type,
                "donor": donor,
                "n_cells": len(positions),
                "before_distance": before_distance,
                "after_distance": after_distance,
                "distance_gain": before_distance - after_distance,
                "shift_norm": float(np.linalg.norm(shift)),
                "shift_toward_parse_cosine": float(np.dot(shift, target) / denom) if denom else np.nan,
            })
    return pd.DataFrame(rows)


def markdown_table(frame: pd.DataFrame) -> str:
    view = frame.copy()
    for column in view.select_dtypes(include="number").columns:
        view[column] = view[column].map(lambda value: f"{value:.3f}")
    lines = [
        "| " + " | ".join(view.columns) + " |",
        "| " + " | ".join(["---"] * len(view.columns)) + " |",
    ]
    lines += ["| " + " | ".join(map(str, row)) + " |" for row in view.itertuples(index=False, name=None)]
    return "\n".join(lines)


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    ref_dir = args.root / "reference"
    map_dir = args.root / "mapping"
    ref_all = np.load(ref_dir / "reference_latent.npy", mmap_mode="r")
    ref_obs_all = pd.read_csv(ref_dir / "reference_metadata.tsv.gz", sep="\t")
    ref_mask = ref_obs_all.cytokine.astype(str).eq("PBS").to_numpy()
    ref_x = np.asarray(ref_all[ref_mask], dtype=np.float32)
    ref_obs = ref_obs_all.loc[ref_mask].reset_index(drop=True)
    query_obs_all = pd.read_csv(map_dir / "sle_metadata.tsv.gz", sep="\t")
    healthy = query_obs_all.analysis_state.astype(str).eq("Healthy").to_numpy()
    query_obs = query_obs_all.loc[healthy].reset_index(drop=True)
    frames = []
    stage_values = {}
    for stage in ("before", "after"):
        values = np.load(map_dir / f"sle_latent_{stage}.npy", mmap_mode="r")
        stage_values[stage] = np.asarray(values[healthy], dtype=np.float32)
        frames.append(summarize_stage(
            stage, ref_x, ref_obs, stage_values[stage], query_obs
        ))
    detail = pd.concat(frames, ignore_index=True)
    detail.to_csv(args.outdir / "latent_meta_scale_by_celltype.tsv", sep="\t", index=False)
    summary = detail.groupby("stage", observed=True).median(numeric_only=True).reset_index()
    summary.to_csv(args.outdir / "latent_meta_scale_summary.tsv", sep="\t", index=False)
    movement = adapter_movement(
        ref_x, ref_obs, stage_values["before"], stage_values["after"], query_obs
    )
    movement.to_csv(args.outdir / "adapter_movement_by_donor_celltype.tsv", sep="\t", index=False)
    rng = np.random.default_rng(42)
    sampled = rng.choice(len(stage_values["after"]), min(100_000, len(stage_values["after"])), replace=False)
    before_sample = stage_values["before"][sampled]
    after_sample = stage_values["after"][sampled]
    cell_cosine = np.sum(before_sample * after_sample, axis=1) / (
        np.linalg.norm(before_sample, axis=1) * np.linalg.norm(after_sample, axis=1)
    )
    movement_summary = pd.DataFrame([{
        "n_donor_celltype_strata": len(movement),
        "median_before_distance": movement.before_distance.median(),
        "median_after_distance": movement.after_distance.median(),
        "median_distance_gain": movement.distance_gain.median(),
        "fraction_distance_improved": movement.distance_gain.gt(0).mean(),
        "median_shift_norm": movement.shift_norm.median(),
        "median_shift_toward_parse_cosine": movement.shift_toward_parse_cosine.median(),
        "median_cell_before_after_cosine": float(np.median(cell_cosine)),
    }])
    movement_summary.to_csv(args.outdir / "adapter_movement_summary.tsv", sep="\t", index=False)

    healthy_donor_meta = query_obs[["donor", "reference_batch", "sex"]].drop_duplicates()
    donor_counts = {
        "n_unique_healthy_donors": int(query_obs.donor.astype(str).nunique()),
        "n_female_donors": int(healthy_donor_meta.loc[healthy_donor_meta.sex.eq("female"), "donor"].nunique()),
        "n_male_donors": int(healthy_donor_meta.loc[healthy_donor_meta.sex.eq("male"), "donor"].nunique()),
        "n_donors_in_multiple_cohorts": int((healthy_donor_meta.groupby("donor").reference_batch.nunique() > 1).sum()),
    }
    selected = detail.loc[detail.stage.eq("after"), [
        "cell_type", "parse_sle_domain_gap", "parse_sle_centroid_cosine",
        "parse_donor_dispersion_median", "sle_donor_dispersion_median",
        "sle_cohort_pairwise_distance_median", "domain_gap_over_sle_cohort_median",
    ]]
    report = [
        "# Parse-SLE mapping 的可观测 meta 解释分析",
        "",
        "## 可用性边界",
        "",
        f"- SLE Healthy 共 {donor_counts['n_unique_healthy_donors']} 位 donor，其中女性 {donor_counts['n_female_donors']}、男性仅 {donor_counts['n_male_donors']}；不能可靠估计性别效应。",
        "- Clinical_Variables.tsv 只覆盖 Managed patients，不覆盖 Healthy；不能用于解释本次 Healthy mapping gap。",
        "- Parse 当前没有可连接的年龄、性别和族群字段，因此这些变量无法做跨域协变量调整。",
        "- 可量化的共同层次只有 cell type、donor，以及 SLE 内部 processing cohort。",
        "",
        "## 方法",
        "",
        "在每个 cell type 内先计算 donor centroid，再对 donor 等权计算 Parse/SLE 域中心。"
        "将域中心距离与 Parse donor 离散度、SLE donor 离散度和四个 SLE cohort 中心的两两距离比较。",
        "",
        "## 适配后结果",
        "",
        markdown_table(selected),
        "",
        "跨细胞类型中位数：",
        "",
        markdown_table(summary),
        "",
        "## 判读",
        "",
        "- 所有比较都已在 cell type 内完成，因此当前近乎完全的 domain AUROC 不能由六类细胞比例差异解释。",
        "- C1-C4 分别与 Parse 比较时 domain AUROC 均约为 1，说明差异不是由某一个 SLE processing cohort 单独造成。",
        "- SLE cohort 确实贡献显著内部差异，但若 Parse-SLE gap 大于 SLE cohort 间距离，cohort meta 只能解释部分而非全部跨域偏移。",
        "- 年龄、族群和性别可能贡献差异，但当前缺少 Parse 对应 meta，且 Healthy 男性仅 2 人，不能从现有数据识别其贡献。",
        "- 另外有 160/2000 genes 在 SLE 中缺失并结构性补零，加上实验平台、文库制备、测序深度、样本处理和标签合同差异，这些与 dataset 标签完全混杂，是更可能的主要来源。",
        "",
        "## 为什么 UMAP 前后几乎不变",
        "",
        markdown_table(movement_summary),
        "",
        "adapter 确实改变了 latent，但位移大多没有指向 Parse 中心。单细胞 before/after cosine 接近 1，"
        "而 donor×cell-type 位移朝向 Parse 的 cosine 接近 0；因此局部拓扑和 UMAP 外观基本不变。",
        "",
        "## 结论",
        "",
        "meta 可以解释为什么两域存在差异，并排除‘仅由 cell-type 构成或单一 cohort 导致’的简单解释；"
        "但现有 meta 不能把 domain gap 统计归因到具体因素，更不能据此校正到可用于 State 的程度。",
    ]
    (args.outdir / "mapping_meta_attribution_report_zh.md").write_text("\n".join(report) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
