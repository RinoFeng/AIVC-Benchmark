#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_AUTO_SHAPE_TYPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt


BASE = Path(
    "/data/zyfeng/State/results/summary/"
    "parse_pbmc_all_completed_metrics_report_20260819"
)
FIG = BASE / "figures"
DE = BASE / "de_topk_choice"
OUT = BASE / "slides_ziyao_reuse_report_figures"
OUT.mkdir(parents=True, exist_ok=True)

PPTX_OUT = OUT / "aivc_ziyao_parse_pbmc_results_plan_reuse_figures_20260826.pptx"
OUTLINE_OUT = OUT / "aivc_ziyao_parse_pbmc_results_plan_reuse_figures_outline_zh_20260826.md"
CONTEXT_DATA = BASE / "metric_context_macro_by_heldout.csv"
CONTEXT_FIG = FIG / "heldout_context_model_lines_common_hvg2000.png"
CONTEXT_COUNT_OUT = BASE / "heldout_context_real_test_cell_counts.csv"
CONTEXT_COUNT_FILES = {
    "donor": Path(
        "/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/"
        "st_se_hvg2000_clean/donor8_train1_val3_test_zeroshot/seed_42/"
        "donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k/eval_best.ckpt/"
        "cell_eval_plus_hvg2000/delta/cell_eval_plus_delta_group_counts.csv"
    ),
    "celltype": Path(
        "/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/"
        "st_se_hvg2000_clean/celltype13_train1_val4_test_zeroshot/seed_42/"
        "celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt/"
        "cell_eval_plus_hvg2000/delta/cell_eval_plus_delta_group_counts.csv"
    ),
}

W, H = 13.333, 7.5
FONT = "Microsoft YaHei"

BG = "F5F1E8"
WHITE = "FFFFFF"
NAVY = "17384A"
INK = "20313A"
MUTED = "66767D"
TEAL = "087D78"
GREEN = "2D8B68"
ORANGE = "E46F2E"
AMBER = "C68A23"
RED = "B84B45"
BLUE = "3E7198"
LINE = "D9D5CA"
PALE_TEAL = "DDEFEA"
PALE_BLUE = "E1ECF3"
PALE_AMBER = "F5E8C9"
PALE_RED = "F3DFDC"
PALE_GRAY = "EBE9E2"


def rgb(value: str) -> RGBColor:
    return RGBColor.from_string(value)


def blank_slide(prs: Presentation):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = rgb(BG)
    return slide


def add_text(
    slide,
    text: str,
    x: float,
    y: float,
    w: float,
    h: float,
    size: float = 16,
    color: str = INK,
    bold: bool = False,
    align=PP_ALIGN.LEFT,
    valign=MSO_ANCHOR.TOP,
    margin: float = 0.03,
):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    frame = box.text_frame
    frame.clear()
    frame.word_wrap = True
    frame.margin_left = Inches(margin)
    frame.margin_right = Inches(margin)
    frame.margin_top = Inches(margin)
    frame.margin_bottom = Inches(margin)
    frame.vertical_anchor = valign
    p = frame.paragraphs[0]
    p.text = text
    p.alignment = align
    p.font.name = FONT
    p.font.size = Pt(size)
    p.font.bold = bold
    p.font.color.rgb = rgb(color)
    return box


def add_rect(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    fill: str = WHITE,
    line: str = LINE,
    radius: bool = True,
):
    shape_type = (
        MSO_AUTO_SHAPE_TYPE.ROUNDED_RECTANGLE
        if radius
        else MSO_AUTO_SHAPE_TYPE.RECTANGLE
    )
    shape = slide.shapes.add_shape(
        shape_type, Inches(x), Inches(y), Inches(w), Inches(h)
    )
    shape.fill.solid()
    shape.fill.fore_color.rgb = rgb(fill)
    shape.line.color.rgb = rgb(line)
    shape.line.width = Pt(0.8)
    return shape


def add_circle(slide, x: float, y: float, d: float, fill: str, line: str):
    shape = slide.shapes.add_shape(
        MSO_AUTO_SHAPE_TYPE.OVAL,
        Inches(x),
        Inches(y),
        Inches(d),
        Inches(d),
    )
    shape.fill.solid()
    shape.fill.fore_color.rgb = rgb(fill)
    shape.line.color.rgb = rgb(line)
    return shape


def add_header(slide, page: str, title: str, kicker: str = "PARSE-PBMC RESULTS"):
    add_text(slide, kicker, 0.55, 0.14, 4.2, 0.25, 9.5, ORANGE, True)
    add_text(slide, title, 0.55, 0.40, 11.75, 0.56, 24, NAVY, True)
    add_text(slide, page, 12.25, 0.17, 0.55, 0.22, 9.5, MUTED, True, PP_ALIGN.RIGHT)
    bar = slide.shapes.add_shape(
        MSO_AUTO_SHAPE_TYPE.RECTANGLE,
        Inches(0.55),
        Inches(1.02),
        Inches(12.2),
        Inches(0.025),
    )
    bar.fill.solid()
    bar.fill.fore_color.rgb = rgb(LINE)
    bar.line.fill.background()


def add_footer(slide, source: str):
    add_text(slide, source, 0.58, 7.10, 9.95, 0.22, 8.0, MUTED)
    add_text(slide, "Ziyao section | 2026-08-26", 10.82, 7.10, 1.93, 0.22, 8.0, MUTED, align=PP_ALIGN.RIGHT)


def add_shared_model_legend(slide, y: float = 1.12):
    items = [
        ("Context mean", "1F77B4", 1.58),
        ("Perturbation mean", "FF7F0E", 1.92),
        ("CellFlow", "2CA02C", 1.28),
        ("PerturbDiff", "D62728", 1.45),
        ("ST+HVG", "9467BD", 1.25),
        ("ST+SE", "8C564B", 1.13),
        ("Stack matched", "E377C2", 1.62),
    ]
    total = sum(width for _, _, width in items)
    x = (W - total) / 2
    for label, color, width in items:
        line = slide.shapes.add_shape(
            MSO_AUTO_SHAPE_TYPE.RECTANGLE,
            Inches(x),
            Inches(y + 0.12),
            Inches(0.22),
            Inches(0.035),
        )
        line.fill.solid()
        line.fill.fore_color.rgb = rgb(color)
        line.line.fill.background()
        add_text(slide, label, x + 0.27, y + 0.035, width - 0.29, 0.22, 9.5, INK, True)
        x += width


def add_takeaway(slide, text: str, y: float = 6.38, color: str = TEAL):
    fill = PALE_TEAL if color in {TEAL, GREEN} else PALE_AMBER
    add_rect(slide, 0.62, y, 12.05, 0.57, fill=fill, line=color)
    add_text(slide, "结论", 0.82, y + 0.12, 0.55, 0.24, 11, color, True)
    add_text(slide, text, 1.43, y + 0.09, 10.95, 0.34, 14, NAVY, True)


def add_card(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    body: str,
    fill: str = WHITE,
    accent: str = TEAL,
    title_size: float = 14,
    body_size: float = 12,
):
    add_rect(slide, x, y, w, h, fill=fill, line=LINE)
    stripe = slide.shapes.add_shape(
        MSO_AUTO_SHAPE_TYPE.RECTANGLE,
        Inches(x),
        Inches(y),
        Inches(0.08),
        Inches(h),
    )
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = rgb(accent)
    stripe.line.fill.background()
    add_text(slide, title, x + 0.22, y + 0.13, w - 0.34, 0.34, title_size, NAVY, True)
    add_text(slide, body, x + 0.22, y + 0.54, w - 0.35, h - 0.63, body_size, INK)


def add_image_fit(slide, path: Path, x: float, y: float, w: float, h: float):
    if not path.exists():
        raise FileNotFoundError(path)
    with Image.open(path) as image:
        iw, ih = image.size
    scale = min(w / iw, h / ih)
    nw, nh = iw * scale, ih * scale
    return slide.shapes.add_picture(
        str(path),
        Inches(x + (w - nw) / 2),
        Inches(y + (h - nh) / 2),
        width=Inches(nw),
        height=Inches(nh),
    )


def add_tag(slide, text: str, x: float, y: float, w: float, fill: str, color: str = WHITE):
    shape = slide.shapes.add_shape(
        MSO_AUTO_SHAPE_TYPE.ROUNDED_RECTANGLE,
        Inches(x),
        Inches(y),
        Inches(w),
        Inches(0.32),
    )
    shape.fill.solid()
    shape.fill.fore_color.rgb = rgb(fill)
    shape.line.fill.background()
    add_text(slide, text, x + 0.05, y + 0.035, w - 0.1, 0.20, 9.5, color, True, PP_ALIGN.CENTER)


def slide_comparison_setup(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R1", "先看比较对象：两类均值基线与两个 State 配置", "RESULTS READING GUIDE")

    # Left schematic: baseline formulas used in the benchmark.
    add_rect(slide, 0.62, 1.24, 6.02, 4.93, PALE_GRAY, LINE)
    add_tag(slide, "BASELINE", 0.88, 1.48, 1.08, TEAL)
    add_text(slide, "没有训练模型，只用可见数据构造预测", 2.10, 1.47, 4.05, 0.32, 17, NAVY, True)

    add_text(slide, "Context mean", 0.94, 2.05, 1.40, 0.27, 13.5, TEAL, True)
    add_rect(slide, 0.94, 2.40, 1.55, 0.76, WHITE, TEAL)
    add_text(slide, "同一 context\n可见非对照细胞", 1.04, 2.57, 1.35, 0.40, 11.2, INK, True, PP_ALIGN.CENTER)
    add_text(slide, "→", 2.56, 2.51, 0.35, 0.50, 18, TEAL, True, PP_ALIGN.CENTER)
    add_rect(slide, 2.98, 2.40, 1.24, 0.76, PALE_TEAL, TEAL)
    add_text(slide, "求均值\nμcontext", 3.10, 2.50, 1.00, 0.54, 11.5, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "→", 4.29, 2.51, 0.35, 0.50, 18, TEAL, True, PP_ALIGN.CENTER)
    add_rect(slide, 4.71, 2.40, 1.54, 0.76, WHITE, TEAL)
    add_text(slide, "该 context 下\n所有干预共用", 4.82, 2.57, 1.32, 0.40, 11.2, INK, True, PP_ALIGN.CENTER)
    add_text(slide, "检验是否只记住实验条件的平均状态", 1.05, 3.22, 5.08, 0.28, 11.5, MUTED, False, PP_ALIGN.CENTER)

    add_text(slide, "Perturbation mean", 0.94, 3.68, 1.72, 0.27, 13.5, BLUE, True)
    add_rect(slide, 0.94, 4.04, 1.58, 0.84, WHITE, BLUE)
    add_text(slide, "各可见 context\n计算 Δ(c,p)", 1.05, 4.23, 1.36, 0.42, 11.2, INK, True, PP_ALIGN.CENTER)
    add_text(slide, "→", 2.57, 4.21, 0.35, 0.50, 18, BLUE, True, PP_ALIGN.CENTER)
    add_rect(slide, 2.98, 4.04, 1.40, 0.84, PALE_BLUE, BLUE)
    add_text(slide, "跨 context\n等权平均 Δp", 3.09, 4.23, 1.18, 0.42, 11.2, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "→", 4.44, 4.21, 0.35, 0.50, 18, BLUE, True, PP_ALIGN.CENTER)
    add_rect(slide, 4.85, 4.04, 1.40, 0.84, WHITE, BLUE)
    add_text(slide, "目标 context\ncontrol + Δp", 4.96, 4.23, 1.18, 0.42, 11.2, INK, True, PP_ALIGN.CENTER)
    add_text(slide, "检验模型是否超过跨条件共享的 cytokine 响应", 1.05, 4.96, 5.08, 0.28, 11.5, MUTED, False, PP_ALIGN.CENTER)
    add_text(slide, "Δ(c,p)=μ(c,p)−μcontrol(c)", 1.12, 5.47, 4.96, 0.32, 13, NAVY, True, PP_ALIGN.CENTER)

    # Right schematic: State input/representation/output differences.
    add_rect(slide, 6.82, 1.24, 5.86, 4.93, WHITE, LINE)
    add_tag(slide, "STATE", 7.08, 1.48, 0.82, ORANGE)
    add_text(slide, "相同任务框架，不同输入表示与输出空间", 8.04, 1.47, 4.15, 0.32, 17, NAVY, True)

    add_text(slide, "ST+HVG", 7.10, 2.08, 1.10, 0.28, 14, TEAL, True)
    add_rect(slide, 7.10, 2.44, 1.40, 0.78, PALE_TEAL, TEAL)
    add_text(slide, "2,000 HVG\n表达", 7.24, 2.52, 1.12, 0.58, 11.5, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "→", 8.54, 2.54, 0.32, 0.48, 17, TEAL, True, PP_ALIGN.CENTER)
    add_rect(slide, 8.92, 2.44, 1.22, 0.78, WHITE, TEAL)
    add_text(slide, "State\n模型", 9.05, 2.52, 0.96, 0.58, 11.5, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "→", 10.18, 2.54, 0.32, 0.48, 17, TEAL, True, PP_ALIGN.CENTER)
    add_rect(slide, 10.56, 2.44, 1.72, 0.78, PALE_TEAL, TEAL)
    add_text(slide, "预测 2,000 HVG", 10.68, 2.70, 1.48, 0.26, 11.3, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "数据集特异、计算成本较低、native space 就是 HVG2000", 7.18, 3.30, 5.00, 0.27, 11.2, MUTED, False, PP_ALIGN.CENTER)

    add_text(slide, "ST+SE", 7.10, 3.78, 1.10, 0.28, 14, ORANGE, True)
    add_rect(slide, 7.10, 4.14, 1.38, 0.82, PALE_AMBER, AMBER)
    add_text(slide, "protein-coding\n表达", 7.21, 4.33, 1.16, 0.42, 10.8, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "→", 8.50, 4.27, 0.27, 0.48, 16, ORANGE, True, PP_ALIGN.CENTER)
    add_rect(slide, 8.81, 4.14, 1.34, 0.82, WHITE, AMBER)
    add_text(slide, "SE-600M\n预训练编码", 8.93, 4.33, 1.10, 0.42, 10.8, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "→", 10.17, 4.27, 0.27, 0.48, 16, ORANGE, True, PP_ALIGN.CENTER)
    add_rect(slide, 10.48, 4.14, 1.80, 0.82, PALE_AMBER, AMBER)
    add_text(slide, "State + decoder\nprotein-space 输出", 10.60, 4.30, 1.56, 0.46, 10.6, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "利用预训练表示、输出更广但成本更高；主比较再对齐到 common 2000HVG", 7.18, 5.07, 5.00, 0.42, 11.2, MUTED, False, PP_ALIGN.CENTER)
    add_text(slide, "比较结论必须区分：common-space 公平排名 vs native-space 原生能力", 7.15, 5.54, 5.07, 0.32, 12.4, NAVY, True, PP_ALIGN.CENTER)

    add_takeaway(slide, "Baseline 是必须超过的简单规则；ST+HVG 与 ST+SE 是两套完整配置，不是只替换一个输入特征。", 6.36)
    add_footer(slide, "Baseline 公式来自 State official mean baselines；ST+SE 主表使用 common 2000HVG 对齐结果")


def slide_common_overview(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R2", "公平主比较：模型已经能识别干预，但不同能力层并不同步")
    add_shared_model_legend(slide, 1.08)
    add_tag(slide, "新 donor", 0.75, 1.40, 1.1, TEAL)
    add_tag(slide, "新 cell type", 6.83, 1.40, 1.35, ORANGE)
    add_image_fit(
        slide,
        FIG / "radar_common_hvg2000_donor_ppt_all_with_stack.png",
        0.55,
        1.60,
        6.05,
        4.58,
    )
    add_image_fit(
        slide,
        FIG / "radar_common_hvg2000_celltype_ppt_all_with_stack.png",
        6.73,
        1.60,
        6.05,
        4.58,
    )
    add_takeaway(
        slide,
        "当前最可信的是干预身份和总体响应方向；精确 DEG 与条件特异机制仍是主要短板。",
        6.37,
    )
    add_footer(slide, "分层颜色：青=扰动识别｜蓝=效应恢复｜橙=关键基因识别｜红=分布预测；Stack 的 4 个 PCA 分布指标为 N/A")


def slide_donor(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R3", "新 donor：State 系列总体领先，可用于跨个体候选优先级筛选")
    add_image_fit(
        slide,
        FIG / "bar_points_common_hvg2000_donor.png",
        0.45,
        1.18,
        9.2,
        5.02,
    )
    add_card(slide, 9.78, 1.28, 2.85, 1.08, "识别干预", "PDS：ST+SE 0.79", PALE_TEAL, GREEN, 13.5, 12)
    add_card(slide, 9.78, 2.50, 2.85, 1.08, "总体方向", "Pearson Δ：0.35", PALE_BLUE, BLUE, 13.5, 12)
    add_card(slide, 9.78, 3.72, 2.85, 1.08, "核心 DEG", "Signed@100：15.5%", PALE_AMBER, AMBER, 13.5, 12)
    add_card(slide, 9.78, 4.94, 2.85, 1.08, "单细胞分布", "Energy：0.27，越低越好", PALE_TEAL, TEAL, 13.5, 11.5)
    add_takeaway(slide, "可辅助判断哪些干预更可能跨个体保持整体反应；不能直接输出精确 biomarker 清单。", 6.37)
    add_footer(slide, "分层颜色：青=扰动识别｜蓝=效应恢复｜橙=关键基因识别｜红=分布预测；柱=均值，点=Donor3/4/6，线=波动")


def slide_celltype(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R4", "新 cell type：整体响应可识别，但细胞类型特异机制尚未稳定恢复")
    add_image_fit(
        slide,
        FIG / "bar_points_common_hvg2000_celltype.png",
        0.45,
        1.18,
        9.2,
        5.02,
    )
    add_card(slide, 9.78, 1.28, 2.85, 1.08, "识别干预", "PDS：ST+SE 0.95", PALE_TEAL, GREEN, 13.5, 12)
    add_card(slide, 9.78, 2.50, 2.85, 1.08, "总体方向", "Pearson Δ：0.41", PALE_BLUE, BLUE, 13.5, 12)
    add_card(slide, 9.78, 3.72, 2.85, 1.08, "核心 DEG", "Signed@100：仅 5.3%", PALE_RED, RED, 13.5, 12)
    add_card(slide, 9.78, 4.94, 2.85, 1.08, "Native full-protein", "PDS 0.96；Pearson Δ 0.36；Top100 0.6%", PALE_AMBER, AMBER, 13.0, 10.7)
    add_takeaway(slide, "适合做总体 response triage；full-protein 仍显示 identity/global 较强，但精确 DEG 不足以单独支持 MoA 或 off-target 结论。", 6.37, AMBER)
    add_footer(slide, "分层颜色：青=扰动识别｜蓝=效应恢复｜橙=关键基因识别｜红=分布预测；主图=common 2000HVG")


def plot_heldout_context_comparison() -> None:
    """Plot per-context model trajectories using only the common-HVG benchmark."""
    context = pd.read_csv(CONTEXT_DATA)
    metrics = [
        "discrimination_score_cosine",
        "pearson_delta",
        "signed_recovery_at_100",
        "energy_distance_pca",
    ]
    context = context[
        context["gene_space"].eq("hvg2000")
        & context["task"].isin(["donor", "celltype"])
        & context["metric"].isin(metrics)
    ].copy()
    if context.empty:
        raise RuntimeError(f"No common-HVG context data found in {CONTEXT_DATA}")

    model_order = [
        "Context mean",
        "Perturbation mean",
        "CellFlow",
        "PerturbDiff",
        "ST+HVG",
        "ST+SE",
        "Stack matched",
    ]
    styles = {
        "Context mean": dict(color="#6B7280", linestyle="--", marker="s", linewidth=3.1, markerfacecolor="white"),
        "Perturbation mean": dict(color="#111827", linestyle="--", marker="D", linewidth=3.1, markerfacecolor="white"),
        "CellFlow": dict(color="#2CA02C", linestyle="-", marker="o", linewidth=2.35),
        "PerturbDiff": dict(color="#D62728", linestyle="-", marker="o", linewidth=2.35),
        "ST+HVG": dict(color="#9467BD", linestyle="-", marker="o", linewidth=2.35),
        "ST+SE": dict(color="#8C564B", linestyle="-", marker="o", linewidth=2.75),
        "Stack matched": dict(color="#E377C2", linestyle=":", marker="^", linewidth=2.35),
    }
    display_name = {
        "Context mean": "Context mean (baseline)",
        "Perturbation mean": "Perturbation mean (baseline)",
        "Stack matched": "Stack matched*",
    }
    count_rows = []
    for task, path in CONTEXT_COUNT_FILES.items():
        counts = pd.read_csv(path)
        group_col = "donor" if task == "donor" else "cell_type"
        counts = counts.groupby(group_col, as_index=False)["n_real"].sum()
        counts = counts.rename(columns={group_col: "heldout", "n_real": "real_test_perturbed_cells"})
        counts["heldout"] = counts["heldout"].replace(
            {"B Intermediate/Memory": "B Intermediate-Memory"}
        )
        counts.insert(0, "task", task)
        count_rows.append(counts)
    count_table = pd.concat(count_rows, ignore_index=True)
    count_table["rank_more_to_fewer_cells"] = count_table.groupby("task")[
        "real_test_perturbed_cells"
    ].rank(method="first", ascending=False).astype(int)
    count_table = count_table.sort_values(["task", "rank_more_to_fewer_cells"])
    count_table.to_csv(CONTEXT_COUNT_OUT, index=False)
    heldout_order = {
        task: count_table[count_table["task"].eq(task)]["heldout"].tolist()
        for task in ["donor", "celltype"]
    }
    heldout_count = count_table.set_index(["task", "heldout"])["real_test_perturbed_cells"].to_dict()
    heldout_label = {
        "B Intermediate-Memory": "B Int/Memory",
        "CD14 Mono": "CD14 Mono",
        "CD4 Memory": "CD4 Memory",
        "pDC": "pDC",
    }

    def format_cell_count(value: int) -> str:
        if value >= 1_000_000:
            return f"{value / 1_000_000:.2f}M"
        return f"{value / 1_000:.0f}k"
    metric_title = {
        "discrimination_score_cosine": "Perturbation identity\nPDS cosine ↑",
        "pearson_delta": "Global effect\nPearson Δ ↑",
        "signed_recovery_at_100": "Key-gene recovery\nSigned@100 ↑",
        "energy_distance_pca": "Distribution recovery\nEnergy distance PCA ↓",
    }
    metric_color = {
        "discrimination_score_cosine": "#0F8B8D",
        "pearson_delta": "#3B6FB6",
        "signed_recovery_at_100": "#E69F00",
        "energy_distance_pca": "#C44E52",
    }
    metric_ylim = {
        ("donor", "discrimination_score_cosine"): (0.45, 0.88),
        ("celltype", "discrimination_score_cosine"): (0.45, 1.03),
        ("donor", "pearson_delta"): (-0.15, 0.45),
        ("celltype", "pearson_delta"): (-0.15, 0.66),
        ("donor", "signed_recovery_at_100"): (0.0, 0.22),
        ("celltype", "signed_recovery_at_100"): (0.0, 0.19),
        ("donor", "energy_distance_pca"): (0.0, 7.0),
        ("celltype", "energy_distance_pca"): (0.0, 9.8),
    }

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.titlesize": 16,
            "axes.labelsize": 13,
            "xtick.labelsize": 12.5,
            "ytick.labelsize": 12.0,
        }
    )
    # Two task rows by four capability-layer columns keeps the layer structure explicit.
    fig, axes = plt.subplots(2, 4, figsize=(24.0, 9.6), dpi=180)
    for row, task in enumerate(["donor", "celltype"]):
        for col, metric in enumerate(metrics):
            ax = axes[row, col]
            sub = context[(context["task"].eq(task)) & (context["metric"].eq(metric))]
            pivot = sub.pivot_table(
                index="model", columns="heldout", values="context_macro_mean", aggfunc="mean"
            ).reindex(index=model_order, columns=heldout_order[task])
            x = np.arange(len(pivot.columns))

            baseline_a = pivot.loc["Context mean"].to_numpy(dtype=float)
            baseline_b = pivot.loc["Perturbation mean"].to_numpy(dtype=float)
            ax.fill_between(
                x,
                np.minimum(baseline_a, baseline_b),
                np.maximum(baseline_a, baseline_b),
                color="#9CA3AF",
                alpha=0.18,
                zorder=0,
            )
            for model in model_order:
                values = pivot.loc[model].to_numpy(dtype=float)
                if not np.isfinite(values).any():
                    continue
                style = styles[model].copy()
                markerfacecolor = style.pop("markerfacecolor", style["color"])
                ax.plot(
                    x,
                    values,
                    label=display_name.get(model, model),
                    markersize=7.2 if model in {"Context mean", "Perturbation mean", "ST+SE"} else 6.3,
                    markeredgewidth=1.4,
                    markeredgecolor=style["color"],
                    markerfacecolor=markerfacecolor,
                    zorder=4 if model in {"Context mean", "Perturbation mean", "ST+SE"} else 3,
                    **style,
                )

            if row == 0:
                ax.set_title(
                    metric_title[metric],
                    pad=11,
                    fontweight="bold",
                    color=metric_color[metric],
                    bbox=dict(
                        boxstyle="round,pad=0.28",
                        facecolor=metric_color[metric] + "14",
                        edgecolor=metric_color[metric],
                        linewidth=1.0,
                    ),
                )
            ax.set_xticks(x)
            ax.set_xticklabels(
                [
                    f"{heldout_label.get(label, label)}\n(n={format_cell_count(heldout_count[(task, label)])})"
                    for label in pivot.columns
                ],
                rotation=18 if task == "celltype" else 0,
                ha="right" if task == "celltype" else "center",
            )
            ax.set_ylim(*metric_ylim[(task, metric)])
            ax.grid(axis="y", color="#D1D5DB", linewidth=0.8, alpha=0.75)
            ax.axhline(0, color="#9CA3AF", linewidth=0.8, zorder=1)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#9CA3AF")
            if col == 0:
                ax.set_ylabel("Context macro mean")
            if metric == "energy_distance_pca":
                ax.text(
                    0.97,
                    0.94,
                    "Stack: N/A",
                    transform=ax.transAxes,
                    ha="right",
                    va="top",
                    fontsize=10.2,
                    color="#E377C2",
                    fontweight="bold",
                )

    handles, labels = axes[0, 0].get_legend_handles_labels()
    legend = fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.992),
        ncol=4,
        frameon=True,
        fontsize=13.0,
        columnspacing=1.45,
        handlelength=2.7,
        title="Gray band = range between the two mean baselines",
        title_fontsize=11.5,
    )
    legend.get_frame().set_facecolor("#F3F4F6")
    legend.get_frame().set_edgecolor("#6B7280")
    fig.text(0.012, 0.59, "Held-out donor", rotation=90, ha="center", va="center", fontsize=15.5, fontweight="bold", color="#17384A")
    fig.text(0.012, 0.235, "Held-out cell type", rotation=90, ha="center", va="center", fontsize=15.5, fontweight="bold", color="#17384A")
    fig.text(
        0.99,
        0.012,
        "More real test perturbed cells (expected easier) → fewer cells (expected harder); sample size is a proxy only.\n"
        "↑ higher is better; ↓ lower is better. * Stack uses matched-stratified sampling and has no frozen-PCA Energy metric.",
        ha="right",
        va="bottom",
        fontsize=11.0,
        color="#4B5563",
    )
    fig.tight_layout(rect=[0.035, 0.095, 0.992, 0.825], h_pad=1.55, w_pad=1.15)
    fig.savefig(CONTEXT_FIG, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def slide_context_comparison(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R5", "四层能力在不同 context 上并不同步")
    add_image_fit(slide, CONTEXT_FIG, 0.45, 1.12, 12.42, 5.08)
    add_takeaway(
        slide,
        "按真实测试细胞数从多到少排列：pDC 少样本且多层退化；但 Donor4 细胞最少却并非所有指标最差，说明样本量只是难度代理。",
        6.36,
        AMBER,
    )
    add_footer(slide, "context 按真实测试扰动细胞数从多到少排列｜四层指标｜灰带=baseline 范围｜Stack Energy=N/A")


def slide_de(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R6", "DEG 证据要分“强效应核心”和“广义响应集合”")
    add_tag(slide, "真实 DE 数分布", 0.72, 1.18, 1.42, TEAL)
    add_image_fit(
        slide,
        DE / "real_de_count_distribution_ecdf_common_hvg2000.png",
        0.5,
        1.42,
        5.15,
        4.65,
    )
    add_tag(slide, "Top-K 敏感性：donor", 5.92, 1.18, 1.72, BLUE)
    add_image_fit(
        slide,
        DE / "topk_metric_curves_donor_common_hvg2000.png",
        5.78,
        1.48,
        6.98,
        2.02,
    )
    add_tag(slide, "Top-K 敏感性：cell type", 5.92, 3.65, 1.95, ORANGE)
    add_image_fit(
        slide,
        DE / "topk_metric_curves_celltype_common_hvg2000.png",
        5.78,
        3.90,
        6.98,
        2.02,
    )
    add_takeaway(slide, "Top100 看强效应核心；Top500 / N_real 看广义恢复。显著 DE 数本身不能当性能，需防止“几乎全判 DE”。", 6.37, AMBER)
    add_footer(slide, "原图复用 | N_real 中位数：donor 658，celltype 497；DE 主表需联合方向与 PR-AUC")


def slide_heterogeneity(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R7", "真实难点来自实验条件：弱响应和新细胞类型更容易失真")
    add_tag(slide, "新 donor", 0.72, 1.17, 1.1, TEAL)
    add_image_fit(
        slide,
        FIG / "cytokine_strength_common_hvg2000_donor.png",
        0.50,
        1.46,
        6.05,
        4.72,
    )
    add_tag(slide, "新 cell type", 6.85, 1.17, 1.35, ORANGE)
    add_image_fit(
        slide,
        FIG / "cytokine_strength_common_hvg2000_celltype.png",
        6.72,
        1.46,
        6.05,
        4.72,
    )
    add_takeaway(slide, "强响应通常更容易恢复，但模型和条件差异仍很大；早研报告必须同时给均值、误差条和 worst-context。", 6.37)
    add_footer(slide, "原图复用 | 横轴=真实响应强度；每个点=模型 × held-out context × cytokine")


def slide_cytokine_predictability(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R8", "不同 cytokine 的可预测性：总体方向与关键基因是两件事")
    add_image_fit(
        slide,
        FIG / "cytokine_baseline_group_factor_boxplots_pearson_delta_common_hvg2000.png",
        0.42,
        1.15,
        9.35,
        5.08,
    )
    add_card(slide, 9.88, 1.23, 2.72, 0.93, "新 donor | 总体方向", "73% cytokine 超过较强 baseline", PALE_TEAL, TEAL, 12.5, 10.8)
    add_card(slide, 9.88, 2.26, 2.72, 0.93, "新 donor | Signed@100", "98% 超过 baseline", PALE_BLUE, BLUE, 12.5, 10.8)
    add_card(slide, 9.88, 3.29, 2.72, 0.93, "新 cell type | 总体方向", "97% 超过 baseline", PALE_TEAL, GREEN, 12.5, 10.8)
    add_card(slide, 9.88, 4.32, 2.72, 0.93, "新 cell type | Signed@100", "仅 1% 超过 baseline", PALE_RED, RED, 12.5, 10.8)
    add_card(
        slide,
        9.88,
        5.35,
        2.72,
        0.82,
        "影响因素",
        "训练/测试量相关性弱；donor 的真实 DEG 数更有解释力",
        PALE_AMBER,
        AMBER,
        11.8,
        9.5,
    )
    add_takeaway(slide, "新 cell type 下可用于总体 response 排序，但关键 DEG/方向仍应视为实验假设；单纯增加同分布细胞数不是充分解法。", 6.37, AMBER)
    add_footer(slide, "common 2000HVG | 箱线图按 ST+SE 是否超过较强 baseline 分组；点=cytokine；检验=Mann-Whitney + BH-FDR")


def slide_summary(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R7", "阶段总结：按研发问题选模型，不用单一总分选“冠军”", "RESULTS SUMMARY")

    headers = ["模型", "当前优势", "早研可用点", "主要风险"]
    xs = [0.60, 2.12, 5.10, 8.74]
    ws = [1.43, 2.90, 3.56, 3.98]
    for x, w, header in zip(xs, ws, headers):
        add_rect(slide, x, 1.24, w, 0.50, NAVY, NAVY, False)
        add_text(slide, header, x + 0.06, 1.36, w - 0.12, 0.22, 11.5, WHITE, True, PP_ALIGN.CENTER)

    rows = [
        ("ST+SE", "身份 / 总体方向 / donor 分布", "跨个体候选排序", "celltype 精确 DEG 仍弱", PALE_TEAL),
        ("ST+HVG", "donor 稳定、协方差结构", "稳健通用基线", "精细机制恢复有限", PALE_BLUE),
        ("PerturbDiff", "celltype 身份和总体方向", "新细胞类型 response triage", "分布与 DEG 不总同步", PALE_AMBER),
        ("CellFlow", "donor DEG / 距离指标有竞争力", "广义响应集合参考", "DE 过度检出；celltype 波动", PALE_RED),
        ("Stack", "特定 context 下有补充信号", "作为模型组合证据", "matched-sampled，口径特殊", PALE_GRAY),
        ("均值基线", "揭示共享干预结构", "判断模型是否真正增益", "不能恢复条件特异效应", PALE_GRAY),
    ]
    y = 1.80
    for model, strength, use, risk, fill in rows:
        for x, w in zip(xs, ws):
            add_rect(slide, x, y, w, 0.64, fill, LINE, False)
        add_text(slide, model, xs[0] + 0.07, y + 0.17, ws[0] - 0.14, 0.25, 11, NAVY, True, PP_ALIGN.CENTER)
        add_text(slide, strength, xs[1] + 0.08, y + 0.10, ws[1] - 0.16, 0.44, 10.5, INK)
        add_text(slide, use, xs[2] + 0.08, y + 0.10, ws[2] - 0.16, 0.44, 10.5, INK)
        add_text(slide, risk, xs[3] + 0.08, y + 0.10, ws[3] - 0.16, 0.44, 10.5, INK)
        y += 0.68

    add_rect(slide, 0.62, 6.02, 12.05, 0.84, PALE_AMBER, AMBER)
    add_text(slide, "口径边界", 0.83, 6.20, 1.05, 0.25, 12, AMBER, True)
    add_text(
        slide,
        "common 2000HVG 用于公平横向比较；native-space 只表示原生能力上限。ST+SE donor/celltype full-protein 与 Stack matched-sampled 不直接参与同表排名。",
        1.88,
        6.13,
        10.42,
        0.47,
        12.5,
        NAVY,
        True,
    )
    add_footer(slide, "结论覆盖 identity / global effect / DEG / distribution / robustness；机制与不确定性仍待补齐")


def slide_results_conclusion_and_limits(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "R9", "阶段总结与下一步：当前结论、主要不足、未来计划", "SUMMARY & ROADMAP")

    columns = [
        (
            0.62,
            "01",
            "当前结论",
            TEAL,
            PALE_TEAL,
            [
                ("ST+SE 当前整体领先", "donor 多层指标最稳；celltype 的身份识别和总体方向较强。"),
                ("机制恢复仍是短板", "celltype Signed@100 很低，简单 perturbation mean 仍有竞争力。"),
                ("难度不只由样本量决定", "donor 更受真实效应强度影响；celltype 主要受条件异质性限制。"),
                ("目前适合早研粗筛", "可做候选排序和 response triage，不能替代 biomarker、MoA 或安全性实验。"),
            ],
        ),
        (
            4.75,
            "02",
            "主要不足",
            AMBER,
            PALE_AMBER,
            [
                ("任务与数据仍窄", "当前以 Parse-PBMC cytokine 为主；小分子、剂量、时间和疾病数据不足。"),
                ("比较口径未完全闭合", "并非所有模型都覆盖 full-protein、native Eval+ 和 frozen-PCA。"),
                ("训练资源有限", "随机种子、超参搜索和训练预算不足，不能代表模型理论上限。"),
                ("外部验证未闭环", "equal-cell repeated DE、机制通路、毒性终点和独立实验仍待补齐。"),
            ],
        ),
        (
            8.88,
            "03",
            "未来计划",
            BLUE,
            PALE_BLUE,
            [
                ("补早研任务", "加入剂量-效应、时间-效应、few-shot、未见及组合干预。"),
                ("补关键数据", "纳入 Tahoe100M、多剂量多时间点、疾病与安全性数据。"),
                ("补模型与统计", "统一 full-space、随机种子、uncertainty 和外部性能门槛。"),
                ("建立研发闭环", "以患者级 IBD anti-TNF 为起点，输出候选、证据等级与验证建议。"),
            ],
        ),
    ]
    for x, num, heading, accent, fill, items in columns:
        add_rect(slide, x, 1.24, 3.83, 4.96, fill, accent)
        add_tag(slide, num, x + 0.26, 1.49, 0.62, accent)
        add_text(slide, heading, x + 1.02, 1.46, 2.38, 0.38, 18, NAVY, True)
        y = 2.04
        for idx, (title, body) in enumerate(items, start=1):
            add_circle(slide, x + 0.28, y + 0.03, 0.34, accent, accent)
            add_text(slide, str(idx), x + 0.325, y + 0.075, 0.25, 0.23, 9.5, WHITE, True, PP_ALIGN.CENTER)
            add_text(slide, title, x + 0.76, y, 2.72, 0.28, 12.4, accent, True)
            add_text(slide, body, x + 0.76, y + 0.34, 2.72, 0.55, 10.9, INK)
            y += 0.98

    add_takeaway(
        slide,
        "决策建议：以 ST+SE 作为优先验证对象，但把小分子、剂量/时间和独立数据验证作为进入研发决策前的必要门槛。",
        6.36,
        AMBER,
    )
    add_footer(slide, "common 2000HVG 用于公平主排名；native-space、Stack matched 和缺失模块单独标注")


def slide_benchmark_plan(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "P1", "下一阶段 Benchmark：已建立什么，还需要补什么", "ROADMAP")

    add_rect(slide, 0.62, 1.25, 5.86, 4.90, PALE_TEAL, TEAL)
    add_tag(slide, "01", 0.88, 1.50, 0.64, TEAL)
    add_text(slide, "已建立：Parse-PBMC 标准化测评", 1.68, 1.48, 4.35, 0.34, 18, NAVY, True)
    add_text(slide, "数据与任务", 0.92, 2.08, 1.35, 0.28, 13, TEAL, True)
    add_text(
        slide,
        "• PBMC 细胞因子干预数据\n• unseen donor + unseen cell type\n• common 2000-HVG + native gene space",
        2.12,
        2.01,
        3.92,
        1.02,
        13.2,
        INK,
    )
    add_text(slide, "模型覆盖", 0.92, 3.22, 1.35, 0.28, 13, TEAL, True)
    add_text(
        slide,
        "• State（HVG / SE）、CellFlow、PerturbDiff\n• Stack 特殊 protocol + 两类 mean baseline",
        2.12,
        3.15,
        3.92,
        0.78,
        13.2,
        INK,
    )
    add_text(slide, "流程产物", 0.92, 4.18, 1.35, 0.28, 13, TEAL, True)
    add_text(
        slide,
        "• frozen split / gene space / PCA\n• cell-eval + 分层扩展指标\n• held-out context 宏平均、误差与失败分析",
        2.12,
        4.11,
        3.92,
        1.10,
        13.2,
        INK,
    )
    add_text(slide, "当前回答：模型能否识别干预、还原总体响应和关键基因，并跨实验条件保持稳定。", 0.92, 5.48, 5.05, 0.42, 12.3, NAVY, True)

    add_rect(slide, 6.85, 1.25, 5.86, 4.90, PALE_AMBER, AMBER)
    add_tag(slide, "02", 7.11, 1.50, 0.64, AMBER)
    add_text(slide, "下一步：补齐早研开发问题与数据", 7.91, 1.48, 4.35, 0.34, 18, NAVY, True)
    add_text(slide, "新增任务", 7.15, 2.08, 1.35, 0.28, 13, AMBER, True)
    add_text(
        slide,
        "• 剂量-效应与时间-效应预测\n• few-shot：少量新实验能否快速适配\n• 完全未见干预 / 组合干预外推\n• 补全模型、随机种子与 uncertainty",
        8.35,
        2.01,
        3.95,
        1.36,
        13.2,
        INK,
    )
    add_text(slide, "新增数据", 7.15, 3.62, 1.35, 0.28, 13, AMBER, True)
    add_text(
        slide,
        "• Tahoe100M：小分子 × cell line × dose\n• 多时间点 / 多剂量单细胞数据\n• 疾病相关、毒性 / 安全性终点数据\n• 独立外部数据集做跨实验室验证",
        8.35,
        3.55,
        3.95,
        1.36,
        13.2,
        INK,
    )
    add_text(slide, "目标回答：什么模型适合候选粗筛、剂量优化、机制假设或安全性预警，以及在哪些条件下会失效。", 7.15, 5.48, 5.05, 0.42, 12.3, NAVY, True)

    add_takeaway(slide, "从单一细胞因子 zero-shot，扩展到小分子、剂量、时间、低样本适配和独立验证。", 6.30)
    add_footer(slide, "下一阶段重点：任务扩展 + 数据补全 + 模型补全，而不是继续堆叠同类指标")


def slide_rnd_application(prs: Presentation):
    slide = blank_slide(prs)
    add_header(slide, "P1", "研发应用起点：IBD 抗 TNF 治疗响应重建", "R&D APPLICATION")

    steps = [
        ("01", "患者输入", "治疗前肠黏膜\n单细胞状态", TEAL, PALE_TEAL),
        ("02", "虚拟干预", "anti-TNF\nadalimumab / infliximab", BLUE, PALE_BLUE),
        ("03", "预测输出", "炎症下降 + 组织修复\n正常免疫保留", ORANGE, PALE_AMBER),
        ("04", "患者级验证", "真实治疗后样本\nresponder / clinical score", GREEN, PALE_TEAL),
    ]
    xs = [0.62, 3.82, 7.02, 10.22]
    for idx, ((num, title, body, accent, fill), x) in enumerate(zip(steps, xs)):
        add_rect(slide, x, 1.42, 2.52, 3.25, fill, accent)
        add_tag(slide, num, x + 0.20, 1.68, 0.58, accent)
        add_text(slide, title, x + 0.20, 2.27, 2.08, 0.40, 17, NAVY, True)
        add_text(slide, body, x + 0.20, 2.92, 2.10, 0.92, 13.5, INK)
        if idx < len(steps) - 1:
            add_text(slide, "→", x + 2.58, 2.70, 0.48, 0.45, 25, MUTED, True, PP_ALIGN.CENTER)

    add_card(slide, 0.72, 4.95, 3.72, 1.03, "药效", "疾病程序是否逆转、组织是否修复", PALE_TEAL, GREEN, 13, 11.5)
    add_card(slide, 4.80, 4.95, 3.72, 1.03, "选择性", "是否只影响致病细胞而非广泛抑制", PALE_BLUE, BLUE, 13, 11.5)
    add_card(slide, 8.88, 4.95, 3.72, 1.03, "稳健与安全", "跨患者一致、正常细胞损伤可控", PALE_AMBER, AMBER, 13, 11.5)
    add_takeaway(slide, "最终交付应是“候选 + 证据等级 + 风险边界 + 推荐实验”，而不是一个孤立模型分数。", 6.30)
    add_footer(slide, "首个闭环：leave-patient-out；后续扩展新靶点、药物重定位和组合治疗")


def write_outline():
    text = """# AIVC 项目汇报：ziyao 部分修订大纲

## 总页数控制

- 建议全稿采用紧凑配置：背景 2 页 + 课题设计 4 页 + 何进结果方法 4 页 + ziyao 10 页 = 20 页。
- ziyao 部分为 10 页：Parse-PBMC 结果 8 页，结论/不足/计划合并 1 页，研发应用 1 页。
- 建议 ziyao 讲述 11-13 分钟，全场控制在 30 分钟内。
- 本版包含比较对象示意页、含 Stack 的 12 指标雷达图、baseline 阴影柱状图、held-out context 四层折线矩阵，以及“结论 + 不足 + 未来计划”三栏收束页。

## 指标解释框架

按附件中的六层框架读取结果，而不是把所有指标压成一个总分：

1. Perturbation identity：是否识别出正确干预，核心为 PDS。
2. Global effect：总体变化方向、排序和强度是否正确，核心为 Pearson/Spearman delta、delta cosine、norm bias。
3. DEG recovery：是否找回关键响应基因且方向正确，核心为 Overlap/Signed@K、Recovery@N_real、PR-AUC。
4. Distribution recovery：是否恢复单细胞分布和变异结构，核心为 Energy、MMD、SWD、covariance。
5. Biological mechanism：通路与机制是否正确，当前尚未形成正式主结果。
6. Robustness / uncertainty：是否跨 donor/cell type 稳定，当前用 held-out 点、误差条和 worst-context 表达，正式 uncertainty 尚待补齐。

## 逐页排版与讲述

| 页 | 标题 | 复用原图 | 讲述重点 | 建议时长 |
|---:|---|---|---|---:|
| R1 | 比较对象说明 | 两个流程示意图 | 解释 Context/Perturbation mean 的真实公式，以及 ST+HVG 与 ST+SE 的输入表示、输出空间和成本差异。 | 1.2 min |
| R2 | 公平主比较总体版图 | donor/celltype 12 指标雷达图 | Stack 展示已有 8 项，4 个 PCA 分布指标留空；雷达是任务内相对分，不是准确率。 | 1.2 min |
| R3 | 新 donor 结果 | baseline 阴影 + held-out 点柱状图 | ST+SE / ST+HVG 跨 donor 较稳；可做候选排序，不能输出精确 biomarker。 | 1.2 min |
| R4 | 新 cell type 结果 | baseline 阴影 + held-out 点柱状图 | PDS/总体方向尚可，但 Signed@100 低且简单 baseline 很强，说明条件特异机制未学稳。 | 1.2 min |
| R5 | Held-out context 四层差异 | donor/celltype × 四层指标折线矩阵 | Context 按真实测试扰动细胞数从多到少排列并标注 n；展示 PDS、Pearson Δ、Signed@100 与 Energy，强调样本量只是难度代理。 | 1.2 min |
| R6 | DEG 证据边界 | N_real ECDF + donor/celltype Top-K 曲线 | Top100 是强效应核心，Top500/Nreal 是广义恢复；显著 DE 数不是越多越好。 | 1.3 min |
| R7 | 异质性与 cytokine 强度 | donor/celltype cytokine strength 原图 | 强响应通常更容易恢复；弱响应与新 cell type 风险更大。 | 1.0 min |
| R8 | 不同 cytokine 的可预测性 | cytokine 因素散点图 | Pearson 层多数超过 baseline，但 celltype Signed@100 仅 1%；样本量不是主要解释因素。 | 1.2 min |
| R9 | 阶段总结与下一步 | 当前结论 / 主要不足 / 未来计划三栏 | ST+SE 当前整体最好；同时明确数据、口径、资源和验证缺口，并给出剂量、时间、few-shot、Tahoe 与外部验证路线。 | 1.8 min |
| P1 | 研发应用 | IBD anti-TNF 四步闭环 | 治疗前患者 + 干预 → 预测治疗后 → 患者级验证；同时评价药效、细胞选择性和安全。 | 1.3 min |

## 面向药企早研的统一表述

- 当前可支持：候选干预粗筛、相对排序、总体响应方向和跨条件失败风险识别。
- 当前可生成假设：受影响基因集合、潜在通路和细胞选择性，需要独立实验确认。
- 当前不能支持：精确 biomarker panel、毒性/安全窗、剂量时间依赖、患者 responder 和临床疗效结论。
- Common 2000HVG 回答“同一张试卷谁更强”；native-space 回答“各自原生流程能力上限”，两者不能混排。
- Stack matched-sampled 属于特殊 protocol，只作为补充证据，不与 standard full-prediction 简单等价。

## 结果页核心数字

- Donor common-HVG：ST+SE PDS 0.79，Pearson delta 0.35，Signed recovery@100 0.155，Recovery@N_real 0.482。
- Celltype common-HVG：ST+SE PDS 0.95，Pearson delta 0.41，但 Signed recovery@100 仅 0.053；简单 perturbation mean 在 DEG 层仍有竞争力。
- Context 稳健性：测试扰动细胞数从多到少为 Donor6/3/4 和 CD4/CD14/B/pDC。pDC 少样本且多层退化；但 Donor4 细胞最少却不是所有指标最差，因此细胞数只能作为难度代理。ST+SE celltype PDS 仍高，但 Perturbation mean 的 Signed@100 在四个 context 中均更高。
- Cytokine 层：ST+SE 的 Pearson delta 在 donor/celltype 分别对 73%/97% cytokine 超过较强 baseline；Signed@100 对应为 98%/1%。
- 训练/测试细胞数与 Pearson 增益相关性弱；donor 中真实 DEG 数与 Pearson 增益 rho=0.44，而 celltype 中仅 0.02。
- N_real 中位数：donor 658，celltype 497。因此 Top100 适合严格核心，Top500/N_real 适合广义恢复。
- CellFlow donor 预测显著 DE 接近整个 HVG2000，说明显著性 recall 可能由过度检出驱动，不能单独解读为机制恢复。
"""
    OUTLINE_OUT.write_text(text, encoding="utf-8")


def main():
    prs = Presentation()
    prs.slide_width = Inches(W)
    prs.slide_height = Inches(H)

    plot_heldout_context_comparison()
    slide_comparison_setup(prs)
    slide_common_overview(prs)
    slide_donor(prs)
    slide_celltype(prs)
    slide_context_comparison(prs)
    slide_de(prs)
    slide_heterogeneity(prs)
    slide_cytokine_predictability(prs)
    slide_results_conclusion_and_limits(prs)
    slide_rnd_application(prs)

    prs.core_properties.title = "AIVC Parse-PBMC results and plan - Ziyao section"
    prs.core_properties.subject = "Parse-PBMC results and plan; 10-slide insert for the final project deck"
    prs.core_properties.author = "Ziyao"
    prs.save(PPTX_OUT)
    write_outline()

    check = Presentation(PPTX_OUT)
    if len(check.slides) != 10:
        raise RuntimeError(f"Expected 10 slides, got {len(check.slides)}")
    print(PPTX_OUT)
    print(OUTLINE_OUT)
    print(f"slides={len(check.slides)} size={PPTX_OUT.stat().st_size}")


if __name__ == "__main__":
    main()
