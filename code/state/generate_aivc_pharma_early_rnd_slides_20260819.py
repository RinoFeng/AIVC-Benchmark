#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path
import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_AUTO_SHAPE_TYPE, MSO_CONNECTOR
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt


BASE = Path("/data/zyfeng/State/results/summary/parse_pbmc_all_completed_metrics_report_20260819")
OUTDIR = BASE / "slides_pharma_early_rnd"
ASSETDIR = OUTDIR / "assets"
PPTX_OUT = OUTDIR / "aivc_pharma_early_rnd_results_20260819.pptx"
OUTLINE_OUT = OUTDIR / "aivc_pharma_early_rnd_results_outline_zh.md"

W = 13.333
H = 7.5
FONT = "Microsoft YaHei"

NAVY = "102A43"
BLUE = "2F6B8A"
TEAL = "2A9D8F"
ORANGE = "E76F51"
AMBER = "E9A23B"
RED = "C84C4C"
GREEN = "3E8E68"
INK = "243746"
MUTED = "6B7C87"
BG = "F5F7F8"
WHITE = "FFFFFF"
LINE = "D9E1E5"
PALE_BLUE = "EAF2F7"
PALE_TEAL = "E9F5F2"
PALE_AMBER = "FFF4DF"
PALE_RED = "FBECEC"

MODEL_COLORS = {
    "ST+SE": "2A9D8F",
    "ST+HVG": "2F6B8A",
    "PerturbDiff": "E76F51",
    "CellFlow": "7A68A6",
    "Perturbation mean": "E9A23B",
    "Context mean": "A8B2B8",
}


def rgb(hex_color: str) -> RGBColor:
    return RGBColor.from_string(hex_color)


def set_run(run, size: float, color: str = INK, bold: bool = False, font: str = FONT):
    run.font.name = font
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.color.rgb = rgb(color)


def add_text(slide, text, x, y, w, h, size=16, color=INK, bold=False,
             align=PP_ALIGN.LEFT, valign=MSO_ANCHOR.TOP, margin=0.08):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = box.text_frame
    tf.clear()
    tf.margin_left = Inches(margin)
    tf.margin_right = Inches(margin)
    tf.margin_top = Inches(margin)
    tf.margin_bottom = Inches(margin)
    tf.vertical_anchor = valign
    for idx, line in enumerate(str(text).split("\n")):
        p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        p.alignment = align
        p.space_after = Pt(0)
        r = p.add_run()
        r.text = line
        set_run(r, size=size, color=color, bold=bold)
    return box


def add_rect(slide, x, y, w, h, fill=WHITE, line=LINE, radius=True):
    shape_type = MSO_AUTO_SHAPE_TYPE.ROUNDED_RECTANGLE if radius else MSO_AUTO_SHAPE_TYPE.RECTANGLE
    s = slide.shapes.add_shape(shape_type, Inches(x), Inches(y), Inches(w), Inches(h))
    s.fill.solid()
    s.fill.fore_color.rgb = rgb(fill)
    s.line.color.rgb = rgb(line)
    s.line.width = Pt(0.8)
    return s


def add_card(slide, x, y, w, h, title, body, fill=WHITE, accent=TEAL,
             title_size=15, body_size=13):
    add_rect(slide, x, y, w, h, fill=fill, line=LINE)
    bar = slide.shapes.add_shape(MSO_AUTO_SHAPE_TYPE.RECTANGLE, Inches(x), Inches(y), Inches(0.08), Inches(h))
    bar.fill.solid(); bar.fill.fore_color.rgb = rgb(accent); bar.line.fill.background()
    add_text(slide, title, x + 0.22, y + 0.16, w - 0.35, 0.35, title_size, NAVY, True)
    add_text(slide, body, x + 0.22, y + 0.62, w - 0.35, h - 0.75, body_size, INK)


def add_header(slide, no, title, section="RESULTS & TRANSLATION"):
    add_text(slide, section, 0.55, 0.18, 3.4, 0.25, 10, ORANGE, True)
    add_text(slide, title, 0.55, 0.45, 11.8, 0.55, 24, NAVY, True)
    add_text(slide, f"{no:02d}", 12.25, 0.18, 0.55, 0.25, 10, MUTED, True, PP_ALIGN.RIGHT)
    line = slide.shapes.add_shape(MSO_AUTO_SHAPE_TYPE.RECTANGLE, Inches(0.55), Inches(1.02), Inches(12.2), Inches(0.025))
    line.fill.solid(); line.fill.fore_color.rgb = rgb(LINE); line.line.fill.background()


def add_footer(slide, source="Parse-PBMC common 2000HVG; context-macro aggregation"):
    add_text(slide, source, 0.58, 7.12, 10.8, 0.22, 8.5, MUTED)
    add_text(slide, "AIVC benchmark | 2026-08-19", 10.9, 7.12, 1.85, 0.22, 8.5, MUTED, align=PP_ALIGN.RIGHT)


def add_takeaway(slide, text, y=6.38, color=TEAL):
    add_rect(slide, 0.62, y, 12.05, 0.56, fill=PALE_TEAL if color == TEAL else PALE_AMBER, line=color)
    add_text(slide, "结论", 0.83, y + 0.12, 0.55, 0.25, 11, color, True)
    add_text(slide, text, 1.42, y + 0.09, 10.95, 0.34, 14, NAVY, True)


def add_pill(slide, text, x, y, w, fill, color=WHITE):
    s = slide.shapes.add_shape(MSO_AUTO_SHAPE_TYPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(0.34))
    s.fill.solid(); s.fill.fore_color.rgb = rgb(fill); s.line.fill.background()
    add_text(slide, text, x + 0.05, y + 0.035, w - 0.1, 0.22, 10, color, True, PP_ALIGN.CENTER)


def add_image_fit(slide, path: Path, x, y, w, h):
    with Image.open(path) as im:
        iw, ih = im.size
    scale = min(w / iw, h / ih)
    nw, nh = iw * scale, ih * scale
    return slide.shapes.add_picture(str(path), Inches(x + (w - nw) / 2), Inches(y + (h - nh) / 2),
                                    width=Inches(nw), height=Inches(nh))


def add_reliability_panel(slide, x, y, w, rows):
    add_rect(slide, x, y, w, 3.55, fill=WHITE, line=LINE)
    add_text(slide, "对早期研发意味着什么？", x + 0.22, y + 0.18, w - 0.4, 0.36, 15, NAVY, True)
    yy = y + 0.72
    for label, body, level in rows:
        if level == "green":
            fill, c = PALE_TEAL, GREEN
        elif level == "amber":
            fill, c = PALE_AMBER, AMBER
        else:
            fill, c = PALE_RED, RED
        add_rect(slide, x + 0.18, yy, w - 0.36, 0.75, fill=fill, line=fill)
        add_pill(slide, label, x + 0.3, yy + 0.18, 0.9, c)
        add_text(slide, body, x + 1.3, yy + 0.1, w - 1.6, 0.55, 11.5, INK)
        yy += 0.88


def setup_matplotlib():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Noto Sans CJK SC", "Arial Unicode MS"],
        "axes.titlesize": 15,
        "axes.labelsize": 11,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 10,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def plot_layer_landscape(layer_df: pd.DataFrame, out: Path):
    models = ["ST+SE", "ST+HVG", "PerturbDiff", "CellFlow", "Perturbation mean"]
    layers = ["Perturbation identity", "Global effect", "DEG recovery", "Distribution recovery"]
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.7), constrained_layout=True)
    for ax, task in zip(axes, ["donor", "celltype"]):
        d = layer_df[(layer_df.task == task) & layer_df.model.isin(models)]
        p = d.pivot(index="model", columns="layer", values="mean_scaled_score").reindex(index=models, columns=layers)
        im = ax.imshow(p.values, vmin=0, vmax=1, cmap="YlGnBu", aspect="auto")
        ax.set_xticks(range(len(layers)), ["Perturbation ID", "Global effect", "DEG recovery", "Distribution"])
        ax.set_yticks(range(len(models)), models)
        ax.set_title("Unseen donor" if task == "donor" else "Unseen cell type", fontweight="bold")
        for i in range(len(models)):
            for j in range(len(layers)):
                v = p.iloc[i, j]
                if pd.notna(v):
                    ax.text(j, i, f"{v:.2f}", ha="center", va="center", color="white" if v > .58 else "#" + NAVY, fontweight="bold")
        ax.tick_params(length=0)
        for s in ax.spines.values(): s.set_visible(False)
    cbar = fig.colorbar(im, ax=axes, shrink=.82, pad=.02)
    cbar.set_label("Within-task relative score (0-1; not absolute accuracy)")
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_raw_metrics(wide: pd.DataFrame, task: str, out: Path):
    models = ["ST+SE", "ST+HVG", "PerturbDiff", "CellFlow", "Perturbation mean"]
    metrics = [
        ("discrimination_score_cosine", "Perturbation ID", "higher"),
        ("pearson_delta", "Global effect corr.", "higher"),
        ("signed_recovery_at_100", "Signed recovery@100", "higher"),
        ("recovery_at_N_real", "Recovery@N_real", "higher"),
    ]
    d = wide[(wide.task == task) & wide.model.isin(models)].set_index("model").reindex(models)
    fig, axes = plt.subplots(1, 4, figsize=(14, 4.2), constrained_layout=True)
    for ax, (m, title, _) in zip(axes, metrics):
        vals = d[m].astype(float)
        colors = ["#" + MODEL_COLORS[x] for x in models]
        ax.barh(range(len(models)), vals, color=colors, height=.58)
        ax.set_yticks(range(len(models)), models if ax is axes[0] else [])
        ax.invert_yaxis()
        ax.set_title(title, fontweight="bold", fontsize=13)
        xmax = max(.5, float(vals.max()) * 1.25)
        ax.set_xlim(0, xmax)
        for i, v in enumerate(vals):
            ax.text(v + xmax * .02, i, f"{v:.2f}", va="center", fontsize=10, fontweight="bold", color="#243746")
        ax.grid(axis="x", color="#E6ECEF", lw=.8)
        ax.set_axisbelow(True)
        for s in ["top", "right", "left"]: ax.spines[s].set_visible(False)
        ax.tick_params(axis="y", length=0)
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_heldout(context_df: pd.DataFrame, out: Path):
    models = ["ST+SE", "ST+HVG", "PerturbDiff", "CellFlow", "Perturbation mean"]
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), constrained_layout=True)
    for ax, task in zip(axes, ["donor", "celltype"]):
        d = context_df[(context_df.task == task) & (context_df.gene_space == "hvg2000") &
                       (context_df.protocol == "standard_full_prediction") &
                       (context_df.metric == "pearson_delta") & context_df.model.isin(models)]
        for i, model in enumerate(models):
            vals = d[d.model == model].context_macro_mean.astype(float).values
            x = np.full(len(vals), i) + np.linspace(-.09, .09, len(vals))
            ax.scatter(x, vals, s=48, color="#" + MODEL_COLORS[model], edgecolor="white", lw=.6, alpha=.9)
            if len(vals):
                ax.errorbar(i, vals.mean(), yerr=vals.std(ddof=1) if len(vals)>1 else 0,
                            fmt="D", color="#243746", capsize=4, ms=5, lw=1.3)
        ax.axhline(0, color="#A8B2B8", lw=1)
        ax.set_xticks(range(len(models)), ["ST+SE", "ST+HVG", "PerturbDiff", "CellFlow", "Pert.mean"], rotation=22, ha="right")
        ax.set_ylabel("Global effect correlation")
        ax.set_title("Held-out donors" if task == "donor" else "Held-out cell types", fontweight="bold")
        ax.grid(axis="y", color="#E6ECEF")
        for s in ["top", "right"]: ax.spines[s].set_visible(False)
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)


def create_assets():
    ASSETDIR.mkdir(parents=True, exist_ok=True)
    setup_matplotlib()
    layer_df = pd.read_csv(BASE / "layer_scores_common_hvg2000_nonstack.csv")
    wide = pd.read_csv(BASE / "main_common_hvg2000_task_model_summary_wide.csv")
    context = pd.read_csv(BASE / "metric_context_macro_by_heldout.csv")
    plot_layer_landscape(layer_df, ASSETDIR / "layer_landscape.png")
    plot_raw_metrics(wide, "donor", ASSETDIR / "donor_raw_metrics.png")
    plot_raw_metrics(wide, "celltype", ASSETDIR / "celltype_raw_metrics.png")
    plot_heldout(context, ASSETDIR / "heldout_reliability.png")


def blank_slide(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    bg = slide.background.fill
    bg.solid(); bg.fore_color.rgb = rgb(BG)
    return slide


def add_title_slide(prs):
    slide = blank_slide(prs)
    band = slide.shapes.add_shape(MSO_AUTO_SHAPE_TYPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(7.5))
    band.fill.solid(); band.fill.fore_color.rgb = rgb(NAVY); band.line.fill.background()
    accent = slide.shapes.add_shape(MSO_AUTO_SHAPE_TYPE.RECTANGLE, Inches(0.75), Inches(1.05), Inches(0.12), Inches(4.9))
    accent.fill.solid(); accent.fill.fore_color.rgb = rgb(TEAL); accent.line.fill.background()
    add_text(slide, "AI 虚拟细胞 Benchmark", 1.15, 1.0, 10.8, 0.65, 32, WHITE, True)
    add_text(slide, "从模型分数到早期研发决策边界", 1.15, 1.85, 10.5, 0.65, 27, "B9E4DC", True)
    add_text(slide, "Parse-PBMC：新 donor / 新 cell type 的细胞因子响应预测", 1.18, 2.85, 9.8, 0.45, 17, "DCE8EE")
    add_card(slide, 1.15, 4.05, 3.35, 1.45, "结果层面", "谁更强？强在哪一层？", fill="173B54", accent=TEAL, title_size=14, body_size=14)
    add_card(slide, 4.75, 4.05, 3.35, 1.45, "可靠性层面", "哪些结果可用于候选排序？", fill="173B54", accent=AMBER, title_size=14, body_size=14)
    add_card(slide, 8.35, 4.05, 3.35, 1.45, "研发应用", "如何走向药效、安全性和验证？", fill="173B54", accent=ORANGE, title_size=14, body_size=14)
    add_text(slide, "Ziyao | 2026-08-19", 1.15, 6.55, 3.5, 0.3, 11, "AFC5D2")


def add_exec_summary(prs):
    slide = blank_slide(prs); add_header(slide, 2, "先说结论：当前模型适合“辅助筛选”，还不能替代机制和安全实验", "EXECUTIVE SUMMARY")
    add_card(slide, .65, 1.32, 3.8, 3.65, "1 | 可以开始用", "候选干预的粗筛和优先级排序\n\n判断整体反应方向、是否产生明显细胞状态变化", PALE_TEAL, GREEN, 17, 15)
    add_card(slide, 4.78, 1.32, 3.8, 3.65, "2 | 可用于提出假设", "通路、受影响基因和细胞状态机制\n\n需要与转录组、蛋白、功能实验交叉验证", PALE_AMBER, AMBER, 17, 15)
    add_card(slide, 8.91, 1.32, 3.8, 3.65, "3 | 目前不能支持", "精确基因面板、毒性结论、临床疗效\n\n当前数据没有剂量/时间/安全终点和患者治疗验证", PALE_RED, RED, 17, 15)
    add_takeaway(slide, "把 AIVC 定位为早研决策支持工具，而不是湿实验替代品。", 5.78)
    add_footer(slide, "结论基于当前 Parse-PBMC common 2000HVG 评测")


def add_scope(prs):
    slide = blank_slide(prs); add_header(slide, 3, "评测设计对应早研中两类关键不确定性", "BENCHMARK DESIGN")
    add_card(slide, .65, 1.35, 3.75, 2.25, "新 donor", "相同干预换到一个训练未见的人，模型还能否预测反应？\n\n对应：跨供体/跨患者可迁移性", PALE_BLUE, BLUE, 16, 14)
    add_card(slide, 4.78, 1.35, 3.75, 2.25, "新 cell type", "相同干预换到一个训练未见的细胞类型，模型还能否预测？\n\n对应：细胞选择性与 off-target 风险", PALE_TEAL, TEAL, 16, 14)
    add_card(slide, 8.91, 1.35, 3.75, 2.25, "模型与基线", "State、CellFlow、PerturbDiff、Stack\n+两种均值 baseline 判断模型是否真正学到条件特异性", PALE_AMBER, AMBER, 16, 14)
    add_rect(slide, .65, 4.05, 12.0, 1.55, WHITE, LINE)
    add_text(slide, "公平性规则", .9, 4.3, 1.35, .35, 15, NAVY, True)
    add_text(slide, "主比较统一到 common 2000HVG；native-space 只展示原生配置；Stack matched-sampled 单独标注。", 2.25, 4.26, 9.95, .55, 15, INK)
    add_text(slide, "这意味着主表差距更接近模型能力差距，而不是 gene space 或预处理差距。", 2.25, 4.92, 9.95, .42, 13, MUTED)
    add_takeaway(slide, "Benchmark 先回答“模型能否跨实验条件泛化”，再讨论药物研发应用。", 5.95)
    add_footer(slide)


def add_reliability_ladder(prs):
    slide = blank_slide(prs); add_header(slide, 4, "指标不是一个总分，而是一条研发可信度阶梯", "EVIDENCE LADDER")
    rows = [
        ("L1", "识别干预 / 整体方向", "用于候选粗筛与 response/no-response 判断", GREEN, PALE_TEAL),
        ("L2", "恢复受影响基因", "用于通路和机制假设；需要正交验证", AMBER, PALE_AMBER),
        ("L3", "恢复细胞分布", "用于比较细胞状态偏移；目前只有相对优劣", AMBER, PALE_AMBER),
        ("L4", "安全性 / 临床疗效", "需要剂量、时间、毒性和患者级真实治疗数据", RED, PALE_RED),
    ]
    y = 1.35
    for level, title, body, c, fill in rows:
        add_rect(slide, .85, y, 11.65, 1.03, fill, fill)
        add_pill(slide, level, 1.08, y + .33, .7, c)
        add_text(slide, title, 2.0, y + .2, 3.3, .35, 16, NAVY, True)
        add_text(slide, body, 5.05, y + .17, 6.95, .48, 13.5, INK)
        y += 1.18
    add_takeaway(slide, "当前证据主要覆盖 L1-L3；L4 仍属于下一阶段验证任务。", 6.2, AMBER)
    add_footer(slide, "PDS / delta correlation / DEG recovery / distribution distance / robustness")


def add_landscape(prs):
    slide = blank_slide(prs); add_header(slide, 5, "总体模型版图：同一模型在不同能力层表现并不一致", "COMMON 2000HVG")
    add_image_fit(slide, ASSETDIR / "layer_landscape.png", .55, 1.15, 8.55, 4.95)
    add_reliability_panel(slide, 9.25, 1.35, 3.42, [
        ("可用", "State 系列可用于反应方向和候选优先级的相对比较。", "green"),
        ("谨慎", "DEG/分布层的相对排名可做机制假设，不是绝对准确率。", "amber"),
        ("不能", "不能把归一化 layer score 当成成功率或临床概率。", "red"),
    ])
    add_takeaway(slide, "需要按研发问题选模型，而不是只选一个“总冠军”。", 6.28)
    add_footer(slide, "图中 0-1 为任务内归一化相对得分，不是绝对准确率")


def add_task_result(prs, no, task):
    is_donor = task == "donor"
    title = "新 donor：可辅助候选排序，但基因级机制仍需实验确认" if is_donor else "新 cell type：能模拟总体反应，但细胞类型特异机制可靠性不足"
    slide = blank_slide(prs); add_header(slide, no, title, "ABSOLUTE METRICS")
    add_image_fit(slide, ASSETDIR / f"{task}_raw_metrics.png", .45, 1.2, 8.35, 4.95)
    if is_donor:
        rows = [
            ("可用", "ST+SE 平均响应相关性约 0.35，可用于候选相对排序和方向判断。", "green"),
            ("谨慎", "真实 DE 规模下恢复约 48%，说明能找回部分广义响应。", "amber"),
            ("不能", "Top100 方向正确恢复仅约 15.5%，不能直接给出精确 biomarker panel。", "red"),
        ]
        take = "donor 泛化已达到“筛选辅助”水平，但还没有达到“机制定论”水平。"
    else:
        rows = [
            ("可用", "ST+SE 干预识别高、平均响应相关性约 0.41，可识别总体方向。", "green"),
            ("谨慎", "真实 DE 规模恢复约 30%；模型能模拟广义反应，但机制细节有限。", "amber"),
            ("不能", "Top100 方向正确恢复约 5%；强 baseline 在 DEG 层更好，说明特异机制未学稳。", "red"),
        ]
        take = "跨 cell type 目前更适合做 response triage，不适合单独支持 cell-type-specific MoA。"
    add_reliability_panel(slide, 9.05, 1.35, 3.62, rows)
    add_takeaway(slide, take, 6.28, TEAL if is_donor else AMBER)
    add_footer(slide)


def add_de_slide(prs):
    slide = blank_slide(prs); add_header(slide, 8, "DEG 可靠性：能恢复“部分响应集合”，不能精确复刻关键基因清单", "MECHANISM EVIDENCE")
    img = BASE / "de_topk_choice/real_de_count_distribution_ecdf_common_hvg2000.png"
    add_image_fit(slide, img, .55, 1.2, 6.75, 4.7)
    add_card(slide, 7.55, 1.35, 2.35, 1.45, "Top100", "强效应核心\n适合主表", PALE_TEAL, GREEN, 16, 14)
    add_card(slide, 10.15, 1.35, 2.35, 1.45, "Top500 / N_real", "更广响应集合\n适合补充", PALE_BLUE, BLUE, 16, 14)
    add_card(slide, 7.55, 3.05, 4.95, 2.25, "早研可信点", "• 可用于提出 pathway / target engagement 假设\n• 可帮助缩小后续转录组验证范围\n• 不能据此确定精确 biomarker panel\n• 方向性 DEG 必须做独立实验确认", WHITE, AMBER, 15, 13)
    add_takeaway(slide, "机制层证据目前属于 hypothesis generation，而不是 mechanism confirmation。", 6.28, AMBER)
    add_footer(slide, "N_real median: donor≈658; celltype≈497")


def add_heterogeneity(prs):
    slide = blank_slide(prs); add_header(slide, 9, "不同 donor / cell type 的波动决定真实研发风险", "ROBUSTNESS")
    add_image_fit(slide, ASSETDIR / "heldout_reliability.png", .55, 1.2, 8.2, 4.85)
    add_reliability_panel(slide, 9.05, 1.35, 3.62, [
        ("可用", "离散点能暴露模型在哪些实验条件下稳定或失效。", "green"),
        ("谨慎", "当前只有 3 个 donor、4 个 cell type，置信范围仍有限。", "amber"),
        ("不能", "不能用细胞数替代独立患者数，也不能外推到临床人群。", "red"),
    ])
    add_takeaway(slide, "进入患者场景后，主指标必须从 cell-macro 升级为 patient-macro 和 worst-patient。", 6.28, AMBER)
    add_footer(slide, "点=留出 donor/cell type；菱形=均值；误差条=留出条件间波动")


def add_native_caveat(prs):
    slide = blank_slide(prs); add_header(slide, 10, "Native-space 结果展示原生能力，但不能替代公平比较", "INTERPRETATION GUARDRAILS")
    add_card(slide, .65, 1.35, 3.75, 3.75, "Common 2000HVG", "同一 gene list、同一 frozen PCA\n\n适合回答：\n模型在同一考试卷上谁更好？", PALE_TEAL, GREEN, 17, 15)
    add_card(slide, 4.78, 1.35, 3.75, 3.75, "Native-space", "ST+SE full-protein\nST+HVG / CellFlow 2000HVG\nStack gene overlap\n\n适合回答：\n各自原生 pipeline 能做到什么？", PALE_BLUE, BLUE, 17, 14)
    add_card(slide, 8.91, 1.35, 3.75, 3.75, "当前缺口", "ST+SE celltype full-space 未完成\nStack 使用 matched-sampled protocol\n不同输出空间的 DE 不能直接排名\n分布指标缺少业务 pass/fail threshold", PALE_RED, RED, 17, 14)
    add_takeaway(slide, "早研决策优先使用 common-space 结论；native-space 用于技术选型和能力上限探索。", 5.92)
    add_footer(slide)


def add_model_portfolio(prs):
    slide = blank_slide(prs); add_header(slide, 11, "模型组合建议：按研发问题选模型，而不是押注单一架构", "MODEL PORTFOLIO")
    data = [
        ("ST+SE", "总体反应方向、干预识别", "候选粗筛 / response ranking", "celltype DEG 细节弱", TEAL),
        ("ST+HVG", "强度校准、协方差结构", "稳健 benchmark / 分布参考", "输出基因空间有限", BLUE),
        ("PerturbDiff", "celltype 平均响应", "跨细胞类型 response triage", "DEG/分布仍需加强", ORANGE),
        ("CellFlow", "donor DEG 与部分分布", "生成式分布假设", "输出校准影响大", "7A68A6"),
        ("Perturbation mean", "强 shared response baseline", "判断模型是否学到条件特异性", "不是个体化模型", AMBER),
    ]
    headers = ["模型", "当前优势", "早研定位", "关键限制"]
    xs = [.65, 2.35, 5.35, 9.1]; ws = [1.6, 2.85, 3.6, 3.55]
    for x, w, h in zip(xs, ws, headers):
        add_rect(slide, x, 1.3, w, .55, NAVY, NAVY, False)
        add_text(slide, h, x+.08, 1.43, w-.16, .25, 12, WHITE, True)
    y = 1.93
    for i, row in enumerate(data):
        fill = WHITE if i % 2 == 0 else "EEF3F5"
        for x, w in zip(xs, ws): add_rect(slide, x, y, w, .78, fill, LINE, False)
        add_pill(slide, row[0], xs[0]+.14, y+.22, 1.28, row[4])
        add_text(slide, row[1], xs[1]+.08, y+.12, ws[1]-.16, .5, 11.5)
        add_text(slide, row[2], xs[2]+.08, y+.12, ws[2]-.16, .5, 11.5)
        add_text(slide, row[3], xs[3]+.08, y+.12, ws[3]-.16, .5, 11.5)
        y += .82
    add_takeaway(slide, "建议采用 model ensemble / evidence triangulation，结果一致时再提高候选优先级。", 6.28)
    add_footer(slide)


def add_evidence_boundary(prs):
    slide = blank_slide(prs); add_header(slide, 12, "当前证据边界：哪些早研问题已经能回答？", "DECISION READINESS")
    add_card(slide, .65, 1.3, 3.75, 4.6, "可进入试用", "✓ 候选干预的粗筛和排序\n✓ 是否产生明显整体反应\n✓ 不同模型是否一致支持同一候选\n✓ 暴露容易失败的 donor / cell type", PALE_TEAL, GREEN, 17, 15)
    add_card(slide, 4.78, 1.3, 3.75, 4.6, "作为研究假设", "△ 可能受影响的通路和基因集合\n△ 细胞状态是否向目标方向移动\n△ 哪类细胞更可能响应\n△ 组合干预是否值得进入实验", PALE_AMBER, AMBER, 17, 15)
    add_card(slide, 8.91, 1.3, 3.75, 4.6, "尚不能做", "× 精确 biomarker panel\n× 毒性 / 安全窗判断\n× 剂量与时间依赖\n× 患者 responder 预测\n× 临床疗效或成药性结论", PALE_RED, RED, 17, 15)
    add_footer(slide, "可靠性判断基于当前 PBMC cytokine benchmark；不是监管或临床验证结论")


def add_rnd_workflow(prs):
    slide = blank_slide(prs); add_header(slide, 13, "面向早期研发的定位：在湿实验前增加一层计算筛选", "R&D TRANSLATION")
    steps = [
        ("01", "候选输入", "靶点 / 化合物 / 组合\n疾病相关细胞状态", BLUE, PALE_BLUE),
        ("02", "虚拟干预", "预测整体反应、DEG、\n细胞分布和异质性", TEAL, PALE_TEAL),
        ("03", "多目标排序", "疗效方向 + 细胞选择性\n稳健性 + 不确定性", AMBER, PALE_AMBER),
        ("04", "实验验证", "优先验证高价值候选\n回流数据继续迭代", ORANGE, PALE_RED),
    ]
    x = .55
    for i, (num, title, body, c, fill) in enumerate(steps):
        add_rect(slide, x, 1.55, 2.75, 3.6, fill, c)
        add_pill(slide, num, x+.2, 1.8, .55, c)
        add_text(slide, title, x+.2, 2.35, 2.25, .4, 17, NAVY, True)
        add_text(slide, body, x+.2, 3.0, 2.3, 1.05, 14, INK)
        if i < 3:
            add_text(slide, "→", x+2.85, 2.9, .45, .45, 25, MUTED, True, PP_ALIGN.CENTER)
        x += 3.12
    add_takeaway(slide, "价值不是“替代实验”，而是减少低价值实验、提高每轮实验的信息密度。", 5.95)
    add_footer(slide)


def add_ibd_pilot(prs):
    slide = blank_slide(prs); add_header(slide, 14, "首个建议落地任务：IBD 抗 TNF 治疗响应重建", "PILOT PROGRAM")
    add_card(slide, .65, 1.3, 3.75, 4.6, "为什么适合起步", "有真实治疗前后纵向样本\n有 responder / non-responder\n药物机制和临床终点相对明确\n免疫、上皮、基质细胞均可评估", PALE_TEAL, GREEN, 17, 14)
    add_card(slide, 4.78, 1.3, 3.75, 4.6, "模型输入与输出", "输入：治疗前患者细胞 + anti-TNF\n\n输出：预测治疗后状态\n炎症下降、组织修复、正常免疫保留、非目标细胞负担", PALE_BLUE, BLUE, 17, 14)
    add_card(slide, 8.91, 1.3, 3.75, 4.6, "Go / No-Go 验证", "leave-patient-out\n真实治疗后单细胞分布\n临床评分和组织学相关性\n已知药物排序\n健康细胞和非目标细胞损伤", PALE_AMBER, AMBER, 17, 14)
    add_footer(slide, "目标：建立患者级、可验证的药效预测闭环，而非直接承诺临床疗效")


def add_roadmap(prs):
    slide = blank_slide(prs); add_header(slide, 15, "下一阶段：用明确的证据门槛推进，而不是继续堆指标", "ROADMAP")
    phases = [
        ("0-2 个月", "Benchmark 完整", ["ST+SE celltype full-space", "Stack 严格匹配", "Tahoe / 小分子数据", "独立验证集"], BLUE, PALE_BLUE),
        ("2-4 个月", "可靠性校准", ["重复等细胞数 DE", "模型 ensemble 一致性", "dose / time / safety readout", "业务 pass/fail threshold"], TEAL, PALE_TEAL),
        ("4-8 个月", "IBD 示范闭环", ["患者级 split", "anti-TNF response", "临床与组织学关联", "候选优先级回测"], AMBER, PALE_AMBER),
        ("8+ 个月", "研发扩展", ["新靶点 / 药物重定位", "组合治疗 Pareto 排序", "银屑病 / 特应性皮炎", "实验数据回流"], ORANGE, PALE_RED),
    ]
    x = .55
    for period, title, bullets, c, fill in phases:
        add_rect(slide, x, 1.35, 2.75, 4.65, fill, c)
        add_pill(slide, period, x+.2, 1.62, 1.15, c)
        add_text(slide, title, x+.2, 2.15, 2.3, .55, 17, NAVY, True)
        add_text(slide, "\n".join(["• " + b for b in bullets]), x+.2, 2.9, 2.25, 2.15, 13, INK)
        x += 3.1
    add_takeaway(slide, "最终交付物应是“候选 + 证据等级 + 风险边界 + 推荐实验”，而不是一个孤立模型分数。", 6.3)
    add_footer(slide)


def write_outline():
    text = """# 面向药企早期研发的 AIVC 结果汇报大纲

## 叙事原则

- 不把模型分数包装成绝对准确率。
- 每个结果页都回答：可支持什么决策、只能生成什么假设、当前不能替代什么实验。
- common 2000HVG 用于公平比较；native-space 只展示原生配置能力。
- 将 AIVC 定位为候选筛选与实验优先级工具，不定位为湿实验或临床验证替代品。

## 15 页结构

| 页 | 标题 | 对早研部门的核心信息 |
|---:|---|---|
| 1 | 从模型分数到早期研发决策边界 | 本部分同时讲表现和可靠性。 |
| 2 | Executive summary | 当前可做候选粗筛；机制仅能生成假设；安全与临床未覆盖。 |
| 3 | Benchmark 设计 | 新 donor 对应跨患者迁移，新 cell type 对应细胞选择性。 |
| 4 | 可信度阶梯 | L1-L3 当前部分覆盖，L4 安全/临床需要新数据。 |
| 5 | 总体模型版图 | 不同模型能力层不同，不能靠单一总分选模型。 |
| 6 | 新 donor 结果 | 平均方向中等；广义 DEG 部分恢复；精确 DEG 仍弱。 |
| 7 | 新 cell type 结果 | 可模拟总体响应，但条件特异机制未学稳。 |
| 8 | DEG 可靠性 | Top100 用于核心，Top500/N_real 用于广义恢复；只能生成机制假设。 |
| 9 | 异质性与稳健性 | 需要看 worst-context，未来必须升级为 patient-macro。 |
| 10 | Native-space 解释边界 | 原生能力与公平排名分开。 |
| 11 | 模型组合建议 | 按任务选模型，并用多模型一致性提高候选优先级。 |
| 12 | 当前证据边界 | 清晰列出可试用、假设生成和不能做的决策。 |
| 13 | 早研工作流 | AIVC 放在湿实验前，提高实验信息密度。 |
| 14 | IBD anti-TNF pilot | 建立患者级真实治疗响应验证闭环。 |
| 15 | Roadmap | 补齐 benchmark、校准可靠性、完成 IBD pilot、扩展药物发现。 |

## 关键可靠性表述

- donor 任务：最佳平均响应相关性约 0.35，真实 DE 规模恢复约 48%，Top100 带方向恢复约 15.5%。可用于候选相对排序，不可直接给出精确 biomarker panel。
- celltype 任务：最佳平均响应相关性约 0.41，但真实 DE 规模恢复约 30%，Top100 带方向恢复约 5%。可用于总体 response triage，不足以单独支持细胞类型特异 MoA。
- 分布指标：目前只能做模型间相对比较，尚未建立面向药效或安全性的绝对 pass/fail threshold。
- 安全性和临床疗效：当前 benchmark 没有剂量、时间、毒性终点和真实患者治疗验证，因此不能做相关承诺。
"""
    OUTLINE_OUT.write_text(text, encoding="utf-8")


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    create_assets()
    prs = Presentation()
    prs.slide_width = Inches(W)
    prs.slide_height = Inches(H)
    add_title_slide(prs)
    add_exec_summary(prs)
    add_scope(prs)
    add_reliability_ladder(prs)
    add_landscape(prs)
    add_task_result(prs, 6, "donor")
    add_task_result(prs, 7, "celltype")
    add_de_slide(prs)
    add_heterogeneity(prs)
    add_native_caveat(prs)
    add_model_portfolio(prs)
    add_evidence_boundary(prs)
    add_rnd_workflow(prs)
    add_ibd_pilot(prs)
    add_roadmap(prs)
    prs.save(PPTX_OUT)
    write_outline()
    check = Presentation(PPTX_OUT)
    assert len(check.slides) == 15
    print(PPTX_OUT)
    print(OUTLINE_OUT)
    print(f"slides={len(check.slides)} size={PPTX_OUT.stat().st_size}")


if __name__ == "__main__":
    main()
