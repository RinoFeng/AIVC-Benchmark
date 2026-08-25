#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_AUTO_SHAPE_TYPE, MSO_CONNECTOR
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt


ROOT = Path("/data/zyfeng/State")
OUT = ROOT / "results/summary/internship_final_presentation_20260821"
OUT.mkdir(parents=True, exist_ok=True)

PPTX_OUT = OUT / "zyfeng_internship_final_presentation_20260824_v2.pptx"
NOTES_OUT = OUT / "zyfeng_internship_final_presentation_speaker_notes_zh_v2.md"
CHART_OUT = OUT / "representative_capability_results_v2.png"

W, H = 13.333, 7.5
FONT = "Microsoft YaHei"

BG = "F6F2E9"
PAPER = "FFFDF8"
NAVY = "173B4D"
INK = "24343C"
MUTED = "66767D"
TEAL = "087D78"
GREEN = "2D8B68"
ORANGE = "E46F2E"
AMBER = "C98B25"
BLUE = "3D7398"
RED = "B94D47"
LINE = "D9D4C8"
PALE_TEAL = "DDEFEA"
PALE_BLUE = "E4EEF4"
PALE_AMBER = "F6E8C8"
PALE_RED = "F3DFDC"
PALE_GRAY = "ECEAE3"
WHITE = "FFFFFF"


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
    margin: float = 0.04,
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


def add_rich_text(slide, parts, x, y, w, h, size=16, align=PP_ALIGN.LEFT):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    frame = box.text_frame
    frame.clear()
    frame.word_wrap = True
    frame.margin_left = frame.margin_right = Inches(0.03)
    frame.margin_top = frame.margin_bottom = Inches(0.03)
    p = frame.paragraphs[0]
    p.alignment = align
    for text, color, bold in parts:
        run = p.add_run()
        run.text = text
        run.font.name = FONT
        run.font.size = Pt(size)
        run.font.bold = bold
        run.font.color.rgb = rgb(color)
    return box


def add_rect(slide, x, y, w, h, fill=PAPER, line=LINE, radius=True):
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


def add_line(slide, x1, y1, x2, y2, color=LINE, width=1.5):
    line = slide.shapes.add_connector(
        MSO_CONNECTOR.STRAIGHT,
        Inches(x1),
        Inches(y1),
        Inches(x2),
        Inches(y2),
    )
    line.line.color.rgb = rgb(color)
    line.line.width = Pt(width)
    return line


def add_circle(slide, x, y, d, fill=TEAL, line=TEAL):
    shape = slide.shapes.add_shape(
        MSO_AUTO_SHAPE_TYPE.OVAL, Inches(x), Inches(y), Inches(d), Inches(d)
    )
    shape.fill.solid()
    shape.fill.fore_color.rgb = rgb(fill)
    shape.line.color.rgb = rgb(line)
    return shape


def add_header(slide, page: str, title: str, kicker: str):
    add_text(slide, kicker, 0.58, 0.15, 5.8, 0.23, 9.5, ORANGE, True)
    add_text(slide, title, 0.58, 0.40, 11.5, 0.61, 27, NAVY, True)
    add_text(slide, page, 12.2, 0.18, 0.55, 0.20, 9.5, MUTED, True, PP_ALIGN.RIGHT)
    add_line(slide, 0.58, 1.04, 12.75, 1.04, LINE, 1.0)


def add_footer(slide, source: str = "资料来源：实习期间脚本、日志与阶段报告（2026.06–08）"):
    add_text(slide, source, 0.60, 7.12, 9.90, 0.22, 7.8, MUTED)
    add_text(slide, "Ziyao Feng | 2026.08", 11.05, 7.12, 1.67, 0.22, 7.8, MUTED, align=PP_ALIGN.RIGHT)


def add_tag(slide, text, x, y, w, fill=TEAL, color=WHITE):
    shape = add_rect(slide, x, y, w, 0.32, fill, fill, True)
    shape.line.fill.background()
    add_text(slide, text, x + 0.04, y + 0.035, w - 0.08, 0.20, 9.5, color, True, PP_ALIGN.CENTER)


def add_card(slide, x, y, w, h, title, body, accent=TEAL, fill=PAPER, body_size=13):
    add_rect(slide, x, y, w, h, fill, LINE, True)
    stripe = add_rect(slide, x, y, 0.08, h, accent, accent, False)
    stripe.line.fill.background()
    add_text(slide, title, x + 0.24, y + 0.16, w - 0.38, 0.34, 14.5, NAVY, True)
    add_text(slide, body, x + 0.24, y + 0.61, w - 0.40, h - 0.72, body_size, INK)


def add_number_card(slide, x, y, w, h, number, label, color=TEAL, note=""):
    add_rect(slide, x, y, w, h, PAPER, LINE, True)
    add_text(slide, number, x + 0.18, y + 0.16, w - 0.36, 0.52, 27, color, True)
    add_text(slide, label, x + 0.18, y + 0.78, w - 0.36, 0.34, 12.5, NAVY, True)
    if note:
        add_text(slide, note, x + 0.18, y + 1.17, w - 0.36, h - 1.28, 11.5, MUTED)


def add_image_fit(slide, path: Path, x, y, w, h):
    with Image.open(path) as image:
        iw, ih = image.size
    scale = min(w / iw, h / ih)
    nw, nh = iw * scale, ih * scale
    slide.shapes.add_picture(
        str(path),
        Inches(x + (w - nw) / 2),
        Inches(y + (h - nh) / 2),
        width=Inches(nw),
        height=Inches(nh),
    )


def make_result_chart():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Noto Sans CJK SC", "DejaVu Sans"],
        "axes.unicode_minus": False,
    })
    # Keep raster chart labels in English because the compute node has no CJK font.
    # Chinese explanations are placed next to the chart as editable PPT text.
    metrics = ["PDS\nidentity", "Pearson delta\nglobal response", "Signed@100\ndirectional DEG"]
    layer_names = ["Perturbation ID", "Effect recovery", "Key-gene recovery"]
    layer_colors = ["#087D78", "#3D7398", "#C98B25"]
    stse = {
        "Unseen donor": [0.791, 0.352, 0.155],
        "Unseen cell type": [0.953, 0.410, 0.053],
    }
    baseline = {
        "Unseen donor": [0.586, 0.101, 0.054],
        "Unseen cell type": [0.594, 0.114, 0.134],
    }
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.15), dpi=180, sharey=True)
    x = np.arange(len(metrics))
    width = 0.34
    for ax, task in zip(axes, stse):
        b1 = ax.bar(x - width / 2, stse[task], width, label="ST+SE", color=layer_colors, edgecolor="#173B4D", linewidth=0.5)
        b2 = ax.bar(x + width / 2, baseline[task], width, label="Perturbation mean baseline", color="#D9D4C8", hatch="//", edgecolor="#7C796F")
        ax.set_title(task, fontsize=16, fontweight="bold", color="#173B4D", pad=13)
        ax.set_xticks(x, metrics, fontsize=11.5)
        ax.set_ylim(0, 1.05)
        ax.grid(axis="y", alpha=0.22)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="y", labelsize=10)
        for bars in (b1, b2):
            ax.bar_label(bars, fmt="%.2f", padding=2, fontsize=9.5, color="#24343C")
        for idx, (layer, color) in enumerate(zip(layer_names, layer_colors)):
            ax.text(
                idx,
                -0.23,
                layer,
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="top",
                fontsize=8.8,
                color=color,
                fontweight="bold",
            )
        if task == "Unseen cell type":
            ax.annotate(
                "baseline > model",
                xy=(2 + width / 2, baseline[task][2]),
                xytext=(1.42, 0.28),
                arrowprops=dict(arrowstyle="->", color="#B94D47", lw=1.4),
                fontsize=10,
                fontweight="bold",
                color="#B94D47",
            )
    axes[0].set_ylabel("score (0–1)", fontsize=11.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, fontsize=11.5, bbox_to_anchor=(0.5, 1.01))
    fig.subplots_adjust(left=0.07, right=0.99, bottom=0.25, top=0.80, wspace=0.16)
    fig.savefig(CHART_OUT, bbox_inches="tight", facecolor="#FFFDF8")
    plt.close(fig)


def slide_cover(prs):
    slide = blank_slide(prs)
    # Quantified evidence replaces purely decorative cover art.
    add_rect(slide, 8.65, -0.35, 5.0, 8.2, NAVY, NAVY, False)
    add_text(slide, "THREE-MONTH LEDGER", 9.15, 0.66, 3.50, 0.25, 10, ORANGE, True)
    cover_stats = [
        ("03", "个月", "从跑通到统一评测", ORANGE),
        ("07", "模型配置 / baseline", "异构输出统一接入", TEAL),
        ("02", "zero-shot 任务", "unseen donor / cell type", AMBER),
        ("05", "证据层级", "从干预识别到稳健性", GREEN),
    ]
    for i, (number, label, note, color) in enumerate(cover_stats):
        y = 1.17 + i * 1.37
        add_text(slide, number, 9.15, y, 1.00, 0.52, 27, color, True)
        add_text(slide, label, 10.20, y + 0.07, 2.20, 0.30, 13, WHITE, True)
        add_text(slide, note, 10.20, y + 0.43, 2.25, 0.24, 10.5, "B8CAD2")
        if i < 3:
            add_line(slide, 9.15, y + 0.89, 12.45, y + 0.89, "456473", 0.8)
    add_tag(slide, "INTERNSHIP FINAL REVIEW", 0.72, 0.72, 2.15, ORANGE)
    add_text(slide, "AI 虚拟细胞 Benchmark", 0.72, 1.45, 7.35, 0.65, 29, NAVY, True)
    add_text(slide, "从模型跑通，到可信评估", 0.72, 2.18, 7.50, 0.72, 31, TEAL, True)
    add_text(slide, "近三个月工作复盘 · 2026.06–08", 0.76, 3.18, 6.7, 0.35, 16, MUTED)
    add_rect(slide, 0.72, 4.12, 7.22, 1.48, PALE_TEAL, TEAL, True)
    add_text(slide, "一条主线", 0.98, 4.43, 1.12, 0.28, 13, TEAL, True)
    add_text(slide, "把零散实验整理成可复现、可比较、能说明边界的评测系统", 2.10, 4.27, 5.48, 0.68, 20, NAVY, True)
    add_text(slide, "Ziyao Feng", 0.76, 6.42, 2.2, 0.28, 14, NAVY, True)
    add_text(slide, "实习生项目结项汇报 · 2026.08.25", 0.76, 6.78, 4.8, 0.24, 10.5, MUTED)


def slide_mission(prs):
    slide = blank_slide(prs)
    add_header(slide, "02", "我的任务：回答三个比“分数高不高”更重要的问题", "ROLE & OBJECTIVE")
    add_card(slide, 0.65, 1.34, 3.82, 2.06, "01  能不能稳定跑通？", "把数据、训练、预测、评估和日志连成可续跑流程。", TEAL, PALE_TEAL, 15)
    add_card(slide, 4.75, 1.34, 3.82, 2.06, "02  能不能公平比较？", "固定切分、gene space、control 和采样，让分数回答同一问题。", BLUE, PALE_BLUE, 15)
    add_card(slide, 8.85, 1.34, 3.82, 2.06, "03  结果到底能信到哪？", "按能力分层：识别干预、恢复效应、找回 DEG、模拟分布。", ORANGE, PALE_AMBER, 15)
    add_rect(slide, 0.65, 3.80, 12.02, 2.38, PAPER, LINE, True)
    add_text(slide, "角色变化", 0.94, 4.08, 1.20, 0.30, 13, ORANGE, True)
    stages = [
        ("实验执行", "把模型跑起来", TEAL),
        ("问题诊断", "解释为什么失败", BLUE),
        ("规范设计", "固定公平口径", AMBER),
        ("结果转译", "说明可用边界", ORANGE),
    ]
    start_x = 2.05
    for i, (title, body, color) in enumerate(stages):
        x = start_x + i * 2.55
        add_circle(slide, x, 4.50, 0.42, color, color)
        add_text(slide, str(i + 1), x + 0.05, 4.55, 0.32, 0.29, 10.5, WHITE, True, PP_ALIGN.CENTER)
        if i < 3:
            add_line(slide, x + 0.43, 4.71, x + 2.52, 4.71, LINE, 2.0)
        add_text(slide, title, x - 0.16, 5.08, 1.45, 0.27, 13.5, NAVY, True)
        add_text(slide, body, x - 0.16, 5.43, 1.76, 0.27, 12.5, MUTED)
    add_text(slide, "最终目标：不是只给模型排榜，而是建立一条可复核的证据链。", 0.90, 6.44, 11.6, 0.36, 17, NAVY, True, PP_ALIGN.CENTER)
    add_footer(slide)


def slide_timeline(prs):
    slide = blank_slide(prs)
    add_header(slide, "03", "三个月时间线：从单任务调参，到多模型统一评测", "THREE-MONTH JOURNEY")
    add_line(slide, 1.12, 3.22, 12.15, 3.22, LINE, 4.0)
    months = [
        (1.10, "06", "跑通与摸底", TEAL, ["Replogle few-shot", "Parse 10M 参数 sweep", "训练/预测流水线"]),
        (4.88, "07", "扩展与诊断", BLUE, ["Parse-PBMC 四任务", "State / CellFlow / baseline", "PCA、coverage、失败诊断"]),
        (8.68, "08", "统一与沉淀", ORANGE, ["unseen donor / cell type", "common 2000HVG + native", "Cell-Eval+、协议、最终报告"]),
    ]
    for x, month, title, color, bullets in months:
        add_circle(slide, x + 1.15, 2.84, 0.76, color, color)
        add_text(slide, month, x + 1.25, 2.98, 0.56, 0.37, 15, WHITE, True, PP_ALIGN.CENTER)
        add_rect(slide, x, 1.34, 3.08, 1.18, PAPER, color, True)
        add_text(slide, f"2026.{month}", x + 0.22, 1.56, 0.82, 0.24, 11, color, True)
        add_text(slide, title, x + 0.22, 1.87, 2.45, 0.39, 17, NAVY, True)
        add_rect(slide, x, 3.84, 3.08, 1.92, PAPER, LINE, True)
        for j, item in enumerate(bullets):
            add_circle(slide, x + 0.23, 4.18 + j * 0.47, 0.11, color, color)
            add_text(slide, item, x + 0.47, 4.08 + j * 0.47, 2.34, 0.28, 13.2, INK)
    add_rect(slide, 0.78, 6.17, 11.90, 0.67, PALE_AMBER, AMBER, True)
    add_text(slide, "变化", 1.02, 6.36, 0.60, 0.23, 11, ORANGE, True)
    add_text(slide, "工作重心从“完成一次实验”转向“让任何结果都能被复现、比较和解释”。", 1.70, 6.29, 10.55, 0.35, 16, NAVY, True)
    add_footer(slide)


def slide_system(prs):
    slide = blank_slide(prs)
    add_header(slide, "04", "我搭建的核心资产：端到端 Benchmark 工作流", "WHAT I BUILT")
    steps = [
        ("数据与切分", "held-out donor / cell type\nzero-shot / few-shot", TEAL),
        ("模型运行", "State · CellFlow\nPerturbDiff · Stack · baseline", BLUE),
        ("预测产物", "统一 AnnData 接口\nmetadata / gene mapping", AMBER),
        ("分层评估", "Cell-Eval + Cell-Eval+\nidentity → distribution", ORANGE),
        ("报告与交接", "protocol · manifest\n图表 · 阶段报告", GREEN),
    ]
    for i, (title, body, color) in enumerate(steps):
        x = 0.65 + i * 2.46
        add_rect(slide, x, 1.62, 2.10, 2.12, PAPER, color, True)
        add_circle(slide, x + 0.77, 1.26, 0.56, color, color)
        add_text(slide, str(i + 1), x + 0.88, 1.35, 0.34, 0.34, 13, WHITE, True, PP_ALIGN.CENTER)
        add_text(slide, title, x + 0.18, 2.00, 1.74, 0.33, 15, NAVY, True, PP_ALIGN.CENTER)
        add_text(slide, body, x + 0.16, 2.46, 1.78, 0.90, 12.2, INK, False, PP_ALIGN.CENTER)
        if i < 4:
            add_text(slide, "→", x + 2.10, 2.31, 0.36, 0.49, 20, MUTED, True, PP_ALIGN.CENTER)
    add_text(slide, "形成的可复用规则", 0.72, 4.25, 2.0, 0.32, 15, ORANGE, True)
    rules = [
        ("Common vs native", "公平横向比较与原生能力分开", PALE_TEAL, TEAL),
        ("Frozen templates", "固定 gene list、PCA 与 MMD 参数", PALE_BLUE, BLUE),
        ("Matched controls", "按实验条件匹配 control 与预测细胞", PALE_AMBER, AMBER),
        ("Evidence layers", "不同指标回答不同能力问题", PALE_RED, RED),
    ]
    for i, (title, body, fill, color) in enumerate(rules):
        x = 0.72 + i * 3.02
        add_rect(slide, x, 4.78, 2.72, 1.36, fill, color, True)
        add_text(slide, title, x + 0.18, 4.96, 2.36, 0.29, 13.5, color, True)
        add_text(slide, body, x + 0.18, 5.36, 2.36, 0.51, 12.0, NAVY, True)
    add_text(slide, "这套流程后来可直接接入新的模型、任务和数据，而不必从头重写评估逻辑。", 0.82, 6.48, 11.7, 0.34, 16, NAVY, True, PP_ALIGN.CENTER)
    add_footer(slide)


def slide_challenges(prs):
    slide = blank_slide(prs)
    add_header(slide, "05", "最费时间的不是“跑模型”，而是把问题定位清楚", "PROBLEMS SOLVED")
    challenges = [
        ("口径不一致", "2,000 HVG 和全 protein space 直接排榜，会把基因空间差异误当成模型差异。", "common 2000HVG 主比较；native 单列", TEAL, PALE_TEAL),
        ("资源瓶颈", "数百 GB H5AD 的随机 I/O 与 dense 转换，曾触发 800G+ 内存并拖慢整机。", "先判 I/O / 内存 / 算法，再选流式或高内存策略", BLUE, PALE_BLUE),
        ("统计功效偏差", "pred/real 细胞数不一致会改变 DE 显著性；control 混杂也会制造偏差。", "按 context × cytokine，必要时再按 cell type 匹配", AMBER, PALE_AMBER),
        ("长任务不可观测", "跨小时到数天的任务，若日志不分阶段，就无法判断正常变慢、卡住或失败。", "阶段日志 + manifest + 可续跑 wrapper", RED, PALE_RED),
    ]
    positions = [(0.70, 1.36), (6.83, 1.36), (0.70, 3.94), (6.83, 3.94)]
    for (title, problem, fix, color, fill), (x, y) in zip(challenges, positions):
        add_rect(slide, x, y, 5.80, 2.18, PAPER, LINE, True)
        add_tag(slide, "问题", x + 0.20, y + 0.18, 0.62, color)
        add_text(slide, title, x + 0.96, y + 0.14, 2.20, 0.38, 15.5, NAVY, True)
        add_text(slide, problem, x + 0.22, y + 0.66, 5.42, 0.72, 13.0, INK)
        add_rect(slide, x + 0.22, y + 1.49, 5.40, 0.46, fill, color, True)
        add_text(slide, "解决：" + fix, x + 0.38, y + 1.56, 5.07, 0.29, 12.2, color, True)
    add_text(slide, "工程判断力的提升：先区分 I/O、内存、算法复杂度和统计口径，再决定是否“加资源”。", 0.82, 6.51, 11.7, 0.35, 16, NAVY, True, PP_ALIGN.CENTER)
    add_footer(slide)


def slide_results(prs):
    slide = blank_slide(prs)
    add_header(slide, "06", "代表性结果：总体响应可用，但机制恢复仍未过关", "RESULTS & RELIABILITY")
    add_rect(slide, 0.72, 1.28, 8.00, 4.96, PAPER, LINE, True)
    add_image_fit(slide, CHART_OUT, 0.92, 1.52, 7.60, 4.42)
    add_rect(slide, 8.98, 1.28, 3.70, 4.96, PALE_GRAY, LINE, True)
    add_text(slide, "研发可用边界", 9.25, 1.56, 1.75, 0.30, 16, ORANGE, True)
    add_card(slide, 9.22, 2.02, 3.22, 1.08, "可用于缩小搜索空间", "干预识别、候选排序、整体响应方向", TEAL, PAPER, 12.0)
    add_card(slide, 9.22, 3.22, 3.22, 1.08, "可作优先级参考", "跨 donor 的高效应 DEG，必须配合实验验证", AMBER, PAPER, 11.8)
    add_card(slide, 9.22, 4.42, 3.22, 1.12, "尚不能下机制结论", "cell type 特异 DEG 仍弱；强 baseline 甚至更高", RED, PAPER, 11.8)
    add_text(slide, "关键认识", 9.25, 5.77, 0.88, 0.27, 11, ORANGE, True)
    add_text(slide, "“能识别干预”不等于“能精确还原机制”。", 10.10, 5.65, 2.22, 0.52, 13.4, NAVY, True)
    add_rect(slide, 0.68, 6.43, 11.96, 0.48, PALE_TEAL, TEAL, True)
    add_text(slide, "个人贡献不只是找出 ST+SE 最优，更重要的是把模型能力拆成可解释的证据层级。", 0.92, 6.49, 11.45, 0.37, 14.2, NAVY, True, PP_ALIGN.CENTER)
    add_footer(slide, "数据来源：Parse-PBMC common 2000HVG 最终阶段报告；柱为 task-level macro mean")


def slide_deliverables(prs):
    slide = blank_slide(prs)
    add_header(slide, "07", "交付成果：代码、规范、结果和协作接口一起沉淀", "DELIVERABLES & COLLABORATION")
    add_number_card(slide, 0.70, 1.38, 2.78, 1.83, "5+2", "模型配置 + baseline", TEAL, "State 两种配置、CellFlow、PerturbDiff、Stack，以及两类均值基线")
    add_number_card(slide, 3.73, 1.38, 2.78, 1.83, "2×2", "核心任务与评估空间", BLUE, "unseen donor / cell type；common 2000HVG / native space")
    add_number_card(slide, 6.76, 1.38, 2.78, 1.83, "5 层", "能力评估框架", AMBER, "干预识别、全局效应、DEG、分布、稳健性")
    add_number_card(slide, 9.79, 1.38, 2.78, 1.83, "40+", "阶段报告与说明文档", ORANGE, "包含 protocol、运行状态、诊断记录、最终汇总与交接说明")
    add_text(slide, "协作方式", 0.78, 3.68, 1.2, 0.28, 14.5, ORANGE, True)
    collab = [
        ("接入异构模型", "对齐 Stack / PerturbDiff / CellFlow / State 的结果目录和元数据", TEAL),
        ("降低交接成本", "用 manifest、固定模板和 wrapper 让他人可以续跑与复核", BLUE),
        ("把技术结果讲清楚", "从日志与 CSV 汇总到报告、PPT 和研发可用性边界", AMBER),
    ]
    for i, (title, body, color) in enumerate(collab):
        x = 0.78 + i * 4.03
        add_card(slide, x, 4.14, 3.72, 1.60, title, body, color, PAPER, 12.8)
    add_rect(slide, 0.78, 6.16, 11.80, 0.70, PALE_AMBER, AMBER, True)
    add_text(slide, "沉淀价值", 1.02, 6.37, 0.85, 0.23, 11.5, ORANGE, True)
    add_text(slide, "后续补 Tahoe、剂量/时间任务或新模型时，可复用同一套评测骨架。", 1.97, 6.30, 10.15, 0.34, 15.5, NAVY, True)
    add_footer(slide)


def slide_reflection(prs):
    slide = blank_slide(prs)
    add_header(slide, "08", "我的收获：从“完成任务”走向“建立可信证据”", "REFLECTION & NEXT STEP")
    reflections = [
        ("工程", "规模化实验的瓶颈常在数据、I/O、内存和可恢复性，而不只在模型本身。", TEAL, PALE_TEAL),
        ("科研", "公平比较要从数据切分和 gene space 开始；指标越多不代表结论越可靠。", BLUE, PALE_BLUE),
        ("沟通", "好的汇报不仅说谁更强，还要说明结果能用于什么、不能替代什么。", AMBER, PALE_AMBER),
    ]
    for i, (title, body, color, fill) in enumerate(reflections):
        x = 0.76 + i * 4.08
        add_rect(slide, x, 1.38, 3.68, 1.82, fill, color, True)
        add_circle(slide, x + 0.22, 1.64, 0.42, color, color)
        add_text(slide, title[0], x + 0.31, 1.69, 0.24, 0.29, 11, WHITE, True, PP_ALIGN.CENTER)
        add_text(slide, title, x + 0.78, 1.57, 1.00, 0.38, 15.5, color, True)
        add_text(slide, body, x + 0.24, 2.12, 3.28, 0.76, 13.2, NAVY, True)
    add_rect(slide, 0.70, 3.66, 11.98, 2.18, PAPER, LINE, True)
    add_text(slide, "如果继续做，我会优先补齐", 0.98, 3.94, 3.2, 0.32, 16, ORANGE, True)
    next_steps = [
        ("外部验证", "Tahoe 与独立数据集", TEAL),
        ("更贴近早研", "剂量、时间、few-shot", BLUE),
        ("可验证门槛", "从相对排名走向实验阈值", AMBER),
        ("效率与自动化", "批量调度、资源估算、失败恢复", RED),
    ]
    for i, (title, body, color) in enumerate(next_steps):
        x = 1.00 + i * 2.86
        add_tag(slide, f"0{i + 1}", x, 4.55, 0.52, color)
        add_text(slide, title, x + 0.68, 4.48, 1.75, 0.29, 13.8, NAVY, True)
        add_text(slide, body, x + 0.68, 4.86, 1.85, 0.34, 12.0, MUTED)
    add_text(slide, "这段实习最大的变化：我不再只问“结果出来了吗”，而会继续追问“它为什么可信、边界在哪里”。", 0.90, 6.20, 11.55, 0.46, 17.5, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "谢谢", 5.86, 6.70, 1.60, 0.35, 15, TEAL, True, PP_ALIGN.CENTER)
    add_footer(slide)


def write_notes():
    notes = """# AI 虚拟细胞 Benchmark 实习结项汇报讲稿

建议总时长：7 分 40 秒到 8 分钟。正文只讲主线，不展开路径、参数和全部指标。

## 第 1 页：封面（20 秒）

**页面目的**：一句话定义三个月工作的主线。

**讲法**：

大家好，我是 Ziyao。过去近三个月，我主要参与 AI 虚拟细胞模型的 benchmark。右侧四个数字概括了工作规模：三个月、七类模型配置和 baseline、两个 zero-shot 任务、五个证据层级。我的工作不是只训练某一个模型，而是逐步把零散实验整理成一套可复现、可比较、还能说明结果可信边界的评测系统。

## 第 2 页：我的任务（45 秒）

**页面目的**：说明个人职责，而不是重复项目背景。

**讲法**：

我把任务概括成三个问题。第一，模型能不能稳定跑通，包括数据、训练、预测和评估。第二，不同模型能不能公平比较，因为它们的基因空间、细胞数量和输出格式并不一致。第三，也是更重要的，结果到底能信到哪一层，是只能识别干预，还是能恢复整体响应、差异基因甚至单细胞分布。我的角色也从最初的实验执行，逐步扩展到问题诊断、规范设计和结果转译。

## 第 3 页：三个月时间线（70 秒）

**页面目的**：按阶段说明工作演进。

**讲法**：

6 月主要是跑通和摸底。我先在 Replogle 和 Parse 10M 上做 few-shot 与参数 sweep，熟悉 State 的预处理、训练和预测流程，也补了 checkpoint、并发和配置接口。7 月把工作扩展到 Parse-PBMC，加入 State、CellFlow 和 baseline，并对 donor、cell type、cytokine coverage 做诊断。这一阶段我意识到，很多“模型问题”其实是切分、I/O、反投影或评估口径问题。8 月则进入统一和沉淀阶段：固定 unseen donor 与 unseen cell type 任务，接入更多模型，统一 common 2000HVG，并建立 Cell-Eval+ 和最终报告。整个过程的变化，是从完成一次实验，转向保证任何结果都能复现、比较和解释。

## 第 4 页：端到端工作流（70 秒）

**页面目的**：展示实际产出和系统性贡献。

**讲法**：

这页是我最终形成的工作骨架。从数据和切分开始，定义 held-out donor 或 cell type；然后运行不同模型；把预测统一成 AnnData 和一致的 metadata；再做 Cell-Eval 与扩展指标；最后用 protocol、manifest 和报告交接。为了公平比较，我补了四类规则：common 和 native space 分开；固定 gene list、PCA 与 MMD；control 和预测细胞按实验条件匹配；指标按能力层解释。这样后续增加模型或数据时，不需要重新发明整套流程。

## 第 5 页：关键难题（70 秒）

**页面目的**：突出个人解决问题的过程。

**讲法**：

最耗时的往往不是训练，而是定位问题。第一，不同模型输出 2,000 个 HVG 或全 protein space，不能直接排榜，所以我建立了 common-space 主比较。第二，数百 GB 的 h5ad 在随机读取或 dense 转换时会拖慢整台机器，我尝试了流式拆分、高内存顺序读取和采样。第三，Stack 的预测细胞数来自 query/control，与 real 数量不同，会影响 DE 的统计功效，因此需要按 context、cytokine，必要时再按 cell type 匹配。第四，长任务必须有阶段日志和可续跑设计，否则无法判断是正常变慢还是已经失败。我的收获是先判断瓶颈属于 I/O、内存、算法还是统计口径，再决定是否加资源。

## 第 6 页：代表性结果与可信边界（90 秒）

**页面目的**：只讲一条最重要的科学结论。

**讲法**：

这里用 ST+SE 和一个强 baseline 做代表。三个颜色对应三个证据层级：青色 PDS 看能否识别正确 cytokine，蓝色 Pearson delta 看整体响应方向，橙色 Signed@100 看高效应差异基因是否同时找对且方向正确。ST+SE 在 donor 和 cell type 的干预识别、整体响应上都明显更强，说明它适合候选干预排序和整体方向判断。但图中红色箭头标出，在 cell type 的 Signed@100 上，强 baseline 反而更高。这说明模型能认出干预，不等于能可靠给出 cell-type 特异 DEG 或机制结论。因此现阶段最可信的用途是缩小实验搜索空间，而不是替代湿实验或直接下机制结论。

## 第 7 页：交付与协作（55 秒）

**页面目的**：量化交付，说明可持续价值。

**讲法**：

最终接入了五类模型配置和两类 baseline，覆盖 donor 与 cell type、common 与 native 两套视角，并把评估整理成五个能力层。summary 目录沉淀了 40 多份阶段报告和说明。协作上，我对齐了不同同事模型的目录、元数据和 DE 输出，并用 manifest、固定模板和 wrapper 降低交接成本。它的价值是后续补 Tahoe、剂量时间任务或新模型时，可以复用同一骨架。

## 第 8 页：心得与下一步（55 秒）

**页面目的**：回到个人成长，简洁收尾。

**讲法**：

我有三点主要收获。工程上，规模化实验首先是数据和资源管理问题。科研上，公平比较从数据切分开始，指标多不等于结论可靠。沟通上，除了说模型谁更强，还必须说明它能用于什么、不能替代什么。如果继续推进，我会优先补独立数据验证、剂量和时间任务、few-shot，以及从相对排名走向可验证的性能门槛。这段实习最大的变化，是我不再只问结果出来了吗，而会继续追问它为什么可信、边界在哪里。谢谢。

## 现场准备

- 建议用 1.0 倍语速完整演练一次，目标 7 分 30 秒左右，留 30 秒缓冲。
- 第 5 页如时间不足，只讲“gene space”和“大文件 I/O”两个例子。
- 第 6 页是重点，不要逐个读数；只讲“identity/global 可用，celltype DEG 仍弱”。
- 若被问到具体材料，可指向最终报告：`parse_pbmc_virtual_cell_evaluation_final_report_zh.pdf`。
"""
    NOTES_OUT.write_text(notes, encoding="utf-8")


def validate_deck(prs):
    if len(prs.slides) != 8:
        raise ValueError(f"Expected 8 slides, found {len(prs.slides)}")
    slide_w = int(prs.slide_width)
    slide_h = int(prs.slide_height)
    for sidx, slide in enumerate(prs.slides, start=1):
        for shape in slide.shapes:
            if shape.left < -Inches(0.5) or shape.top < -Inches(0.5):
                raise ValueError(f"Slide {sidx}: shape starts too far outside slide")
            if shape.left + shape.width > slide_w + Inches(0.5):
                raise ValueError(f"Slide {sidx}: shape exceeds right boundary")
            if shape.top + shape.height > slide_h + Inches(0.5):
                raise ValueError(f"Slide {sidx}: shape exceeds bottom boundary")


def main():
    make_result_chart()
    prs = Presentation()
    prs.slide_width = Inches(W)
    prs.slide_height = Inches(H)
    slide_cover(prs)
    slide_mission(prs)
    slide_timeline(prs)
    slide_system(prs)
    slide_challenges(prs)
    slide_results(prs)
    slide_deliverables(prs)
    slide_reflection(prs)
    validate_deck(prs)
    prs.save(PPTX_OUT)
    write_notes()
    print(PPTX_OUT)
    print(NOTES_OUT)
    print(CHART_OUT)


if __name__ == "__main__":
    main()
