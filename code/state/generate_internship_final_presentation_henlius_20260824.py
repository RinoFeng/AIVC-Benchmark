#!/usr/bin/env python3
"""Build the internship final presentation on the supplied Henlius template."""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from pptx import Presentation
from pptx.enum.shapes import PP_PLACEHOLDER
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt


SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import generate_internship_final_presentation_20260821 as base  # noqa: E402


ROOT = Path("/data/zyfeng/State/results/summary/internship_final_presentation_20260821")
TEMPLATE = ROOT / "Henlius PPT模板_英_2026_V1.0.pptx"
PPTX_OUT = ROOT / "zyfeng_internship_final_presentation_Henlius_20260825_v2.pptx"
NOTES_OUT = ROOT / "zyfeng_internship_final_presentation_Henlius_20260825_v2_speaker_notes_zh.md"
SOURCE_NOTES = ROOT / "zyfeng_internship_final_presentation_Henlius_speaker_notes_zh.md"
CHART_OUT = ROOT / "representative_capability_results_Henlius.png"

FONT = "Microsoft YaHei"
BLUE = "0C519D"
ORANGE = "F08300"
CYAN = "00A0E9"
YELLOW = "FCC800"
NAVY = "173F67"
INK = "243545"
MUTED = "647586"
WHITE = "FFFFFF"
BG = "FFFFFF"
LINE = "D8E2EC"
PALE_BLUE = "EAF3FB"
PALE_CYAN = "EAF8FC"
PALE_ORANGE = "FFF2E5"
PALE_YELLOW = "FFF9DD"
PALE_RED = "FCECE8"
PALE_GRAY = "F5F7F9"
RED = "B84A3F"
GREEN = "2B8A72"


def remove_all_slides(prs: Presentation) -> None:
    for slide_id in list(prs.slides._sldIdLst):
        prs.part.drop_rel(slide_id.rId)
        prs.slides._sldIdLst.remove(slide_id)


def remove_shape(shape) -> None:
    element = shape._element
    element.getparent().remove(element)


def set_placeholder_text(shape, text: str, size: float, color: str, bold: bool = True) -> None:
    frame = shape.text_frame
    frame.clear()
    frame.word_wrap = True
    frame.margin_left = frame.margin_right = Inches(0.02)
    frame.margin_top = frame.margin_bottom = Inches(0.01)
    p = frame.paragraphs[0]
    p.text = text
    p.font.name = FONT
    p.font.size = Pt(size)
    p.font.bold = bold
    p.font.color.rgb = base.rgb(color)


def add_content_slide(prs: Presentation, title: str, page: int):
    slide = prs.slides.add_slide(prs.slide_layouts[4])
    for shape in list(slide.shapes):
        if not shape.is_placeholder:
            continue
        ptype = shape.placeholder_format.type
        if ptype == PP_PLACEHOLDER.TITLE:
            set_placeholder_text(shape, title, 25.5, BLUE, True)
            shape.left = Inches(0.62)
            shape.top = Inches(0.30)
            shape.width = Inches(11.55)
            shape.height = Inches(0.61)
        elif ptype == PP_PLACEHOLDER.SLIDE_NUMBER:
            set_placeholder_text(shape, str(page), 9, MUTED, False)
        else:
            remove_shape(shape)
    return slide


def add_text(slide, text, x, y, w, h, size=16, color=INK, bold=False,
             align=PP_ALIGN.LEFT, valign=MSO_ANCHOR.TOP, margin=0.03):
    return base.add_text(slide, text, x, y, w, h, size, color, bold, align, valign, margin)


def add_rect(slide, x, y, w, h, fill=WHITE, line=LINE, radius=True):
    return base.add_rect(slide, x, y, w, h, fill, line, radius)


def add_circle(slide, x, y, d, fill=BLUE, line=BLUE):
    return base.add_circle(slide, x, y, d, fill, line)


def add_line(slide, x1, y1, x2, y2, color=LINE, width=1.5):
    return base.add_line(slide, x1, y1, x2, y2, color, width)


def add_source(slide, text="资料来源：实习期间脚本、日志与阶段报告（2026.06–08）"):
    add_text(slide, text, 0.82, 6.74, 9.8, 0.20, 8.5, MUTED)


def add_card(slide, x, y, w, h, title, body, accent=BLUE, fill=WHITE,
             title_size=15, body_size=13):
    add_rect(slide, x, y, w, h, fill, LINE, True)
    stripe = add_rect(slide, x, y, 0.08, h, accent, accent, False)
    stripe.line.fill.background()
    add_text(slide, title, x + 0.23, y + 0.15, w - 0.38, 0.36,
             title_size, accent, True)
    add_text(slide, body, x + 0.23, y + 0.59, w - 0.40, h - 0.69,
             body_size, INK)


def add_stat(slide, x, y, w, h, value, label, note, color=BLUE):
    add_rect(slide, x, y, w, h, WHITE, LINE, True)
    add_text(slide, value, x + 0.18, y + 0.13, w - 0.36, 0.48, 25, color, True)
    add_text(slide, label, x + 0.18, y + 0.72, w - 0.36, 0.34, 12.5, NAVY, True)
    add_text(slide, note, x + 0.18, y + 1.10, w - 0.36, h - 1.20, 10.8, MUTED)


def make_chart() -> None:
    labels = ["PDS\nidentity", "Pearson delta\nglobal response", "Signed@100\ndirectional DEG"]
    layers = ["Perturbation ID", "Effect recovery", "Key-gene recovery"]
    layer_colors = [BLUE, CYAN, ORANGE]
    model = [[0.79, 0.35, 0.15], [0.95, 0.41, 0.05]]
    baseline = [[0.59, 0.10, 0.05], [0.59, 0.11, 0.13]]
    titles = ["Unseen donor", "Unseen cell type"]

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13})
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.2), sharey=True)
    x = np.arange(len(labels))
    width = 0.35
    for ax, mvals, bvals, title in zip(axes, model, baseline, titles):
        for i, (mv, bv) in enumerate(zip(mvals, bvals)):
            ax.bar(i - width / 2, mv, width, color=f"#{layer_colors[i]}",
                   edgecolor="#29475F", linewidth=0.8)
            ax.bar(i + width / 2, bv, width, color="#DED9D0", edgecolor="#87837B",
                   linewidth=1.1, hatch="//")
            ax.text(i - width / 2, mv + 0.025, f"{mv:.2f}", ha="center", fontsize=11.5, color="#243545")
            ax.text(i + width / 2, bv + 0.025, f"{bv:.2f}", ha="center", fontsize=11.5, color="#243545")
            ax.text(i, -0.23, layers[i], transform=ax.get_xaxis_transform(), ha="center",
                    fontsize=10.5, fontweight="bold", color=f"#{layer_colors[i]}")
        ax.set_title(title, fontsize=20, fontweight="bold", color="#173F67", pad=14)
        ax.set_xticks(x, labels, fontsize=12)
        ax.set_ylim(0, 1.05)
        ax.grid(axis="y", alpha=0.22)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("score (0–1)", fontsize=13)
    axes[1].annotate("baseline > model", xy=(2.18, 0.13), xytext=(1.32, 0.29),
                     arrowprops=dict(arrowstyle="->", color=f"#{RED}", lw=1.8),
                     color=f"#{RED}", fontsize=12, fontweight="bold")
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=f"#{BLUE}", ec="#29475F"),
        plt.Rectangle((0, 0), 1, 1, fc="#DED9D0", ec="#87837B", hatch="//"),
    ]
    fig.legend(handles, ["ST+SE", "Perturbation mean baseline"], loc="upper center",
               ncol=2, frameon=False, fontsize=13, bbox_to_anchor=(0.5, 1.03))
    fig.subplots_adjust(top=0.80, bottom=0.27, left=0.07, right=0.99, wspace=0.18)
    fig.savefig(CHART_OUT, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def slide_cover(prs: Presentation):
    slide = prs.slides.add_slide(prs.slide_layouts[0])
    title = slide.shapes.title
    subtitle = slide.placeholders[1]
    set_placeholder_text(title, "AI 虚拟细胞 Benchmark", 30, BLUE, True)
    title.left, title.top, title.width, title.height = Inches(0.67), Inches(1.74), Inches(8.7), Inches(0.78)
    set_placeholder_text(subtitle, "从模型跑通，到可信评估", 22, ORANGE, True)
    subtitle.left, subtitle.top, subtitle.width, subtitle.height = Inches(0.67), Inches(2.72), Inches(7.8), Inches(0.55)
    add_text(slide, "实习生项目结项汇报 · 2026.06–08", 0.70, 3.48, 5.6, 0.34, 14, MUTED)
    stats = [("03", "个月"), ("07", "模型配置 / baseline"), ("02", "zero-shot 任务"), ("05", "证据层级")]
    for i, (value, label) in enumerate(stats):
        x = 0.72 + i * 1.82
        add_text(slide, value, x, 4.45, 0.66, 0.42, 21, BLUE if i % 2 == 0 else ORANGE, True)
        add_text(slide, label, x + 0.60, 4.51, 1.20, 0.31, 10.5, NAVY, True)
    add_text(slide, "Ziyao Feng", 0.70, 6.15, 2.4, 0.30, 14, NAVY, True)
    add_text(slide, "Internship Final Presentation · 2026.08.25", 0.70, 6.50, 4.8, 0.24, 10, MUTED)


def slide_background(prs: Presentation):
    slide = add_content_slide(prs, "背景：AIVC 让早期研发先做计算筛选，再做关键实验", 2)

    add_text(slide, "什么是 AIVC？", 0.76, 1.12, 1.65, 0.38, 14.5, BLUE, True)
    add_text(slide, "学习单细胞扰动数据，预测特定实验条件下细胞受到干预后的状态。",
             2.48, 1.12, 9.48, 0.38, 13.8, NAVY, True)

    # Editable input -> model -> output diagram.
    add_rect(slide, 0.76, 1.67, 3.15, 2.32, PALE_BLUE, BLUE, True)
    add_text(slide, "输入", 1.02, 1.88, 0.60, 0.31, 14.5, BLUE, True)
    inputs = [
        ("细胞基础状态", "cell type / donor"),
        ("候选干预", "cytokine / drug"),
        ("实验条件", "dose / time"),
    ]
    for i, (title, note) in enumerate(inputs):
        y = 2.30 + i * 0.50
        add_circle(slide, 1.02, y + 0.04, 0.15, BLUE if i == 0 else CYAN, BLUE if i == 0 else CYAN)
        add_text(slide, title, 1.30, y - 0.01, 1.05, 0.32, 12.2, INK, True)
        add_text(slide, note, 2.50, y - 0.01, 1.12, 0.42, 10.8, MUTED)

    add_text(slide, "→", 4.06, 2.55, 0.48, 0.48, 24, MUTED, True, PP_ALIGN.CENTER)
    add_rect(slide, 4.52, 1.67, 3.04, 2.32, PALE_CYAN, CYAN, True)
    add_circle(slide, 5.50, 2.03, 1.05, CYAN, CYAN)
    add_text(slide, "AI", 5.68, 2.30, 0.70, 0.34, 17, WHITE, True, PP_ALIGN.CENTER)
    add_text(slide, "虚拟细胞模型", 4.93, 3.22, 2.22, 0.31, 16, NAVY, True, PP_ALIGN.CENTER)
    add_text(slide, "从既有实验学习响应规律", 4.82, 3.58, 2.45, 0.24, 10.8, MUTED, False, PP_ALIGN.CENTER)

    add_text(slide, "→", 7.70, 2.55, 0.48, 0.48, 24, MUTED, True, PP_ALIGN.CENTER)
    add_rect(slide, 8.17, 1.67, 4.43, 2.32, PALE_ORANGE, ORANGE, True)
    add_text(slide, "预测输出", 8.46, 1.88, 1.15, 0.31, 14.5, ORANGE, True)
    outputs = [
        ("整体响应", "是否有效、方向多强"),
        ("关键基因", "哪些 DEG 值得验证"),
        ("细胞分布", "群体是否出现异质变化"),
    ]
    for i, (title, note) in enumerate(outputs):
        y = 2.30 + i * 0.50
        add_circle(slide, 8.46, y + 0.04, 0.15, ORANGE, ORANGE)
        add_text(slide, title, 8.74, y - 0.01, 1.05, 0.25, 12.5, INK, True)
        add_text(slide, note, 9.83, y - 0.01, 2.28, 0.32, 10.8, MUTED)

    add_text(slide, "为什么做这个项目？", 0.76, 4.35, 1.95, 0.38, 14.5, ORANGE, True)
    add_text(slide, "早研组合空间大、湿实验成本高；药企需要知道现有模型能否真正帮助优先级决策。",
             2.88, 4.35, 9.10, 0.38, 13.5, NAVY, True)

    goals = [
        ("探索可用模型", "跑通公开模型，比较哪些任务上真正优于简单 baseline", BLUE, PALE_BLUE),
        ("建立评估体系", "统一数据切分、gene space 与多层指标，避免只看单一分数", CYAN, PALE_CYAN),
        ("辅助早研决策", "界定可用于候选排序的证据，以及必须回到实验验证的边界", ORANGE, PALE_ORANGE),
    ]
    for i, (title, body, color, fill) in enumerate(goals):
        add_card(slide, 0.76 + i * 4.08, 4.86, 3.70, 1.28, title, body, color, fill, 14.2, 12.0)

    add_rect(slide, 0.82, 6.27, 11.66, 0.42, PALE_YELLOW, YELLOW, True)
    add_text(slide, "定位：AIVC 不是替代湿实验，而是帮助把有限实验资源优先用在更值得验证的候选上。",
             1.03, 6.31, 11.20, 0.34, 14.2, NAVY, True, PP_ALIGN.CENTER)
    add_source(slide, "项目定位：公开 AIVC 模型探索 + 标准化 benchmark + 药物早研决策边界")


def slide_mission(prs: Presentation):
    slide = add_content_slide(prs, "我的任务：回答三个比“分数高不高”更重要的问题", 3)
    cards = [
        ("01  能不能稳定跑通？", "把数据、训练、预测、评估和日志连成可续跑流程。", BLUE, PALE_BLUE),
        ("02  能不能公平比较？", "固定切分、gene space、control 和采样，让分数回答同一问题。", CYAN, PALE_CYAN),
        ("03  结果到底能信到哪？", "按能力分层：识别干预、恢复效应、找回 DEG、模拟分布。", ORANGE, PALE_ORANGE),
    ]
    for i, args in enumerate(cards):
        add_card(slide, 0.75 + i * 4.05, 1.28, 3.75, 1.82, *args, title_size=15, body_size=13.2)
    add_text(slide, "角色变化", 0.78, 3.55, 1.2, 0.30, 14, ORANGE, True)
    stages = [
        ("实验执行", "把模型跑起来", BLUE),
        ("问题诊断", "解释为什么失败", CYAN),
        ("规范设计", "固定公平口径", YELLOW),
        ("结果转译", "说明可用边界", ORANGE),
    ]
    for i, (title, body, color) in enumerate(stages):
        x = 1.20 + i * 2.95
        add_circle(slide, x, 4.15, 0.46, color, color)
        add_text(slide, str(i + 1), x + 0.06, 4.20, 0.34, 0.31, 11, WHITE, True, PP_ALIGN.CENTER)
        if i < 3:
            add_line(slide, x + 0.48, 4.38, x + 2.85, 4.38, LINE, 2.2)
        add_text(slide, title, x - 0.14, 4.84, 1.58, 0.31, 14, NAVY, True)
        add_text(slide, body, x - 0.14, 5.24, 1.95, 0.31, 12.5, MUTED)
    add_rect(slide, 0.82, 5.93, 11.65, 0.55, PALE_ORANGE, ORANGE, True)
    add_text(slide, "最终目标：不是只给模型排榜，而是建立一条可复核的证据链。",
             1.06, 6.05, 11.15, 0.31, 16, NAVY, True, PP_ALIGN.CENTER)
    add_source(slide)


def slide_timeline(prs: Presentation):
    slide = add_content_slide(prs, "三个月时间线：从单任务调参，到多模型统一评测", 4)
    months = [
        ("06", "跑通与摸底", ["Replogle few-shot", "Parse 10M 参数 sweep", "训练 / 预测流水线"], BLUE, PALE_BLUE),
        ("07", "扩展与诊断", ["Parse-PBMC 四任务", "State / CellFlow / baseline", "PCA、coverage、失败诊断"], CYAN, PALE_CYAN),
        ("08", "统一与沉淀", ["unseen donor / cell type", "common 2000HVG + native", "Cell-Eval+、协议、最终报告"], ORANGE, PALE_ORANGE),
    ]
    add_line(slide, 1.26, 3.03, 12.05, 3.03, LINE, 3.2)
    for i, (month, title, bullets, color, fill) in enumerate(months):
        x = 0.92 + i * 4.10
        add_rect(slide, x, 1.30, 3.50, 1.30, fill, color, True)
        add_text(slide, f"2026.{month}", x + 0.22, 1.51, 1.05, 0.28, 12, color, True)
        add_text(slide, title, x + 0.22, 1.90, 2.88, 0.35, 18, NAVY, True)
        add_circle(slide, x + 1.52, 2.72, 0.62, color, color)
        add_text(slide, month, x + 1.62, 2.84, 0.42, 0.33, 14, WHITE, True, PP_ALIGN.CENTER)
        add_rect(slide, x, 3.58, 3.50, 2.08, WHITE, LINE, True)
        for j, item in enumerate(bullets):
            add_circle(slide, x + 0.27, 3.98 + j * 0.50, 0.11, color, color)
            add_text(slide, item, x + 0.52, 3.86 + j * 0.50, 2.75, 0.33, 13.2, INK)
    add_rect(slide, 0.82, 5.98, 11.66, 0.50, PALE_YELLOW, YELLOW, True)
    add_text(slide, "工作重心：从“完成一次实验”转向“让任何结果都能被复现、比较和解释”。",
             1.05, 6.09, 11.18, 0.29, 15.5, NAVY, True, PP_ALIGN.CENTER)
    add_source(slide)


def slide_workflow(prs: Presentation):
    slide = add_content_slide(prs, "我搭建的核心资产：端到端 Benchmark 工作流", 5)
    steps = [
        ("数据与切分", "held-out donor / cell type", BLUE),
        ("模型运行", "State · CellFlow · Stack", CYAN),
        ("预测产物", "AnnData + metadata", YELLOW),
        ("分层评估", "identity → distribution", ORANGE),
        ("报告交接", "protocol · manifest", GREEN),
    ]
    for i, (title, body, color) in enumerate(steps):
        x = 0.70 + i * 2.47
        add_rect(slide, x, 1.35, 2.04, 1.76, WHITE, color, True)
        add_circle(slide, x + 0.79, 1.13, 0.52, color, color)
        add_text(slide, str(i + 1), x + 0.89, 1.23, 0.32, 0.29, 12, WHITE, True, PP_ALIGN.CENTER)
        add_text(slide, title, x + 0.16, 1.82, 1.78, 0.33, 14.5, color, True, PP_ALIGN.CENTER)
        add_text(slide, body, x + 0.16, 2.31, 1.78, 0.52, 11.8, INK, False, PP_ALIGN.CENTER)
        if i < 4:
            add_text(slide, "→", x + 2.05, 2.02, 0.40, 0.42, 19, MUTED, True, PP_ALIGN.CENTER)
    add_text(slide, "形成的可复用规则", 0.76, 3.62, 2.1, 0.32, 14.5, ORANGE, True)
    rules = [
        ("Common vs native", "公平横向比较与原生能力分开", BLUE, PALE_BLUE),
        ("Frozen templates", "固定 gene list、PCA 与 MMD", CYAN, PALE_CYAN),
        ("Matched controls", "按实验条件匹配 control 与预测细胞", YELLOW, PALE_YELLOW),
        ("Evidence layers", "不同指标回答不同能力问题", ORANGE, PALE_ORANGE),
    ]
    for i, (title, body, color, fill) in enumerate(rules):
        x = 0.76 + i * 3.05
        add_card(slide, x, 4.12, 2.70, 1.48, title, body, color, fill, 13.2, 11.6)
    add_rect(slide, 0.82, 5.98, 11.66, 0.50, PALE_BLUE, BLUE, True)
    add_text(slide, "新模型、新数据可以直接接入，不必从头重写评估逻辑。",
             1.04, 6.09, 11.20, 0.29, 15.5, NAVY, True, PP_ALIGN.CENTER)
    add_source(slide)


def slide_challenges(prs: Presentation):
    slide = add_content_slide(prs, "最费时间的不是“跑模型”，而是把问题定位清楚", 6)
    challenges = [
        ("口径不一致", "2,000 HVG 与全 protein space 直接排榜，会把 gene space 差异误当成模型差异。", "common 主比较，native 单列", BLUE, PALE_BLUE),
        ("资源瓶颈", "数百 GB H5AD 的随机 I/O 与 dense 转换，曾触发 800G+ 内存并拖慢整机。", "先判 I/O、内存或复杂度", CYAN, PALE_CYAN),
        ("统计功效偏差", "pred / real 细胞数不一致会改变 DE 显著性；control 混杂也会制造偏差。", "按 context × cytokine 匹配", YELLOW, PALE_YELLOW),
        ("长任务不可观测", "跨小时到数天的任务若日志不分阶段，就无法判断变慢、卡住或失败。", "阶段日志 + manifest + 续跑", ORANGE, PALE_ORANGE),
    ]
    for i, (title, issue, fix, color, fill) in enumerate(challenges):
        x = 0.73 + (i % 2) * 6.18
        y = 1.30 + (i // 2) * 2.55
        add_rect(slide, x, y, 5.70, 2.15, WHITE, LINE, True)
        add_rect(slide, x, y, 0.10, 2.15, color, color, False)
        add_text(slide, title, x + 0.30, y + 0.19, 2.0, 0.36, 16, color, True)
        add_text(slide, issue, x + 0.30, y + 0.66, 5.08, 0.70, 12.8, INK)
        add_rect(slide, x + 0.28, y + 1.52, 5.14, 0.40, fill, color, True)
        add_text(slide, "解决：" + fix, x + 0.43, y + 1.59, 4.84, 0.26, 11.6, color, True)
    add_rect(slide, 0.82, 6.03, 11.66, 0.46, PALE_ORANGE, ORANGE, True)
    add_text(slide, "工程判断：先区分 I/O、内存、算法复杂度与统计口径，再决定是否“加资源”。",
             1.02, 6.12, 11.22, 0.28, 15, NAVY, True, PP_ALIGN.CENTER)
    add_source(slide)


def slide_results(prs: Presentation):
    slide = add_content_slide(prs, "代表性结果：总体响应可用，但机制恢复仍未过关", 7)
    add_rect(slide, 0.70, 1.22, 8.05, 4.94, WHITE, LINE, True)
    base.add_image_fit(slide, CHART_OUT, 0.90, 1.47, 7.65, 4.42)
    add_rect(slide, 9.03, 1.22, 3.59, 4.94, PALE_GRAY, LINE, True)
    add_text(slide, "研发可用边界", 9.28, 1.50, 1.85, 0.34, 16, ORANGE, True)
    add_card(slide, 9.25, 1.96, 3.13, 1.05, "可用于缩小搜索空间", "干预识别、候选排序、整体响应方向", BLUE, WHITE, 13.6, 11.8)
    add_card(slide, 9.25, 3.15, 3.13, 1.05, "可作优先级参考", "跨 donor 高效应 DEG，仍需实验验证", YELLOW, WHITE, 13.6, 11.8)
    add_card(slide, 9.25, 4.34, 3.13, 1.12, "尚不能下机制结论", "cell type 特异 DEG 弱；强 baseline 甚至更高", ORANGE, WHITE, 13.6, 11.6)
    add_text(slide, "关键认识", 9.28, 5.68, 0.88, 0.27, 11, ORANGE, True)
    add_text(slide, "“能识别干预”不等于“能精确还原机制”。", 10.12, 5.57, 2.12, 0.54, 13.3, NAVY, True)
    add_source(slide, "数据来源：Parse-PBMC common 2000HVG；柱为 task-level macro mean")


def slide_deliverables(prs: Presentation):
    slide = add_content_slide(prs, "交付成果：代码、规范、结果和协作接口一起沉淀", 8)
    stats = [
        ("5+2", "模型配置 + baseline", "State 两种配置、CellFlow、PerturbDiff、Stack 与两类基线", BLUE),
        ("2×2", "任务与评估空间", "unseen donor / cell type；common / native", CYAN),
        ("5 层", "能力评估框架", "干预识别、全局效应、DEG、分布、稳健性", YELLOW),
        ("40+", "报告与说明文档", "protocol、运行状态、诊断记录、最终汇总", ORANGE),
    ]
    for i, args in enumerate(stats):
        add_stat(slide, 0.70 + i * 3.07, 1.26, 2.77, 1.80, *args)
    add_text(slide, "协作与沉淀", 0.76, 3.52, 1.4, 0.31, 14.5, ORANGE, True)
    collab = [
        ("接入异构模型", "对齐 Stack / PerturbDiff / CellFlow / State 的目录和元数据", BLUE, PALE_BLUE),
        ("降低交接成本", "用 manifest、固定模板和 wrapper 支持续跑与复核", CYAN, PALE_CYAN),
        ("把结果讲清楚", "从日志与 CSV 汇总到报告、PPT 和研发可用边界", ORANGE, PALE_ORANGE),
    ]
    for i, (title, body, color, fill) in enumerate(collab):
        add_card(slide, 0.76 + i * 4.08, 4.00, 3.70, 1.62, title, body, color, fill, 14.2, 12.0)
    add_rect(slide, 0.82, 6.02, 11.66, 0.48, PALE_YELLOW, YELLOW, True)
    add_text(slide, "后续补 Tahoe、剂量 / 时间任务或新模型时，可复用同一套评测骨架。",
             1.03, 6.12, 11.22, 0.29, 15, NAVY, True, PP_ALIGN.CENTER)
    add_source(slide)


def slide_reflection(prs: Presentation):
    slide = add_content_slide(prs, "我的收获：从“完成任务”走向“建立可信证据”", 9)
    reflections = [
        ("工程", "规模化实验的瓶颈常在数据、I/O、内存和可恢复性，而不只在模型本身。", BLUE, PALE_BLUE),
        ("科研", "公平比较从数据切分和 gene space 开始；指标越多不代表结论越可靠。", CYAN, PALE_CYAN),
        ("沟通", "好的汇报不仅说谁更强，还要说明能用于什么、不能替代什么。", ORANGE, PALE_ORANGE),
    ]
    for i, (title, body, color, fill) in enumerate(reflections):
        x = 0.76 + i * 4.08
        add_card(slide, x, 1.28, 3.70, 1.70, title, body, color, fill, 16, 13)
    add_rect(slide, 0.76, 3.42, 11.86, 2.16, WHITE, LINE, True)
    add_text(slide, "如果继续做，我会优先补齐", 1.02, 3.70, 3.1, 0.34, 16, ORANGE, True)
    next_steps = [
        ("01", "外部验证", "Tahoe 与独立数据集", BLUE),
        ("02", "更贴近早研", "剂量、时间、few-shot", CYAN),
        ("03", "可验证门槛", "从相对排名走向实验阈值", YELLOW),
        ("04", "效率与自动化", "批量调度、资源估算、失败恢复", ORANGE),
    ]
    for i, (num, title, body, color) in enumerate(next_steps):
        x = 1.02 + i * 2.86
        add_circle(slide, x, 4.27, 0.47, color, color)
        add_text(slide, num, x + 0.05, 4.36, 0.37, 0.29, 10.5, WHITE, True, PP_ALIGN.CENTER)
        add_text(slide, title, x + 0.62, 4.19, 1.86, 0.31, 13.5, NAVY, True)
        add_text(slide, body, x + 0.62, 4.60, 1.91, 0.54, 11.5, MUTED)
    add_rect(slide, 0.82, 5.98, 11.66, 0.54, PALE_BLUE, BLUE, True)
    add_text(slide, "最大的变化：不再只问“结果出来了吗”，而会继续追问“为什么可信、边界在哪里”。",
             1.03, 6.09, 11.22, 0.31, 15.5, NAVY, True, PP_ALIGN.CENTER)
    add_source(slide)


def validate(prs: Presentation) -> None:
    if len(prs.slides) != 9:
        raise ValueError(f"Expected 9 slides, got {len(prs.slides)}")
    sw, sh = prs.slide_width, prs.slide_height
    for si, slide in enumerate(prs.slides, 1):
        for shape in slide.shapes:
            if shape.left < -Inches(0.5) or shape.top < -Inches(0.5):
                raise ValueError(f"Slide {si}: shape starts outside slide")
            if shape.left + shape.width > sw + Inches(0.5):
                raise ValueError(f"Slide {si}: shape exceeds right boundary")
            if shape.top + shape.height > sh + Inches(0.5):
                raise ValueError(f"Slide {si}: shape exceeds bottom boundary")


def write_notes() -> None:
    source = SOURCE_NOTES
    if source.exists():
        text = source.read_text(encoding="utf-8")
    else:
        text = "# AI 虚拟细胞 Benchmark 实习结项汇报讲稿\n"
    for page in range(8, 1, -1):
        text = text.replace(f"## 第 {page} 页：", f"## 第 {page + 1} 页：")
    background_notes = """## 第 2 页：AIVC 背景与项目定位（45 秒）

**页面目的**：让非算法听众先理解 AIVC 是什么，以及这项 benchmark 为什么对药企早研有价值。

**讲法**：

AIVC 可以理解为一个从既有单细胞扰动实验中学习规律的计算模型。给它细胞基础状态、候选干预和实验条件，它尝试预测干预后的整体响应、关键差异基因和细胞分布。药物早研面对的组合非常大，不可能把所有候选、细胞类型、剂量和时间点都先做湿实验。因此我们的项目不是承诺用 AI 替代实验，而是帮助药企探索目前哪些公开模型真正可用，并建立统一评估体系，判断它们在哪些任务上能够辅助候选排序，哪些机制结论仍必须回到实验验证。最终目标是把有限实验资源优先用在更值得验证的候选上。
"""
    anchor = "## 第 3 页："
    if anchor in text:
        text = text.replace(anchor, background_notes + "\n" + anchor, 1)
    lines = text.splitlines()
    if lines:
        lines[0] = "# AI 虚拟细胞 Benchmark 实习结项汇报讲稿（Henlius 模板版）"
    text = "\n".join(lines)
    if "\n\n---\n\n模板：" in text:
        text = text.split("\n\n---\n\n模板：", 1)[0].rstrip()
    text = text.replace("建议总时长：7 分 40 秒到 8 分钟。",
                        "建议总时长：7 分 30 秒到 8 分钟。")
    timing_updates = {
        "第 1 页：封面（20 秒）": "第 1 页：封面（15 秒）",
        "第 3 页：我的任务（45 秒）": "第 3 页：我的任务（40 秒）",
        "第 4 页：三个月时间线（70 秒）": "第 4 页：三个月时间线（60 秒）",
        "第 5 页：端到端工作流（70 秒）": "第 5 页：端到端工作流（60 秒）",
        "第 6 页：关键难题（70 秒）": "第 6 页：关键难题（60 秒）",
        "第 7 页：代表性结果与可信边界（90 秒）": "第 7 页：代表性结果与可信边界（80 秒）",
        "第 8 页：交付与协作（55 秒）": "第 8 页：交付与协作（45 秒）",
        "第 9 页：心得与下一步（55 秒）": "第 9 页：心得与下一步（45 秒）",
    }
    for old, new in timing_updates.items():
        text = text.replace(old, new)
    text = text.replace("第 5 页如时间不足", "第 6 页如时间不足")
    text = text.replace("第 6 页是重点", "第 7 页是重点")
    text += "\n\n---\n\n模板：Henlius PPT模板_英_2026_V1.0.pptx；内容与图表保持可编辑或可复现。\n"
    NOTES_OUT.write_text(text, encoding="utf-8")


def main() -> None:
    ROOT.mkdir(parents=True, exist_ok=True)
    make_chart()
    prs = Presentation(str(TEMPLATE))
    remove_all_slides(prs)
    slide_cover(prs)
    slide_background(prs)
    slide_mission(prs)
    slide_timeline(prs)
    slide_workflow(prs)
    slide_challenges(prs)
    slide_results(prs)
    slide_deliverables(prs)
    slide_reflection(prs)
    prs.core_properties.title = "AI 虚拟细胞 Benchmark：从模型跑通，到可信评估"
    prs.core_properties.subject = "实习生项目结项汇报"
    prs.core_properties.author = "Ziyao Feng"
    validate(prs)
    prs.save(PPTX_OUT)
    write_notes()
    print(PPTX_OUT)
    print(NOTES_OUT)
    print(CHART_OUT)


if __name__ == "__main__":
    main()
