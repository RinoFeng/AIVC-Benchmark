#!/usr/bin/env python3
from __future__ import annotations

import html
import os
import shutil
import struct
import textwrap
import zipfile
from pathlib import Path


BASE = Path("/data/zyfeng/State/results/summary/parse_pbmc_all_completed_metrics_report_20260819")
FIG = BASE / "figures"
TOPK = BASE / "de_topk_choice"
OUTDIR = BASE / "slides"
TEMPLATE = Path("/data/jin_he/.pptx_vendor/pptx/templates/default.pptx")
PPTX_OUT = OUTDIR / "aivc_ziyao_results_rnd_slides_20260819.pptx"
OUTLINE_OUT = OUTDIR / "aivc_ziyao_results_rnd_slides_outline_zh.md"

EMU_PER_IN = 914400
SLIDE_W = 13.333333
SLIDE_H = 7.5
SLIDE_CX = int(SLIDE_W * EMU_PER_IN)
SLIDE_CY = int(SLIDE_H * EMU_PER_IN)

FONT = "Microsoft YaHei"
TITLE_COLOR = "123047"
TEXT_COLOR = "263238"
MUTED = "607D8B"
ACCENT = "1F77B4"
ACCENT2 = "E76F51"
GREEN = "2A9D8F"
BG = "F7F3EA"
CARD = "FFFFFF"
LIGHT_BLUE = "EAF4FB"
LIGHT_GREEN = "EAF6F0"
LIGHT_ORANGE = "FFF1E6"


def emu(v: float) -> int:
    return int(v * EMU_PER_IN)


def esc(s: str) -> str:
    return html.escape(str(s), quote=False)


def png_size(path: Path) -> tuple[int, int]:
    with path.open("rb") as f:
        sig = f.read(24)
    if sig[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"not a PNG: {path}")
    return struct.unpack(">II", sig[16:24])


def fit_box(path: Path, x: float, y: float, w: float, h: float) -> tuple[float, float, float, float]:
    iw, ih = png_size(path)
    scale = min(w / iw, h / ih)
    nw = iw * scale
    nh = ih * scale
    return x + (w - nw) / 2, y + (h - nh) / 2, nw, nh


def text_paragraphs(lines: list[str], size: int = 20, color: str = TEXT_COLOR, bold: bool = False) -> str:
    parts = []
    for line in lines:
        b = ' b="1"' if bold else ""
        parts.append(
            f'<a:p><a:r><a:rPr lang="zh-CN" sz="{size * 100}"{b}>'
            f'<a:solidFill><a:srgbClr val="{color}"/></a:solidFill>'
            f'<a:latin typeface="{FONT}"/><a:ea typeface="{FONT}"/><a:cs typeface="{FONT}"/>'
            f'</a:rPr><a:t>{esc(line)}</a:t></a:r></a:p>'
        )
    return "".join(parts)


def textbox(
    sid: int,
    name: str,
    x: float,
    y: float,
    w: float,
    h: float,
    lines: list[str] | str,
    size: int = 20,
    color: str = TEXT_COLOR,
    bold: bool = False,
    fill: str | None = None,
    line: str | None = None,
    radius: bool = False,
) -> str:
    if isinstance(lines, str):
        lines = [lines]
    fill_xml = f'<a:solidFill><a:srgbClr val="{fill}"/></a:solidFill>' if fill else "<a:noFill/>"
    line_xml = (
        f'<a:ln w="12700"><a:solidFill><a:srgbClr val="{line}"/></a:solidFill></a:ln>'
        if line
        else "<a:ln><a:noFill/></a:ln>"
    )
    prst = "roundRect" if radius else "rect"
    return f"""
<p:sp>
  <p:nvSpPr><p:cNvPr id="{sid}" name="{esc(name)}"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr>
  <p:spPr>
    <a:xfrm><a:off x="{emu(x)}" y="{emu(y)}"/><a:ext cx="{emu(w)}" cy="{emu(h)}"/></a:xfrm>
    <a:prstGeom prst="{prst}"><a:avLst/></a:prstGeom>{fill_xml}{line_xml}
  </p:spPr>
  <p:txBody><a:bodyPr wrap="square" anchor="t" lIns="91440" rIns="91440" tIns="45720" bIns="45720"/><a:lstStyle/>
    {text_paragraphs(lines, size=size, color=color, bold=bold)}
  </p:txBody>
</p:sp>"""


def image_xml(sid: int, name: str, rel_id: str, path: Path, x: float, y: float, w: float, h: float) -> str:
    fx, fy, fw, fh = fit_box(path, x, y, w, h)
    return f"""
<p:pic>
  <p:nvPicPr><p:cNvPr id="{sid}" name="{esc(name)}"/><p:cNvPicPr/><p:nvPr/></p:nvPicPr>
  <p:blipFill><a:blip r:embed="{rel_id}"/><a:stretch><a:fillRect/></a:stretch></p:blipFill>
  <p:spPr><a:xfrm><a:off x="{emu(fx)}" y="{emu(fy)}"/><a:ext cx="{emu(fw)}" cy="{emu(fh)}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr>
</p:pic>"""


def bg_shape() -> str:
    return f"""
<p:sp>
  <p:nvSpPr><p:cNvPr id="1000" name="Background"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr>
  <p:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{SLIDE_CX}" cy="{SLIDE_CY}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:solidFill><a:srgbClr val="{BG}"/></a:solidFill><a:ln><a:noFill/></a:ln></p:spPr>
</p:sp>"""


def header(slide_no: int, title: str, kicker: str = "AIVC benchmark") -> list[str]:
    return [
        textbox(2, "kicker", 0.55, 0.25, 2.6, 0.28, kicker, size=11, color=ACCENT2, bold=True),
        textbox(3, "title", 0.55, 0.48, 12.0, 0.55, title, size=25, color=TITLE_COLOR, bold=True),
        textbox(4, "page", 12.35, 0.24, 0.55, 0.28, f"{slide_no:02d}", size=11, color=MUTED, bold=True),
    ]


def bullet_card(sid: int, x: float, y: float, w: float, h: float, title: str, bullets: list[str], fill: str) -> str:
    lines = [title] + [f"• {b}" for b in bullets]
    return textbox(sid, title, x, y, w, h, lines, size=15, color=TEXT_COLOR, bold=False, fill=fill, line="D6DEE3", radius=True)


class Slide:
    def __init__(self, title: str, shapes: list[str], images: list[Path] | None = None):
        self.title = title
        self.shapes = shapes
        self.images = images or []


def build_slides() -> list[Slide]:
    slides: list[Slide] = []

    # 1
    shapes = [
        textbox(10, "main title", 0.75, 0.75, 8.3, 1.05, "AI 虚拟细胞 Benchmark\n阶段性结果与研发应用", size=28, color=TITLE_COLOR, bold=True),
        textbox(11, "subtitle", 0.82, 2.05, 8.6, 0.7, "Parse-PBMC 细胞因子干预任务：评估模型能否预测未见实验条件下的细胞反应", size=18, color=TEXT_COLOR),
        bullet_card(12, 0.85, 3.25, 3.8, 2.2, "今天讲三件事", ["哪些模型已完成可比评测", "不同指标层看到的模型能力", "如何走向真实药物研发应用"], LIGHT_BLUE),
        bullet_card(13, 4.95, 3.25, 3.8, 2.2, "讲法原则", ["用 common 2000HVG 做公平横向比较", "native-space 只作为原生配置补充", "结果服务于药效/安全性预测场景"], LIGHT_GREEN),
        bullet_card(14, 9.05, 3.25, 3.2, 2.2, "当前限制", ["ST+SE celltype full-space 未完成", "Stack matched-sampled 单独标注", "DE 指标受细胞数影响"], LIGHT_ORANGE),
    ]
    slides.append(Slide("Section title", shapes))

    # 2
    shapes = header(2, "本轮结果纳入范围：两个泛化任务、六类模型")
    shapes += [
        bullet_card(10, 0.75, 1.35, 3.7, 1.75, "任务 1：新 donor", ["训练没见过的捐献者", "给定该 donor 的对照细胞", "预测细胞因子处理后的状态"], LIGHT_BLUE),
        bullet_card(11, 4.8, 1.35, 3.7, 1.75, "任务 2：新 cell type", ["训练没见过的细胞类型", "给定该 cell type 的对照细胞", "预测处理后的细胞状态"], LIGHT_GREEN),
        bullet_card(12, 8.85, 1.35, 3.7, 1.75, "模型", ["State ST+HVG / ST+SE", "CellFlow / PerturbDiff / Stack", "context mean / perturbation mean baseline"], LIGHT_ORANGE),
        textbox(13, "scope note", 0.75, 3.55, 11.8, 1.0, "通俗解释：模型不是只预测一个平均数，而是要预测一群细胞在某个“实验条件 + 干预”下会变成什么样。", size=21, color=TITLE_COLOR, bold=True, fill="FFFFFF", line="D6DEE3", radius=True),
        textbox(14, "validity", 0.75, 5.0, 11.8, 1.0, "主比较：所有模型裁剪到同一 common 2000HVG。\n补充比较：各模型 native-space，但 gene 数和评估口径不同，不能直接替代主排名。", size=17, color=TEXT_COLOR, fill="FFFFFF", line="D6DEE3", radius=True),
    ]
    slides.append(Slide("Scope", shapes))

    # 3
    shapes = header(3, "指标分层：每一层回答一个药物研发问题")
    card_data = [
        ("扰动识别", "模型是否知道这是哪种干预？", "PDS / discrimination", LIGHT_BLUE),
        ("平均药效", "平均反应方向和强度对不对？", "Pearson / Spearman / cosine", LIGHT_GREEN),
        ("受影响基因", "关键响应基因有没有找回来？", "Overlap@100 / signed recovery", LIGHT_ORANGE),
        ("细胞分布", "一群细胞的状态分布像不像真实处理后？", "Energy / MMD / Wasserstein", "F0EBF8"),
        ("稳健性", "是否只在少数条件上表现好？", "context macro / worst context", "EEF2F2"),
    ]
    x = 0.55
    for i, (t, q, m, c) in enumerate(card_data):
        shapes.append(textbox(10 + i, t, x + i * 2.55, 1.65, 2.25, 3.2, [t, q, "", m], size=15, color=TEXT_COLOR, fill=c, line="CFD8DC", radius=True))
    shapes.append(textbox(20, "takeaway", 0.75, 5.6, 11.8, 0.75, "主结论不能靠单一总分：有的模型更会识别干预，有的模型更会恢复受影响基因，有的模型更会恢复细胞分布。", size=18, color=TITLE_COLOR, bold=True))
    slides.append(Slide("Metric layers", shapes))

    # 4
    shapes = header(4, "Common 2000HVG 是最公平的横向比较")
    shapes += [
        textbox(10, "why", 0.75, 1.35, 5.6, 2.3, ["为什么要统一 gene space？", "• ST+SE 原生输出 full protein-coding", "• ST+HVG / CellFlow 多数是 2000HVG", "• gene space 不统一时，分数混入了模型、基因集合和预处理差异"], size=17, color=TEXT_COLOR, fill="FFFFFF", line="D6DEE3", radius=True),
        textbox(11, "rule", 6.75, 1.35, 5.65, 2.3, ["报告规则", "• 主表：common 2000HVG", "• 补充：native-space", "• Stack matched-sampled 单独标注", "• 未完成 ST+SE celltype full-space 不进主图"], size=17, color=TEXT_COLOR, fill=LIGHT_BLUE, line="BFD7EA", radius=True),
        textbox(12, "message", 0.75, 4.35, 11.65, 1.1, "Take-home：后面所有“模型间谁更好”的主结论，优先看 common 2000HVG。native-space 只说明模型原生配置的表现。", size=21, color=TITLE_COLOR, bold=True, fill=LIGHT_ORANGE, line="F2C49B", radius=True),
    ]
    slides.append(Slide("Common space rule", shapes))

    # 5
    img1 = FIG / "radar_common_hvg2000_donor_complete_nonstack.png"
    img2 = FIG / "radar_common_hvg2000_celltype_complete_nonstack.png"
    shapes = header(5, "Common 2000HVG 总览：donor 与 celltype 难度不同")
    shapes += [
        image_xml(10, "donor radar", "rId2", img1, 0.55, 1.25, 5.95, 4.85),
        image_xml(11, "celltype radar", "rId3", img2, 6.75, 1.25, 5.95, 4.85),
        textbox(12, "takeaway", 0.8, 6.25, 11.6, 0.55, "结果概览：donor 任务中 State 系列整体更稳定；celltype 任务中 shared cytokine mean 很强，说明跨细胞类型预测仍有明显挑战。", size=16, color=TITLE_COLOR, bold=True),
    ]
    slides.append(Slide("Common radar", shapes, [img1, img2]))

    # 6
    img = FIG / "bar_points_common_hvg2000_donor.png"
    shapes = header(6, "Donor zero-shot：ST+SE / ST+HVG 在多数结构指标领先")
    shapes += [
        image_xml(10, "donor bars", "rId2", img, 0.55, 1.15, 8.15, 5.65),
        textbox(11, "points", 9.0, 1.35, 3.45, 4.3, ["主要观察", "• ST+SE：干预识别、平均药效、DEG 和分布距离整体最好", "• ST+HVG：响应强度校准和 covariance 恢复好", "• CellFlow：DEG recovery 有竞争力", "• baseline 明显低于模型，说明 donor 泛化有模型价值"], size=16, color=TEXT_COLOR, fill="FFFFFF", line="D6DEE3", radius=True),
    ]
    slides.append(Slide("Donor results", shapes, [img]))

    # 7
    img = FIG / "bar_points_common_hvg2000_celltype.png"
    shapes = header(7, "Celltype zero-shot：平均干预反应强，真正 context-specific 更难")
    shapes += [
        image_xml(10, "celltype bars", "rId2", img, 0.55, 1.15, 8.15, 5.65),
        textbox(11, "points", 9.0, 1.35, 3.45, 4.45, ["主要观察", "• ST+SE：干预识别和平均药效方向最强", "• Perturbation mean 在 DEG / distribution 上很强", "• 说明很多细胞因子反应是 shared mean response", "• 模型下一步要证明能学到细胞类型特异调制"], size=16, color=TEXT_COLOR, fill="FFFFFF", line="D6DEE3", radius=True),
    ]
    slides.append(Slide("Celltype results", shapes, [img]))

    # 8
    img1 = FIG / "radar_native_effective_donor_complete_nonstack.png"
    img2 = FIG / "radar_native_effective_celltype_complete_nonstack.png"
    shapes = header(8, "Native-space：看原生 pipeline，但不要和 common-space 混为一谈")
    shapes += [
        image_xml(10, "native donor", "rId2", img1, 0.6, 1.25, 5.65, 4.55),
        image_xml(11, "native celltype", "rId3", img2, 6.55, 1.25, 5.65, 4.55),
        textbox(12, "note", 0.85, 6.05, 11.2, 0.65, "解释限制：ST+SE donor native 是 full-protein 空间；ST+SE celltype full-protein 还未完成；native-space 适合展示原生配置，不适合替代公平排名。", size=15, color=TITLE_COLOR, bold=True),
    ]
    slides.append(Slide("Native space", shapes, [img1, img2]))

    # 9
    imgs = [
        FIG / "heatmap_common_hvg2000_donor_pearson_delta.png",
        FIG / "heatmap_common_hvg2000_donor_signed_recovery_at_100.png",
        FIG / "heatmap_common_hvg2000_celltype_pearson_delta.png",
        FIG / "heatmap_common_hvg2000_celltype_signed_recovery_at_100.png",
    ]
    shapes = header(9, "留出条件异质性：不能只看平均分")
    boxes = [(0.45, 1.2), (6.75, 1.2), (0.45, 3.9), (6.75, 3.9)]
    for i, (im, (x, y)) in enumerate(zip(imgs, boxes)):
        shapes.append(image_xml(10 + i, f"heatmap {i}", f"rId{2+i}", im, x, y, 5.85, 2.2))
    shapes.append(textbox(20, "takeaway", 0.75, 6.35, 11.6, 0.45, "Take-home：模型均值高但留出 donor/celltype 波动大时，后续药物研发场景需要看 worst-case 和患者级稳定性。", size=14, color=TITLE_COLOR, bold=True))
    slides.append(Slide("Heterogeneity", shapes, imgs))

    # 10
    img1 = FIG / "cytokine_strength_common_hvg2000_donor.png"
    img2 = FIG / "cytokine_strength_common_hvg2000_celltype.png"
    shapes = header(10, "细胞因子强度影响预测难度")
    shapes += [
        image_xml(10, "cytokine donor", "rId2", img1, 0.55, 1.2, 5.95, 4.7),
        image_xml(11, "cytokine celltype", "rId3", img2, 6.75, 1.2, 5.95, 4.7),
        textbox(12, "takeaway", 0.8, 6.15, 11.5, 0.65, "强 response 通常更容易被平均效应指标捕捉；但分布重塑也更明显，distance 类指标可能更难。", size=15, color=TITLE_COLOR, bold=True),
    ]
    slides.append(Slide("Cytokine strength", shapes, [img1, img2]))

    # 11
    img1 = TOPK / "real_de_count_distribution_ecdf_common_hvg2000.png"
    img2 = TOPK / "topk_metric_curves_donor_common_hvg2000.png"
    img3 = TOPK / "topk_metric_curves_celltype_common_hvg2000.png"
    shapes = header(11, "DEG Top-K：Top100 看核心，Top500 看更广义恢复")
    shapes += [
        image_xml(10, "de count", "rId2", img1, 0.55, 1.15, 4.9, 4.55),
        image_xml(11, "donor topk", "rId3", img2, 5.55, 1.1, 3.55, 4.55),
        image_xml(12, "celltype topk", "rId4", img3, 9.0, 1.1, 3.55, 4.55),
        textbox(13, "takeaway", 0.85, 6.05, 11.2, 0.75, "N_real 中位数：donor≈658，celltype≈497。主表保留 Top100 作为强响应基因核心指标；Top500 和 N_real 作为补充。", size=15, color=TITLE_COLOR, bold=True),
    ]
    slides.append(Slide("DE Top-K", shapes, [img1, img2, img3]))

    # 12
    shapes = header(12, "逐模型结论：不同模型能力层不同")
    model_cards = [
        ("ST+SE", ["干预识别和平均药效最强", "donor common-HVG 多数指标领先", "celltype full-space 仍待完成"], LIGHT_GREEN),
        ("ST+HVG", ["强度校准好", "协方差结构恢复稳", "2000HVG 主比较的重要基准"], LIGHT_BLUE),
        ("PerturbDiff", ["celltype 平均效应强", "身份识别有优势", "分布/DEG 仍有差距"], LIGHT_ORANGE),
        ("CellFlow", ["donor DEG 有竞争力", "当前受输出校准影响", "需要更贴近官方设定复现"], "F0EBF8"),
        ("Baselines", ["perturbation mean 很强", "说明 shared cytokine response 是强基线", "模型必须超过它才说明学到实验条件特异性"], "EEF2F2"),
        ("Stack", ["matched-sampled 已补充", "口径不同，不进主排名", "后续需更严格 matched full protocol"], "FCEFEF"),
    ]
    for i, (m, bs, c) in enumerate(model_cards):
        x = 0.55 + (i % 3) * 4.25
        y = 1.25 + (i // 3) * 2.55
        shapes.append(bullet_card(10 + i, x, y, 3.85, 2.25, m, bs, c))
    slides.append(Slide("Model takeaways", shapes))

    # 13
    shapes = header(13, "从 benchmark 到研发应用：做“体外实验的预演”")
    shapes += [
        textbox(10, "pipeline1", 0.75, 1.35, 3.3, 3.6, ["输入", "患者疾病细胞状态", "+", "候选靶点/药物/组合"], size=20, color=TEXT_COLOR, fill=LIGHT_BLUE, line="BFD7EA", radius=True),
        textbox(11, "arrow1", 4.25, 2.5, 0.8, 0.6, "→", size=34, color=ACCENT2, bold=True),
        textbox(12, "pipeline2", 5.15, 1.35, 3.3, 3.6, ["AI 虚拟细胞", "预测处理后的细胞状态", "", "不是只看平均表达，而是看一群细胞的反应"], size=18, color=TEXT_COLOR, fill=LIGHT_GREEN, line="BBDACD", radius=True),
        textbox(13, "arrow2", 8.65, 2.5, 0.8, 0.6, "→", size=34, color=ACCENT2, bold=True),
        textbox(14, "pipeline3", 9.55, 1.35, 3.0, 3.6, ["输出", "疗效排序", "安全性风险", "患者稳定性", "实验优先级"], size=20, color=TEXT_COLOR, fill=LIGHT_ORANGE, line="F2C49B", radius=True),
        textbox(15, "message", 0.8, 5.65, 11.5, 0.8, "研发价值：先用模型筛掉明显无效或风险高的候选，再把湿实验资源集中到更有希望的靶点、药物和组合上。", size=20, color=TITLE_COLOR, bold=True),
    ]
    slides.append(Slide("R&D translation", shapes))

    # 14
    shapes = header(14, "推荐第一个研发示范场景：IBD 抗 TNF 治疗响应")
    shapes += [
        bullet_card(10, 0.75, 1.35, 3.6, 3.8, "为什么选 IBD", ["有治疗前后真实样本", "抗 TNF 等药物机制明确", "肠道组织包含免疫、上皮和基质细胞", "可以直接验证 responder / non-responder"], LIGHT_GREEN),
        bullet_card(11, 4.65, 1.35, 3.6, 3.8, "模型要回答", ["治疗后炎症是否下降", "上皮修复是否恢复", "是否避免广泛免疫抑制", "新患者上是否稳定"], LIGHT_BLUE),
        bullet_card(12, 8.55, 1.35, 3.6, 3.8, "验证方式", ["leave-patient-out", "真实治疗后单细胞", "临床评分 / 组织学改善", "已知药物 ranking sanity check"], LIGHT_ORANGE),
        textbox(13, "takeaway", 0.8, 5.85, 11.3, 0.65, "这一步不是直接承诺临床疗效，而是建立“患者级、可验证”的 virtual-cell 药效预测闭环。", size=18, color=TITLE_COLOR, bold=True),
    ]
    slides.append(Slide("IBD application", shapes))

    # 15
    shapes = header(15, "后续计划：先把 benchmark 做硬，再进入药物研发场景")
    shapes += [
        bullet_card(10, 0.75, 1.25, 3.7, 4.6, "P0：补齐评测", ["ST+SE celltype full-space", "Stack 严格 matched protocol", "Tahoe / PAS-PCV 小分子药物数据", "独立验证集"], LIGHT_BLUE),
        bullet_card(11, 4.8, 1.25, 3.7, 4.6, "P1：增强评价", ["equal-cell repeated DE", "实验条件特异性指标", "Top500 broad DEG recovery", "patient-macro / worst-patient"], LIGHT_GREEN),
        bullet_card(12, 8.85, 1.25, 3.7, 4.6, "P2：研发应用", ["IBD 抗 TNF 响应重建", "新靶点/药物重定位", "组合治疗排序", "疗效 + 安全性 Pareto 排名"], LIGHT_ORANGE),
        textbox(13, "summary", 0.8, 6.15, 11.3, 0.55, "最终目标：从“模型分数”走向“可验证、可解释、可节省实验成本”的药物研发决策支持。", size=16, color=TITLE_COLOR, bold=True),
    ]
    slides.append(Slide("Next plan", shapes))

    return slides


def slide_xml(shapes: list[str]) -> str:
    content = "\n".join([bg_shape()] + shapes)
    return f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<p:sld xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">
  <p:cSld><p:spTree>
    <p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>
    <p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>
    {content}
  </p:spTree></p:cSld>
  <p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr>
</p:sld>"""


def slide_rels(image_count: int, media_ids: list[int]) -> str:
    rels = [
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideLayout" Target="../slideLayouts/slideLayout6.xml"/>'
    ]
    for i, media_id in enumerate(media_ids, start=2):
        rels.append(
            f'<Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="../media/image{media_id}.png"/>'
        )
    return '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' + "".join(rels) + "</Relationships>"


def presentation_xml(n_slides: int) -> str:
    slide_ids = "".join(
        f'<p:sldId id="{256 + i}" r:id="rId{7 + i}"/>' for i in range(1, n_slides + 1)
    )
    return f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<p:presentation xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" saveSubsetFonts="1" autoCompressPictures="0">
  <p:sldMasterIdLst><p:sldMasterId id="2147483648" r:id="rId1"/></p:sldMasterIdLst>
  <p:sldIdLst>{slide_ids}</p:sldIdLst>
  <p:sldSz cx="{SLIDE_CX}" cy="{SLIDE_CY}" type="screen16x9"/>
  <p:notesSz cx="6858000" cy="9144000"/>
  <p:defaultTextStyle><a:defPPr><a:defRPr lang="zh-CN"/></a:defPPr></p:defaultTextStyle>
</p:presentation>"""


def presentation_rels(n_slides: int) -> str:
    rels = [
        '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/presProps" Target="presProps.xml"/>',
        '<Relationship Id="rId4" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/viewProps" Target="viewProps.xml"/>',
        '<Relationship Id="rId5" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/theme" Target="theme/theme1.xml"/>',
        '<Relationship Id="rId6" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/tableStyles" Target="tableStyles.xml"/>',
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slideMaster" Target="slideMasters/slideMaster1.xml"/>',
        '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/printerSettings" Target="printerSettings/printerSettings1.bin"/>',
    ]
    for i in range(1, n_slides + 1):
        rels.append(
            f'<Relationship Id="rId{7+i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/slide" Target="slides/slide{i}.xml"/>'
        )
    return '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' + "".join(rels) + "</Relationships>"


def content_types(n_slides: int) -> str:
    overrides = [
        '<Override PartName="/ppt/presentation.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.presentation.main+xml"/>',
        '<Override PartName="/ppt/slideMasters/slideMaster1.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideMaster+xml"/>',
        '<Override PartName="/ppt/presProps.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.presProps+xml"/>',
        '<Override PartName="/ppt/viewProps.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.viewProps+xml"/>',
        '<Override PartName="/ppt/theme/theme1.xml" ContentType="application/vnd.openxmlformats-officedocument.theme+xml"/>',
        '<Override PartName="/ppt/tableStyles.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.tableStyles+xml"/>',
    ]
    for i in range(1, 12):
        overrides.append(
            f'<Override PartName="/ppt/slideLayouts/slideLayout{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slideLayout+xml"/>'
        )
    for i in range(1, n_slides + 1):
        overrides.append(
            f'<Override PartName="/ppt/slides/slide{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.presentationml.slide+xml"/>'
        )
    overrides += [
        '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>',
        '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>',
    ]
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="jpeg" ContentType="image/jpeg"/>'
        '<Default Extension="png" ContentType="image/png"/>'
        '<Default Extension="bin" ContentType="application/vnd.openxmlformats-officedocument.presentationml.printerSettings"/>'
        + "".join(overrides)
        + "</Types>"
    )


def write_pptx(slides: list[Slide]) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    media_counter = 0
    slide_media: list[list[int]] = []
    media_paths: list[tuple[int, Path]] = []
    for sl in slides:
        ids = []
        for im in sl.images:
            if not im.exists():
                raise FileNotFoundError(im)
            media_counter += 1
            ids.append(media_counter)
            media_paths.append((media_counter, im))
        slide_media.append(ids)

    with zipfile.ZipFile(PPTX_OUT, "w", compression=zipfile.ZIP_DEFLATED) as out:
        with zipfile.ZipFile(TEMPLATE) as tmpl:
            skip = {
                "[Content_Types].xml",
                "ppt/presentation.xml",
                "ppt/_rels/presentation.xml.rels",
            }
            for item in tmpl.infolist():
                if item.filename in skip:
                    continue
                out.writestr(item, tmpl.read(item.filename))

        out.writestr("[Content_Types].xml", content_types(len(slides)))
        out.writestr("ppt/presentation.xml", presentation_xml(len(slides)))
        out.writestr("ppt/_rels/presentation.xml.rels", presentation_rels(len(slides)))

        for i, sl in enumerate(slides, start=1):
            out.writestr(f"ppt/slides/slide{i}.xml", slide_xml(sl.shapes))
            out.writestr(f"ppt/slides/_rels/slide{i}.xml.rels", slide_rels(len(sl.images), slide_media[i - 1]))
        for media_id, path in media_paths:
            out.writestr(f"ppt/media/image{media_id}.png", path.read_bytes())


def write_outline() -> None:
    md = """# AIVC 项目汇报：ziyao 部分 PPT 大纲

约 15 页，建议讲 12-15 分钟。全组 PPT 控制在 20 页以内时，可压缩第 8/9/10 页中的一页。

## 汇报要求摘要

| 要求 | 本版处理方式 |
|---|---|
| 从药企研发痛点出发 | 结果后半段接到“体外实验预演”“降低高失败率”“药效+安全性排序”。 |
| 少用技术黑话 | `context` 讲成“实验条件”，`perturbation` 讲成“干预”，DEG 讲成“真实受影响基因”。 |
| 背景 2-3 页、课题设计、结果、总结 | 本文件只覆盖 ziyao 的结果和计划部分；前面背景/课题设计由组内其它成员负责。 |
| 结果中文、通俗易懂 | 每页只保留一个 take-home message，图支撑结论。 |
| 后续计划 | 分成 benchmark 完善、评价指标增强、研发应用三层。 |

## 最终页面大纲

| 页码 | 标题 | 版式 | 核心信息 |
|---:|---|---|---|
| 1 | AI 虚拟细胞 Benchmark 阶段性结果与研发应用 | 大标题 + 三个卡片 | 说明 ziyao 部分讲结果、解释、研发应用。 |
| 2 | 本轮结果纳入范围 | 三个卡片 + 说明框 | donor/celltype 两个泛化任务；模型范围；common 2000HVG 主比较。 |
| 3 | 指标分层 | 五张横向卡片 | 每层指标回答一个药物研发问题。 |
| 4 | Common 2000HVG 是最公平的横向比较 | 左右规则卡片 | native-space 不能替代 common-space 主排名。 |
| 5 | Common 2000HVG 总览 | donor/celltype 雷达图 | donor 和 celltype 呈现不同难度。 |
| 6 | Donor zero-shot 结果 | 柱状图+离散点 + 结论框 | ST+SE/ST+HVG 在 donor 上整体强。 |
| 7 | Celltype zero-shot 结果 | 柱状图+离散点 + 结论框 | celltype 中 shared cytokine mean 很强，context-specific 更难。 |
| 8 | Native-space 比较 | native 雷达图 + caveat | 展示原生配置，但强调不可直接公平排名。 |
| 9 | 留出条件异质性 | heatmap 小图矩阵 | 不能只看平均分，需要看不同 donor/celltype 的失败模式。 |
| 10 | 细胞因子强度影响 | cytokine strength scatter | 强 response 更容易被平均效应捕捉，但分布重塑更难。 |
| 11 | DEG Top-K 选择 | N_real 分布 + top-K 曲线 | Top100 看核心 DEG，Top500/N_real 做补充。 |
| 12 | 逐模型结论 | 6 个模型卡片 | 每个模型在不同能力层的强弱。 |
| 13 | 从 benchmark 到研发应用 | 输入-模型-输出流程图 | AIVC 是湿实验前的“体外实验预演”。 |
| 14 | 第一个研发示范：IBD 抗 TNF | 三个卡片 | 用患者治疗前后数据验证药效预测闭环。 |
| 15 | 后续计划 | P0/P1/P2 三栏 | 先补齐 benchmark，再进入药物/靶点/组合排序。 |

## 最后研发应用页讲述重点

1. AIVC 的研发价值不是“生成表达矩阵”，而是提前判断候选药物是否把疾病细胞推向更健康、更安全的状态。
2. 第一阶段推荐做 IBD 抗 TNF 治疗响应重建，因为它有患者级治疗前后数据，可以直接验证模型预测。
3. 真正进入药物发现时，应同时看疗效、细胞选择性、跨患者稳定性、安全性和可成药性，而不是压成一个单一分数。
4. 后续路线是：补齐 benchmark -> 建立 patient-level clinical benchmark -> 做新靶点/药物/组合排序 -> 用独立实验验证。
"""
    OUTLINE_OUT.write_text(md, encoding="utf-8")


def main() -> None:
    slides = build_slides()
    write_pptx(slides)
    write_outline()
    print(PPTX_OUT)
    print(OUTLINE_OUT)


if __name__ == "__main__":
    main()
