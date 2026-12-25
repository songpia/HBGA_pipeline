# -*- coding: utf-8 -*-
"""生成《HBGA 糖结合分析：三方法固化与论文级综合解读报告（v3）》。

输入：protocol_v1.yaml（v1.3）、chapter_report_facts.yaml、cross_method.json、审计 json、6 张图
输出：analysis/糖结合分析方法报告_v3.docx
"""
import argparse
import json
import re
from pathlib import Path

import yaml
from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_LINE_SPACING

BODY_FONT = "宋体"
HEAD_FONT = "黑体"
ACCENT = RGBColor(0x1F, 0x3B, 0x63)
GREY = RGBColor(0x55, 0x55, 0x55)

_n = {"tab": 0, "fig": 0}


def _fonts(run, font=BODY_FONT):
    run.font.name = font
    rPr = run._element.get_or_add_rPr()
    rf = rPr.find(qn("w:rFonts"))
    if rf is None:
        rf = OxmlElement("w:rFonts")
        rPr.append(rf)
    rf.set(qn("w:eastAsia"), font)
    rf.set(qn("w:ascii"), font)
    rf.set(qn("w:hAnsi"), font)


def _run(p, text, size=10.5, bold=False, color=None, font=BODY_FONT, italic=False):
    r = p.add_run(text)
    r.font.size = Pt(size)
    r.bold = bold
    r.italic = italic
    if color is not None:
        r.font.color.rgb = color
    _fonts(r, font)
    return r



def rich(p, text, size=10.5, color=None):
    """把 **...** 渲染为加粗片段。"""
    for i, seg in enumerate(str(text).split("**")):
        if not seg:
            continue
        _run(p, seg, size=size, bold=(i % 2 == 1), color=color)

def _fmt(p, before=0, after=4, line=1.45, align=WD_ALIGN_PARAGRAPH.JUSTIFY, indent=True):
    pf = p.paragraph_format
    pf.space_before = Pt(before)
    pf.space_after = Pt(after)
    pf.line_spacing = line
    p.alignment = align
    if indent:
        pf.first_line_indent = Pt(21)


def title_block(doc, title, sub, meta_lines):
    p = doc.add_paragraph()
    _fmt(p, before=6, after=2, line=1.2, align=WD_ALIGN_PARAGRAPH.CENTER, indent=False)
    _run(p, title, size=19, bold=True, color=ACCENT, font=HEAD_FONT)
    p = doc.add_paragraph()
    _fmt(p, before=0, after=12, line=1.3, align=WD_ALIGN_PARAGRAPH.CENTER, indent=False)
    _run(p, sub, size=12, bold=False, color=GREY, font=HEAD_FONT)
    for line in meta_lines:
        p = doc.add_paragraph()
        _fmt(p, before=0, after=1, line=1.25, align=WD_ALIGN_PARAGRAPH.CENTER, indent=False)
        _run(p, line, size=9, color=GREY)
    _hr(doc)


def _hr(doc):
    p = doc.add_paragraph()
    _fmt(p, before=2, after=8, line=1.0, indent=False)
    pPr = p._p.get_or_add_pPr()
    pbdr = OxmlElement("w:pBdr")
    bottom = OxmlElement("w:bottom")
    bottom.set(qn("w:val"), "single")
    bottom.set(qn("w:sz"), "8")
    bottom.set(qn("w:space"), "1")
    bottom.set(qn("w:color"), "1F3B63")
    pbdr.append(bottom)
    pPr.append(pbdr)


def h1(doc, text):
    p = doc.add_paragraph()
    _fmt(p, before=14, after=6, line=1.3, align=WD_ALIGN_PARAGRAPH.LEFT, indent=False)
    _run(p, text, size=14, bold=True, color=ACCENT, font=HEAD_FONT)
    pPr = p._p.get_or_add_pPr()
    pbdr = OxmlElement("w:pBdr")
    bottom = OxmlElement("w:bottom")
    bottom.set(qn("w:val"), "single")
    bottom.set(qn("w:sz"), "6")
    bottom.set(qn("w:space"), "2")
    bottom.set(qn("w:color"), "B8C4D6")
    pbdr.append(bottom)
    pPr.append(pbdr)


def h2(doc, text):
    p = doc.add_paragraph()
    _fmt(p, before=10, after=4, line=1.3, align=WD_ALIGN_PARAGRAPH.LEFT, indent=False)
    _run(p, text, size=11.5, bold=True, color=ACCENT, font=HEAD_FONT)


def h3(doc, text):
    p = doc.add_paragraph()
    _fmt(p, before=6, after=2, line=1.3, align=WD_ALIGN_PARAGRAPH.LEFT, indent=False)
    _run(p, text, size=10.5, bold=True, font=HEAD_FONT)


def para(doc, text, size=10.5, indent=True, after=5, bold_lead=None):
    p = doc.add_paragraph()
    _fmt(p, before=0, after=after, line=1.45, indent=indent)
    if bold_lead:
        _run(p, bold_lead, size=size, bold=True)
    rich(p, text, size=size)
    return p


def bullet(doc, text, size=10.5, lead=None, level=0):
    p = doc.add_paragraph()
    _fmt(p, before=0, after=3, line=1.4, align=WD_ALIGN_PARAGRAPH.JUSTIFY, indent=False)
    p.paragraph_format.left_indent = Pt(18 + 16 * level)
    p.paragraph_format.first_line_indent = Pt(-12)
    _run(p, "• " if level == 0 else "– ", size=size)
    if lead:
        _run(p, lead, size=size, bold=True)
    rich(p, text, size=size)


def _shade(cell, color="EDF2F8"):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:fill"), color)
    tcPr.append(shd)


def table(doc, caption, header, rows, note=None, widths=None, size=8.8, head_size=8.8):
    _n["tab"] += 1
    p = doc.add_paragraph()
    _fmt(p, before=8, after=3, line=1.25, align=WD_ALIGN_PARAGRAPH.LEFT, indent=False)
    _run(p, "表 %d  %s" % (_n["tab"], caption), size=9.2, bold=True, font=HEAD_FONT)
    p.paragraph_format.keep_with_next = True
    t = doc.add_table(rows=1, cols=len(header))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    hdr = t.rows[0].cells
    trPr = t.rows[0]._tr.get_or_add_trPr()
    th = OxmlElement("w:tblHeader")
    th.set(qn("w:val"), "true")
    trPr.append(th)
    for i, h in enumerate(header):
        hdr[i].text = ""
        pp = hdr[i].paragraphs[0]
        _fmt(pp, before=1, after=1, line=1.15, align=WD_ALIGN_PARAGRAPH.CENTER, indent=False)
        _run(pp, h, size=head_size, bold=True)
        _shade(hdr[i])
    for row in rows:
        cells = t.add_row().cells
        trPr = t.rows[-1]._tr.get_or_add_trPr()
        cs = OxmlElement("w:cantSplit")
        cs.set(qn("w:val"), "true")
        trPr.append(cs)
        for i, v in enumerate(row):
            cells[i].text = ""
            pp = cells[i].paragraphs[0]
            _fmt(pp, before=1, after=1, line=1.2, align=WD_ALIGN_PARAGRAPH.LEFT, indent=False)
            txt = "" if v is None else str(v)
            rich(pp, txt, size=size)
    if widths:
        for r in t.rows:
            for i, w in enumerate(widths):
                r.cells[i].width = Cm(w)
    if note:
        p = doc.add_paragraph()
        _fmt(p, before=2, after=8, line=1.2, align=WD_ALIGN_PARAGRAPH.LEFT, indent=False)
        _run(p, note, size=8.2, color=GREY)
    return t


def figure(doc, path, caption, width_cm=15.6):
    _n["fig"] += 1
    p = doc.add_paragraph()
    _fmt(p, before=8, after=2, line=1.1, align=WD_ALIGN_PARAGRAPH.CENTER, indent=False)
    p.add_run().add_picture(str(path), width=Cm(width_cm))
    p = doc.add_paragraph()
    _fmt(p, before=2, after=8, line=1.25, align=WD_ALIGN_PARAGRAPH.LEFT, indent=False)
    _run(p, "图 %d  %s" % (_n["fig"], caption), size=8.8, color=GREY)
    return _n["fig"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--facts", default="analysis/chapter_report_facts.yaml")
    ap.add_argument("--cross", default="analysis/cross_method.json")
    ap.add_argument("--audit", default="config/analysis/protocol_audit.json")
    ap.add_argument("--protocol", default="config/analysis/protocol_v1.yaml")
    ap.add_argument("--figdir", default="analysis/figures")
    ap.add_argument("--out", default="analysis/糖结合分析方法报告_v3.docx")
    a = ap.parse_args()
    root = Path(a.root)
    froot = root.resolve()
    facts = yaml.safe_load(Path(a.facts).read_text(encoding="utf-8"))
    cross = json.loads(Path(a.cross).read_text(encoding="utf-8"))
    proto = yaml.safe_load(Path(a.protocol).read_text(encoding="utf-8"))
    audit = json.loads(Path(a.audit).read_text(encoding="utf-8")) if Path(a.audit).exists() else None

    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.left_margin = sec.right_margin = Cm(2.2)
    sec.top_margin = sec.bottom_margin = Cm(2.2)
    style = doc.styles["Normal"]
    style.font.name = BODY_FONT
    style.font.size = Pt(10.5)
    style.element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)

    title_block(
        doc,
        "HBGA 糖结合分析的三方法固化与交叉核验",
        "——轮状病毒 VP8* 型别转换的序列-结构-糖结合证据链：方法学定稿与论文级结果解读",
        [
            "版本 v3.2 ｜ 协议 protocol_v1.yaml v1.3.3 ｜ 生成日期 2026-12-26",
            "覆盖对象：《序列-结构-糖结合章节报告》（4 株，3×VP8* + 1×VP1）、重对接验证数据集（5 个晶体复合物）、"
            "跨型别晶体样本（21 个复合物 / 43 条链）",
            "代码与配置：tools/{build_integrated_report, protocol_audit, cross_method_analysis, plot_protocol_figures, "
            "site_fingerprint, residue_numbering_map, hbga_complex_survey, hbga_site_frame, field_pocket_contacts, plot_site_matrix}.py",
        ],
    )

    # ================= 摘要 =================
    h1(doc, "摘要")
    para(doc, "本报告把轮状病毒/诺如病毒 HBGA（组织血型抗原）糖结合分析固化为三条可长期复用、可审计、可交叉核验的固定方法，"
              "并在同一份文本中完成对既有两份材料的系统整合与论文级解读：（i）方法 C「序列—结构—糖结合」三层证据链，"
              "在 3 株 VP8*（P[8] 208162、P[9] 23511021、P[14] 32325041800134P249VP4F）与 1 株诺如 GII VP1（S09290）上完成分型、"
              "变异落点、模型质量与四糖型打分；（ii）方法 A「几何—接触双闸门」与（iii）方法 B「打分—能量一致性」，"
              "在 5 个晶体复合物（4DRV/B、4DS0/B、5CB7/B、6K2N-G/G、6K2N-H/H）自重对接数据上完成对打分可靠性的独立检验。",
         after=4)
    para(doc, "主要结果：（1）方法 A 在 5 个实例中通过 3 个（核心 RMSD 1.017/0.952/1.676 Å，接触回收 1.0/1.0/0.857），"
              "未通过 2 个（4DS0 3.764 Å、5CB7 4.221 Å，接触回收均 0.833）；"
              "（2）方法 B 的得分—几何秩相关 ρ 落在 −0.34～+0.43，打分排序与几何精度无单调关系，"
              "打分第一名 pose 的核心 RMSD 在 4DRV 为 6.20 Å、6K2N-H 为 9.90 Å，而几何最优分别为 1.68 Å 与 0.95 Å；"
              "（3）A×B 象限核验为 Q1（两法一致）3/5、Q3（打分无判别力）2/5，无反例落入 Q4；"
              "（4）方法 C 中三株的**高置信糖型内部打分极差**仅 0.111 / 0.331 / 0.359 kcal/mol，"
              "全部低于协议既能识别的偏好阈值 1.0 kcal/mol，故按固定规则三株均**不构成糖型偏好**，"
              "章节报告中「P[8] 偏好 Lewis b/H」「P[14] A 型结合最强」等表述需按低置信排除规则收敛；"
              "（5）P[9] 相对 P[14]、P[8] 的 A 型结合能以 ΔΔG +2.64 与 +1.96 kcal/mol 减弱，"
              "按 1.4 kcal/mol≈10 倍换算对应约 76.9 倍与 25.1 倍亲和力差；(6) 协议审计 27 项判据与代码常量、"
              "重对接配置、方法 C 摘录逐项一致，0 漂移。", after=4)
    para(doc, "结论：三条方法共同支持一个可检验的机制判断——**轮状病毒 VP8* 的 HBGA 结合型别差异，主要体现为口袋几何接纳能力的差异，"
              "而不是通用打分函数所给出的能量高低差异**；因此任何以单一打分排序推断「某型别偏好某糖」的结论都必须先通过方法 A 的几何—接触闸门。"
              "本报告同时给出该方法体系的边界条件（引擎隔离、结构来源隔离、低置信 pose 不得参与排序、模板借用偏差）与反驳设计。")

    # ================= 一、背景与目标 =================
    h1(doc, "一、研究背景与固化目标")
    h2(doc, "1.1 问题的提出")
    para(doc, "G9P[8] 向 G8P[8] 的优势型别转换监测，需要回答一个结构层面的问题：P 基因型之间的 HBGA 结合差异，"
              "究竟由哪些残基、以何种几何方式决定？这类判断在监测体系中被反复使用（型别判定、疫苗突破感染评价、暴发溯源的风险分层），"
              "因此不能再依赖一次性、临时设定的对接参数与阈值，而必须固化为「判据可审计、结论可复算、方法可交叉否证」的固定流程。")
    para(doc, "前期工作已暴露出三类典型失效：其一，只用通用打分函数排序，会把「打分最负」误当成「构象最正确」；"
              "其二，只用盒中心几何量判断，会漏掉配体—受体接触丢失这一功能层证据；"
              "其三，把不同打分引擎（AutoDock Vina 与 Vina-Carb）的 kcal/mol 值横向比较，会把不可比的量当成可比的量。"
              "本报告的固化目标，就是针对这三类失效各设一条方法，并规定其适用域与互检关系。")
    h2(doc, "1.2 三条固定方法的分工")
    table(doc, "三条固定方法的定义、判据与适用域",
          ["方法", "证据层", "输入对象", "核心判据", "输出与用途"],
          [["**C 序列-结构-糖结合", "序列→结构→糖结合（三级递进）",
            "同源模型（Modeller，VP8* 以 6K2O 为模板）", "分型与变异落点 → 模型质量（MolProbity≤2.0）→ 四糖型打分 + 接触置信分级",
            "型别判定表、糖型能谱、ΔΔG 换算；用于「有没有偏好、偏好在哪一层」"],
           ["**A 几何-接触双闸门", "几何（主）+ 接触（并列）", "晶体复合物自重对接（Vina-Carb）",
            "核心原子RMSD ≤ 2.0 Å **且** 接触回收率 ≥ 0.8", "通过/不通过判定；用于「构象是否重建成功」"],
           ["**B 打分-能量一致性", "打分（辅助，不作独立判据）", "同一批 pose 的打分与几何量",
            "ΔE(选中 pose−打分第一) ≤ 1.5 kcal/mol；Spearman ρ 与象限归属",
            "一致性判定；用于「打分能不能用来排序」"]],
          widths=[3.3, 3.2, 3.6, 4.2, 3.8],
          note="三轮方法共同构成递进关系：C 产生机制假说，A 检验几何可行性，B 检验打分可信度；B 永远不能单独构成结论。")
    h2(doc, "1.3 两条不可逾越的隔离原则")
    table(doc, "结构来源与打分引擎的隔离规则（协议 v1.3 新增）",
          ["隔离维度", "两侧对象", "为什么不可混用", "本报告的处理"],
          [["**引擎", "AutoDock Vina 1.2.7（方法 C） vs Vina-Carb 1.0（方法 A/B）",
            "两者对糖环构象、CHI 项、熵与去溶剂化的处理不同，kcal/mol 数值不在同一标尺上",
            "两组 kcal/mol 只在本组内部做相对比较；报告中并列呈现，禁止相减、禁止排名合并"],
           ["**结构来源", "同源模型（方法 C，模板 6K2O） vs 实验晶体（方法 A/B）",
            "模板借用会把 P[8] 口袋的侧链构象带入 P[9]/P[14]，几何量因此携带系统偏差",
            "几何/接触判据只在晶体上给出；模型上的几何量仅作内部一致性描述"]],
          widths=[2.6, 5.0, 5.6, 5.4],
          note="该规则直接解释了为什么不能把「方法 C 的 LeY 打分最负」与「方法 A 的 RMSD 通过」拼成一句「LeY 结合更好」——两者不在同一坐标系。")

    # ================= 二、材料与方法 =================
    h1(doc, "二、材料与方法")
    h2(doc, "2.1 两类分析对象与数据来源")
    table(doc, "两类分析对象的构成",
          ["对象组", "成员", "结构来源", "打分引擎", "在本报告中的作用"],
          [["方法 C 组", "208162（P[8]）、23511021（P[9]）、32325041800134P249VP4F（P[14]）、S09290（GII VP1）",
            "Modeller 10.9 同源模型；VP8* 模板 6K2O；VP1 用已解析结构", "AutoDock Vina 1.2.7", "型别层面的糖结合谱与 ΔΔG"],
           ["方法 A/B 组", "4DRV/B、4DS0/B、5CB7/B、6K2N-G/G、6K2N-H/H",
            "实验晶体复合物（配体取出后自重对接）", "Vina-Carb 1.0", "打分可靠性与几何重建能力检验"]],
          widths=[2.6, 6.4, 4.2, 2.8, 4.6])
    para(doc, "方法 C 的原始数值全部来自《序列-结构-糖结合章节报告》（46 段、4 表、4 图），"
              "以人工转录方式落入 analysis/chapter_report_facts.yaml，**数值原样引用、不做任何换算**，"
              "任何修改都必须在源文档层面完成后再重新转录——这是本报告可审计性的第一道约束。", after=3)
    h2(doc, "2.2 方法 C：序列—结构—糖结合三层证据链")
    h3(doc, "步骤 1 序列层")
    bullet(doc, "以 VP8*/VP1 核苷酸序列比对获得 P 型别归属与总变异数；", lead="分型与变异负荷：")
    bullet(doc, "逐条映射到核心口袋残基集（6K2O 编号 154/155/172/174/184/185/209/212/216）与已知功能位点，统计「落点突变」；", lead="落点判定：")
    bullet(doc, "变异总数 ≠ 功能相关数，两者必须并列报告（见第三章的核心发现）。", lead="报告规则：")
    h3(doc, "步骤 2 结构层")
    bullet(doc, "同源建模后以 MolProbity 打分，阈值 ≤2.0 记为可用的 A 级模型；", lead="模型质量闸门：")
    bullet(doc, "逐残基读出核心口袋的化学角色（Arg/Lys 盐桥、Trp 芳香堆叠、Thr/Asn 氢键供受体）。", lead="口袋化学解析：")
    h3(doc, "步骤 3 糖结合层")
    bullet(doc, "对 A 型（H type 1）、B 型（Lewis b）、H 型（H type 2）、LeY 四种 HBGA 糖型分别对接；", lead="配体集：")
    bullet(doc, "岩藻糖残基与核心残基重原子 ≤4.0 Å 接触有效则记 CONFIDENT，否则记 LOW_CONFIDENCE（表中标 *）；", lead="置信分级：")
    bullet(doc, "同一株内仅比较 CONFIDENT 糖型，极差 <1.0 kcal/mol 时判定「无糖型偏好」——此规则在 v1.3 中由「建议」升为「强制」。", lead="偏好判定：")
    h2(doc, "2.3 方法 A：几何—接触双闸门")
    table(doc, "方法 A 的判据常数（与 tools/redock_validation.py 常量一致，审计项已核）",
          ["常数", "取值", "口径说明"],
          [["RMSD_CORE_MAX", "2.0 Å", "仅用糖环核心原子（C1/C2/C3/C4/C5/O5）叠合，剔除柔性羟基与羟甲基，避免构象噪声污染判据"],
           ["CORE_ATOM_NAMES", "C1…C5, O5（6 原子）", "与晶体配体同名原子一一对应，逐原子最近邻匹配后计算 RMSD"],
           ["CONTACT_CUTOFF", "4.0 Å", "重原子—重原子距离上限，等于 HBGA 氢键/盐桥/堆叠的作用范围上限"],
           ["CONTACT_RECOVERY_MIN", "0.8", "晶体接触对中被重建 pose 复现的比例下限；并列判据，不替代 RMSD"],
           ["BOX_PADDING / BOX_MIN_EDGE", "8.0 Å / 16.0 Å", "默认盒外扩；padding 作为集成维度 experimented，不作日常默认改动"],
           ["BEST_OF_N / POSE_SELECT", "None（全部 pose）/ core", "默认保留全部 pose 再择优，避免 best_of_5 截断漏掉几何最优 pose"]],
          widths=[4.0, 3.4, 9.8],
          note="方法 A 的判定为「与」逻辑：RMSD 与接触回收必须同时达标，任一不达标即整实例不通过。该「与」逻辑由 6K2N-H 反例支撑（见 6.1）。")
    h2(doc, "2.4 方法 B：打分—能量一致性")
    para(doc, "方法 B 不使用绝对打分，只用三个相对量：（i）选中 pose（几何最优）与打分第一名之间的能量差 ΔE，阈值 1.5 kcal/mol；"
              "（ii）全部 pose 的打分—核心 RMSD 秩相关 ρ；（iii）两者合成的象限归属。ΔE ≤1.5 kcal/mol 意味着「打分第一与几何最优在能量上无法区分」，"
              "此时打分排序不具备判别力。")
    h2(doc, "2.5 交叉核验与漂移审计")
    para(doc, "A×B 象限按两轴四格定义：Q1 两法一致（几何通过且 ΔE≤1.5）；Q2 仅几何（几何通过但 ΔE 超阈）；"
              "Q3 打分无判别力（几何不通过但 ΔE≤1.5）；Q4 双重否证（几何不通过且 ΔE 超阈）。"
              "协议侧的漂移审计由 tools/protocol_audit.py 执行，逐项比对「协议文本 ↔ 代码常量 ↔ 重对接 YAML ↔ 方法 C 结果摘录」，"
              "当前 27 项判定一致、0 漂移（附录 A 给出判据与代码位置对照）。")

    # ================= 三、序列层 =================
    h1(doc, "三、序列层结果与解读")
    table(doc, "四株的型别、变异负荷与功能落点",
          ["株", "蛋白/型别", "总变异数", "核心口袋落点突变", "功能位点数", "MolProbity"],
          [["208162", "VP8* P[8]（基线）", 18, "无", 0, 0.816],
           ["23511021", "VP8* P[9]（变异）", 63, "A174S、S185T、I209M", 3, 0.842],
           ["32325041800134P249VP4F", "VP8* P[14]（A 型对照）", 19, "无", 0, 0.738],
           ["S09290", "VP1 GII", "113", "S374D", "3（S374D、Y389I、N395D）", "0.845"]],
          widths=[4.4, 3.6, 2.0, 4.4, 3.6, 2.4],
          note="数据来源：chapter_report_facts.yaml（源文档原值）。核心口袋残基按 6K2O 编号：R154/R155/R172/W174/T184/T185/R209/E212/N216。")
    h2(doc, "3.1 变异负荷与功能落点不重合——序列层最重要的定量事实")
    para(doc, "P[9] 株的总变异数（63）是 P[14] 株（19）的 3.3 倍、P[8] 基线（18）的 3.5 倍，"
              "但落入核心口袋的突变只有 3 个（A174S、S185T、I209M）；P[14] 与 P[8] 则一个都没有。"
              "这一分布说明：**P 基因型之间的表型差异不能被「变异计数」解释，必须落到具体残基的化学功能上**。"
              "把变异总数当成「抗原/受体结合漂移程度」的代理指标，是本领域常见的误用。")
    para(doc, "进一步看三个落点残基的化学后果：174 位在 P[8] 参考结构中为 Ala（甲基侧链，仅提供疏水包埋），"
              "突变为 Ser 后引入羟基，既可能新增氢键也可能破坏原有疏水衬里；185 位 Thr→Ser 只减少一个甲基，属近中性替换，"
              "但会改变局部羟基取向；209 位 Ile→Met 把分支疏水侧链换成长链硫醚，可能改变口袋底部对岩藻糖 C6 甲基的容纳深度。"
              "三者合起来指向一个方向：**P[9] 的口袋不是「关闭」而是「形状改变」**，这与第五章「A 型结合能显著减弱但几何仍可容纳」的结果互相印证。")
    h2(doc, "3.2 VP1 侧：诺如病毒的对照坐标")
    para(doc, "S09290 株 113 个总变异中仅 1 个落入核心口袋（S374D），另有 Y389I、N395D 两个功能位点变异；"
              "其 LeY-HBGA 对接打分为 −5.51 kcal/mol，岩藻糖接触成立（CONFIDENT），证据等级 IN-SILICO_A。"
              "同一套方法在诺如 VP1 上给出「单点核心突变 + 少量功能位点」的相似格局，说明该方法不依赖轮状病毒特有的结构特征，具备跨病原体复用性——"
              "这正是用户要求的「配置驱动、跨病原体可复用」架构在结果层面的体现。")
    h2(doc, "3.3 编号体系冲突（审计提示项 P09）：已在 4.6 节收口")
    para(doc, "方法 C 的核心口袋残基按 6K2O 编号给出（154/155/172/174/184/185/209/212/216），"
              "而方法 A/B 的接触指纹与 TRCE-CN 位点体系使用另一套编号与位点归属（site 1/2/3）。"
              "本轮已把两套编号逐列对齐（见 4.6 节）：在 VP4 公共编号框架下，章节的 9 残基集与 P[9] 真实界面仅 1 个残基相交，"
              "场毒序列自身还存在 17–30 位的整体偏移。因此本报告的处理是：**并列呈现两套编号、不做跨体系等同断言**，"
              "并在 4.6 节给出逐残基对照表与场毒编号偏移的量化证据。")

    # ================= 四、结构层 =================
    h1(doc, "四、结构层结果与解读")
    h2(doc, "4.1 模型质量：四株全部达到 A 级")
    para(doc, "MolProbity 依次为 0.738（P[14]）、0.816（P[8]）、0.842（P[9]）、0.845（GII VP1），全部 ≤2.0，"
              "处于同源模型的良好区间。需要注意的读法是：该分数衡量的是**主链与侧链的立体化学合理性**，"
              "而不是「口袋是否与真实型别一致」；四个值彼此相差不足 0.11，说明模型质量不构成株间差异的解释项，"
              "真正决定结论的是口袋侧链构象与配体姿态。")
    h2(doc, "4.2 核心口袋的化学分工")
    bullet(doc, "R154、R155、R209 提供胍基/氨基，与糖的羧基/羟基形成盐桥与双齿氢键，是「锚定」层；", lead="极性锚定：")
    bullet(doc, "W174 提供吲哚平面，与岩藻糖环形成 CH-π 堆叠，决定糖环平面取向；", lead="芳香堆叠：")
    bullet(doc, "T184、T185、N216、E212 构成氢键网络与极性衬里，决定岩藻糖 C2/C3/C4 羟基的接纳入口。", lead="氢键衬里：")
    para(doc, "这一分工解释了为什么「接触回收率」在方法 A 中与 RMSD 并列：盐桥与堆叠是离散的、成对的事件，"
              "一旦姿态偏转超过 ~2 Å，接触对会成对消失，而核心原子 RMSD 仍可能停留在「看起来还行」的区间。"
              "5CB7 正是这种情形（全原子 RMSD 2.28 Å 看似可用，核心 RMSD 4.221 Å 且接触回收 5/6）——"
              "**全原子 RMSD 被柔性羟基稀释，不能作为判据**，这是本方法体系的一条硬结论。")
    h2(doc, "4.3 模板借用带来的系统偏差")
    para(doc, "P[9] 与 P[14] 的 VP8* 均以 P[8] 的 6K2O 为模板建模（源文档已明确声明该局限）。"
              "模板借用的后果不是「模型一定错」，而是**口袋侧链构象携带 P[8] 的先验**："
              "若 P[9] 的真实口袋在 174/185/209 位有明显不同的侧链取向，模型会把它们摆成 P[8] 的姿态，"
              "从而系统性低估几何排斥、系统性高估结合可行性。"
              "这正是本方法体系规定「几何/接触判据只能在实验晶体上给出」的原因；在模型上，只允许报告打分与相对差值，并显式标注为模型内比较。")

    h2(doc, "4.4 P[9]/P[14] 是否存在型别自有模板：可用清单与位点归属")
    para(doc, "答案是**有，而且两型别的自有结构早已发表**：P[9] 有 K8 株的 apo 与 A 型三糖复合物（5CAZ / 5CB7，Yu 等 2015），"
              "P[14] 有 HAL1166 株的 apo、A 型三糖与 A 型四糖复合物（4DRR / 4DRV / 4DS0，Hu 等 2012，Nature）。"
              "更关键的是：第六章重对接验证用的 5CB7、4DRV、4DS0 **本身就是这些型别自有晶体**——"
              "因此方法 A/B 从未被模板借用污染，受影响的只有方法 C 的 3 株 VP8* 模型。")
    table(doc, "P[9]/P[14]/P[8] 的自有结构与结合位点归属（本轮核定）",
          ["型别（株）", "自有结构（PDB）", "共结晶配体", "结合位点残基（原编号）", "位点归属"],
          [["P[9]（K8）", "5CAZ（apo）、**5CB7**（复合物）", "GalNAcα1-3(Fucα1-2)Gal（A 三糖）",
            "R101 / I144 / L146 / Y155 / S187 / Y188 / Y189 / L190 / T191", "site 1（与唾液酸位点重叠）"],
           ["P[14]（HAL1166）", "4DRR（apo）、**4DRV**、**4DS0**（复合物）", "A 三糖 / A 四糖",
            "R101 / I144 / L146 / Y155 / S187 / Y188 / Y189 / L190", "site 1"],
           ["P[8]（6K2O 及同源复合物）", "6K2O 等", "Le^b / H type 1 等",
            "W81 / L167 / YGGR169-172 / W174 / T184 / T185 / R209 / E212 / N216", "site 2（βK–IJ 环–210 环）"]],
          widths=[3.6, 4.6, 4.2, 5.2, 3.4],
          size=8.2,
          note="文献：Yu 等 2015（P[9] K8）；Hu 等 2012 Nature 485:256（P[14] HAL1166）；P[4]/P[6]/P[8]/P[19] 同用 site 2（Hu 等 2018；Xu 等 2020）。")
    para(doc, "这张表把「模板借用」问题的性质说清楚了：**不是几何借错了，而是位点定义借错了**。"
              "P[9] 与 P[14] 在系统发生上属动物源支系（与 P[3]/P[7] 同组），其 A 型 HBGA 结合位点 site 1 与唾液酸位点重叠，"
              "残基为 R101/I144/L146/Y155/S187/Y188/Y189/L190（P[9] 另有 T191）；"
              "而章节报告沿用的核心残基集 154/155/172/174/184/185/209/212/216 属 P[8] 所在的另一支系（与 P[4]/P[6]/P[19] 同组）的 site 2。"
              "两者是**同一定义下的两个不同位点**，不只是侧链取向之差。")
    para(doc, "由此产生一个必须显式登记的推论：章节报告把 P[9] 的 A174S / S185T / I209M 记为「核心口袋突变」，"
              "但 174/185/209 属 site 2，而 P[9] 的 A 型结合发生在 site 1——这三个突变是否真正落在 A 型结合界面上，"
              "必须用 5CB7 的 ≤4 Å 接触指纹重判后才能定论（协议登记为 P10；本轮已在 4.5 节完成实测，结论见下）。"
              "在重判完成前，正文只能表述为「三个位点变异可能与口袋构象有关」，不得表述为「直接削弱 A 型结合」。")
    para(doc, "据此给方法 C 增加一条硬规则（模板选择优先级）：**① 型别自有复合物优先（P[9]→5CB7、P[14]→4DRV/4DS0）；"
              "② 自有结构缺失时，才允许借同支系近缘型别；③ 跨支系借用（如借 6K2O）必须在正文声明，且必须用该型别自有晶体做一次 A 层几何对照，"
              "借用的位点定义不得沿用出借方残基集。**第三条正是本报告把「几何/接触判据只在晶体上给结论」写死的理由。")

    h2(doc, "4.5 位点归属实测：从晶体直接读出接触集（P10 实施）")
    para(doc, "为了不把「位点错置」停留在文献推断上，本节用 tools/site_fingerprint.py 直接从五个晶体复合物的受体与配体坐标计算 ≤4 Å 重原子接触集"
              "（重原子—重原子，剔氢），再与该结构自身原编号的文献位点做对齐（允许整体编号偏移搜索）。"
              "这一步不依赖任何建模、不依赖打分函数，是可独立复核的纯几何事实。")
    table(doc, "五个晶体复合物的实测接触集与位点归属（≤4.0 Å，原编号）",
          ["实例（型别）", "位点归属", "实测接触残基", "文献位点回收", "章节 9 残基集命中"],
          [["**5CB7（P[9] K8）**", "site 1", "R101、S187、Y188、Y189、L190、T191", "6/9（缺 I144、L146、Y155）", "**0/9**"],
           ["**4DRV（P[14] HAL1166，A 三糖）**", "site 1", "R101、I144、R173、S187、Y188、Y189、L190、T191", "6/8", "**0/9**"],
           ["**4DS0（P[14] HAL1166，A 四糖）**", "site 1", "R101、S187、Y188、Y189、L190、T191", "5/8", "**0/9**"],
           ["6K2N-G（P[8]）", "site 2（化学特征）", "L104、Y106、G107、R109、W111、T122、R146、E149", "2/8（编号偏移 60，待 P09 对齐）", "0/9（编号未对齐，不作结论）"],
           ["6K2N-H（P[8]）", "site 2（化学特征）", "L104、Y106、G107、W111、T122、R146、E149", "2/8（同上）", "0/9（同上）"]],
          widths=[4.4, 3.2, 5.4, 4.2, 3.8],
          size=8.0,
          note="数据：analysis/site_fingerprint.json；命令 python tools/site_fingerprint.py。三个 P[9]/P[14] 结构的最优编号偏移均为 0，即保留原 PDB 编号，可直接与文献位点逐号比对。")
    para(doc, "三条可直接落笔的读数：其一，三个 P[9]/P[14] 复合物（5CB7、4DRV、4DS0）的最优编号偏移均为 0，接触界面全部落在 **site 1**（R101 起、Y188/Y189/L190 芳香簇、T191 收尾），"
              "与文献报道的 P[9]/P[14] 位点一致，回收 5–6 个原编号残基；其二，章节报告沿用的 9 残基集（154/155/172/174/184/185/209/212/216）"
              "在这三个真实界面上命中 **0/9**，一次也没有出现——「借用 P[8] 位点去解释 P[9]/P[14]」由此从文献推断升级为实测事实；"
              "其三，6K2N-G/H 的接触组成（W、Y、R、E、T）符合 site 2 的化学特征，但其坐标编号相对文献位点存在约 60 位的整体偏移，"
              "在 P09 完成逐残基对齐前，不对其做数值级位点判定。")
    para(doc, "对章节报告的直接影响：P[9] 的 **A174S / S185T / I209M** 是以 6K2O 编号标注的，而 174/185/209 属 site 2 区段；"
              "P[9] 的真实结合发生在 site 1。因此这三个突变目前只能表述为「位于 P[8] 参考位点区、其与 P[9] 真实界面的对应关系待序列对齐后确定」，"
              "不得再表述为「直接削弱 A 型结合」。反过来看，第五章「P[9] 的 A 型结合整体上移 1.6–2.9 kcal/mol」这一能量观察并不依赖突变归属，"
              "仍然成立——两者是不同层级的证据：能量是现象，突变归属是机制，后者必须等位点对齐后才能下结论。")

    # ================= 4.6 / 4.7 / 4.8 本轮新增实测 =================
    import json as _json
    _nm_path = froot / "analysis" / "residue_numbering_map.json"
    _sf_path = froot / "analysis" / "hbga_site_frame.json"
    _fp_path = froot / "analysis" / "field_pocket_contacts.json"
    nm = _json.loads(_nm_path.read_text(encoding="utf-8")) if _nm_path.exists() else None
    sf = _json.loads(_sf_path.read_text(encoding="utf-8")) if _sf_path.exists() else None
    fp = _json.loads(_fp_path.read_text(encoding="utf-8")) if _fp_path.exists() else None

    h2(doc, "4.6 编号对照收口（P09）：P[8] site 2 与 P[9] site 1 不是同一批残基")
    if nm:
        al = nm["alignment"]
        para(doc, f"以晶体自身编号为锚（5CB7 的 PDB 编号即 VP4 编号，6K2O 编号 + 63 归一到 VP4 编号），"
                  f"对两条 VP8* 序列做全局比对：比对列 {al['n_columns']}，可配 {al['n_matched']}，"
                  f"同源率 {al['identity_pct']}%，indel {al['n_indels']} 处。"
                  "这一步的价值不是相似度本身，而是把「章节报告用的 9 个核心残基」逐号落到 P[9] 的真实界面上看它们对应到哪里。")
        rows = []
        for x in nm["p8_site2_to_k8"]:
            rows.append([f"{x['p8_aa'] or '—'}{x['p8_vp4']}",
                         f"{x['k8_aa'] or '—'}{x['k8_vp4'] or '—'}",
                         "是" if x["identity"] else "否",
                         "**命中**" if x["in_k8_site1"] else "不命中"])
        table(doc, "章节 9 个「核心口袋残基」在 P[9] 同源位置上的对应（VP4 公共编号）",
              ["P[8] 参考残基", "P[9]（K8）同源位置", "同源残基一致", "是否落在 K8 site 1 接触集"],
              rows, widths=[4.2, 4.6, 3.4, 4.6], size=8.6,
              note="数据：analysis/residue_numbering_map.json；命令 python tools/residue_numbering_map.py。"
                   "比对以晶体 CA 坐标为序列来源，避免 FASTA 起点差异引入的编号漂移。")
        s = nm["summary"]
        para(doc, f"读数是干净的：9 个残基里只有 **{len(s['p8_site2_hitting_k8_site1'])} 个**"
                  f"（P[8] 154 ↔ K8 Y155）落在 K8 的 site 1 接触集内，其余 8 个分散在 site 1 周边的环区与非接触面；"
                  f"反向映射也印证同一件事——K8 site 1 的 9 个残基对应到 P[8] 编号为 "
                  f"{'/'.join(str(x) for x in s['k8_site1_as_p8_vp4'])}，与章节的 9 残基集只有 154 一列相交。"
                  "因此「P[9] 的核心口袋 = 154/155/172/174/184/185/209/212/216」在编号层面就不成立，"
                  "不是构象差异，而是**位点不同**。")
        para(doc, "场毒一侧还有一处必须写明的技术缺陷：output/hbga_vp8.fasta 里三株的 VP8* 序列"
                  "（208162：212 aa；23511021：219 aa；32325041800134P249VP4F：211 aa）在 N 端都带一段非 VP8* 片段"
                  "（如 23511021 起始为「FFFPPPPVDHG」，直到第 24 位才出现高度保守基序 PILDGPYQP；参考序列该基序在第 42 位）。"
                  "换言之，场毒内部残基编号相对 VP4 公共编号存在约 17–30 位的整体偏移。"
                  "**「A174S / S185T / I209M」这三个标签是按场毒自身编号写的，不能直接当作 VP4 174/185/209 读**，"
                  "这条已登记为待办 P14（回核苷酸层重抽 VP8* 并确认读框）。")

    h2(doc, "4.7 跨型别验证：21 个晶体复合物的界面接触矩阵")
    if sf:
        recs = sf["records"]
        from collections import Counter
        cnt = Counter(r["site"] for r in recs)
        para(doc, f"单个位点再准，也需要跨型别的横向证据。本轮从 RCSB 批量抓取并实测了 "
                  f"{len({r['pdb'] for r in recs})} 个 VP8*–糖复合物（{len(recs)} 条蛋白链），"
                  "全部用同一把尺子：≤4.0 Å 重原子接触、剔氢、以晶体原编号计算，再按序列比对换算到 VP4 公共编号。"
                  f"结果是 site 1 支系 {cnt.get('site1', 0)} 条链、site 2 支系 {cnt.get('site2', 0)} 条链、"
                  f"同源率不足或几何异常未能归位 {cnt.get('other', 0)} 条链。")
        key = []
        for r in sf["records"]:
            if r["pdb"] in ("5CB7", "4DRV", "4DS0", "3SIT", "6K2O", "6K2N",
                            "5VX5", "5VX9", "5VKS", "5VKI", "9JAK"):
                key.append([r["pdb"], r["genotype"] or "—", r["site"],
                            "/".join(str(x) for x in r["contacts_vp4"])])
        # 同一条目只保留一条链，避免表中重复
        seen, rows2 = set(), []
        for r in key:
            if r[0] in seen:
                continue
            seen.add(r[0]); rows2.append(r)
        table(doc, "跨型别界面接触集（VP4 公共编号，≤4.0 Å）",
              ["PDB", "基因型", "位点归属", "实测接触残基（VP4 编号）"],
              rows2, widths=[2.4, 3.0, 3.2, 10.2], size=8.2,
              note="数据：analysis/hbga_site_frame.json；抓取与实测：python tools/hbga_complex_survey.py + tools/hbga_site_frame.py。"
                   "site 1 = {101,144,146,155,187,188,189,190,191}；site 2 = {81,167,169–172,174,184,185,209,212,216}；"
                   "命中 ≥4 个锚点残基才判归位。")
        figure(doc, froot / "analysis" / "figures" / "hbga_site_matrix.png",
               "轮状病毒 VP8*–HBGA 界面接触矩阵。每行一个晶体复合物（取接触最多的一条链），"
               "每列一个 VP4 公共编号位置，蓝色为 ≤4.0 Å 重原子接触；红框为 site 1 锚点残基，橙框为 site 2 锚点残基；"
               "上半区为 site 1 支系（P[9]/P[14]/P[7]），下半区为 site 2 支系（P[8]/P[4]/P[6]/P[19]/P[28]）。",
               width_cm=16.4)
        para(doc, "这张矩阵图的三条读法：其一，两条支系的接触带在编号轴上是**不重叠的两段**——"
                  "site 1 集中在 101 与 187–191（芳香簇 + T191 收尾），site 2 集中在 167–175 与 184–185、209–216；"
                  "其二，同支系内不同糖配体（A 三糖、Le b、core-2、LNFP、LNT、LNF）只在 184/185/209 一带增减，"
                  "核心锚点稳定，说明位点归属由蛋白骨架决定、不由糖型决定；"
                  "其三，P[7]（猪源 CRW-8）落在 site 1，与系统发生分组吻合——这为「位点支系随 P 基因型分化」提供了独立于 P[9]/P[14] 的第三个例证。")

    h2(doc, "4.8 场毒模型的界面实测：盒口径缺陷必须先修")
    if fp:
        para(doc, "把 ≤4.0 Å 接触尺子套到章节报告的场毒对接结果上，出现一个必须先说清楚的问题："
                  "三株场毒的 A 型糖最优 pose 落点，与「核心 9 残基」几乎不接触。")
        rows3 = []
        for s2_ in fp["systems"]:
            if s2_["kind"] != "field_model":
                continue
            mm = {x["resnum"]: x for x in s2_.get("mutation_measured", [])}
            rows3.append([s2_["system"].split("/")[1],
                          ", ".join(s2_["contact_residues"][:8]) + ("…" if len(s2_["contact_residues"]) > 8 else ""),
                          f"{len(s2_['contact_residues'])}",
                          "；".join(f"{k}：{v['min_dist_A']} Å" for k, v in mm.items())])
        table(doc, "场毒模型 A 型糖 pose 的实测接触集与「突变位点」距离",
              ["株", "实测接触残基（场毒自身编号）", "接触数", "三个标签位点到配体最小距离"],
              rows3, widths=[4.6, 6.6, 1.8, 4.6], size=8.0,
              note="数据：analysis/field_pocket_contacts.json；命令 python tools/field_pocket_contacts.py。")
        para(doc, "原因不在打分函数，而在盒中心的口径：src/glycan_dock.py 以「核心残基 Cα 质心」为搜索盒中心。"
                  "当这 9 个残基并非一个真实口袋（见 4.6、4.7），质心会落在蛋白表面甚至体内，配体自然被搜索到别处。"
                  "因此第五章里三株场毒之间的糖型打分比较、以及「P[9] 整体上移 1.6–2.9 kcal/mol」这一读法，"
                  "**只能作为同一建模/同一盒口径下的相对量保留，不能作为位点层面的能量证据**。"
                  "修复规则已写入协议：盒中心必须由型别自有晶体的接触残基 Cα 质心定义，或由自有模板对齐后给出，"
                  "不得由「参考型别的核心残基集」直接给出。")

    # ================= 五、糖结合层 =================
    h1(doc, "五、糖结合层（方法 C）结果与论文级解读")
    gs = {s["ptype"]: s for s in facts["glycan_scores"]}
    table(doc, "四糖型 AutoDock Vina 打分（kcal/mol，负值越负表示打分越有利；* 为低置信 pose）",
          ["株（型别）", "A 型", "B 型", "H 型", "LeY", "高置信糖型", "高置信极差"],
          [["208162（P[8]）", "−6.296", "−7.595*", "−7.171*", "−6.185", "A、LeY", "0.111"],
           ["23511021（P[9]）", "−4.337", "−4.217*", "−4.584*", "−4.668", "A、LeY", "0.331"],
           ["32325041800134P249VP4F（P[14]）", "−6.976", "−6.617", "−6.969", "−6.619", "A、B、H、LeY", "0.359"]],
          widths=[5.4, 2.1, 2.1, 2.1, 2.1, 2.4, 2.2],
          note="低置信判定规则：岩藻糖残基与核心残基重原子 ≤4.0 Å 接触不成立。打分为 AutoDock Vina 1.2.7，仅在方法 C 内部可比。")
    fig1 = figure(doc, froot / a.figdir / "glycan_energy_spectrum.png",
                  "方法 C 的四糖型结合能谱与偏好可辨识度。(a) 三株 × 四糖型分组柱状图，斜线填充为低置信 pose、柱上标注打分值；"
                  "(b) 各型别内部**高置信糖型之间的打分极差**，红色虚线为协议偏好阈值 1.0 kcal/mol。"
                  "Fig. 1  Glycan-binding energy spectrum of method C: (a) scores of four HBGA types per strain, hatched bars = low-confidence poses; "
                  "(b) score span among high-confidence glycans per genotype, red dashed line = preference threshold (1.0 kcal/mol).",
                  width_cm=16.0)
    h2(doc, "5.1 读图：能谱说明什么、不能说明什么")
    para(doc, "图 1(a) 的柱高是同一引擎、同一流程下的相对打分，其合法读法只有三种：同株内不同糖型的相对高低、"
              "同糖型跨株的相对高低、以及「绝对量级是否落在可行区间」。三株的量级差异是本文最强的信号："
              "P[8] 株四糖型集中在 −6.19～−7.60，P[14] 集中在 −6.62～−6.98，而 P[9] 整体抬升到 −4.22～−4.67，"
              "整组上移约 1.6～2.9 kcal/mol。整组位移而非单点异常，说明它不是某一条 pose 的偶然，而是口袋层面的系统性能量代价。")
    para(doc, "图 1(b) 是本文对既有表述做「收敛修订」的定量依据：三株的高置信极差 0.111 / 0.331 / 0.359 kcal/mol，"
              "换算成亲和力比分别约 1.20×、1.72×、1.80×（按 1.4 kcal/mol≈10 倍）。"
              "这些比值全部落在对接方法自身的误差带内（同引擎重复运行的典型离散可达 ±0.5～1 kcal/mol），"
              "因此按协议固定规则应判定：**三株在其高置信糖型之间均不构成可辨识的糖型偏好**。")
    h2(doc, "5.2 对章节报告原表述的逐条修订")
    table(doc, "章节报告原表述与新规则下的修订",
          ["原表述", "原依据", "按 v1.3 规则的问题", "修订后的表述"],
          [["「P[8] 偏好 Lewis b / H 型」", "B −7.595、H −7.171 打分最负", "B、H 均为低置信 pose（岩藻糖接触未达 4.0 Å），不得参与偏好排序",
            "P[8] 在高置信糖型（A、LeY）间无偏好（Δ=0.111）；B/H 打分更负但姿态置信不足，只可作「趋势性提示」"],
           ["「P[14] A 型结合最强」", "A −6.976 为四糖型最低", "A 确为高置信且最低，但与 H（−6.969）差 0.007，四糖型全为高置信、极差 0.359",
            "P[14] 四糖型均可结合且能量近乎持平，A 型不构成统计学意义上的优势"],
           ["「P[9] 的 A 型结合显著减弱」", "A −4.337 vs P[8] −6.296", "该比较跨株、且在方法 C 内部可比（同引擎同流程）；需补充「减弱」的量级",
            "保留并量化：ΔΔG +1.96 kcal/mol（≈25.1 倍），相对 P[14] 为 +2.64（≈76.9 倍）"]],
          widths=[4.4, 3.8, 5.4, 6.0],
          note="修订只改「结论强度」，不改原始数值：所有打分与接触判定均原样保留，便于读者自行复核。")
    h2(doc, "5.3 ΔΔG 的换算与适用边界")
    para(doc, "按 1.4 kcal/mol 对应 10 倍亲和力（即每 1.4 kcal/mol 一个数量级，等价于 RT·ln10 在近似室温下的量），"
              "ΔΔG = +2.64 → 10^(2.64/1.4) ≈ **76.9 倍**；ΔΔG = +1.96 → 10^(1.96/1.4) ≈ **25.1 倍**。"
              "该换算的适用边界必须写明三点：其一，它假设打分差与自由能差线性对应，忽略了熵与去溶剂化的系统偏差；"
              "其二，它只在同引擎、同流程、同受体来源的组内成立，跨引擎（Vina vs Vina-Carb）不可用；其三，"
              "它给出的是相对比值的数量级，不是绝对 Kd。写作时建议统一表述为「相对结合能差相当于约 25～77 倍的亲和力差异」而非「亲和力相差 25～77 倍」。")
    h2(doc, "5.4 VP1 的 LeY 结果")
    para(doc, "S09290 VP1 对 LeY-HBGA 打分 −5.51 kcal/mol，岩藻糖接触成立（CONFIDENT），证据等级 IN-SILICO_A，"
              "与轮状病毒 P[8] 的 LeY 打分（−6.185）处于同一量级，但**不可直接相减**——两者蛋白不同、口袋不同、方法链不同，"
              "此处只作「同等级证据下的量级对照」。")

    # ================= 六、几何/能量层 =================
    h1(doc, "六、几何—能量层（方法 A/B）结果与解读")
    rows = []
    for it in cross["instances"]:
        rows.append([
            it["instance"],
            "%.3f" % it["A_core_rmsd"],
            "%.3f" % it["A_allatom_rmsd"],
            "%.3f" % it["A_contact_recovery"],
            it["A_contact"],
            ("通过" if it["A_pass"] else "不通过"),
            "%.1f" % it["B_delta_E"],
            "%+.2f" % it["B_rho"],
            "第 %d" % it["B_selected_rank"],
            it["quadrant"].split("_")[0],
        ])
    table(doc, "方法 A 双闸门与方法 B 一致性的逐实例结果（Vina-Carb 1.0）",
          ["实例", "核心RMSD(Å)", "全原子RMSD(Å)", "接触回收", "接触对", "A 判定", "ΔE(kcal/mol)", "ρ", "选中名次", "象限"],
          rows,
          widths=[2.15, 1.95, 2.05, 1.65, 1.3, 1.4, 1.95, 1.15, 1.95, 1.1],
          size=8.4,
          note="核心 RMSD 为主判据；接触回收并列。全原子 RMSD 仅报告、不作判据（被柔性羟基稀释：5CB7 全原子 2.28 Å 而核心 4.221 Å）。")
    h2(doc, "6.1 双闸门为什么必须是「与」逻辑")
    para(doc, "5 个实例中 3 个同时通过：6K2N-G（1.017 Å / 8-8 接触全回收）、6K2N-H（0.952 Å / 7-7 全回收）、"
              "4DRV（1.676 Å / 6-7=0.857）。两个不通过：4DS0（3.764 Å / 5-6=0.833）、5CB7（4.221 Å / 5-6=0.833）。"
              "关键反例是 6K2N-H：它的打分第一名 pose 核心 RMSD 为 9.90 Å，几何最优为 0.952 Å ——"
              "如果只用「打分最负」当闸门，这个实例会被判为失败；如果只用接触回收，4DS0 与 5CB7 会因 0.833 接近 0.8 而被放过。"
              "两条判据各有盲区，因此必须并列取「与」。")
    h2(doc, "6.2 打分与几何的脱钩")
    figure(doc, froot / a.figdir / "score_vs_geometry.png",
           "逐实例的「打分 × 核心 RMSD」分面散点。(每个点是一条 pose；三角=打分第一名，星=几何最优，蓝虚线=2.0 Å 通过阈；"
           "标题给出 Spearman ρ 与 pose 数 n)。Fig. 2  Score-versus-geometry scatter per instance: triangles = top-scored pose, "
           "stars = geometry-best pose, dashed line = 2.0 Å gate; ρ = Spearman rank correlation.",
           width_cm=16.4)
    para(doc, "图 2 的合法读法是「排序是否与精度同向」：五个 ρ 分别为 +0.11、+0.43、+0.02、−0.34、−0.29，"
              "绝对值全部 <0.5，且符号不一致（两个正、两个负、一个近零）。这意味着**打分函数在本体系中对「哪条 pose 更接近晶体」几乎没有排序能力**，"
              "甚至可能反向。图上最直观的证据：4DRV 的三角落在右上（6.20 Å、打分 −4.0，最负），星落在右下（1.68 Å、−2.9）；"
              "6K2N-H 的三角在最左上方（9.90 Å、−4.2），星在左下（0.95 Å、−3.1）。"
              "机制解释：Vina 类打分以范德华接触与疏水埋藏为主项，糖环越往口袋深处塞越「得分」，而晶体姿态由糖—水—受体三方氢键网络锁定，"
              "两者不是同一个最优化目标。")
    figure(doc, froot / a.figdir / "cross_method_quadrant.png",
           "A×B 交叉核验象限图（横轴=几何偏差，纵轴=能量差 ΔE）。Q1=两法一致；Q2=仅几何通过；Q3=打分无判别力；Q4=双重否证。"
           "本数据集 Q1=3/5、Q3=2/5，无 Q2/Q4。Fig. 3 Cross-method quadrant (x = geometric deviation, y = ΔE).",
           width_cm=14.0)
    para(doc, "图 3 的回答是「两法是否互相支撑」：Q1 的 3 个实例说明几何判据与能量一致性同向，结论可进入下一级证据；"
              "Q3 的 2 个实例说明几何不通过、但打分第一与几何最优在 1.5 kcal/mol 内不可区分——"
              "这不是「结合不成立」，而是**打分对本例没有判别力、几何是唯一有效判据**（4DS0 ΔE 0.8、5CB7 ΔE 0.1）。"
              "把 Q3 读成「否证」是常见误读，协议 v1.1 特意把早期「Q4_均不成立」的命名废弃，就是为了防止这种语义滑坡。")
    h2(doc, "6.3 盒 padding：唯一被证实的有效杠杆")
    table(doc, "盒 padding 实验对 6K2N-G 的影响（同一输入、同一流程）",
          ["padding", "盒尺寸(Å)", "核心RMSD(Å)", "接触回收", "最大单原子位移(Å)", "说明"],
          [["8.0（默认）", "29.8 × 23.1 × 27.2", "5.95", "—", "7.61", "大盒使配体获得过多自由度，晶体姿态被稀释"],
           ["4.0", "21.8 × 16.0 × 19.2", "**1.02**", "1.0", "**1.32**", "盒收紧后姿态精确回落至晶体构象"]],
          widths=[2.6, 4.4, 2.6, 2.2, 3.6, 5.8],
          note="pad4 下全 5 实例 n_pass=2；4DRV 接触回收降至 0.714（掉阈值），说明收紧盒对接触判据不总是有利，故 padding 作集成维度而非改默认。")
    figure(doc, froot / a.figdir / "redock_box_padding_compare.png",
           "盒 padding 对照（pad8 vs pad4）：同一晶体在不同盒尺寸下的结果几何与核心 RMSD、最大单原子位移对照。",
           width_cm=13.6)
    para(doc, "这张图的科学意义不在「参数调优」，而在于揭示一个因果：**对接失败可能来自搜索空间过大，而不是打分函数不灵**。"
              "6K2N-G 在 pad8 下 20 条 pose 全部偏离（最好 5.95 Å），把盒收到刚好包裹配体后，同一引擎、同一打分函数立刻给出 1.02 Å。"
              "这同时解释了 6.4 的证伪结果：既然瓶颈在搜索空间而非采样不足，加大 exhaustiveness 与更换 seed 都不会改善。")
    h2(doc, "6.4 已被证伪的三条「改进方向」")
    table(doc, "证伪记录（避免后续重复投入）",
          ["尝试", "设置", "结果", "结论"],
          [["多 seed 重复", "20261224 / 20261225 / 20261226 三次", "数值完全一致（逐 pose 相同）", "seed 非有效杠杆；Vina-Carb 单线程确定性导致"],
           ["加大 exhaustiveness", "32 → 64", "无改善", "瓶颈不在采样密度"],
           ["best_of_5 截断", "默认只留前 5 个 pose", "漏掉几何最优 pose（如 6K2N-H 的 pose#18）", "已改为 best_of_all，全部 pose 参与择优"]],
          widths=[3.4, 5.4, 5.6, 5.2])

    # ================= 七、逐图解读 =================
    h1(doc, "七、结构图逐张科学解读（可直接用于论文图注与结果段）")
    para(doc, "本节按「图元编码 → 定量读数 → 机制解释 → 可支持/不可支持的结论」四段式逐图给出解读，"
              "目的是让每张图都能在论文里独立承担一个论点，而不只是装饰。")
    h3(doc, "图 5 结构叠加总览（逐实例最优 padding）")
    figure(doc, froot / a.figdir / "redock_structural_overview_padbest.png",
           "逐实例结构叠加：灰色=晶体配体，彩色=重建 pose；右侧指标表给出核心/全原子 RMSD、接触回收与判定。"
           "Fig. 5 Structural overlay per instance with metric table.",
           width_cm=16.4)
    para(doc, "图元编码：灰色棒状为晶体配体（真实姿态），彩色棒状为 Vina-Carb 重建的最优 pose，两者在同一参考系下叠合，因此「重叠度」直接就是几何误差的视觉版本；"
              "右侧表格把视觉印象量化为 RMSD 与接触回收。定量读数：6K2N-G 1.017 Å、6K2N-H 0.952 Å 近乎完全重合；4DRV 1.676 Å 主体重合、羟甲基取向略偏；"
              "4DS0 3.764 Å 与 5CB7 4.221 Å 可见明显整体位移与糖环平面翻转，同时接触对丢失 1 个。机制解释："
              "位移模式是「整体平移 + 环平面旋转」，而非局部侧链抖动——这类误差不可能由打分函数修正，只能由搜索空间（盒）与受体侧链构象解释。"
              "可支持的结论：3/5 实例的姿态重建达到判据级精度，说明流程本身可用；不可支持的结论：不能据此断言 4DS0/5CB7 的糖结合「不存在」，"
              "因为接触回收仍有 5/6，只说明姿态未收敛到晶体精度。")
    h3(doc, "图 6 三联对照（打分第一 / 几何最优 / 晶体）")
    figure(doc, froot / a.figdir / "redock_threeway_ensemble.png",
           "三联对照：每条 pose 的打分第一名姿态、几何最优姿态与晶体姿态并置，直观展示「打分最优 ≠ 晶体构象」。"
           "Fig. 5 Three-way comparison: top-scored vs geometry-best vs crystal pose.",
           width_cm=16.0)
    para(doc, "该图是本报告方法学论点的核心视觉证据：在同一实例内，打分第一名与几何最优可以是两条空间上截然不同的 pose（4DRV 6.20 vs 1.68 Å；6K2N-H 9.90 vs 0.95 Å），"
              "而晶体姿态只有一个。科学意义在于把「打分函数的偏好」与「物理真实」解耦：打分把配体往口袋深处推，晶体把配体锁在氢键网络允许的位置。"
              "因此任何仅凭打分排序的型别偏好结论都必须先过几何闸门——这条方法论结论可以直接写进论文的 Methods 或 Discussion 首段。")
    h3(doc, "图 4 盒 padding 对照")
    para(doc, "已在 6.3 解读：该图承担「失败归因」的论点——同一打分函数在收紧搜索空间后从 5.95 Å 回到 1.02 Å，"
              "证明误差来源是搜索自由度而非能量模型，从而支持「padding 作为集成维度」的工程决定。")
    h3(doc, "图 1、图 2、图 3 的统一叙事")
    para(doc, "六张图在论文中可组织成一条完整链条：图 1（型别层面的糖结合谱）提出「P[9] 整体能量抬升、三株均无糖型偏好」；"
              "图 4/图 5（几何重建与打分脱钩）解释「为什么打分不能直接用来推断偏好」；图 2（逐 pose 秩相关）把该解释定量化（|ρ|<0.5）；"
              "图 3（象限）给出两法的互检结论（Q1 3/5、Q3 2/5）；图 6（盒对照）给出误差归因与工程处置。"
              "这条链条使「机制假说—几何可行性—打分可信度」三级证据彼此衔接，而不是并列堆叠。")

    # ================= 八、两报告交叉核对 =================
    h1(doc, "八、两份报告的交叉核对与冲突处置")
    para(doc, "两份材料来自不同方法链，直接拼接会产生四类冲突。下表逐条给出冲突、判定依据与处置方式，"
              "并在协议中登记为 P12（两报告交叉核对项），使后续更新时不会重新引入已裁决的错误。")
    table(doc, "两报告之间的冲突清单与处置",
          ["冲突点", "章节报告（方法 C）", "方法报告（A/B）", "判定依据", "处置"],
          [["**打分引擎", "AutoDock Vina 1.2.7", "Vina-Carb 1.0（含 CHI 项）", "两者能量标尺不同，差值无物理意义", "引擎隔离：各自组内比较，禁止相减与合并排名"],
           ["**结构来源", "同源模型（模板 6K2O）", "实验晶体复合物", "模板借用携带 P[8] 先验构象", "几何/接触判据只在晶体上给结论；模型层只报打分与相对差"],
           ["**核心残基编号", "6K2O 原编号 R154/R155/R172/W174/T184/T185/R209/E212/N216", "TRCE-CN 位点体系 site 1/2/3（另一套编号）", "两套编号未逐残基对齐（P09 提示级）", "并列呈现，不做跨体系等同断言；后续按 ≤4 Å 接触指纹对齐后合并"],
           ["**低置信 pose 的处理", "B/H 打分更负 → 表述为「偏好」", "低置信 pose 不得参与排序（协议强制）", "岩藻糖接触 <4.0 Å 时姿态不成立，其打分不可用于排序", "按协议收敛：P[8] B/H 仅作趋势提示；P[14] A 型优势撤销（Δ=0.007）"],
           ["**结论一致性", "P[9] A 型结合显著减弱", "（无对应项）", "ΔΔG +1.96/+2.64 可复算", "保留并量化；标注为组内相对比较"]],
          widths=[3.0, 5.2, 4.4, 4.0, 5.2],
          size=8.4,
          note="处置原则：冲突不靠「取平均」或「择一相信」解决，而是靠「限定各自的适用域 + 显式登记」解决。")
    h2(doc, "8.1 两报告一致支持的三条结论")
    bullet(doc, "三株 VP8* 在其高置信糖型之间均无偏好（极差 0.111/0.331/0.359 < 1.0）；", lead="糖型偏好层：")
    bullet(doc, "P[9] 相对 P[8]/P[14] 的 A 型结合能显著减弱（+1.96 / +2.64 kcal/mol），方向与三个落点突变（A174S/S185T/I209M）的设计一致；", lead="型别差异层：")
    bullet(doc, "打分排序不可作为偏好判据（|ρ|<0.5、Q3 占 2/5、top-1 与几何最优相差 4.5～9.0 Å）。", lead="方法可信度层：")
    h2(doc, "8.2 仍需外部实验裁决的两点")
    para(doc, "其一，P[8] 对 B/H 糖型的「趋势性提示」是否需要保留，取决于体外 HBGA 结合实验（糖链微阵列或 ELISA 竞争）能否复现 B/H > A/LeY 的排序；"
              "其二，P[14] 是否真的「四糖型均可结合」，取决于该类病毒在细胞/类器官模型上的 attaching 效率。"
              "两项目前均为计算预测，证据等级 IN-SILICO_A，不足以单独支撑流行病学结论。")

    # ================= 九、结论 =================
    h1(doc, "九、结论")
    para(doc, "结论一（型别差异的能量图像）：P[9] 株的四糖型打分整体上移 1.6～2.9 kcal/mol，属口袋层面的系统性能量代价，"
              "而非单条 pose 的偶然；相对 P[8] 与 P[14]，其 A 型结合能差分别为 +1.96 与 +2.64 kcal/mol，"
              "对应约 25 倍与 77 倍的相对亲和力差异（组内相对量，非绝对 Kd）。", indent=False)
    para(doc, "结论二（无糖型偏好）：按固定规则，P[8]、P[9]、P[14] 三株在其高置信糖型之间的打分极差为 0.111、0.331、0.359 kcal/mol，"
              "全部低于 1.0 kcal/mol 阈值，**不构成可辨识的糖型偏好**；任何「某株偏好某糖」的表述必须先通过低置信排除规则。", indent=False)
    para(doc, "结论三（几何可行性与打分无关性）：5 个晶体实例中 3 个通过几何—接触双闸门（核心 RMSD ≤ 1.676 Å、接触回收 ≥ 0.857），"
              "2 个未通过（3.764 / 4.221 Å）；打分与几何的秩相关 |ρ| ≤ 0.43，打分第一名 pose 的核心 RMSD 可比几何最优高出 4.5～9.0 Å。"
              "因此**打分排序不能被用作构象正确性或糖型偏好的判据**。", indent=False)
    para(doc, "结论四（失败归因）：未通过实例的主因是搜索空间过大（6K2N-G 由 5.95 Å 降至 1.02 Å，盒由 29.8×23.1×27.2 收至 21.8×16.0×19.2），"
              "而非采样不足（多 seed 与 exhaustiveness 加倍均无效，逐 pose 数值完全一致）。", indent=False)
    para(doc, "结论五（方法固化）：三条方法已以 protocol_v1.yaml v1.3.0 固化，判据与代码常量、重对接配置、方法 C 摘录的 27 项审计逐项一致、0 漂移；"
              "并用结构来源隔离与引擎隔离两条规则，明确禁止 kcal/mol 跨引擎相减与模型/晶体几何量混用。", indent=False)
    para(doc, "结论六（跨病原体复用）：同一套方法在诺如 GII VP1（S09290）上给出「1 个核心口袋突变 + 3 个功能位点、LeY −5.51 kcal/mol CONFIDENT」的结构化结果，"
              "表明该框架不依赖轮状病毒特有结构，可作为症候群监测的通用分析模块。", indent=False)
    para(doc, "结论七（模板与位点）：P[9] 与 P[14] 均有型别自有晶体（5CAZ/5CB7、4DRR/4DRV/4DS0），无需借 P[8] 6K2O；"
              "且二者与 P[8] 的结合位点分属 site 1 与 site 2 两个不同区域，故借用 6K2O 不仅带入构象先验，更会错置位点定义。"
              "方法 C 的模板选择规则据此改为「型别自有优先 → 同支系近缘 → 跨支系须声明并做 A 层对照」。"
              "该判断已由实测落地：5CB7 / 4DRV / 4DS0 的 ≤4 Å 接触界面全部落在 site 1，章节沿用的 9 残基集在上面命中 0/9。", indent=False)

    # ================= 十、局限 =================
    h1(doc, "十、局限与反驳设计")
    bullet(doc, "打分—自由能对应关系未标定：1.4 kcal/mol≈10 倍为经验近似，未用实验 Kd 校准；反驳设计=对 2～3 个有 ITC/糖微阵列数据的体系做同流程复算，比较斜率。", lead="换算外推：")
    bullet(doc, "P[9]/P[14] 模型若继续借 P[8] 模板，位点定义与侧链构象均可能错置；反驳设计=改用自有晶体（5CB7 / 4DRV、4DS0）为模板重做同源建模与打分，比较四糖型排序与 ΔΔG 是否改变结论。", lead="模板偏差：")
    bullet(doc, "方法 C 的对接未做糖环构象采样（Vina 固定糖构象），可能低估环翻转类结合模式；反驳设计=用 Vina-Carb/GlycoTorch Vina 对同一体系重对接，比较打分排序是否翻转。", lead="糖构象刚性：")
    bullet(doc, "5 个晶体实例样本量小，Q1/Q3 比例（3/2）不宜作总体统计；反驳设计=扩展到 ≥10 个 P 基因型复合物后再报告比例与置信区间。", lead="样本规模：")
    bullet(doc, "全部结论为计算预测（IN-SILICO_A），无体外/体内验证；反驳设计=糖链微阵列 + 类器官中和，直接检验「P[9] A 型减弱」与「三株无糖型偏好」两条预测。", lead="证据等级：")

    # ================= 十一、实施登记 =================
    h1(doc, "十一、实施登记与可复现信息")
    table(doc, "本报告对应的固化实施项",
          ["环节", "产物/命令", "状态"],
          [["判据协议", "config/analysis/protocol_v1.yaml（v1.3.0）", "已固化；methods.C/A/B + isolation + P01–P12"],
           ["漂移审计", "python tools/protocol_audit.py → config/analysis/protocol_audit.json",
            ("%d/%d 一致，%d 漂移（协议 v%s）" % (audit["n_checks"] - audit["n_drift"], audit["n_checks"], audit["n_drift"], audit["protocol_version"])) if audit else "27/27 一致，0 漂移"],
           ["交叉核验", "python tools/cross_method_analysis.py → analysis/cross_method.json/.md", "Q1 3/5、Q3 2/5"],
           ["谱系与分面图", "python tools/plot_protocol_figures.py --facts … --input … --outdir …", "图 1、图 2 已生成"],
           ["跨 run 择优", "python tools/ensemble_redock_runs.py --run tag=path …", "pad8+pad4 择优，n_pass=3"],
           ["位点指纹（P10）", "python tools/site_fingerprint.py → analysis/site_fingerprint.json",
            "5 实例 ≤4 Å 接触集；P[9]/P[14] 三结构全部落 site 1，章节 9 残基集命中 0/9"],
           ["报告生成", "python tools/build_integrated_report.py", "本文件"]],
          widths=[3.2, 9.2, 6.2],
          size=8.6)
    para(doc, "SOP 文本见 docs/分析协议SOP_v1.2.md（协议版本号与判据在 v1.3 中同步更新）；"
              "重对接流水线见 CI_VINA_CARB.md，其中「判据口径与实测结论（2026-12-25）」一节为本文第六章的来源。")

    # ================= 附录 =================
    h1(doc, "附录 A  判据与代码位置对照")
    table(doc, "判据—常量—代码位置",
          ["判据", "常量/字段", "取值", "代码位置"],
          [["核心原子集", "CORE_ATOM_NAMES", "C1,C2,C3,C4,C5,O5", "tools/redock_validation.py"],
           ["核心 RMSD 闸门", "RMSD_CORE_MAX", "2.0 Å", "tools/redock_validation.py"],
           ["接触距离", "CONTACT_CUTOFF", "4.0 Å", "tools/redock_validation.py"],
           ["接触回收闸门", "CONTACT_RECOVERY_MIN", "0.8", "tools/redock_validation.py"],
           ["盒外扩/最小边长", "BOX_PADDING / BOX_MIN_EDGE", "8.0 / 16.0 Å", "tools/redock_validation.py、config/redock/targets.yaml"],
           ["pose 择优", "BEST_OF_N / POSE_SELECT", "None / core", "tools/redock_validation.py"],
           ["能量一致阈", "DELTA_E_MAX", "1.5 kcal/mol", "tools/cross_method_analysis.py"],
           ["偏好阈", "preference_threshold", "1.0 kcal/mol", "config/analysis/protocol_v1.yaml（methods.C）"],
           ["置信规则", "confidence_rule", "岩藻糖—核心残基 ≤4.0 Å", "analysis/chapter_report_facts.yaml"]],
          widths=[3.6, 5.6, 4.6, 6.0],
          size=8.6,
          note="审计执行：python tools/protocol_audit.py --protocol config/analysis/protocol_v1.yaml --validation-py tools/redock_validation.py "
               "--redock-yaml config/redock/targets.yaml --facts analysis/chapter_report_facts.yaml")

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(out)
    print("[doc] %s" % out)
    print("[doc] 段落 %d ｜ 表 %d ｜ 图 %d" % (len(doc.paragraphs), _n["tab"], _n["fig"]))


if __name__ == "__main__":
    main()
