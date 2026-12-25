#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成《糖-受体结合双方法分析报告》docx（协议 v1.x）。

数据源：
  config/analysis/protocol_v1.yaml      —— 固定的方法与阈值
  config/analysis/protocol_audit.json   —— 协议-代码一致性审计结果
  analysis/cross_method.json            —— 方法A×方法B 逐实例结果
图：
  analysis/figures/*.png（由调用方预先放好）

用法：
  python tools/build_analysis_report.py --analysis analysis --out analysis/糖结合分析方法报告_v1.docx
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

REPO = Path(__file__).resolve().parent.parent


def _font(run, size=10.5, bold=False, mono=False, color=None):
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.name = "Consolas" if mono else "宋体"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    if color:
        run.font.color.rgb = RGBColor(*color)


def para(doc, text, size=10.5, bold=False, align=None, space_after=6, mono=False):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(space_after)
    if align == "center":
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    _font(p.add_run(text), size=size, bold=bold, mono=mono)
    return p


def heading(doc, text, level=1):
    h = doc.add_heading(level=level)
    _font(h.add_run(text), size=15 if level == 1 else 12, bold=True, color=(0x1F, 0x4E, 0x79))
    return h


def table(doc, headers, rows, widths=None, size=8.8):
    t = doc.add_table(rows=1, cols=len(headers))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, h in enumerate(headers):
        cell = t.rows[0].cells[i]
        cell.text = ""
        _font(cell.paragraphs[0].add_run(str(h)), size=size, bold=True)
    for r in rows:
        cells = t.add_row().cells
        for i, v in enumerate(r):
            cells[i].text = ""
            _font(cells[i].paragraphs[0].add_run(str(v)), size=size)
    if widths:
        for row in t.rows:
            for i, w in enumerate(widths):
                row.cells[i].width = Cm(w)
    return t


def figure(doc, path: Path, caption: str, width_cm=16.5):
    if not path.exists():
        para(doc, f"（图缺失：{path.name}）", size=9)
        return
    doc.add_picture(str(path), width=Cm(width_cm))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    para(doc, caption, size=9, align="center", space_after=10)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis", default="analysis")
    ap.add_argument("--protocol", default="config/analysis/protocol_v1.yaml")
    ap.add_argument("--audit", default="config/analysis/protocol_audit.json")
    ap.add_argument("--out", default="analysis/糖结合分析方法报告_v1.docx")
    args = ap.parse_args()

    ana = Path(args.analysis)
    proto = yaml.safe_load(Path(args.protocol).read_text(encoding="utf-8"))
    cm = json.loads((ana / "cross_method.json").read_text(encoding="utf-8"))
    audit_p = Path(args.audit)
    audit = json.loads(audit_p.read_text(encoding="utf-8")) if audit_p.exists() else None
    A = proto["methods"]["A_geometry_contact"]
    B = proto["methods"]["B_score_energy"]

    doc = Document()
    sec = doc.sections[0]
    sec.left_margin = sec.right_margin = Cm(2.2)
    sec.top_margin = sec.bottom_margin = Cm(2.0)

    para(doc, "糖-受体结合双方法分析报告", size=19, bold=True, align="center", space_after=4)
    para(doc, f"协议版本 v{proto['protocol']['version']}　冻结日期 {proto['protocol']['frozen']}",
         size=10.5, align="center", space_after=2)
    para(doc, "几何-接触双闸门（方法A） × 打分-能量一致性（方法B）交叉核验",
         size=10.5, align="center", space_after=14)

    heading(doc, "一、目的与设计原则")
    para(doc, proto["protocol"]["principle"].strip())
    para(doc, "两种方法被固定在 config/analysis/protocol_v1.yaml 中，并由 tools/protocol_audit.py "
              "对代码常量与 redock YAML 做逐项审计；任何一侧单独改动都会被判为漂移并阻断发布。"
              "因此本报告的口径可长期复用、可复核、可追责。")

    heading(doc, "二、方法A：几何-接触双闸门（判定“是否复现晶体结合模式”）")
    table(doc, ["参数", "固定值", "含义"], [
        ["pose 池", A["pose_pool"], "全部输出 pose 参与挑选，禁止 top-N 截断"],
        ["挑选口径", A["pose_select"], "按糖环核心 RMSD 挑，并在同一 pose 上计接触回收"],
        ["受体处理", A["receptor"], "受体不叠合，RMSD 为原位 RMSD"],
        ["核心原子", "、".join(A["core_atoms"]), "吡喃环 5C + 环氧 O5，按残基名+原子名刚性配对"],
        ["核心 RMSD 阈值", f"≤{A['core_rmsd_max_A']} Å", "闸门 1（主判据）"],
        ["全原子 RMSD", A["allatom_rmsd"], "照实报告，不参与判定"],
        ["配体自身叠合", A["ligand_self_alignment"], "会消去整体位移，RMSD 退化为 0.1–0.4 Å，无判别力"],
        ["接触阈值", f"≤{A['contact_cutoff_A']} Å", "重原子距离"],
        ["接触回收阈值", f"≥{A['contact_recovery_min']}", "闸门 2：晶体接触集被 pose 覆盖的比例"],
        ["盒 padding", f"{A['box']['default_padding_A']} Å（集成 {A['box']['ensemble_paddings_A']}）",
         "默认 8 Å；4 Å 作为可枚举配置维度参与集成"],
    ], widths=[3.6, 5.0, 8.2])

    heading(doc, "三、方法B：打分-能量一致性（判定“打分函数是否认可该结合模式”）")
    table(doc, ["参数", "固定值", "含义"], [
        ["打分引擎", B["engine"], "CHI 加权的糖专用打分，单位 kcal/mol"],
        ["选 pose 口径", B["selection"], "打分最优 pose（独立于方法A，构成对照口径）"],
        ["能量等价阈值", "ΔE ≤ 1.5 kcal/mol", "ΔE = 选中 pose 打分 − 打分最优打分"],
        ["跨糖型规则", B["cross_glycan_rule"], "A/B/H/LeY 四糖型横向比较"],
        ["使用限制", "仅限同一体系内相对排序", "含分子间 CHI 项，绝对值不与实验自由能对齐"],
    ], widths=[3.6, 5.0, 8.2])

    heading(doc, "四、交叉核验象限规则")
    q = proto["cross_validation"]["quadrant"]
    table(doc, ["象限", "判定条件与含义"], [
        ["Q1 一致", q["Q1_agree"]],
        ["Q2 仅几何", q["Q2_geom_only"]],
        ["Q3 打分无判别力", q["Q3_score_blind"]],
        ["Q4 双重否证", q["Q4_double_fail"]],
    ], widths=[3.6, 13.2])
    para(doc, proto["cross_validation"]["corroboration"].strip(), size=9.5)

    heading(doc, "五、结果：逐实例双方法数值与象限归属")
    rows = []
    for r in cm["instances"]:
        rows.append([
            r["instance"], f"{r['box_padding_A']}", f"{r['A_core_rmsd']:.2f}",
            f"{r['A_allatom_rmsd']}", f"{r['A_contact_recovery']} ({r['A_contact']})",
            "过" if r["A_pass"] else "未过",
            f"#{r['B_top1_pose']} ({r['B_top1_score']})",
            f"#{r['A_selected_pose']} ({r['B_selected_score']})",
            f"{r['B_delta_E']}", f"{r['B_rho']}", r["quadrant"],
        ])
    table(doc, ["实例", "盒\npadding", "核心\nRMSD", "全原子\nRMSD", "接触\n回收", "A\n判定",
                "打分第一\n(分值)", "A选中pose\n(分值)", "ΔE", "ρ",
                "象限"], rows, widths=[1.7, 1.3, 1.3, 1.3, 1.7, 1.0, 2.3, 2.3, 1.1, 1.1, 2.3])
    para(doc, f"Q1（双方法一致，可作为结合模式结论）：{cm['n_Q1']}/{cm['n_instances']}；"
              f"Q3（打分无判别力）：{sum(1 for r in cm['instances'] if r['quadrant'].startswith('Q3'))}/"
              f"{cm['n_instances']}。其余象限本次未出现。", space_after=10)

    figure(doc, ana / "figures" / "cross_method_quadrant.png",
           "图1　方法A × 方法B 交叉核验象限图：横轴为糖环核心原位 RMSD（阈值 2.0 Å），"
           "纵轴为选中 pose 相对打分最优的 ΔE（阈值 1.5 kcal/mol），颜色即象限归属。")
    figure(doc, ana / "figures" / "redock_structural_overview_padbest.png",
           "图2　逐实例结构叠加（每实例取最优盒 padding）：蓝=晶体现糖环骨架，橙=核心 RMSD 最优 pose，"
           "绿=位点残基 Cα，灰=受体 Cα；灰线为同名核心原子位移。表内数值与图1同源。")
    figure(doc, ana / "figures" / "redock_threeway_ensemble.png",
           "图3　打分排序与几何精度系统性错位：每行一个实例，三列分别为晶体构象、打分第一（top-1）与"
           "几何最优（全部 pose）。4DRV 的 top-1 核心 RMSD 为 6.20 Å，而几何最优仅 1.68 Å，"
           "说明“打分最优”不等于“晶体构象”。")
    figure(doc, ana / "figures" / "redock_box_padding_compare.png",
           "图4　盒 padding 8 Å→4 Å 对照：细蓝框为对接盒边界。6K2N-G 盒收紧后核心 RMSD 5.95→1.02 Å；"
           "4DRV 收紧后接触回收 0.857→0.714，说明 padding 是有效但方向按实例不同的搜索空间杠杆。")

    heading(doc, "六、前期拟开展分析登记")
    table(doc, ["编号", "分析项", "状态", "依据/前置条件"],
          [[p["id"], p["item"], p["status"],
            (p.get("evidence") or p.get("precondition") or "")] for p in proto["planned_analyses"]],
          widths=[1.4, 5.6, 1.6, 8.2], size=8.2)

    heading(doc, "七、已知限制")
    para(doc, "1. 受体固定刚性：方法A只能证明“该构象能否在刚体位点内被复现”，不能判定侧链重排后的结合能力；"
              "4DS0 与 5CB7 的核心 RMSD 稳定在 3.8–4.2 Å，且三种 seed、两种盒长均复现同一量级，"
              "指向刚性受体/打分模型的口径限制而非搜索不足。")
    para(doc, "2. 方法B的 ΔE 只回答“能量是否等价”：5CB7 的 ΔE 仅 0.1 kcal/mol、ρ=0.02，"
              "表示打分函数对该位点几乎无判别力，此时不得以“打分靠前”替代几何判据。")
    para(doc, "3. site_3b 残基集仍为 provisional（167/172/174/184/185/209/212），"
              "待按 6K2O 或 P[8]-Le b 复合物 ≤4 Å 接触指纹重算后再冻结。")
    para(doc, "4. 跨糖型分支（A/B/H/LeY 结合能比较）目前只有 P[9]（3 核心突变）的试点数据"
              "（A −4.34、B −4.22、H −4.58、LeY −4.67 kcal/mol），尚未在五实例上系统化。")

    heading(doc, "八、长期使用方式（复现命令）")
    for line in [
        "# 1) 协议自检：协议 vs 代码常量 vs redock YAML 是否一致",
        "python tools/protocol_audit.py",
        "# 2) 逐实例跑（CI 或本地），不同 padding 各跑一次",
        "python tools/run_redock_ci.ps1 -Action run -BoxPadding 8",
        "python tools/run_redock_ci.ps1 -Action run -BoxPadding 4",
        "# 3) 按实例择优集成（可追溯 ensemble_source）",
        "python tools/ensemble_redock_runs.py --run \"pad8=<dir8>\" --run \"pad4=<dir4>\" --output output/ensemble",
        "# 4) 双方法交叉核验 + 报告",
        "python tools/cross_method_analysis.py --input output/ensemble --output analysis",
        "python tools/build_analysis_report.py --analysis analysis",
    ]:
        para(doc, line, size=9, mono=True, space_after=2)

    heading(doc, "附录：协议-代码一致性审计")
    if audit:
        para(doc, f"审计版本 v{audit['protocol_version']}：{audit['n_checks'] - audit['n_drift']}/"
                  f"{audit['n_checks']} 项一致，漂移 {audit['n_drift']} 项。", space_after=4)
        drift_rows = [[c["item"], f"{c['protocol']}", f"{c['code']}", c["source"]]
                      for c in audit["checks"] if not c["ok"]] or [["无", "—", "—", "—"]]
        table(doc, ["检查项", "协议值", "实际值", "来源"], drift_rows, widths=[4.6, 4.2, 4.6, 3.4], size=8.2)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out))
    print(f"[report] wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
