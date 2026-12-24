# -*- coding: utf-8 -*-
"""reporter.py —— 单样本-单 HBGA markdown 报告 + 证据等级标记 + 局限性声明。"""
import os
from pathlib import Path
from common import LIMITATION_TEXT, EVIDENCE_LEVELS, EVIDENCE_DESC, REJECT_VP5


def final_evidence(decision, model_result, pocket_result, dock_result):
    """pose 校验后最终证据等级（A/B/C/NA）。"""
    if not decision.get("run_glycan_docking"):
        return EVIDENCE_LEVELS["NA"]
    mol = model_result.get("molprobity_score")
    cj = pocket_result.get("core_jaccard") or 0
    conf = dock_result.get("pose_confidence")
    if conf == "LOW_CONFIDENCE_POSE":
        return EVIDENCE_LEVELS["C"]
    if mol is not None and mol <= 2.0 and cj >= 0.7:
        return EVIDENCE_LEVELS["A"]
    if mol is not None and mol <= 2.5 and cj >= 0.6:
        return EVIDENCE_LEVELS["B"]
    return EVIDENCE_LEVELS["C"]


def _fmt_score(v):
    """打分统一 1 位小数；None → —。"""
    if v is None:
        return "—"
    try:
        return f"{float(v):.1f}"
    except (TypeError, ValueError):
        return str(v)


def _mut_lines(muts):
    """变异位点 markdown 行。"""
    if not muts:
        return "  无变异"
    rows = []
    for m in muts:
        tag = []
        if m.get("label_inconsistent"):
            tag.append("标签不一致（参考株与结构模板不同源）")
        if m["in_core"]:
            tag.append("核心口袋")
        if m["is_reported_functional"]:
            tag.append("文献功能位点")
        rows.append(f"- {m['label']} {'（' + '、'.join(tag) + '）' if tag else ''}")
    return "\n".join(rows)


def render_section(sample, glycan_type, decision, model_result, pocket_result,
                   dock_result, interactions, fig_paths):
    """渲染单个（样本-糖）报告段。"""
    L = []
    L.append(f"## HBGA 糖型：{glycan_type}-HBGA")
    L.append("")
    L.append(f"- 结合打分：{_fmt_score(dock_result.get('binding_score'))}（{dock_result.get('binding_score_type') or '未计算'}）")
    L.append(f"- delta_score：{dock_result.get('delta_score') or '—'}")
    L.append(f"- pose 可信度：{dock_result.get('pose_confidence')}")
    L.append(f"- 岩藻糖-核心残基有效接触：{dock_result.get('fucose_contact')}")
    if dock_result.get("reason"):
        L.append(f"- 备注：{dock_result['reason']}")
    L.append("")
    if interactions:
        L.append("### 关键相互作用")
        L.append("")
        L.append("| 残基编号 | 残基类型 | 作用类型 | 距离(Å) |")
        L.append("|---|---|---|---|")
        for r in interactions:
            L.append(f"| {r['残基编号']} | {r['残基类型']} | {r['作用类型']} | {r['距离']} |")
    else:
        L.append("_无相互作用记录_")
    L.append("")
    fig = fig_paths.get("binding_detail", {}).get("png")
    if fig and os.path.exists(fig):
        L.append(f"![结合细节图]({os.path.relpath(fig, os.path.dirname(fig))})")
    return "\n".join(L)


def write_report(sample, decision, model_result, pocket_result, dock_records, fig_paths, cfg):
    """写单样本 report.md。dock_records: {glycan_type: (dock_result, interactions)}。"""
    outdir = os.path.join(cfg["output_root"], sample["sample_id"])
    os.makedirs(outdir, exist_ok=True)
    L = []
    L.append(f"# {sample['sample_id']} 结构-糖结合分析报告")
    L.append("")
    L.append(f"- 蛋白类型：{sample['protein_type']}")
    L.append(f"- 基因型：{sample['genotype']}")
    L.append(f"- P 型：{sample.get('p_type') or '—'}")
    L.append(f"- 参与糖分析结构域：{sample.get('active_domain')}")
    L.append("")
    L.append("## 序列与变异注释")
    L.append(f"- 变异数：{sample.get('n_mut', 0)}；落在核心口袋：{sample.get('mut_in_core', 0)}；文献功能位点：{sample.get('mut_is_reported', 0)}")
    L.append(_mut_lines(sample.get("mutations", [])))
    L.append("")
    L.append("## 结构质控")
    L.append(f"- MolProbity：{model_result.get('molprobity_score')}")
    L.append(f"- Ramachandran allowed：{model_result.get('rama_allowed')}%")
    L.append(f"- 结构来源：{model_result.get('source')}")
    if sample.get("expected_template"):
        L.append(f"- 预期同源模板（基因型基线）：{sample['expected_template']}")
    L.append("")
    L.append("## 口袋评估")
    L.append(f"- core_jaccard：{pocket_result.get('core_jaccard')}")
    L.append(f"- 口袋体积（代理）：{pocket_result.get('pocket_volume')}")
    L.append(f"- 口袋工具：{pocket_result.get('source')}")
    L.append("")
    L.append("## 准入判定")
    L.append(f"- 是否进入糖对接：{decision.get('run_glycan_docking')}")
    L.append(f"- 原因：{decision.get('reason')}")
    L.append("")
    if decision.get("p_type_warning"):
        L.append("> P 型感知拦截：")
        L.append(f"> {decision['p_type_warning']}")
        L.append("")

    if decision.get("run_glycan_docking"):
        L.append("## HBGA 糖结合分析")
        L.append("")
        for g, (dock, inter) in dock_records.items():
            ev = final_evidence(decision, model_result, pocket_result, dock)
            L.append(f"### {g}-HBGA —— 证据等级 {ev}")
            L.append("")
            L.append(render_section(sample, g, decision, model_result, pocket_result,
                                    dock, inter, fig_paths))
            L.append("")
    else:
        if sample.get("is_bypass"):
            L.append(f"## 说明：{REJECT_VP5}")
        else:
            L.append("## 说明：未通过准入判定，未执行糖结合分析")
        L.append("")

    L.append("## 局限性声明")
    L.append("")
    L.append(LIMITATION_TEXT)
    L.append("")

    report_path = os.path.join(outdir, "report.md")
    Path(report_path).write_text("\n".join(L), encoding="utf-8")
    return report_path


def append_publication(report_path, sample, pub, cfg):
    """向 report.md 追加可发表级组合图 + 解读。"""
    if not report_path or not os.path.exists(report_path):
        report_path = os.path.join(cfg["output_root"], sample["sample_id"], "report.md")
    outdir = os.path.dirname(report_path)
    combined = pub.get("combined")
    interp = pub.get("interpretation", "")
    L = ["", "## 可发表级组合图与解读", ""]
    if combined and os.path.exists(combined):
        L.append("![结构-糖结合组合图](%s)" % os.path.relpath(combined, outdir))
        L.append("")
    if interp:
        L.append(interp)
        L.append("")
    with open(report_path, "a", encoding="utf-8") as f:
        f.write("\n".join(L))
    return report_path
