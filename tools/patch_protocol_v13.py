# -*- coding: utf-8 -*-
"""把协议从 v1.2.0 升到 v1.3.0：引擎隔离、低置信禁止排序、P12 两报告交叉核对。"""
from pathlib import Path
import sys

p = Path(sys.argv[1] if len(sys.argv) > 1 else "config/analysis/protocol_v1.yaml")
t = p.read_text(encoding="utf-8")

rep = [
    ("# 糖-受体结合分析固定协议 v1.2（2026-12-25 冻结）",
     "# 糖-受体结合分析固定协议 v1.3（2026-12-25 冻结）"),
    ('  version: "1.2.0"', '  version: "1.3.0"'),
    ("      delta_delta_g: \"以高置信的同糖型结果为基准计算 ΔΔG；经验换算 1.4 kcal/mol ≈ 10 倍亲和力\"",
     "      delta_delta_g: \"以高置信的同糖型结果为基准计算 ΔΔG；经验换算 1.4 kcal/mol ≈ 10 倍亲和力\"\n"
     "      low_confidence_ranking: \"LOW_CONFIDENCE 糖型不得参与糖型偏好排序，只能作趋势性提示；排序只在 CONFIDENT 糖型之间进行（v1.3 强制）\"\n"
     "      preference_threshold_kcal_mol: 1.0   # 高置信糖型内部极差 < 本阈值 → 判定\"不构成糖型偏好\"\n"
     "      preference_rule: \"同株 CONFIDENT 糖型内部打分极差 < 1.0 kcal/mol 时，判为无糖型偏好；不得表述为'偏好某糖'\"\n"
     "      engine_exclusivity: \"方法 C 的 kcal/mol 仅在与 AutoDock Vina 1.2.7 同引擎的组内可比，禁止与 Vina-Carb 组数值相减或合并排名\""),
    ("  reporting: \"凡跨结构来源比较，必须注明结构来源（crystal vs modelled）与方法归属（A/B/C）\"",
     "  reporting: \"凡跨结构来源比较，必须注明结构来源（crystal vs modelled）与方法归属（A/B/C）\"\n"
     "  engine_isolation:\n"
     "    rule: >\n"
     "      方法 C 使用 AutoDock Vina 1.2.7，方法 A/B 使用 Vina-Carb 1.0（含 CHI 糖环项）。\n"
     "      两者对糖环构象、熵、去溶剂化的处理不同，kcal/mol 不在同一标尺上：禁止相减、禁止合并排名、禁止互为阈值依据。\n"
     "    reporting: \"报告中两组能量值必须分组呈现，并在表注写明引擎与版本\""),
    ("report:\n  sections:",
     "report:\n  sections:"),
    ("    - 前期分析登记与状态",
     "    - 两报告交叉核对（P12）\n    - 前期分析登记与状态"),
    ("    docx: analysis/糖结合分析方法报告_v2.docx",
     "    docx: analysis/糖结合分析方法报告_v3.docx"),
]

for a, b in rep:
    if a not in t:
        raise SystemExit("anchor missing: %s" % a[:40])
    t = t.replace(a, b, 1)

# 追加 P12 登记
p12 = (
    "  - id: P12\n"
    "    item: 两份材料（《序列-结构-糖结合章节报告》与方法报告）的交叉核对\n"
    "    status: done\n"
    "    evidence: >\n"
    "      核对四类冲突并登记处置：引擎不同（AutoDock Vina 1.2.7 vs Vina-Carb 1.0）→ 能量隔离；\n"
    "      结构来源不同（同源模型 vs 实验晶体）→ 几何判据只在晶体上给结论；\n"
    "      核心残基编号不同（6K2O 原编号 vs TRCE-CN site 集）→ 并列不下等同断言（并入 P09）；\n"
    "      低置信 pose 处理不同（章节按打分排序 vs 协议禁止排序）→ 按 v1.3 收敛修订。\n"
    "      结论：三株无糖型偏好、P[9] A 型减弱、打分排序不可作判据三项两报告一致支持。\n"
)
anchor = "\nreport:"
if anchor not in t:
    raise SystemExit("anchor missing: report")
t = t.replace(anchor, "\n" + p12 + anchor, 1)

p.write_text(t, encoding="utf-8")
print("[protocol] ->", p, "v1.3.0")
