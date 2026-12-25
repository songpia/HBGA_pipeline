# -*- coding: utf-8 -*-
"""在协议中登记「型别自有模板优先」规则，并更新 P10 状态。"""
from pathlib import Path
import sys

p = Path(sys.argv[1] if len(sys.argv) > 1 else "config/analysis/protocol_v1.yaml")
t = p.read_text(encoding="utf-8")

anchor = "      numbering: \"报告必须声明残基编号体系"
if anchor not in t:
    raise SystemExit("anchor missing: numbering")
add = (
    "      template_policy: >\n"
    "        模板选择优先级（v1.3.1）：① 型别自有复合物优先（P[9]→5CB7；P[14]→4DRV / 4DS0）；\n"
    "        ② 自有结构缺失时，才可借同支系近缘型别；③ 跨支系借用（如借 P[8] 6K2O）必须在正文声明，\n"
    "        且必须用该型别自有晶体做一次方法 A 几何对照；④ 借用的位点定义不得沿用出借方残基集\n"
    "        （P[8] 的 site 2 残基 W81/L167/YGGR169-172/W174/T184/T185/R209/E212/N216\n"
    "        与 P[9]/P[14] 的 site 1 残基 R101/I144/L146/Y155/S187/Y188/Y189/L190 为不同位点）。\n"
)
t = t.replace(anchor, add + anchor, 1)

old_p10 = (
    "  - id: P10\n"
    "    item: P[9]/P[14] 核心残基借用 P[8](6K2O) 模板的合法性重核\n"
    "    status: pending\n"
    "    precondition: \"需该型别自有复合物接触指纹；未重核前 C 层结论只能作假说级别表述\""
)
new_p10 = (
    "  - id: P10\n"
    "    item: P[9]/P[14] 核心残基借用 P[8](6K2O) 模板的合法性重核\n"
    "    status: ready_to_verify\n"
    "    evidence: >\n"
    "      P[9] 自有复合物 5CB7（K8 + A 三糖）、P[14] 自有复合物 4DRV（A 三糖）/ 4DS0（A 四糖）均已发表，\n"
    "      且三者正是方法 A/B 的重对接验证实例，接触指纹可直接取用；\n"
    "      文献位点归属：P[9] 为 site 1（R101/I144/L146/Y155/S187/Y188/Y189/L190/T191），\n"
    "      P[14] 为 site 1（缺 T191），P[8]/P[4]/P[6]/P[19] 为 site 2。\n"
    "    precondition: \"需以 5CB7 / 4DRV / 4DS0 的 ≤4 Å 接触集重算 P[9]/P[14] 的落点突变归属；\n"
    "      完成前 A174S/S185T/I209M 只能表述为「可能与口袋构象有关」，不得表述为「直接削弱 A 型结合」\""
)
if old_p10 not in t:
    raise SystemExit("anchor missing: P10")
t = t.replace(old_p10, new_p10, 1)

t = t.replace('  version: "1.3.0"', '  version: "1.3.1"', 1)
p.write_text(t, encoding="utf-8")
print("[protocol] ->", p, "v1.3.1")
