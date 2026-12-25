# -*- coding: utf-8 -*-
"""协议 v1.3.2：登记 P10 位点归属实测结果（site_fingerprint）。"""
from pathlib import Path
import sys

p = Path(sys.argv[1] if len(sys.argv) > 1 else "config/analysis/protocol_v1.yaml")
t = p.read_text(encoding="utf-8")

old = "    status: ready_to_verify\n    evidence: >"
if old not in t:
    raise SystemExit("anchor missing: P10 status")
new = (
    "    status: verified_partial\n"
    "    evidence: >\n"
    "      tools/site_fingerprint.py 从晶体坐标直接计算 ≤4 Å 重原子接触集（analysis/site_fingerprint.json）：\n"
    "      5CB7 接触 R101/S187/Y188/Y189/L190/T191（文献 site 1 回收 6/9）；\n"
    "      4DRV 接触 R101/I144/R173/S187/Y188/Y189/L190/T191（6/8）；\n"
    "      4DS0 接触 R101/S187/Y188/Y189/L190/T191（5/8）；\n"
    "      三者最优编号偏移均为 0（保留原编号），位点归属全部为 site 1；\n"
    "      章节沿用的 9 残基集 154/155/172/174/184/185/209/212/216 在上述三个界面上命中 0/9；\n"
    "      6K2N-G/H 接触组成符合 site 2 化学特征，但编号相对文献位点整体偏移约 60 位，待 P09 对齐后判定。\n"
)
t = t.replace(old, new, 1)

old2 = "      完成前 A174S/S185T/I209M 只能表述为「可能与口袋构象有关」，不得表述为「直接削弱 A 型结合」"
new2 = ("      实测已确认 P[9]/P[14] 结合界面为 site 1，而 174/185/209 属 site 2 区段；\n"
        "      A174S/S185T/I209M 与 P[9] 真实界面的对应关系仍须按 VP8* 序列比对建立编号对照（并入 P09），\n"
        "      在此之前只能表述为「位于 P[8] 参考位点区」，不得表述为「直接削弱 A 型结合」")
if old2 in t:
    t = t.replace(old2, new2, 1)

t = t.replace('  version: "1.3.1"', '  version: "1.3.2"', 1)
p.write_text(t, encoding="utf-8")
print("[protocol] ->", p, "v1.3.2")
