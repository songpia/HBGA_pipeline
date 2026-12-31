# -*- coding: utf-8 -*-
"""札如 / 星状 重点区域熵层（v2）
   修正：札如 VP1 是 ORF1 多聚蛋白的 C 端切割产物（非独立 ORF2；ORF2 编码 VP2），
        因此以 ORF1 多聚蛋白为坐标，分别取 RdRp 基序区与 VP1 P 区两个重点窗口。
   星状：ORF1a / ORF1b / 衣壳（ORF2）分别建层，衣壳取 C 端 45% 作表面（刺突）区。
"""
import csv
import json
import os
import sys
from collections import Counter, defaultdict

import epitope_entropy as ee
from Bio.Seq import Seq

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("ENTROPY_DATA_DIR", HERE)   # 私有数据目录，不入库
REF = os.path.join(DATA, "refs")


def gb_records(path):
    out, acc, seq, feats, in_origin = [], None, [], [], False
    for line in open(path, encoding="utf-8"):
        if line.startswith("LOCUS"):
            if acc:
                out.append((acc, "".join(seq), feats))
            acc, seq, feats, in_origin = line.split()[1], [], [], False
        elif line.startswith("ORIGIN"):
            in_origin = True
        elif line.startswith("//"):
            in_origin = False
        elif in_origin:
            seq.append("".join(c for c in line.rstrip() if c.isalpha()))
    if acc:
        out.append((acc, "".join(seq), feats))
    return out


genome = {}
for acc, s, _ in gb_records(os.path.join(REF, "sapastro_refs.gb")):
    genome[acc.split(".")[0]] = s.upper()
SA, AS = genome["NC_006554"], genome["NC_001943"]

prot = {
    ("札如", "ORF1poly"): str(Seq(SA[12:6858]).translate()),
    ("星状", "ORF1a"): str(Seq(AS[85:2845]).translate()),
    ("星状", "ORF1b"): str(Seq(AS[2844:4380]).translate()),
    ("星状", "衣壳"): str(Seq(AS[4372:6733]).translate()),
}
L = {k: len(v.rstrip("*")) for k, v in prot.items()}
print("参考蛋白长度（去终止子）：", L)

# 重点区域窗口（provisional，0-based，半开区间）
def windows(kind, orf):
    n = L[(kind, orf)]
    if (kind, orf) == ("札如", "ORF1poly"):
        vp1_start = n - 530                      # VP1（衣壳）约 530 aa，位于多聚蛋白 C 端
        return [(f"RdRp基序区(aa1200–1450)", 1199, min(1450, vp1_start)),
                (f"VP1_P区(aa{vp1_start+320}–{n})", min(vp1_start + 320, n - 1), n)]
    if (kind, orf) == ("星状", "衣壳"):
        return [(f"衣壳表面区(aa{int(n*0.55)+1}–{n})", int(n * 0.55), n)]
    return [("全蛋白", 0, n)]


d = json.load(open(os.path.join(DATA, "master.json"), encoding="utf-8"))

# 隔离清单（外源参考误入）：列 province,sample_id；未设 ENTROPY_EXCLUDE_CSV 则不过滤
_EXC = os.environ.get("ENTROPY_EXCLUDE_CSV")
_bad, _nev = set(), 0
if _EXC:
    from pandas import read_csv
    _df = read_csv(_EXC, encoding="utf-8-sig")
    _bad = {(str(a).strip(), str(b).strip()) for a, b in zip(_df["province"], _df["sample_id"])}

todo, skipped = [], Counter()
for k, v in d.items():
    virus = v.get("virus", "")
    if virus not in ("札如病毒", "星状病毒"):
        continue
    nt = (v.get("seq") or "").upper()
    if _bad and (v.get("prov", ""), str(v.get("sample", "")).strip()) in _bad:
        _nev += 1
        continue
    if len(nt) < 400:
        skipped[virus] += 1
        continue
    todo.append((k, "札如" if virus == "札如病毒" else "星状", nt, v.get("segment", "")))

MIN_ID = 0.85
maps, assign = defaultdict(list), []
for sid, kind, nt, seg in todo:
    best = None
    for (kk, orf), raa in prot.items():
        if kk != kind:
            continue
        bm = None
        for q in ee.frames6(nt):
            mm = ee.map_to_ref(raa, q)
            if len(mm) < 60:
                continue
            idn = sum(1 for p, a in mm.items() if raa[p] == a) / len(mm)
            if idn < MIN_ID:
                continue
            if bm is None or len(mm) > len(bm):
                bm = (mm, idn)
        if bm:
            maps[(kk, orf)].append(bm[0])
            if best is None or len(bm[0]) > best[1]:
                best = (orf, len(bm[0]), bm[1])
    assign.append(dict(id=sid, 病原=kind, 原始节段=seg, 归属ORF=(best[0] if best else "未归属"),
                       aa列=(best[1] if best else 0), 一致率=(round(best[2], 3) if best else "NA")))

with open(os.path.join(REF, "sapastro_orf_assignment.csv"), "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["id", "病原", "原始节段", "归属ORF", "aa列", "一致率"])
    w.writeheader(); w.writerows(assign)
if _EXC:
    print(f"按隔离清单剔除 {_nev} 条；剩余 {len(todo)} 条")
print("归属统计：", Counter((a["病原"], a["归属ORF"]) for a in assign))

summary, site_rows = [], []
for (kk, orf), ml in maps.items():
    n = len(ml)
    cols = defaultdict(Counter)
    for m in ml:
        for p, a in m.items():
            cols[p][a] += 1
    raa = prot[(kk, orf)]
    need = min(40, n)
    keep = sorted(p for p, c in cols.items() if sum(c.values()) >= need and sum(c.values()) / n >= 0.6)
    if not keep:
        summary.append(dict(层=f"{kk}_{orf}", N=n, 可信列数=0, 均熵="NA", 说明="列覆盖不足"))
        continue
    ent = {p: ee.entropy(cols[p], sum(cols[p].values())) for p in keep}
    span = f"{keep[0]+1}–{keep[-1]+1}"
    summary.append(dict(层=f"{kk}_{orf}", N=n, 可信列数=len(keep), 均熵=round(sum(ent.values()) / len(ent), 3),
                        说明=f"可信列覆盖参考 aa {span}（{len(keep)}/{L[(kk,orf)]}）"))
    for name, rs, re_ in windows(kk, orf):
        inside = [ent[p] for p in keep if rs <= p < re_]
        outside = [ent[p] for p in keep if not (rs <= p < re_)]
        if len(inside) >= 8 and len(outside) >= 8:
            obs, pv = ee.permp(inside, outside, iters=2000)
            note = (f"区内 {len(inside)} 列均熵 {sum(inside)/len(inside):.3f}；"
                    f"其余 {len(outside)} 列 {sum(outside)/len(outside):.3f}；差 {obs:+.3f}；p={pv:.3f}")
        else:
            obs, pv, note = None, None, f"区内 {len(inside)} 列 / 其余 {len(outside)} 列，样本不足不做检验"
        summary.append(dict(层=f"{kk}_{orf}::{name}", N=n, 可信列数=len(keep),
                            均熵=round(sum(inside) / len(inside), 3) if inside else "NA", 说明=note))
        for p in keep:
            site_rows.append(dict(层=f"{kk}_{orf}::{name}", 参考位点=p + 1, 参考aa=raa[p],
                                  区内=("是" if rs <= p < re_ else "否"),
                                  列N=sum(cols[p].values()), 熵=round(ent[p], 4),
                                  主要aa=cols[p].most_common(3)))

for f, rows, flds in [("entropy_summary_sapastro.csv", summary, ["层", "N", "可信列数", "均熵", "说明"]),
                      ("entropy_site_sapastro.csv", site_rows,
                       ["层", "参考位点", "参考aa", "区内", "列N", "熵", "主要aa"])]:
    with open(os.path.join(REF, f), "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=flds)
        w.writeheader(); w.writerows(rows)

print("\n层\tN\t可信列\t均熵\t说明")
for s in summary:
    print(f'{s["层"]}\t{s["N"]}\t{s["可信列数"]}\t{s["均熵"]}\t{s["说明"]}')
