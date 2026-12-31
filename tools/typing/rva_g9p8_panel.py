# -*- coding: utf-8 -*-
"""轮状 11 节段层：G9P[8] 单基因型面板重跑（可行性定量核查）

背景：v1 的 11 节段层是「长记录池」整体出数（N=7–23），型别混合、只能描述性。
本脚本按用户要求改「单基因型面板」路线：
1) 长记录（全基因组/未标注、nt>=600）先做参考锚定的 11 节段归属（与 v1 同一套闸门）；
2) 对归属出 seg9(VP7) 的片段，用仓库公开 VP7 参考（G1/G3/G8/G9，config/ref/ref_fasta）
   做 G 型判定（一致率>=0.85，取最高者）；对 seg4(VP4) 的片段，用 P[8] VP4 参考判 P[8]；
3) 取 G=G9 且 P=P[8] 的子集，逐节段算熵，报告 N 与可信列数。
结论口径：N<30 一律「仅描述性」；若 N 过小则如实记「单基因型面板不可用」。
输出：refs/rva_g9p8_calls.csv、refs/rva_g9p8_segment_summary.csv、refs/entropy_site_rva_g9p8.csv
"""
import csv
import json
import os
import re
import sys
from collections import Counter, defaultdict

import pandas as pd
from Bio.Align import PairwiseAligner

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import epitope_entropy as ee

OUT = os.path.join(HERE, "refs")
NMIN_LAYER, COV_MIN, COL_MIN = 30, 0.6, 40
PUBREF = os.environ.get("HBGA_PUBREF", r"C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\config\ref\ref_fasta")

GENE_SEG = {"VP1": 1, "VP2": 2, "VP3": 3, "VP4": 4, "NSP1": 5, "VP6": 6,
            "NSP3": 7, "NSP2": 8, "VP7": 9, "NSP4": 10, "NSP5": 11, "NSP6": 11}
SIZE = {1: (3200, 3350), 2: (2600, 2800), 3: (2500, 2700), 4: (2300, 2400),
        5: (1500, 1650), 6: (1300, 1400), 7: (1000, 1100), 8: (1000, 1100),
        9: (950, 1100), 10: (700, 800), 11: (600, 700)}

recs = ee.read_fasta(os.path.join(OUT, "ncbi_rva_genomes.fasta"))
recs += ee.read_fasta(os.path.join(OUT, "ncbi_refs.fasta"))
recs += ee.read_fasta(ee.VP7_REF)
panel = {}
for d, sq in recs:
    m = re.search(r"segment: (\d+)", d)
    seg = int(m.group(1)) if m else None
    if seg is None:
        g = re.search(r"\b(VP\d|NSP\d)\b", d)
        seg = GENE_SEG.get(g.group(1)) if g else None
    if seg is None:
        continue
    if not ('complete cds' in d or 'complete sequence' in d or 'complete genome' in d):
        continue
    lo, hi = SIZE[seg]
    if not (lo <= len(sq) <= hi):
        continue
    gene = re.search(r"\b(VP\d|NSP\d)\b", d).group(1) if re.search(r"\b(VP\d|NSP\d)\b", d) else f"seg{seg}"
    if seg not in panel or len(sq) > len(panel[seg][1]):
        panel[seg] = (d.split()[0], sq, gene)
aa_panel = {k: ee.best_cds(v[1]).replace('*', '') for k, v in panel.items()}
print("参考面板：", {k: (panel[k][2], len(panel[k][1])) for k in sorted(panel)}, flush=True)

# G 型公开参考（仓库内 4 条）
GREF = {}
if os.path.isdir(PUBREF):
    for f in sorted(os.listdir(PUBREF)):
        if f.startswith("VP7_ref_") and f.endswith(".fasta"):
            gt = f.replace("VP7_ref_", "").replace(".fasta", "").split("_")[0]
            GREF[gt] = ee.read_fasta(os.path.join(PUBREF, f))[0][1].replace("*", "").upper()
print("G 型公开参考：", {k: len(v) for k, v in GREF.items()}, flush=True)

# P[8] VP4 参考
p8acc, p8aa = None, ""
for d, sq in ee.read_fasta(os.path.join(OUT, "ncbi_refs.fasta")):
    if 'P[8]' in d[:400] and 'VP4' in d[:400]:
        aa = ee.best_cds(sq).replace('*', '')
        if len(aa) > len(p8aa):
            p8acc, p8aa = d.split()[0], aa
print("P[8] VP4 参考", p8acc, len(p8aa), flush=True)

NT = PairwiseAligner()
NT.mode = 'local'
NT.match_score = 2
NT.mismatch_score = -3
NT.open_gap_score = -8
NT.extend_gap_score = -1


def nt_align(rnt, nt):
    try:
        al = NT.align(rnt, nt)[0]
    except IndexError:
        return None
    a1, a2 = al.aligned
    nts = sum(x[1] - x[0] for x in a1)
    qlen = sum(x[1] - x[0] for x in a2)
    if nts == 0:
        return None
    s1 = "".join(rnt[i:j] for i, j in a1)
    s2 = "".join(nt[i:j] for i, j in a2)
    same = sum(1 for x, y in zip(s1, s2) if x == y and x != '-' and y != '-')
    denom = sum(1 for x, y in zip(s1, s2) if x != '-' and y != '-')
    ident = same / denom if denom else 0
    return (ident, qlen / len(nt), nts / len(rnt), qlen)


def assign_one(nt, depth=0):
    best = None
    for seg, (acc, rnt, gene) in panel.items():
        r = nt_align(rnt, nt)
        if not r:
            continue
        ident, covq, covr, qlen = r
        if ident < 0.85:
            continue
        s = covq * ident
        if best is None or s > best[2]:
            best = (seg, ident, s, covq)
    if best and best[3] >= 0.9:
        return [(best[0], nt)]
    if depth >= 2 or len(nt) < 500:
        return []
    mid = len(nt) // 2
    left, right = assign_one(nt[:mid], depth + 1), assign_one(nt[mid:], depth + 1)
    if left and right:
        return left + right
    return left or right or []


def call_g(sub):
    """用公开 VP7 G 型参考判 G；返回 (型别, 一致率)"""
    best = (None, 0.0)
    for gt, refaa in GREF.items():
        mm = None
        for q in ee.frames6(sub):
            m = ee.map_to_ref(refaa, q)
            if mm is None or len(m) > len(mm):
                mm = m
        if not mm or len(mm) < 150:
            continue
        idn = sum(1 for p, a in mm.items() if refaa[p] == a) / len(mm)
        if idn > best[1]:
            best = (gt, idn)
    return best if best[1] >= 0.85 else (None, best[1])


def call_p8(sub):
    """判是否 P[8]；返回 (标签, 一致率)"""
    mm = None
    for q in ee.frames6(sub):
        m = ee.map_to_ref(p8aa[:247], q)
        if mm is None or len(m) > len(mm):
            mm = m
    if not mm or len(mm) < 90:
        return ("未判定", 0.0)
    idn = sum(1 for p, a in mm.items() if p8aa[:247][p] == a) / len(mm)
    return (("P[8]" if idn >= 0.85 else "非P[8]"), idn)


master = json.load(open(os.path.join(HERE, "master.json"), encoding="utf-8"))
todo = [(sid, v["seq"]) for sid, v in master.items()
        if v["virus"] == "轮状病毒" and v["segment"] in ("全基因组", "未标注") and v["length"] >= 600]
print("长记录", len(todo), flush=True)

_EXC = os.environ.get("ENTROPY_EXCLUDE_CSV")
if _EXC and os.path.exists(_EXC):
    _bad = {(r["province"].strip(), r["sample_id"].strip())
            for r in csv.DictReader(open(_EXC, encoding="utf-8-sig"))}
    _n0 = len(todo)
    todo = [t for t in todo
            if (master[t[0]]["prov"], master[t[0]]["sample"]) not in _bad]
    print("按隔离清单剔除", _n0 - len(todo), "条；剩余", len(todo), flush=True)

calls, maps = [], defaultdict(list)
for sid, nt in todo:
    parts = assign_one(nt)
    segs = [s for s, _ in parts]
    g = p = None
    gc = pc = 0.0
    for s, sub in parts:
        if s == 9 and len(sub) >= 700:
            g, gc = call_g(sub)
        if s == 4 and len(sub) >= 1000:
            p, pc = call_p8(sub)
    calls.append(dict(id=sid, 节段="+".join(map(str, segs)) if segs else "未归属",
                      G=g or "未判定", G一致率=round(gc, 3),
                      P=p or "未判定", P一致率=round(pc, 3),
                      G9P8=(g == "G9" and p == "P[8]")))
    if g == "G9" and p == "P[8]":
        for s, sub in parts:
            if len(sub) < 500:
                continue
            refaa = aa_panel[s]
            bm = None
            for q in ee.frames6(sub):
                mm = ee.map_to_ref(refaa, q)
                if len(mm) < 30:
                    continue
                idn = sum(1 for pp, a in mm.items() if refaa[pp] == a) / len(mm)
                if idn >= 0.85 and (bm is None or len(mm) > len(bm)):
                    bm = mm
            if bm:
                maps[s].append(bm)

cdf = pd.DataFrame(calls)
cdf.to_csv(os.path.join(OUT, "rva_g9p8_calls.csv"), index=False, encoding="utf-8-sig")
print("节段组合分布（前 10）：", cdf["节段"].value_counts().head(10).to_dict(), flush=True)
print("G 判定分布：", cdf["G"].value_counts().to_dict(), flush=True)
print("P 判定分布：", cdf["P"].value_counts().to_dict(), flush=True)
print("G9P[8] 子集：", int(cdf["G9P8"].sum()), flush=True)

srows, site_rows = [], []
for s in sorted(maps):
    ms = maps[s]
    n = len(ms)
    refaa = aa_panel[s]
    pm = defaultdict(Counter)
    for m in ms:
        for p, a in m.items():
            pm[p + 1][a] += 1
    good = []
    for pos in range(1, len(refaa) + 1):
        c = pm.get(pos, Counter())
        tot = sum(c.values())
        if tot < min(COL_MIN, n):
            continue
        r = dict(节段=f"seg{s}", 基因=panel[s][2], 层级N=n, 位点=pos, 参考aa=refaa[pos - 1],
                 共识aa=c.most_common(1)[0][0], 列N=tot, 覆盖占比=round(tot / n, 3),
                 可信=("是" if tot >= COV_MIN * n else "否"), 熵H=round(ee.entropy(c, tot), 3))
        site_rows.append(r)
        if r["可信"] == "是":
            good.append(r["熵H"])
    srows.append(dict(节段=f"seg{s}", 基因=panel[s][2], N=n, 可信列数=len(good),
                      AA长度=len(refaa), 覆盖比例=round(len(good) / len(refaa), 3),
                      均熵=round(sum(good) / len(good), 3) if good else "NA",
                      说明=("可用" if n >= NMIN_LAYER else "N<30，仅描述性；单基因型面板不可用")))
    print(f"seg{s}/{panel[s][2]}: N={n} 列={len(good)} 均熵={srows[-1]['均熵']}", flush=True)

pd.DataFrame(srows).to_csv(os.path.join(OUT, "rva_g9p8_segment_summary.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(site_rows).to_csv(os.path.join(OUT, "entropy_site_rva_g9p8.csv"), index=False, encoding="utf-8-sig")
print("完成")
