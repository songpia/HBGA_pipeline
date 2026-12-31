# -*- coding: utf-8 -*-
"""轮状 11 节段层：参考锚定的节段归属 + 逐节段熵
- 参考面板：refs/ncbi_rva_genomes.fasta（含 segment: N 标注，每节段取最长 complete cds）
- 归属：记录 nt 对 11 节段参考 nt 做局部比对，取 覆盖×一致率 最优者（覆盖>=60%、一致率>=85%）
- 熵：在所属节段参考的 AA 坐标系里算逐位点熵
输出：entropy_site_rva_segments.csv、entropy_summary_rva_segments.csv、rva_segment_assignment.csv
"""
import json
import os
import re
import sys
from collections import Counter, defaultdict

import pandas as pd
from Bio.Align import PairwiseAligner

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("ENTROPY_DATA_DIR", HERE)   # 私有数据目录，不入库
sys.path.insert(0, HERE)
import epitope_entropy as ee

OUT = os.path.join(DATA, "refs")
NMIN_LAYER, COV_MIN, COL_MIN = 30, 0.6, 40

# ---------- 参考面板 ----------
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
print("参考面板：", {k: (v[2], len(v[1])) for k, v in sorted(panel.items())})
aa_panel = {k: ee.best_cds(v[1]).replace('*', '') for k, v in panel.items()}
print("AA 长度：", {k: len(v) for k, v in aa_panel.items()})

NT = PairwiseAligner()
NT.mode = 'local'
NT.match_score = 2
NT.mismatch_score = -3
NT.open_gap_score = -8
NT.extend_gap_score = -1

master = json.load(open(os.path.join(DATA, "master.json"), encoding="utf-8"))
todo = [(sid, v["seq"], v["year"], v["prov"]) for sid, v in master.items()
        if v["virus"] == "轮状病毒" and v["segment"] in ("全基因组", "未标注") and v["length"] >= 600]
print("待归属记录", len(todo))

_EXC = os.environ.get("ENTROPY_EXCLUDE_CSV")
if _EXC and os.path.exists(_EXC):
    import csv as _csv
    _bad = {(r["province"].strip(), r["sample_id"].strip())
            for r in _csv.DictReader(open(_EXC, encoding="utf-8-sig"))}
    _n0 = len(todo)
    todo = [t for t in todo
            if (master[t[0]]["prov"], master[t[0]]["sample"]) not in _bad]
    print("按隔离清单剔除", _n0 - len(todo), "条；剩余", len(todo), "条")

assign_rows, maps = [], defaultdict(list)


def nt_align(rnt, nt):
    """返回 (一致率, 查询覆盖, 参考覆盖, 最长查询片段长度)"""
    try:
        al = NT.align(rnt, nt)[0]
    except IndexError:
        return None
    a1, a2 = al.aligned
    nts = sum(x[1] - x[0] for x in a1)
    qlen = sum(x[1] - x[0] for x in a2)
    if nts == 0:
        return None
    # 直接数比对列上的相同碱基，避免用打分数被错配/缺口压低
    s1 = "".join(rnt[i:j] for i, j in a1)
    s2 = "".join(nt[i:j] for i, j in a2)
    same = sum(1 for x, y in zip(s1, s2) if x == y and x != '-' and y != '-')
    denom = sum(1 for x, y in zip(s1, s2) if x != '-' and y != '-')
    ident = same / denom if denom else 0
    return (ident, qlen / len(nt), nts / len(rnt), qlen)


def assign_one(nt, depth=0):
    """把一条记录归属到节段；覆盖不了整条时二分递归切分"""
    best, allcov = None, {}
    for seg, (acc, rnt, gene) in panel.items():
        r = nt_align(rnt, nt)
        if not r:
            continue
        ident, covq, covr, qlen = r
        allcov[seg] = (ident, covq)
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


for sid, nt, yr, prov in todo:
    parts = assign_one(nt)
    if not parts:
        assign_rows.append(dict(id=sid, 节段='未归属', 一致率='NA', 覆盖='NA', 切分='—'))
        continue
    tag = '+'.join(str(s) for s, _ in parts)
    note = '拼接体切分(%d段)' % len(parts) if len(parts) > 1 else '单节段'
    assign_rows.append(dict(id=sid, 节段='+'.join(f'seg{s}/{panel[s][2]}' for s, _ in parts),
                            一致率='NA', 覆盖=round(sum(len(p) for _, p in parts) / len(nt), 3), 切分=note))
    for seg, sub in parts:
        if len(sub) < 500:
            continue
        refaa = aa_panel[seg]
        bm = None
        for q in ee.frames6(sub):
            mm = ee.map_to_ref(refaa, q)
            if len(mm) < 30:
                continue
            idn = sum(1 for p, a in mm.items() if refaa[p] == a) / len(mm)
            if idn >= 0.85 and (bm is None or len(mm) > len(bm)):
                bm = mm
        if bm:
            maps[(seg, panel[seg][2])].append(bm)

adf = pd.DataFrame(assign_rows)
print(adf["节段"].value_counts().to_string())

site_rows, summ = [], []
for (seg, gene), ms in sorted(maps.items()):
    n = len(ms)
    refaa = aa_panel[seg]
    pm = defaultdict(Counter)
    for m in ms:
        for p, a in m.items():
            pm[p + 1][a] += 1
    out = []
    for pos in range(1, len(refaa) + 1):
        c = pm.get(pos, Counter())
        tot = sum(c.values())
        if tot < min(COL_MIN, n):
            continue
        out.append(dict(节段=f'seg{seg}', 基因=gene, 层级N=n, 位点=pos, 参考aa=refaa[pos - 1],
                        共识aa=c.most_common(1)[0][0], 列N=tot, 覆盖占比=round(tot / n, 3),
                        可信=('是' if tot >= COV_MIN * n else '否'),
                        熵H=round(ee.entropy(c, tot), 3)))
    good = [r['熵H'] for r in out if r['可信'] == '是']
    site_rows += out
    summ.append(dict(节段=f'seg{seg}', 基因=gene, N=n, 可信列数=len(good),
                     AA长度=len(refaa), 覆盖比例=round(len(good) / len(refaa), 3),
                     均熵=round(sum(good) / len(good), 3) if good else 'NA',
                     说明='' if n >= NMIN_LAYER else 'N<30，仅描述性'))
    print(f"seg{seg}/{gene}: N={n} 列={len(good)} 均熵={summ[-1]['均熵']}", flush=True)

pd.DataFrame(site_rows).to_csv(os.path.join(OUT, "entropy_site_rva_segments.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(summ).to_csv(os.path.join(OUT, "entropy_summary_rva_segments.csv"), index=False, encoding="utf-8-sig")
adf.to_csv(os.path.join(OUT, "rva_segment_assignment.csv"), index=False, encoding="utf-8-sig")
print("完成")
