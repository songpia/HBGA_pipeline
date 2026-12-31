# -*- coding: utf-8 -*-
"""诺如全基因组层：同株 ORF1（非结构多蛋白）与 VP1（衣壳）逐位点熵对比
数据：master.json 中 诺如 全基因组 ≥7000 nt；参考 GII.4 NC_029646.1；基因型由 VP1 比对判定。
输出：entropy_site_noro_genome_orf1.csv / _vp1.csv，entropy_summary_p2_noro.csv
"""
import json
import os
import sys
from collections import Counter, defaultdict

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("ENTROPY_DATA_DIR", HERE)   # 私有数据目录，不入库
sys.path.insert(0, HERE)
import epitope_entropy as ee

OUT = os.path.join(DATA, "refs")
NMIN_LAYER, COV_MIN, COL_MIN = 30, 0.6, 40

RD = ee.read_fasta(os.path.join(OUT, "ncbi_refs.fasta"))
refs = {d.split()[0].split('|')[0]: (d, sq) for d, sq in RD}
gII = refs["NC_029646.1"][1]
orf1 = ee.best_cds(gII[:5300]).replace('*', '')
vp1_refs = {}
for nm, sq in ee.read_fasta(os.path.join(DATA, "refs", "norovirus_VP1.fasta")):
    gt = nm.split('|')[0].strip()
    aa = ee.best_cds(sq).replace('*', '')
    if aa:
        vp1_refs[gt] = aa
print("ORF1 参考长度", len(orf1), "；VP1 参考型别数", len(vp1_refs))


def best_by_ident(refseq, nt, minlen=200, minid=0.85):
    best = None
    for q in ee.frames6(nt):
        mm = ee.map_to_ref(refseq, q)
        if len(mm) < minlen:
            continue
        ident = sum(1 for p, a in mm.items() if refseq[p] == a) / len(mm)
        if ident < minid:
            continue
        score = len(mm) * ident
        if best is None or score > best[2]:
            best = (mm, ident, score)
    return best


master = json.load(open(os.path.join(DATA, "master.json"), encoding="utf-8"))
recs = [(sid, v["seq"], v["year"]) for sid, v in master.items()
        if v["virus"] == "诺如病毒" and v["segment"] == "全基因组" and v["length"] >= 7000]
print("全基因组候选", len(recs))

_EXC = os.environ.get("ENTROPY_EXCLUDE_CSV")
if _EXC and os.path.exists(_EXC):
    import csv as _csv
    _bad = {(r["province"].strip(), r["sample_id"].strip())
            for r in _csv.DictReader(open(_EXC, encoding="utf-8-sig"))}
    _n0 = len(recs)
    recs = [t for t in recs
            if (master[t[0]]["prov"], master[t[0]]["sample"]) not in _bad]
    print("按隔离清单剔除", _n0 - len(recs), "条；剩余", len(recs), "条")

vp1_by_gt = defaultdict(list)
orf1_by_gt = defaultdict(list)
gt_of = []
for sid, nt, yr in recs:
    # 定型：先比 GII.4（多数为本型），>=0.97 直接采用；否则再遍历其他型
    r4 = best_by_ident(vp1_refs.get('GII.4', ''), nt, minlen=300, minid=0.90)
    if r4 and r4[1] >= 0.97:
        bestgt, bestmap, bestid = 'GII.4', r4[0], r4[1]
    else:
        bestgt, bestmap, bestid = None, None, 0
        for gt, aa in vp1_refs.items():
            r = best_by_ident(aa, nt, minlen=300, minid=0.90)
            if r and r[1] > bestid:
                bestgt, bestmap, bestid = gt, r[0], r[1]
    if bestgt is None:
        continue
    gt_of.append((sid, bestgt, bestid))
    vp1_by_gt[bestgt].append(bestmap)
    # ORF1：直接从基因组取最长完整 ORF，再单次比对（避免 6 框 × 1700 aa）
    aa1 = ee.best_cds(nt).replace('*', '')
    if len(aa1) < 1000:
        continue
    mm = ee.map_to_ref(orf1, aa1)
    if len(mm) >= 1000:
        ident = sum(1 for p, a in mm.items() if orf1[p] == a) / len(mm)
        if ident >= 0.85:
            orf1_by_gt[bestgt].append(mm)

print("定型分布", Counter(g for _, g, _ in gt_of).most_common(6))
print("ORF1 纳入", {k: len(v) for k, v in orf1_by_gt.items()})

rows_v, rows_o, summ = [], [], []


def emit(maps, length, layer, refseq):
    n = len(maps)
    pm = defaultdict(Counter)
    for m in maps:
        for p, a in m.items():
            pm[p + 1][a] += 1
    out = []
    for pos in range(1, length + 1):
        c = pm.get(pos, Counter())
        tot = sum(c.values())
        if tot < min(COL_MIN, n):
            continue
        out.append(dict(层=layer, 层标签='GII.4', 层级N=n, 位点=pos,
                        参考aa=refseq[pos - 1], 共识aa=c.most_common(1)[0][0], 列N=tot,
                        覆盖占比=round(tot / n, 3),
                        可信=('是' if tot >= COV_MIN * n else '否'),
                        熵H=round(ee.entropy(c, tot), 3)))
    good = [r['熵H'] for r in out if r['可信'] == '是']
    summ.append(dict(层=layer, 层标签='GII.4', N=n, 可信列数=len(good),
                     均熵=round(sum(good) / len(good), 3) if good else 'NA', 说明=''))
    return out


if len(vp1_by_gt.get('GII.4', [])) >= NMIN_LAYER:
    rows_v = emit(vp1_by_gt['GII.4'], len(vp1_refs['GII.4']), '诺如全基因组_VP1', vp1_refs['GII.4'])
if len(orf1_by_gt.get('GII.4', [])) >= NMIN_LAYER:
    rows_o = emit(orf1_by_gt['GII.4'], len(orf1), '诺如全基因组_ORF1', orf1)

sdf = pd.DataFrame(summ)
print(sdf.to_string(index=False))

# 非结构 vs 衣壳（列级置换检验）
hv = [r['熵H'] for r in rows_v if r['可信'] == '是']
ho = [r['熵H'] for r in rows_o if r['可信'] == '是']
if hv and ho:
    d, p = ee.permp(ho, hv)
    print(f"ORF1 均熵 {sum(ho)/len(ho):.3f}（{len(ho)} 列）vs VP1 均熵 {sum(hv)/len(hv):.3f}（{len(hv)} 列）；差 {d:+.3f}，置换 p={p:.4g}")
    sdf = pd.concat([sdf, pd.DataFrame([dict(层='诺如_ORF1vsVP1', 层标签='GII.4',
                                             N=len(vp1_by_gt['GII.4']), 可信列数=f'{len(ho)}/{len(hv)}',
                                             均熵=round(d, 3),
                                             说明=f'ORF1 减 VP1，置换 p={p:.4g}')])], ignore_index=True)

pd.DataFrame(rows_v).to_csv(os.path.join(OUT, "entropy_site_noro_genome_vp1.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(rows_o).to_csv(os.path.join(OUT, "entropy_site_noro_genome_orf1.csv"), index=False, encoding="utf-8-sig")
sdf.to_csv(os.path.join(OUT, "entropy_summary_p2_noro.csv"), index=False, encoding="utf-8-sig")
print("写出完成")
