# -*- coding: utf-8 -*-
"""P1 层：①轮状 VP4 VP8*（P[8]）；②诺如诊断扩增子区段（GII/GI）
规则沿用表位熵纳入规则 v1：层内 N>=30、列覆盖>=60%、列下限 min(40,层N)、
亚系 0.95 单链接双簇强制拆层、只作变异度指标。
参考：NCBI efetch 抓取的 P[8] VP4 与 GII.4 全基因组（NC_029646.1）。
"""
import csv
import json
import os
import sys
from collections import Counter, defaultdict

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("ENTROPY_DATA_DIR", HERE)   # 私有数据目录，不入库
sys.path.insert(0, HERE)
import epitope_entropy as ee   # 复用 tr/best_cds/frames6/map_to_ref/entropy/permp/cluster_maps

OUT = os.path.join(DATA, "refs")
NMIN_LAYER, COV_MIN = 30, 0.6
COL_MIN = 40

RD = ee.read_fasta(os.path.join(OUT, "ncbi_refs.fasta"))
refs = {}
for d, sq in RD:
    acc = d.split()[0].split('|')[0]
    refs[acc] = (d, sq)
print("参考：", len(refs), "条；有 VP4 标注的：",
      [k for k, (d, _) in refs.items() if 'VP4' in d][:5])


def best_frame_map(refaa, nt):
    """在六框中取与参考对齐命中最多的一框"""
    best = None
    for q in ee.frames6(nt):
        if len(q) < 30:
            continue
        m = ee.map_to_ref(refaa, q)
        if best is None or len(m) > len(best):
            best = m
    return best or {}


def build_layer(name, records, refaa, col_limit=None, label_of=None, stratify=None):
    maps = defaultdict(list)
    for sid, nt, lab in records:
        m = best_frame_map(refaa, nt)
        if len(m) < 100:
            continue
        if m:
            maps[lab].append(m)
    layers = []
    for lab, ms in maps.items():
        layers.append((lab, lab, ms))
        if len(ms) >= 2 * NMIN_LAYER:
            cl = sorted(ee.cluster_maps(ms), key=len, reverse=True)
            big = [c for c in cl if len(c) >= NMIN_LAYER]
            if len(big) >= 2:
                for k, idx in enumerate(cl, 1):
                    if len(idx) >= NMIN_LAYER:
                        layers.append((f"{lab}-L{k}", lab, [ms[i] for i in idx]))
    site_rows, summ = [], []
    for lab, base, ms in layers:
        n = len(ms)
        pm = defaultdict(Counter)
        for m in ms:
            for p0, a in m.items():
                pm[p0 + 1][a] += 1
        ncol = col_limit or len(refaa)
        for pos in range(1, ncol + 1):
            c = pm.get(pos, Counter())
            tot = sum(c.values())
            if tot < min(COL_MIN, n):
                continue
            site_rows.append(dict(层=name, 层标签=lab, 层级N=n,
                                  位点=pos, 位点注=refaa[pos - 1] if pos <= len(refaa) else '-',
                                  共识aa=c.most_common(1)[0][0], 列N=tot,
                                  覆盖占比=round(tot / n, 3),
                                  可信=('是' if tot >= COV_MIN * n else '否'),
                                  熵H=round(ee.entropy(c, tot), 3)))
        good = [r for r in site_rows if r['层'] == name and r['层标签'] == lab and r['可信'] == '是']
        h = [r['熵H'] for r in good]
        summ.append(dict(层=name, 层标签=lab, N=n, 可信列数=len(h),
                         均熵=round(sum(h) / len(h), 3) if h else 'NA',
                         说明='' if n >= NMIN_LAYER else 'N<30，仅描述性'))
    return site_rows, summ


master = json.load(open(os.path.join(DATA, "master.json"), encoding="utf-8"))
det = pd.read_excel(os.path.join(DATA, "全病原_重定型明细.xlsx")).set_index('id')

# 隔离清单（外源参考误入）：列 province,sample_id；未设 ENTROPY_EXCLUDE_CSV 则不过滤
_EXC = os.environ.get("ENTROPY_EXCLUDE_CSV")
if _EXC and os.path.exists(_EXC):
    import csv as _csv
    _bad = {(r["province"].strip(), r["sample_id"].strip())
            for r in _csv.DictReader(open(_EXC, encoding="utf-8-sig"))}
    _n0 = len(master)
    master = {k: v for k, v in master.items()
              if (v.get("prov", ""), str(v.get("sample", "")).strip()) not in _bad}
    print("按隔离清单剔除", _n0 - len(master), "条；剩余", len(master), "条")

# ---------- ① 轮状 VP4 VP8* ----------
p8_refs = [k for k, s in refs.items() if 'VP4' in s[:400]]
print("VP4 参考候选", p8_refs)
# 取 P 型为 P[8] 的参考 AA；defline 里带 genotype P[8]
p8acc, p8aa = None, ""
for k, (d, sq) in refs.items():
    if 'P[8]' in d[:400] and 'VP4' in d[:400]:
        aa = ee.best_cds(sq).replace('*', '')
        if len(aa) > len(p8aa):
            p8acc, p8aa = k, aa
if not p8aa:
    p8acc, p8aa = "OR756415.1", ee.best_cds(refs["OR756415.1"][1]).replace('*', '')
print("P[8] VP4 参考", p8acc, "aa 长度", len(p8aa), "（VP8* 取 1-247）")

recs = []
for sid, v in master.items():
    if v["virus"] != "轮状病毒" or v["segment"] != "VP4":
        continue
    P = str(det.at[sid, 'P']) if sid in det.index else 'NA'
    if P != 'P[8]':
        continue
    if v["length"] < 500:
        continue
    recs.append((sid, v["seq"], 'P[8]'))
print("VP4 P[8] 候选", len(recs))
s1, m1 = build_layer('轮状VP4_VP8*', recs, p8aa, col_limit=247)
print(pd.DataFrame(m1).to_string(index=False))

# ---------- ② 诺如诊断扩增子 ----------
gII = refs["NC_029646.1"][1] if "NC_029646.1" in refs else \
    [sq for d, sq in refs.values() if 'GII' in d[:200]][0]
JUNC_ORF1_N = 120   # RdRp C 端 120 aa
JUNC_VP1_N = 80     # VP1 N 端 80 aa


def genome_orf1(g):
    """从全基因组 nt 提 ORF1：取 5' 半段的最长完整 ORF"""
    aa = ee.best_cds(g[:5300]).replace('*', '')
    return aa


def vp1_ref_for(label):
    pref = 'GII.4' if label == 'GII' else 'GI.3'
    cands = []
    for nm, sq in ee.read_fasta(os.path.join(DATA, "refs", "norovirus_VP1.fasta")):
        gt = nm.split('|')[0].strip()
        aa = ee.best_cds(sq).replace('*', '')
        if gt == pref and aa:
            return gt, aa
        if gt.startswith(label) and aa:
            cands.append((gt, aa))
    if cands:
        return cands[0]
    return (pref, ee.best_cds(vp1g))


JUNC = {}
for lab, gsrc in (('GII', gII), ('GI', None)):
    if gsrc is None:
        for k, (d, sq) in refs.items():
            if ('Norovirus GI' in d[:120]) or ('GI.' in d[:40] and 'GII' not in d[:40]):
                gsrc = sq
                break
    if gsrc is None:
        continue
    o1 = genome_orf1(gsrc)
    gt, v1 = vp1_ref_for(lab)
    JUNC[lab] = (o1[-JUNC_ORF1_N:], v1[:JUNC_VP1_N], len(o1), gt)
    print(f"扩增子参考 {lab}: ORF1 {len(o1)} aa（取末{JUNC_ORF1_N}）+ {gt} VP1（取前{JUNC_VP1_N}）")

amp_labels = {"RdRp", "ORF1-ORF2连接区", "引物区(GI/GII)", "未标注"}
recs2 = []
for sid, v in master.items():
    if v["virus"] != "诺如病毒":
        continue
    if v["segment"] not in amp_labels:
        continue
    if not (490 <= v["length"] <= 620):
        continue
    gt = str(det.at[sid, 'assigned']) if sid in det.index else 'NA'
    if gt not in ('I', 'II'):
        continue
    recs2.append((sid, v["seq"], 'GII' if gt == 'II' else 'GI', len(v["seq"]), v["year"]))
print("扩增子候选", len(recs2), Counter(r[2] for r in recs2))

s2, m2 = [], []
for lab, (o1tail, vp1head, orf1len, gtref) in JUNC.items():
    sub = [r for r in recs2 if r[2] == lab]
    maps, years = [], []
    for sid, nt, lb, _, yr in sub:
        # ORF1 与 ORF2 不同阅读框：两块分别选各自最优框，并要求一致率>=0.65
        best_r, best_v = None, None
        for q in ee.frames6(nt):
            for refseq, is_r in ((o1tail, True), (vp1head, False)):
                mm = ee.map_to_ref(refseq, q)
                if len(mm) < 30:
                    continue
                ident = sum(1 for p, a in mm.items() if refseq[p] == a) / len(mm)
                if ident < 0.65:
                    continue
                if is_r and (best_r is None or len(mm) > len(best_r[0])):
                    best_r = (mm, ident)
                if not is_r and (best_v is None or len(mm) > len(best_v[0])):
                    best_v = (mm, ident)
        cand = {}
        if best_r:
            for p0, a in best_r[0].items():
                cand[orf1len - JUNC_ORF1_N + p0 + 1] = a
        if best_v:
            for p0, a in best_v[0].items():
                cand[JUNC_ORF1_N + p0 + 1] = a
        if len(cand) >= 60:
            maps.append(cand)
            years.append(yr)
    import numpy as np
    L = JUNC_ORF1_N + JUNC_VP1_N

    def rows_for(ms, lab):
        n = len(ms)
        pm = defaultdict(Counter)
        for m in ms:
            for pos, a in m.items():
                pm[pos][a] += 1
        out = []
        for pos in range(1, L + 1):
            c = pm.get(pos, Counter())
            tot = sum(c.values())
            if tot < min(COL_MIN, n):
                continue
            out.append(dict(层='诺如扩增子', 层标签=lab, 层级N=n, 位点=pos,
                            位点注=('RdRp_%d' % (orf1len - JUNC_ORF1_N + pos) if pos <= JUNC_ORF1_N
                                    else 'VP1_%d' % (pos - JUNC_ORF1_N)),
                            共识aa=c.most_common(1)[0][0], 列N=tot,
                            覆盖占比=round(tot / n, 3),
                            可信=('是' if tot >= COV_MIN * n else '否'),
                            熵H=round(ee.entropy(c, tot), 3),
                            参考型别=gtref))
        return out

    def summarize(rows, lab, n):
        good = [r['熵H'] for r in rows if r['可信'] == '是']
        return dict(层='诺如扩增子', 层标签=lab, N=n, 可信列数=len(good),
                    均熵=round(sum(good) / len(good), 3) if good else 'NA',
                    说明='' if n >= NMIN_LAYER else 'N<30，仅描述性')

    if not maps:
        continue
    n = len(maps)
    rows = rows_for(maps, lab)
    s2 += rows
    m2.append(summarize(rows, lab, n))

    # 年度分层（扩增子无法定型到基因型，按"同群级同一年"控制人群结构）
    yr_groups = defaultdict(list)
    for m, yr in zip(maps, years):
        yr_groups[str(yr)].append(m)
    for yr, ms in sorted(yr_groups.items()):
        if len(ms) < NMIN_LAYER:
            m2.append(dict(层='诺如扩增子', 层标签=f'{lab}-{yr}', N=len(ms), 可信列数='NA',
                           均熵='NA', 说明='N<30，仅描述性'))
            continue
        r_yr = rows_for(ms, f'{lab}-{yr}')
        s2 += r_yr
        m2.append(summarize(r_yr, f'{lab}-{yr}', len(ms)))
print(pd.DataFrame(m2).to_string(index=False))

# ---------- 写盘 ----------
pd.DataFrame(s1).to_csv(os.path.join(OUT, "entropy_site_vp4_vp8.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(s2).to_csv(os.path.join(OUT, "entropy_site_noro_amplicon.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(m1 + m2).to_csv(os.path.join(OUT, "entropy_summary_p1.csv"), index=False, encoding="utf-8-sig")

# 逐位点注：扩增子坐标标签
with open(os.path.join(OUT, "amplicon_coords.csv"), "w", encoding="utf-8-sig", newline="") as f:
    w = csv.writer(f)
    w.writerow(["层标签", "坐标序号", "标签"])
    for lab, (o1t, v1h, o1len, gt) in JUNC.items():
        for i in range(JUNC_ORF1_N):
            w.writerow([lab, i + 1, f"RdRp{o1len - JUNC_ORF1_N + i + 1}"])
        for i in range(JUNC_VP1_N):
            w.writerow([lab, JUNC_ORF1_N + i + 1, f"VP1_{i + 1}"])
print("完成")
