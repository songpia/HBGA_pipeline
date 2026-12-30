# -*- coding: utf-8 -*-
"""轮状 VP8* 层 HBGA 接触位点熵对照（site_1/2/3 vs 其余位点）
位点表编号：位点_VP8本地 = 位点_VP4全长 − 63；本层坐标为 VP4 全长编号（OR756415.1）
"""
import os
import sys
import openpyxl
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("ENTROPY_DATA_DIR", HERE)   # 私有数据目录，不入库
sys.path.insert(0, HERE)
import epitope_entropy as ee

OUT = os.path.join(DATA, "refs")
SITE = os.path.join(DATA, "按型别关键位点表.xlsx")

w = openpyxl.load_workbook(SITE, read_only=True)["糖结合位点_VP8"]
rows = list(w.iter_rows(values_only=True))
hdr = rows[0]
ix = {h: i for i, h in enumerate(hdr)}
by_site = {}
for r in rows[1:]:
    if r[ix['位点_VP4全长']] is None:
        continue
    site = str(r[ix['site']]).strip()
    by_site.setdefault(site, set()).add(int(r[ix['位点_VP4全长']]))
print("位点集：", {k: len(v) for k, v in by_site.items()})

vp8 = pd.read_csv(os.path.join(OUT, "entropy_site_vp4_vp8.csv"))
vp8 = vp8[(vp8["层标签"] == "P[8]") & (vp8["可信"] == "是")]
pos = set(vp8["位点"])
print("VP8* 层可信列", len(vp8), "位点覆盖", min(pos), "-", max(pos))

summ = []
others = [r.熵H for r in vp8.itertuples() if r.位点 not in set().union(*by_site.values())]
for site, ps in sorted(by_site.items()):
    hit = ps & pos
    vals = [r.熵H for r in vp8.itertuples() if r.位点 in hit]
    if not vals:
        summ.append(dict(位点集=site, 位点数=len(hit), N列=len(vals), 均熵='NA', 其余均熵=round(sum(others) / len(others), 3),
                         差值='NA', 置换p='NA', 说明='该位点集不在可信列内'))
        continue
    d, p = ee.permp(vals, others)
    summ.append(dict(位点集=site, 位点数=len(hit), N列=len(vals),
                     均熵=round(sum(vals) / len(vals), 3),
                     其余均熵=round(sum(others) / len(others), 3),
                     差值=round(d, 3), 置换p=p, 说明=''))

# 全部 HBGA 位点合并
allsite = set().union(*by_site.values()) & pos
vals = [r.熵H for r in vp8.itertuples() if r.位点 in allsite]
d, p = ee.permp(vals, others)
summ.append(dict(位点集='全部HBGA位点', 位点数=len(allsite), N列=len(vals),
                 均熵=round(sum(vals) / len(vals), 3), 其余均熵=round(sum(others) / len(others), 3),
                 差值=round(d, 3), 置换p=p, 说明=''))
df = pd.DataFrame(summ)
print(df.to_string(index=False))
df.to_csv(os.path.join(OUT, "entropy_vp8_overlay_summary.csv"), index=False, encoding="utf-8-sig")
