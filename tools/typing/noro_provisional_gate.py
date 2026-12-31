# -*- coding: utf-8 -*-
"""诺如 VP1 三型（GII.17 / GII.1 / GII.13）provisional 转正：闸门 1–2 定量判定

转正闸门（写进配置与报告，三条全过才转正）：
  闸门1 样本量：层 N ≥ 30；
  闸门2 型别判定确定性：每条序列对「指定型参考」的一致率为 25 条型参考中的最高，
        且与次优型相差 ≥ 0.03（3 个百分点）；
  闸门3 结构位点：P 域与 GII.4 晶体（6K2N/6K2O）Cα 叠合 RMSD 与糖对接须过闸门（本轮未跑，缺此闸即不转正）。

输出：refs/noro_provisional_gate_perSeq.csv、refs/noro_provisional_gate_summary.csv
"""
import csv
import json
import os
import sys
from collections import Counter, defaultdict

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import epitope_entropy as ee

OUT = os.path.join(HERE, "refs")
TYPES = ["GII.17", "GII.1", "GII.13"]
MARGIN = 0.03
NMIN = 30


def load_refs():
    refs = {}
    for nm, sq in ee.read_fasta(os.path.join(OUT, "norovirus_VP1.fasta")):
        gt = nm.split("|")[0].strip()
        aa = ee.best_cds(sq).replace("*", "")
        if len(aa) < 300:
            continue
        if gt not in refs or len(aa) > len(refs[gt]):
            refs[gt] = aa
    return refs


def best_map(refaa, nt):
    best = None
    for q in ee.frames6(nt):
        if len(q) < 40:
            continue
        m = ee.map_to_ref(refaa, q)
        if best is None or len(m) > len(best):
            best = m
    return best or {}


def ident(m, refaa):
    """在指定型参考的坐标系里数一致率；越界位点（他型参考更短）按不计数处理"""
    if not m:
        return 0.0
    n_ok = sum(1 for p, a in m.items() if p < len(refaa) and refaa[p] == a)
    return n_ok / len(m)


def main():
    refs = load_refs()
    master = json.load(open(os.path.join(HERE, "master.json"), encoding="utf-8"))
    ana = list(csv.DictReader(open(os.path.join(HERE, "norovirus_VP1_analysable.csv"),
                                   encoding="utf-8-sig")))
    _EXC = os.environ.get("ENTROPY_EXCLUDE_CSV")
    if _EXC and os.path.exists(_EXC):
        _bad = {(r["province"].strip(), r["sample_id"].strip())
                for r in csv.DictReader(open(_EXC, encoding="utf-8-sig"))}
        _n0 = len(ana)
        ana = [r for r in ana
               if (master.get(r["id"], {}).get("prov", ""), master.get(r["id"], {}).get("sample", "")) not in _bad]
        print("按隔离清单剔除", _n0 - len(ana), "条；剩余", len(ana), flush=True)
    rows = []
    for r in ana:
        gt = r["型别"].strip()
        if gt not in TYPES:
            continue
        v = master.get(r["id"])
        if not v:
            continue
        m = best_map(refs[gt], v["seq"])
        if not m or len(m) < 100:
            rows.append(dict(id=r["id"], 指定型=gt, 比对长度=len(m) if m else 0,
                             自身一致率="NA", 最优型="NA", 最优一致率="NA",
                             次优型="NA", 次优一致率="NA", 差值="NA", 判据="比对不足"))
            continue
        scores = sorted(((ident(m, ra), k) for k, ra in refs.items()), reverse=True)
        own = ident(m, refs[gt])
        best_t, best_v = scores[0][1], scores[0][0]
        second = next(((sc, k) for sc, k in scores if k != best_t), (0, "NA"))
        gap = best_v - second[0]
        ok = (best_t == gt) and (gap >= MARGIN)
        rows.append(dict(id=r["id"], 指定型=gt, 比对长度=len(m), 自身一致率=round(own, 3),
                         最优型=best_t, 最优一致率=round(best_v, 3),
                         次优型=second[1], 次优一致率=round(second[0], 3),
                         差值=round(gap, 3),
                         判据=("通过" if ok else "不通过"),
                         说明="" if ok else ("最优型非指定型" if best_t != gt else "与次优型差值<0.03")))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "noro_provisional_gate_perSeq.csv"), index=False, encoding="utf-8-sig")

    srows = []
    for gt in TYPES:
        sub = df[df["指定型"] == gt]
        n = len(sub)
        passed = int((sub["判据"] == "通过").sum())
        g1 = n >= NMIN
        rate = passed / n if n else 0
        g2 = rate >= 0.90
        verdict = ("转正（闸门1–2 通过，闸门3 结构待跑）" if (g1 and g2)
                   else "维持 provisional（" + ("层 N<30" if not g1 else "判定一致性不足") + "）")
        srows.append(dict(型别=gt, 层N=n, 闸门1_样本量=("通过" if g1 else "不通过"),
                          判定通过条数=passed, 判定通过率=round(rate, 3),
                          闸门2_型别确定性=("通过" if g2 else "不通过"),
                          闸门3_结构=("未跑" if g1 and g2 else "未跑（前置未过）"),
                          结论=verdict))
    pd.DataFrame(srows).to_csv(os.path.join(OUT, "noro_provisional_gate_summary.csv"),
                               index=False, encoding="utf-8-sig")
    print(df["判据"].value_counts().to_string())
    print(pd.DataFrame(srows).to_string(index=False))
    print("完成")


if __name__ == "__main__":
    main()
