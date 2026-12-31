# -*- coding: utf-8 -*-
"""VP4 的 P 型判定 v3：先洗净「核酸 + 非核酸字母」的混杂串，再翻译比对。

v3 相对 v2 的唯一改动：对 seq 先做净化——
1) 若整体就是 IUPAC 核酸字母 → 原样用；
2) 若混杂（含 J/O/U/Z 等测序仪不会输出的字母）→ 用正则切出所有 ≥30 nt 的纯 ACGT 连续段，
   按长度降序保留，累计到不少于 400 nt 或取前 5 段；每段各自六框翻译后与参考比对，取最优。
   这样嵌在噪声里的真实 VP4 片段（例如 S14678 中间那段 426 aa 的读段）能被救回来，
   而不是像 v2 那样整串翻译成全 X。

输出 refs/vp4_ptype_calls_v3.csv，并打印与 v2 的差异。
"""
import json
import os
import re
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import epitope_entropy as ee

OUT = os.path.join(HERE, "refs")
MIN_LEN, MIN_IDENT = 150, 0.85
VP8_END = 247
NT = set("ACGTNURYKMSWBDHV-.")
SEG_MIN = 30
SEG_TOTAL = 400
SEG_TOPN = 5


def build_panel():
    panel = {}
    p = os.path.join(OUT, "vp4_ptype_refs.fasta")
    if os.path.exists(p):
        for d, s in ee.read_fasta(p):
            pt = d.split("|")[0].strip()
            aa = ee.best_cds(s).replace("*", "")
            if len(aa) >= 700:
                panel.setdefault(pt, []).append((d.split("|")[1].split()[0], aa))
    q = os.path.join(OUT, "ncbi_refs.fasta")
    if os.path.exists(q):
        for d, s in ee.read_fasta(q):
            head = d[:400]
            if "P[8]" in head and ("VP4" in head or "spike" in head.lower()):
                aa = ee.best_cds(s).replace("*", "")
                if len(aa) >= 700:
                    panel.setdefault("P[8]", []).append((d.split()[0], aa))
    return panel


def ident_of(m, refaa):
    if not m:
        return 0.0
    return sum(1 for p, a in m.items() if p < len(refaa) and refaa[p] == a) / len(m)


def purine_segments(s):
    segs = [x.group() for x in re.finditer(r"[ACGT]{%d,}" % SEG_MIN, s.upper())]
    segs.sort(key=len, reverse=True)
    keep, tot = [], 0
    for x in segs:
        keep.append(x)
        tot += len(x)
        if tot >= SEG_TOTAL or len(keep) >= SEG_TOPN:
            break
    return keep


def make_queries(seq):
    """返回 (字母表标签, 查询帧列表, 净化说明)"""
    s = seq.upper()
    if set(s) <= NT:
        return "nt", ee.frames6(s), "纯核酸"
    segs = purine_segments(s)
    if not segs:
        clean = "".join(c if c in "ACDEFGHIKLMNPQRSTVWYXBZ" else "X" for c in s)
        return "aa", [clean], "无可用核酸段，按氨基酸直比"
    qs = []
    for x in segs:
        qs.extend(ee.frames6(x))
    return "nt混杂", qs, f"切出 {len(segs)} 段纯核酸（合计 {sum(len(x) for x in segs)} nt）"


def main():
    panel = build_panel()
    master = json.load(open(os.path.join(HERE, "master.json"), encoding="utf-8"))
    v2 = pd.read_csv(os.path.join(OUT, "vp4_ptype_calls_v2.csv")).set_index("id")
    xls = os.path.join(HERE, "全病原_重定型明细.xlsx")
    det = pd.read_excel(xls).set_index("id") if os.path.exists(xls) else None

    rows = []
    for sid, v in master.items():
        if v.get("virus") != "轮状病毒" or v.get("segment") != "VP4":
            continue
        seq = v.get("seq") or ""
        kind, queries, note = make_queries(seq)
        scores = {}
        for pt, vs in panel.items():
            for acc, refaa_full in vs:
                refaa = refaa_full[:VP8_END]
                best_m = None
                for q in queries:
                    mm = ee.map_to_ref(refaa, q)
                    if best_m is None or len(mm) > len(best_m):
                        best_m = mm
                if not best_m:
                    continue
                idn = ident_of(best_m, refaa)
                scores[(pt, acc)] = (idn * len(best_m), idn, len(best_m))
        ok = [(k, sc) for k, sc in scores.items() if sc[2] >= MIN_LEN and sc[1] >= MIN_IDENT]
        ok.sort(key=lambda x: (x[1][1], x[1][2]), reverse=True)
        bytype = {}
        for (pt, acc), sc in sorted(scores.items(), key=lambda x: (x[1][1], x[1][2]), reverse=True):
            bytype.setdefault(pt, sc)
        best_pt = ok[0][0][0] if ok else "未判定"
        t2 = [pt for pt in bytype if pt != (ok[0][0][0] if ok else None)]
        t2.sort(key=lambda pt: bytype[pt][1], reverse=True)
        rows.append(dict(
            id=sid, 字母=kind, 样例名=v.get("sample", ""), 序列长度=len(seq), 净化=note,
            既有P=(str(det.at[sid, "P"]) if det is not None and sid in det.index else "NA"),
            判定P=best_pt,
            一致率=round(ok[0][1][1], 3) if ok else "NA",
            比对长度=ok[0][1][2] if ok else (max((sc[2] for sc in scores.values()), default=0)),
            参考登录号=ok[0][0][1] if ok else "",
            次优型别=(t2[0] if t2 else ""),
            次优一致率=(round(bytype[t2[0]][1], 3) if t2 else "NA"),
            v2判定=(v2.at[sid, "判定P"] if sid in v2.index else ""),
        ))
    df = pd.DataFrame(rows)
    df["既有P"] = df["既有P"].replace({"nan": "NA", "None": "NA"})
    df.to_csv(os.path.join(OUT, "vp4_ptype_calls_v3.csv"), index=False, encoding="utf-8-sig")

    print("净化类型：")
    print(df["字母"].value_counts().to_string())
    print("\n判定结果：")
    print(df["判定P"].value_counts().to_string())
    chg = df[df["v2判定"] != df["判定P"]]
    print(f"\nv2 → v3 改判 {len(chg)} 条：")
    print(pd.crosstab(chg["v2判定"], chg["判定P"]).to_string())
    print("\n改判明细（前 12 条）：")
    print(chg[["id", "样例名", "序列长度", "净化", "v2判定", "判定P", "一致率", "比对长度"]].head(12).to_string(index=False))
    und = df[df["判定P"] == "未判定"]
    print(f"\n仍未判定 {len(und)} 条（去重样例 {und['样例名'].nunique()} 个）：")
    print(und[["id", "样例名", "序列长度", "净化", "比对长度"]].head(12).to_string(index=False))


if __name__ == "__main__":
    main()
