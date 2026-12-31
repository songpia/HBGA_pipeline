# -*- coding: utf-8 -*-
"""轮状病毒 1,390 条记录逐条归属清单（P0 / P1 / P2 三层 + 未纳入原因）

目的：把「哪个 id 进了哪一层、为什么进/没进」落成一张可核对的表，
      供报告与审稿逐条回查（不再只给汇总数）。
口径（与 entropy_v1.yaml 一致）：
- P0 轮状 VP7：segment=VP7，G 已判定，aa>=250，落 G3 坐标系比对长度>=200
- P1 轮状 VP4 VP8*：segment=VP4，P=P[8]，nt>=500，落 P[8] VP4 参考比对长度>=100（窗口 1-247）
- P2 轮状 11 节段：segment∈(全基因组,未标注)，nt>=600，归属结果取自 refs/rva_segment_assignment.csv
输出：rotavirus_record_manifest.csv、rotavirus_record_manifest_summary.csv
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


def p8_vp4_aa():
    """P[8] VP4 参考（与 entropy_layers.py 同一选法）"""
    best_acc, best_aa = None, ""
    for d, sq in ee.read_fasta(os.path.join(OUT, "ncbi_refs.fasta")):
        if 'P[8]' in d[:400] and 'VP4' in d[:400]:
            aa = ee.best_cds(sq).replace('*', '')
            if len(aa) > len(best_aa):
                best_acc, best_aa = d.split()[0], aa
    return best_acc, best_aa


def load_exclude():
    """隔离清单（外源参考误入）。

    支持两种输入：
    - foreign_ref_hits.csv（逐记录，列 province/pathogen/fasta_file/sample_id）
      → 返回 (prov, fasta_file, sample_id) 三元组集合：记录级精确对齐，仅剔除该 file 下的该样例
    - foreign_ref_samples.csv（逐样例，列 province/pathogen/sample_id）
      → 返回 (prov, '*', sample_id)：该省该样例所有记录
    未设 ENTROPY_EXCLUDE_CSV 则不过滤。
    """
    p = os.environ.get("ENTROPY_EXCLUDE_CSV", "").strip()
    if not p or not os.path.exists(p):
        return set(), 0
    df = pd.read_csv(p, encoding="utf-8-sig")
    df.columns = [c.strip().lstrip("\ufeff") for c in df.columns]
    if "sample_id" not in df.columns:
        return set(), 0
    if "pathogen" in df.columns:
        df = df[df["pathogen"].astype(str).str.contains("轮状")]
    df = df.copy()
    for c in ("province", "fasta_file", "sample_id"):
        if c in df.columns:
            df[c] = df[c].astype(str).str.strip()
    keys = set()
    if "fasta_file" in df.columns:
        for _, r in df.iterrows():
            keys.add((r["province"], r["fasta_file"], r["sample_id"]))
    else:
        for _, r in df.iterrows():
            keys.add((r["province"], "*", r["sample_id"]))
    return keys, len(df)


def main():
    master = json.load(open(os.path.join(HERE, "master.json"), encoding="utf-8"))
    det = pd.read_excel(os.path.join(HERE, "全病原_重定型明细.xlsx")).set_index('id')
    EXCL, n_excl = load_exclude()
    if EXCL:
        print(f"[exclude] 应用隔离清单：{n_excl} 条")
    vp7_ref = ee.read_fasta(ee.VP7_REF)[0][1].replace('*', '')
    p8acc, p8aa = p8_vp4_aa()

    seg_assign = {}
    ap = os.path.join(OUT, "rva_segment_assignment.csv")
    if os.path.exists(ap):
        for r in csv.DictReader(open(ap, encoding="utf-8-sig")):
            seg_assign[r["id"]] = r
    pcall = {}
    cp = os.path.join(OUT, "vp4_ptype_calls.csv")
    if os.path.exists(cp):
        for r in csv.DictReader(open(cp, encoding="utf-8-sig")):
            pcall[r["id"]] = r

    rows = []
    n_drop = 0
    for sid, v in master.items():
        if v["virus"] != "轮状病毒":
            continue
        if sid in EXCL:
            n_drop += 1
            continue
        _key3 = (v.get("prov", ""), v.get("fasta_file", ""), str(v.get("sample", "")).strip())
        _key2 = (_key3[0], "*", _key3[2])
        if _key3 in EXCL or _key2 in EXCL:
            n_drop += 1
            continue
        g = str(det.at[sid, "G"]) if sid in det.index else "NA"
        p = str(det.at[sid, "P"]) if sid in det.index else "NA"
        g = "NA" if g in ("nan", "None", "") else g
        p = "NA" if p in ("nan", "None", "") else p
        layers, reasons = [], []
        seg = v["segment"]
        n = v["length"]

        # P0：VP7
        if seg == "VP7":
            if g == "NA":
                reasons.append("P0:型别未判定")
            elif n < 400:
                reasons.append("P0:nt<400")
            else:
                aa = ee.best_cds(v["seq"])
                if len(aa) < 250:
                    reasons.append("P0:翻译<250aa")
                else:
                    m = ee.map_to_ref(vp7_ref, aa)
                    if len(m) < 200:
                        reasons.append("P0:比对长度<200")
                    else:
                        layers.append("P0")
        # P1：VP4 VP8*
        if seg == "VP4":
            is_p8 = (p == "P[8]") or (pcall.get(sid, {}).get("判定P") == "P[8]")
            if not is_p8:
                reasons.append("P1:非P[8]" + ("" if p != "NA" else "(未判定)"))
            elif n < 500:
                reasons.append("P1:nt<500")
            else:
                best = None
                for q in ee.frames6(v["seq"]):
                    mm = ee.map_to_ref(p8aa, q)
                    if best is None or len(mm) > len(best):
                        best = mm
                if not best or len(best) < 100:
                    reasons.append("P1:比对长度<100")
                else:
                    layers.append("P1")
        # P2：11 节段
        if seg in ("全基因组", "未标注"):
            r = seg_assign.get(sid)
            if not r:
                reasons.append("P2:未进节段归属（nt<600 或非长记录）")
            elif r["节段"] == "未归属":
                reasons.append("P2:11 节段均未归属")
            else:
                layers.append("P2")
        elif seg in ("VP7", "VP4", "VP1"):
            reasons.append(f"P2:分节段记录({seg})不属 11 节段层")

        if seg == "VP1":
            reasons.append("全段:仅 2 条 VP1 单节段，未成层")

        rows.append(dict(id=sid, 年份=v.get("year", "NA"), 省份=v.get("prov", "NA"),
                         segment字段=seg, nt长度=n, 重定型G=g, 重定型P=p,
                         落入层="+".join(layers) if layers else "未纳入",
                         层数=len(layers),
                         未纳入原因="；".join(reasons) if not layers else "",
                         归属明细=(seg_assign[sid]["节段"] if sid in seg_assign else "")))

    df = pd.DataFrame(rows).sort_values(["层数", "id"], ascending=[False, True])
    df.to_csv(os.path.join(OUT, "rotavirus_record_manifest.csv"), index=False, encoding="utf-8-sig")

    # 汇总
    c = Counter(df["落入层"])
    srows = [dict(统计项="轮状记录总数", 值=len(df))]
    if EXCL:
        srows.insert(0, dict(统计项="隔离清单剔除记录数", 值=n_drop))
    for k, v in c.most_common():
        srows.append(dict(统计项=f"落入层={k}", 值=v))
    srows.append(dict(统计项="未纳入合计", 值=int((df["落入层"] == "未纳入").sum())))
    rc = Counter()
    for x in df[df["落入层"] == "未纳入"]["未纳入原因"]:
        for t in str(x).split("；"):
            if t:
                rc[t] += 1
    for k, v in rc.most_common(20):
        srows.append(dict(统计项=f"未纳入原因:{k}", 值=v))
    pd.DataFrame(srows).to_csv(os.path.join(OUT, "rotavirus_record_manifest_summary.csv"),
                               index=False, encoding="utf-8-sig")

    print(df["落入层"].value_counts().to_string())
    print("\n未纳入原因：")
    for k, v in rc.most_common(15):
        print(f"  {k}: {v}")
    print("\n按 segment 字段 × 落入层：")
    print(pd.crosstab(df["segment字段"], df["落入层"]).to_string())
    print("完成")


if __name__ == "__main__":
    main()
