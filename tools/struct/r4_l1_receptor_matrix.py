# -*- coding: utf-8 -*-
"""第四册 L1：轮状病毒 VP8*–HBGA 受体谱矩阵（第二版，判定口径写清）

型别判定优先级：① 标题里的 P[..] 显式写法；② 与七个本型自有晶体的 VP8* 序列一致率 ≥90%；
             ③ 都不成立时记「未定」，并给出最高一致率与所缺参照，不用猜。
糖类别判定优先级：① 标题关键词（LNDFH I / Le b、LNFP I、LNFP II、core 2、LNT、GM3、A-type）；
                 ② 糖残基代码组成（A2G+FUC 记 A 型；A2G+NAG 且无 FUC 记 core 2 类）；
                 ③ 组成相同而类别不可分（Fuc+Gal+GlcNAc+Glc 的四种）一律记「类别待引文核定」，不硬指。
"""
import json
import os
import re
import subprocess
import sys

import gemmi
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices

sys.stdout.reconfigure(encoding="utf-8")
BASE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("HBGA_REPO", os.path.dirname(os.path.abspath(__file__)))
OUTDIR = os.path.join(BASE, "refs", "pdb")
SURVEY = os.path.join(REPO, "analysis", "hbga_complex_survey.json")

ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
CODE_CN = {"A2G": "α-GalNAc", "GAL": "Gal", "GLA": "α-Gal", "GLC": "Glc", "BGC": "β-Glc",
           "NAG": "GlcNAc", "FUC": "Fuc", "SIA": "Neu5Ac", "NGA": "GalNAc", "MAN": "Man"}
REF = {"P[8]": "6K2N", "P[4]": "5VX5", "P[6]": "5VX9", "P[9]": "5CB7",
       "P[14]": "4DRV", "P[19]": "5VKS", "P[28]": "9JAK"}
al = Align.PairwiseAligner()
al.mode = "global"
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -10
al.extend_gap_score = -0.5


def ensure(pid):
    for ext in (".pdb", ".cif"):
        p = os.path.join(OUTDIR, pid + ext)
        if os.path.exists(p):
            return p
    p = os.path.join(OUTDIR, pid + ".cif")
    r = subprocess.run(["curl.exe", "-s", "-f", "-L", "-o", p, f"https://files.rcsb.org/download/{pid}.cif"])
    return p if r.returncode == 0 and os.path.getsize(p) > 1000 else None


def vp8_seqs(path):
    st = gemmi.read_structure(path)
    out = {}
    for ch in st[0]:
        res = [r for r in ch if r.name in ONE]
        if 130 <= len(res) <= 220:
            out[ch.name] = "".join(ONE[r.name] for r in res)
    return out


def ident(a, b):
    a_ = al.align(a, b)[0]
    tot = same = 0
    for (x0, x1), (y0, y1) in zip(a_.aligned[0], a_.aligned[1]):
        for k in range(x1 - x0):
            tot += 1
            if a[x0 + k] == b[y0 + k]:
                same += 1
    return same / max(tot, 1)


def glycan_chains(path):
    """从坐标里把糖链按顺序读出来（链名:残基序列）"""
    st = gemmi.read_structure(path)
    out = []
    for ch in st[0]:
        s = [r.name for r in ch if r.name in ("NAG", "FUC", "GAL", "GLC", "BGC", "A2G", "SIA", "NGA", "MAN", "GLA")]
        if s:
            out.append(f"{ch.name}:" + "-".join(s))
    return out


def classify(title, chains):
    t = (title or "").lower()
    seqs = ["-".join(c.split(":")[1].split("-")) for c in chains]
    joined = "/".join(seqs)
    allres = [r for s in seqs for r in s.split("-")]
    fuc = allres.count("FUC")
    has_a2g = "A2G" in allres
    has_sia = "SIA" in allres
    # 1) 标题关键词（作者自己写的配体名最权威）
    for kw, lab in (("lnfp1", "LNFP I"), ("lnfp i", "LNFP I"), ("lnfp-i", "LNFP I"), ("lnfpi", "LNFP I"),
                    ("lnfp2", "LNFP II"), ("lnfp ii", "LNFP II"), ("lnfp-ii", "LNFP II"),
                    ("lndfh", "Le b / LNDFH I"), ("le b", "Le b / LNDFH I"), ("lewis b", "Le b / LNDFH I"),
                    ("core 2", "mucin core 2"), ("core-2", "mucin core 2"),
                    ("gm3", "GM3（唾液酸）"), ("sialic", "唾液酸"),
                    ("a-type", "A 型（A 抗原三糖）"), ("a type", "A 型（A 抗原三糖）")):
        if kw in t:
            return lab, "title"
    if "lnt" in t and "lnfp" not in t:
        return "LNT", "title"
    # 2) 坐标里的糖链组成（比 JSON 的代码列表更硬）
    if has_sia:
        return "GM3（唾液酸）", "coordinates"
    if has_a2g:
        return "A 型（A 抗原三糖）", "coordinates"
    if fuc >= 2:
        return "Le 类（2 个 Fuc，Le a/Le b 不可分，待引文核定）", "coordinates"
    if fuc == 1:
        if any(len(s.split("-")) == 4 for s in seqs):
            return "H 型（H type 1 四糖，依组成推断）", "coordinates"
        return "LNFP I/II/III（1 个 Fuc 五糖，不可分，待引文核定）", "coordinates"
    if any(len(s.split("-")) == 4 for s in seqs):
        return "LNT", "coordinates"
    return "其他/未定", "coordinates"


survey = json.load(open(SURVEY, encoding="utf-8"))
refs = {}
for g, pid in REF.items():
    p = ensure(pid)
    seqs = vp8_seqs(p)
    refs[g] = max(seqs.values(), key=len)

rows = []
for e in survey["entries"]:
    pid = e["pdb"]
    p = ensure(pid)
    if not p:
        print("下载失败", pid)
        continue
    seqs = vp8_seqs(p)
    seq = max(seqs.values(), key=len) if seqs else ""
    ids = {g: ident(seq, s) for g, s in refs.items()}
    best_g = max(ids, key=ids.get)
    title = e.get("title", "")
    m = re.search(r"P\[(\d+)\]", title)
    if m:
        gtype, how = f"P[{m.group(1)}]", "标题显式"
    elif ids[best_g] >= 0.90:
        gtype, how = best_g, f"序列 {ids[best_g]*100:.0f}%"
    else:
        gtype, how = "未定", f"最高 {best_g} {ids[best_g]*100:.0f}%"
    t = title.lower()
    note = ""
    if "group c" in t:
        gtype, how, note = "C 组（非 A 组 P 基因型体系）", "标题显式", "C 组轮状病毒不带 P 基因型"
    if "crw-8" in t:
        gtype, how = "P[7]（猪源 CRW-8）", "文献推定（本参照集无 P[7]）"
        note = "猪源毒株；文献（Front Mol Biosci 2021 综述）记为 P[7]，本参照集无 P[7] 晶体，未做序列核验"
    if "neonate" in t and gtype == "未定":
        gtype, how = "P[11]（新生儿型 N155 类）", "文献推定（本参照集无 P[11]）"
        note = "新生儿型牛-人重配株；文献记为 P[11]，本参照集无 P[11] 晶体"
    chains = glycan_chains(p)
    gclass, src = classify(title, chains)
    comp = "+".join(e.get("sugar_codes") or [])
    comp_cn = "-".join(CODE_CN.get(c, c) for c in (e.get("sugar_codes") or []))
    rows.append({"PDB": pid, "分辨率(Å)": e.get("resolution"), "型别": gtype, "型别依据": how,
                 "糖类别": gclass, "类别依据": src, "坐标实读糖链": "; ".join(chains) or "无糖",
                 "糖组成(代码)": comp, "糖组成(简称)": comp_cn,
                 "备注": note, "标题": title})
det = pd.DataFrame(rows).sort_values(["型别", "PDB"])
det.to_csv(os.path.join(BASE, "refs", "r4_l1_complex_detail.csv"), index=False, encoding="utf-8-sig")

COLS = ["A 型（A 抗原三糖）", "Le b / LNDFH I", "Le 类（2 个 Fuc，Le a/Le b 不可分，待引文核定）",
        "LNFP I", "LNFP II", "LNFP I/II/III（1 个 Fuc 五糖，不可分，待引文核定）",
        "H 型（H type 1 四糖，依组成推断）", "mucin core 2", "LNT", "GM3（唾液酸）", "其他/未定"]
mat = {}
for r in rows:
    mat.setdefault(r["型别"], {}).setdefault(r["糖类别"], []).append(f"{r['PDB']}({r['分辨率(Å)']}Å)")
order = sorted(mat, key=lambda x: (x.startswith("未定"), x.startswith("猪源"), x.startswith("C 组"), x))
mrows = [[g] + ["；".join(mat[g].get(c, [])) or "—" for c in COLS] for g in order]
mdf = pd.DataFrame(mrows, columns=["P 型"] + COLS)
mdf.to_csv(os.path.join(BASE, "refs", "r4_l1_receptor_matrix.csv"), index=False, encoding="utf-8-sig")
print(mdf.to_string(index=False))
print()
print(det[["PDB", "分辨率(Å)", "型别", "型别依据", "糖类别", "类别依据", "备注"]].to_string(index=False))


