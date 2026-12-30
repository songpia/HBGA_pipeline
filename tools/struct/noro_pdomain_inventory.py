# -*- coding: utf-8 -*-
"""诺如 P 域晶体全量盘点：型别 × 配体（HBGA 糖 / 胆汁酸 / 无）
检索：RCSB 全文 "norovirus protruding domain" + "norovirus P domain"，取实验结构；
逐条下 CIF → 用本队列各型 P 域做一致率归属（最高型 ≥85% 记为同型，否则记「待定」）
→ 记录配体（糖残基链 / CHO、TCH 等胆汁酸 / 无）。
"""
import json
import os
import sys
import urllib.request

import gemmi
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.Seq import Seq

sys.stdout.reconfigure(encoding="utf-8")
BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "refs", "pdb")
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}
SUG = {"NAG", "FUC", "GAL", "GLC", "BGC", "A2G", "SIA", "NGA", "MAN", "GLA", "NDG", "BMA", "XYS"}
BILE = {"CHO", "TCH", "TUD", "GCD", "CBS", "BMA"}


def read_fasta(p):
    seqs, name, buf = {}, None, []
    for line in open(p, encoding="utf-8", errors="ignore"):
        line = line.strip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:], []
        elif name:
            buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


pdom = {}
for h, s in read_fasta(os.path.join(BASE, "refs", "norovirus_VP1.fasta")).items():
    g = h.split("|")[0].strip()
    aa = str(Seq(s.upper()[: len(s) // 3 * 3]).translate()).split("*")[0]
    if len(aa) > 480 and g not in pdom and g.startswith("GII."):
        pdom[g] = aa[219:539]

al = Align.PairwiseAligner()
al.mode = "global"
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -10
al.extend_gap_score = -0.5


def sc(a, b):
    A = al.align(a, b)[0]
    t = s = 0
    for (x0, x1), (y0, y1) in zip(A.aligned[0], A.aligned[1]):
        for k in range(x1 - x0):
            t += 1
            if a[x0 + k] == b[y0 + k]:
                s += 1
    return 100 * s / max(t, 1)


def search(term, rows=200):
    q = {"query": {"type": "terminal", "service": "full_text", "parameters": {"value": term}},
         "return_type": "entry",
         "request_options": {"paginate": {"start": 0, "rows": rows},
                             "results_content_type": ["experimental"]}}
    req = urllib.request.Request("https://search.rcsb.org/rcsbsearch/v2/query",
                                 data=json.dumps(q).encode(),
                                 headers={"Content-Type": "application/json"})
    return [r["identifier"] for r in json.loads(urllib.request.urlopen(req, timeout=60).read().decode())
            .get("result_set", [])]


ids = []
for t in ["norovirus protruding domain", "norovirus P domain", "norwalk virus P domain"]:
    for i in search(t):
        if i not in ids:
            ids.append(i)
print("候选条目", len(ids))

rows = []
for pid in ids:
    p = os.path.join(OUT, pid + ".cif")
    if not os.path.exists(p) or os.path.getsize(p) < 2000:
        try:
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pid}.cif", p)
        except Exception:
            continue
    try:
        st = gemmi.read_structure(p)
    except Exception:
        continue
    prof = []
    for ch in st[0]:
        res = [r for r in ch if r.name in AA3]
        if 270 <= len(res) <= 400:
            prof.append((ch.name, "".join(AA3[r.name] for r in res)))
    if not prof:
        continue
    best = max(((g, sc(q, s)) for _, s in prof for g, q in pdom.items()), key=lambda x: x[1])
    sug, bile = [], []
    for ch in st[0]:
        s = [r.name for r in ch if r.name in SUG]
        if s:
            sug.append("-".join(s))
        b = [r.name for r in ch if r.name in ("CHO", "TCH", "TUD", "CBS")]
        if b:
            bile.extend(b)
    rows.append({"PDB": pid, "同型": best[0], "一致率": round(best[1], 1),
                 "糖链": "; ".join(sorted(set(sug))), "胆汁酸": ",".join(sorted(set(bile)))})

import pandas as pdas  # noqa: E402

df = pdas.DataFrame(rows).sort_values(["同型", "一致率"], ascending=[True, False])
df.to_csv(os.path.join(BASE, "refs", "noro_pdomain_inventory.csv"), index=False, encoding="utf-8-sig")
g = df[df["一致率"] >= 85].groupby("同型").agg(
    n=("PDB", "size"),
    with_sugar=("糖链", lambda s: (s.str.len() > 0).sum()),
    sugar_list=("糖链", lambda s: "; ".join(sorted({x for x in s if x}))))
print(g.to_string())
print()
print(df[df["同型"].isin(["GII.1", "GII.13", "GII.22"])][
          ["PDB", "同型", "一致率", "糖链", "胆汁酸"]].to_string(index=False))
