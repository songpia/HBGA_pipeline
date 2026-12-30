# -*- coding: utf-8 -*-
"""罕见型别（GII.1/GII.13/GII.22）糖结合晶体：标题、配体、接触残基（用型别参照链做归属）"""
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
LIST = ["4ROX", "4RPD", "4QVJ", "6GVZ", "6GW0", "5ZV9", "5ZVC", "6JYO", "6JYN", "6JYR", "6JYS",
        "4RM0", "4RLZ", "22XH", "22ZW", "22ZV", "9OLT", "9EDO", "9EDN", "6GW4"]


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
    if len(aa) > 480 and g not in pdom and g in ("GII.1", "GII.13", "GII.17", "GII.22", "GII.4"):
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


def meta(pid):
    try:
        e = json.loads(urllib.request.urlopen(
            f"https://data.rcsb.org/rest/v1/core/entry/{pid}", timeout=30).read().decode())
        return e["struct"]["title"], e.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0]
    except Exception:
        return "", None


out = []
for pid in LIST:
    p = os.path.join(OUT, pid + ".cif")
    if not os.path.exists(p) or os.path.getsize(p) < 2000:
        try:
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pid}.cif", p)
        except Exception:
            print(pid, "下载失败")
            continue
    st = gemmi.read_structure(p)
    prof = []
    for ch in st[0]:
        res = [r for r in ch if r.name in AA3]
        if 270 <= len(res) <= 400:
            prof.append((ch.name, "".join(AA3[r.name] for r in res)))
    if not prof:
        continue
    chname, chseq = max(prof, key=lambda x: max(sc(q, x[1]) for q in pdom.values()))
    rk = sorted(((g, round(sc(q, chseq), 1)) for g, q in pdom.items()), key=lambda x: -x[1])
    # 接触残基（该链与糖 4 Å）
    ns = gemmi.NeighborSearch(st, 4.0, 0).populate()
    contacts, gly = set(), []
    for ch in st[0]:
        s = [r for r in ch if r.name in SUG]
        if not s:
            continue
        gly.append(f"{ch.name}:" + "-".join(r.name for r in s))
        for r in s:
            for a in r:
                for m in ns.find_atoms(a.pos, "\0", radius=4.0):
                    cra = m.to_cra(st[0])
                    if cra.chain.name == chname and cra.residue.name in AA3:
                        contacts.add((cra.residue.seqid.num, AA3[cra.residue.name]))
    contacts = sorted(contacts)
    title, res = meta(pid)
    out.append({"PDB": pid, "分辨率": res, "链": chname, "归属": rk[0][0], "一致率": rk[0][1],
                "次高": f"{rk[1][0]} {rk[1][1]}%", "糖链": "; ".join(gly) or "无糖",
                "接触残基数": len(contacts),
                "接触残基": ",".join(f"{n}{aa}" for n, aa in contacts), "标题": title})
    print(f"{pid} {res} {rk[0][0]} {rk[0][1]}% | {out[-1]['糖链'][:50]} | n={len(contacts)} | {title[:60]}")

json.dump(out, open(os.path.join(BASE, "refs", "rare_noro_glycan_detail.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("已写 refs/rare_noro_glycan_detail.json")
