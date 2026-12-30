# -*- coding: utf-8 -*-
"""把 GII.13 晶体接触残基映射到本队列编号（经序列比对，不用 1:1 平移）"""
import json
import os
import sys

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
SUG = {"NAG", "FUC", "GAL", "GLC", "BGC", "A2G", "SIA", "NGA", "MAN", "GLA"}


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


def pdomain(geno):
    for h, s in read_fasta(os.path.join(BASE, "refs", "norovirus_VP1.fasta")).items():
        if h.split("|")[0].strip() == geno:
            aa = str(Seq(s.upper()[: len(s) // 3 * 3]).translate()).split("*")[0]
            if len(aa) > 480:
                return aa[219:539]
    return None


al = Align.PairwiseAligner()
al.mode = "global"
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -10
al.extend_gap_score = -0.5

# 5LKG（GII.17）的 8 个接触残基，作为比较锚
G17 = {347, 348, 349, 378, 380, 442, 443, 444}

ref = pdomain("GII.13")
for pid in ["5ZVC", "6JYN", "6JYS"]:
    st = gemmi.read_structure(os.path.join(OUT, pid + ".cif"))
    # 选与 GII.13 最像的链
    cand = []
    for ch in st[0]:
        res = [r for r in ch if r.name in AA3]
        if 270 <= len(res) <= 400:
            cand.append((ch.name, res))
    best = None
    for chname, res in cand:
        seq = "".join(AA3[r.name] for r in res)
        A = al.align(seq, ref)[0]
        # 打分：一致数
        same = 0
        for (x0, x1), (y0, y1) in zip(A.aligned[0], A.aligned[1]):
            for k in range(x1 - x0):
                if seq[x0 + k] == ref[y0 + k]:
                    same += 1
        if best is None or same > best[0]:
            best = (same, chname, res, seq, A)
    same, chname, res, seq, A = best
    # 建 crystal 残基序号 → 本队列 P 域下标
    m = {}
    ci = 0
    for (x0, x1), (y0, y1) in zip(A.aligned[0], A.aligned[1]):
        for k in range(x1 - x0):
            m[res[x0 + k].seqid.num] = y0 + k + 220  # 本队列 VP1 编号（P 域起 220）
    # 糖接触
    ns = gemmi.NeighborSearch(st, 4.0, 0).populate()
    contacts = set()
    gly = []
    for ch in st[0]:
        s = [r for r in ch if r.name in SUG]
        if not s:
            continue
        gly.append(f"{ch.name}:" + "-".join(r.name for r in s))
        for r in s:
            for a in r:
                for mk in ns.find_atoms(a.pos, "\0", radius=4.0):
                    cra = mk.to_cra(st[0])
                    if cra.chain.name == chname and cra.residue.name in AA3:
                        contacts.add(cra.residue.seqid.num)
    mapped = sorted(m.get(c, -1) for c in contacts)
    hit = [x for x in mapped if x in G17]
    print(f"{pid} 链{chname} 糖={'/'.join(sorted(set(gly)))}")
    print(f"   晶体编号接触残基: {sorted(contacts)}")
    print(f"   映射到本队列 VP1 编号: {mapped}")
    print(f"   与 5LKG 的 8 个位点重合: {hit}  ({len(hit)}/8)")
print("\n5LKG(GII.17) 位点集:", sorted(G17))

