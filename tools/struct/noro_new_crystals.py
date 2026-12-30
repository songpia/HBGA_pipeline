# -*- coding: utf-8 -*-
"""2026 年新入的四条 GII.17 复合物晶体：链/糖/接触残基/与 5F4O 的序列一致率。"""
import glob
import os
import sys

import gemmi
import numpy as np
from Bio import Align
from Bio.Align import substitution_matrices

sys.stdout.reconfigure(encoding="utf-8")
BASE = os.path.dirname(os.path.abspath(__file__))
PDB = os.path.join(BASE, "refs", "pdb")
SUGAR = {"NAG", "GAL", "GLC", "FUC", "GLA", "BGC", "NDG", "XYS", "MAN", "A2G", "BMA", "LAT", "DFL", "LND"}
al = Align.PairwiseAligner()
al.mode = "global"
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -10
al.extend_gap_score = -0.5
ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def analyse(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    prot = []
    tot = {}
    for ch in st[0]:
        seq = "".join(ONE.get(r.name, "X") for r in ch if r.name in ONE)
        if len(seq) > 100:
            tot[ch.name] = (ch, seq)
    ligs = {}
    for ch in st[0]:
        for r in ch:
            if r.name in SUGAR:
                ligs.setdefault(ch.name, []).append(r)
    return tot, ligs


def contacts(chains, lig_res, cutoff=4.0):
    out = {}
    for name, (chain, _seq) in chains.items():
        for res in chain:
            if res.name not in ONE:
                continue
            for lr in lig_res:
                for a in res:
                    for b in lr:
                        if a.pos.dist(b.pos) <= cutoff:
                            out.setdefault(name, set()).add(res.seqid.num)
                            break
    return {k: sorted(v) for k, v in out.items()}


ref_seq = None
for pid in ["5F4O", "28WR", "28ZE", "29AG", "29BS"]:
    p = os.path.join(PDB, pid + (".pdb" if pid == "5F4O" else ".cif"))
    tot, ligs = analyse(p)
    chains_desc = {k: (v[0].name, len(v[1])) for k, v in tot.items()}
    names = list(tot)
    main = tot[names[0]][1]
    if ref_seq is None:
        ref_seq = main
    a = al.align(ref_seq, main)[0]
    idn = sum(1 for blk in a.aligned[0] for _ in range(blk[1] - blk[0])) and a.score
    print(f"{pid}: 蛋白链 {chains_desc}；糖链 {[(k, len(v)) for k, v in ligs.items()]}")
    print("     糖残基种类", sorted({r.name for v in ligs.values() for r in v}))
    for lc, lres in ligs.items():
        print(f"     糖链 {lc} → 接触残基", contacts(tot, lres))
    print(f"     与 5F4O 序列比对得分 {a.score}，长度 {len(main)}/参考 {len(ref_seq)}")
