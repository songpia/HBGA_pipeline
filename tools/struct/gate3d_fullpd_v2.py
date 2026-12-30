# -*- coding: utf-8 -*-
"""完整 P 域模型 vs GII.17 自有晶体 / 4OP7 的 Cα 叠合。
对应关系由序列比对给出（不用固定编号偏移——晶体内部有缺失残基，固定偏移会在缺口后整体错位）。"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices

sys.stdout.reconfigure(encoding="utf-8")
BASE = os.path.dirname(os.path.abspath(__file__))
PDB = os.path.join(BASE, "refs", "pdb")
MOD = os.path.join(BASE, sys.argv[1] if len(sys.argv) > 1 else "fold_stage2pd_v2")
SITES = [347, 348, 349, 378, 380, 442, 443, 444]
AA1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
       "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
       "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}

al = Align.PairwiseAligner()
al.mode = "global"
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -10
al.extend_gap_score = -0.5


def read_chain(path, ch="A"):
    xyz, seq = {}, {}
    for line in open(path, encoding="utf-8", errors="ignore"):
        if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == ch:
            rs = int(line[22:26])
            xyz[rs] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            seq[rs] = AA1.get(line[17:20].strip(), "X")
    return xyz, seq


def correspondence(mseq, cseq):
    """返回 {模型残基号: 晶体残基号}，按全局比对块逐位对应"""
    mk, ck = sorted(mseq), sorted(cseq)
    ms = "".join(mseq[k] for k in mk)
    cs = "".join(cseq[k] for k in ck)
    a = al.align(ms, cs)[0]
    cor = {}
    for (x0, x1), (y0, y1) in zip(a.aligned[0], a.aligned[1]):
        for k in range(x1 - x0):
            cor[mk[x0 + k]] = ck[y0 + k]
    return cor


def fit(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, S, Vt = np.linalg.svd(Pc.T @ Qc)
    best = None
    for R in (U @ Vt, Vt.T @ U.T):
        if np.linalg.det(R) < 0:
            continue
        r = float(np.sqrt(((Pc @ R.T - Qc) ** 2).sum(1).mean()))
        if best is None or r < best[0]:
            best = (r, R, P.mean(0), Q.mean(0))
    return best[1], best[2], best[3], best[0]


# 自检：同源两拷贝
a5, _ = read_chain(os.path.join(PDB, "5F4O.pdb"), "A")
b5, _ = read_chain(os.path.join(PDB, "5F4O.pdb"), "B")
common = sorted(set(a5) & set(b5))
R0, Pm0, Qm0, r0 = fit(np.array([a5[k] for k in common]), np.array([b5[k] for k in common]))
print("自检 5F4O A-B RMSD", round(r0, 2), "（应 <1）")
assert r0 < 1.0

rows, site_rows = [], []
for f in sorted(glob.glob(os.path.join(MOD, "*", "*rank_001*.pdb"))):
    strain = os.path.basename(f).split("_")[0]
    m, mseq = read_chain(f)
    sc = os.path.join(os.path.dirname(f), os.path.basename(f).replace(
        "unrelaxed_rank_001", "scores_rank_001").replace(".pdb", ".json"))
    plddt = ptm = None
    if os.path.exists(sc):
        js = json.load(open(sc))
        plddt = round(float(np.mean(js["plddt"])), 2)
        ptm = round(float(js.get("ptm", float("nan"))), 3)
    for cid in ["5F4O", "5LKG", "5ZV7", "4OP7"]:
        cpath = os.path.join(PDB, cid + ".pdb")
        if not os.path.exists(cpath):
            continue
        c, cseq = read_chain(cpath)
        cor = correspondence(mseq, cseq)
        keys = sorted(cor)
        P = np.array([m[k] for k in keys])
        Q = np.array([c[cor[k]] for k in keys])
        R, Pm, Qm, r_all = fit(P, Q)
        idn = float(np.mean([mseq[k] == cseq[cor[k]] for k in keys]))
        # 框架：去掉两端 5 个与位点 ±3（按晶体编号判断）
        excl = set(keys[:5]) | set(keys[-5:])
        site_cryst = {cor[k] for k in keys} & set(SITES)
        excl |= {k for k in keys if cor[k] in SITES}
        core = [i for i, k in enumerate(keys) if k not in excl]
        rc = (P[core] - Pm) @ R.T - (Q[core] - Qm)
        r_core = float(np.sqrt((rc ** 2).sum(1).mean()))
        disp = {}
        for s in SITES:
            mks = [k for k in keys if cor[k] == s]
            if mks:
                mk = mks[0]
                disp[s] = float(np.linalg.norm((m[mk] - Pm) @ R.T - (c[s] - Qm)))
        vals = np.array(list(disp.values()))
        rows.append({"模型": strain, "参照": cid, "对应残基": len(keys),
                     "序列一致率": f"{idn*100:.1f}%", "全局RMSD": round(r_all, 2),
                     "框架RMSD": round(r_core, 2),
                     "位点回收": f"{len(site_cryst)}/{len(SITES)}",
                     "位点中位": round(float(np.median(vals)), 2),
                     "位点最大": round(float(vals.max()), 2),
                     "≤2.0占比": f"{int((vals <= 2.0).sum() / len(vals) * 100)}%",
                     "pLDDT": plddt, "pTM": ptm})
        for s, v in disp.items():
            site_rows.append({"模型": strain, "参照": cid, "晶体残基": s,
                              "模型残基": [k for k in keys if cor[k] == s][0],
                              "Cα位移": round(v, 2)})

sm = pd.DataFrame(rows)
sp = pd.DataFrame(site_rows)
tag = "v2" if "v2" in MOD else "v1"
sm.to_csv(os.path.join(BASE, "refs", f"gate3d_fullpd_summary_{tag}.csv"), index=False, encoding="utf-8-sig")
sp.to_csv(os.path.join(BASE, "refs", f"gate3d_fullpd_sites_{tag}.csv"), index=False, encoding="utf-8-sig")
print(sm.to_string(index=False))
