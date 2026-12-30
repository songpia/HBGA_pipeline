# -*- coding: utf-8 -*-
"""为诺如 GII.17 的自重对接（self_dock）准备二聚体受体 PDB 与专用 target 配置。

为什么要二聚体：GII.17 的糖位点跨二聚体界面——5LKG 的 C 链糖一边接触 A 链 347/348/349/378，
另一边接触 B 链 442/443/444；5ZV7 同理。只给单条链，442–444 侧的口袋壁缺失，位姿会漂，
接触回收必然掉。做法是把 B 链原子重编号到 1000+ 后并入 A 链（单一链标签，符合现有
redock_validation 的单受体链假设），位点集相应地写成 [347,348,349,378,1442,1443,1444]。
"""
import os
import re
import sys

sys.stdout.reconfigure(encoding="utf-8")
BASE = os.path.dirname(os.path.abspath(__file__))
PDB_SRC = os.path.join(BASE, "refs", "pdb")
REPO = os.environ.get("HBGA_REPO", os.path.dirname(os.path.abspath(__file__)))
REF_PDB = os.path.join(REPO, "config", "ref", "ref_pdb")

LIG_RES = {"GLC", "GAL", "FUC", "GLA", "NAG", "BGC"}
DROP_RES = {"HOH", "GOL", "EDO", "WAT", "SO4", "NA", "CL", "MG", "ZN", "K", "CA", "PEG", "PGE"}
MERGE = {"5LKG": ("A", "B", "C"), "5ZV7": ("A", "B", "C")}  # (主链, 并入链, 配体链)


def rewrite(src, dst, chain_a, chain_b, lig_chain, offset=1000):
    out, serial = [], 0
    contacts = {}
    for line in open(src, encoding="utf-8", errors="ignore"):
        if line.startswith("END"):
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        ch = line[21]
        rn = line[17:20].strip()
        if ch not in (chain_a, chain_b, lig_chain):
            continue
        if rn in DROP_RES:
            continue
        if ch == lig_chain and rn not in LIG_RES:
            continue
        rs = int(line[22:26])
        if ch == chain_b:
            ch, rs = chain_a, rs + offset
        serial += 1
        out.append(f"{line[:6]}{serial:5d}{line[11:21]}{ch}{rs:4d}{line[26:]}")
    open(dst, "w", encoding="utf-8").write("".join(out) + "END\n")
    return len(out)


def contact_set(path, lig_chain, cutoff=4.0):
    prot, lig = [], []
    for line in open(path, encoding="utf-8", errors="ignore"):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        rn = line[17:20].strip()
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if line[21] == lig_chain and rn in LIG_RES:
            lig.append(xyz)
        elif line[21] != lig_chain and line.startswith("ATOM"):
            prot.append((int(line[22:26]), xyz))
    res = set()
    for a in lig:
        for rs, b in prot:
            if sum((a[i] - b[i]) ** 2 for i in range(3)) <= cutoff ** 2:
                res.add(rs)
    return sorted(res)


for pid, (ca, cb, cl) in MERGE.items():
    dst = os.path.join(REF_PDB, f"VP1_ref_{pid}_dimer.pdb")
    n = rewrite(os.path.join(PDB_SRC, pid + ".pdb"), dst, ca, cb, cl)
    print(f"{pid} → {os.path.basename(dst)} 原子 {n}；位点集 {contact_set(dst, cl)}")
