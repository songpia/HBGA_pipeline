# -*- coding: utf-8 -*-
"""从坐标文件里把每条 entry 的糖残基原样列出来（链、残基名、原子数、与前一位连接）"""
import os
import sys
from collections import defaultdict

import gemmi

sys.stdout.reconfigure(encoding="utf-8")
OUTDIR = r""
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE HIC HID HIE CYX".split())
ENTRIES = ["5VX5", "5VX9", "6K2N", "6K2O", "5YMS", "5YMT", "4YG0", "4YG6", "3SIT", "7KHU", "7KI5", "6OAI", "5VKS", "9JAK", "5CB7"]

for pid in ENTRIES:
    p = None
    for ext in (".cif", ".pdb"):
        q = os.path.join(OUTDIR, pid + ext)
        if os.path.exists(q):
            p = q
            break
    if not p:
        print(pid, "无坐标")
        continue
    st = gemmi.read_structure(p)
    st.setup_entities()
    sugars = defaultdict(list)
    for ch in st[0]:
        for r in ch:
            if r.name in AA or r.name in ("HOH", "SO4", "NA", "PO4", "GOL", "PGE", "MRD", "CL", "MG", "ZN", "EDO", "PEG"):
                continue
            sugars[(ch.name, r.seqid.num)].append((r.name, len(list(r))))
    print("=" * 6, pid)
    for (ch, num), lst in sorted(sugars.items()):
        print(f"  {ch} {num}: " + " → ".join(f"{n}({k}原子)" for n, k in lst))
