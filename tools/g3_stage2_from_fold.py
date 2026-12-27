"""阶段 2（CI 版）：把折叠得到的逐株 VP7 单体当作“游离态”，与实验闭态（4V7Q / 8BP8 三聚体）
的 SASA 基线逐位对比，输出逐株 free-vs-closed 表。

判据与本地实验版一致：
  Δ = 游离 − 闭态
  Δ >  5 Å²           → 装配接口位点（在颗粒里被邻 protomer 挡住）
  Δ < -5 Å²           → 闭态外露（多为晶格/构象差异，标记待核）
  |Δ| <= 5 Å² 且 游离 < 5 Å² → 始终埋藏
  |Δ| <= 5 Å² 且 游离 >= 5 Å² → 始终暴露

用法：
  python tools/g3_stage2_from_fold.py --out-dir output/g3vp7/<strain> --strain <strain> \
      --baseline config/modeling/g3vp7/closed_baseline.json --dst output/g3vp7/stage2/<strain>_free_vs_closed.json
"""
from __future__ import annotations

import argparse
import glob
import json
import os

from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

SITES = {"CLDN3": [74, 80, 82, 109, 113],
         "CNP": list(range(161, 170)),
         "LDV": [237, 238, 239],
         "GPR": [253, 254, 255],
         "表位": [194, 208, 210, 211, 212, 213, 214, 217, 220, 232, 238, 242, 266]}


def sasa_of(pdb: str):
    st = PDBParser(QUIET=True).get_structure("s", pdb)
    sr = ShrakeRupley()
    sr.compute(st[0], level="R")
    chain_id = [c.id for c in st[0]][0]
    ch = st[0][chain_id]
    vals = {r.id[1]: float(r.sasa) for r in ch if r.id[0] == " "}
    seq = "".join(seq1(r.resname) for r in ch if r.id[0] == " ")
    return vals, seq


def kind_of(free, d):
    if free is None:
        return "未建模"
    if d is None:
        return "无闭态参照"
    if d > 5.0:
        return "装配接口位点"
    if d < -5.0:
        return "闭态外露（待核）"
    return "始终埋藏" if free < 5.0 else "始终暴露"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--strain", required=True)
    ap.add_argument("--baseline", required=True)
    ap.add_argument("--dst", required=True)
    a = ap.parse_args()

    cand = sorted(glob.glob(os.path.join(a.out_dir, "*rank_001*.pdb")))
    cand = [c for c in cand if "unrelaxed" in c] or cand
    if not cand:
        print(f"no rank_001 pdb in {a.out_dir}")
        return 1
    free, seq = sasa_of(cand[0])
    base = json.load(open(a.baseline, encoding="utf-8"))["rows"]

    rows = {}
    for grp, sites in SITES.items():
        for pos in sites:
            key = f"{grp}:{pos}"
            fs = free.get(pos)
            b = base.get(key, {})
            c4, c8 = b.get("sasa_closed_4V7Q"), b.get("sasa_closed_8BP8")
            d4 = None if fs is None or c4 is None else round(fs - c4, 1)
            d8 = None if fs is None or c8 is None else round(fs - c8, 1)
            rows[key] = {"aa": b.get("aa", "-"),
                         "sasa_free": None if fs is None else round(fs, 1),
                         "sasa_closed_4V7Q": c4, "sasa_closed_8BP8": c8,
                         "d_4v7q": d4, "d_8bp8": d8,
                         "kind": kind_of(fs, d4)}

    out = {"strain": a.strain, "free_source": os.path.basename(cand[0]),
           "free_model_len": len(seq), "rows": rows}
    os.makedirs(os.path.dirname(a.dst) or ".", exist_ok=True)
    json.dump(out, open(a.dst, "w", encoding="utf-8"), ensure_ascii=False, indent=2)

    print(f"[stage2] {a.strain}  model={os.path.basename(cand[0])}  van={len(seq)}aa  -> {a.dst}")
    for key in ("CLDN3:74", "CLDN3:109", "CNP:164", "LDV:238", "GPR:254", "表位:266"):
        r = rows.get(key, {})
        print(f"  {key:12s} free={r.get('sasa_free')}  closed4={r.get('sasa_closed_4V7Q')}  "
              f"d4={r.get('d_4v7q')}  {r.get('kind')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
