# -*- coding: utf-8 -*-
"""contacts.py —— 位点接触集实测 + 规范编号偏移核对（吸收 TRCE-CN_final contacts 模型）。

科学口径：
  * 位点残基接触集必须来自 PDB 的 ≤4 Å 几何实测，而非文献并集或位点并集；
  * 接触集必须是所属位点残基的子集、无重复，apo 模板不得登记接触集；
  * 局部 PDB 残基号 → 规范 VP4 编号 的偏移须经实测核验（关键：6K2N/6K2O 链 A/B
    实为 63 而非配置文件里沿用的 64）。

用法：
  python tools/contacts.py --pdb 6K2N --pchain B --lchain G --lres A2G,GAL,NAG \
      --site site_3a --config config/ref/genotype_baseline.json [--offset 64] [--cutoff 4.0]
"""
import argparse
import json
from pathlib import Path

import numpy as np
import MDAnalysis as mda

ROOT = Path(__file__).resolve().parent.parent
REF_PDB = ROOT / "config" / "ref" / "ref_pdb"


def split_protein_ligand(pdb_path, pchain, lchain, lres):
    u = mda.Universe(str(pdb_path))
    prot = u.select_atoms(f"segid {pchain} and protein")
    lig = u.select_atoms(f"segid {lchain} and resname {' '.join(lres)}")
    if not len(prot):
        raise RuntimeError(f"{pdb_path} 无蛋白链 {pchain}")
    if not len(lig):
        raise RuntimeError(f"{pdb_path} 链 {lchain} 无配体糖 {lres}")
    return prot, lig


def contact_map(prot, lig, cutoff=4.0):
    """返回与配体任一组原子 ≤ cutoff Å 的蛋白残基号（PDB 局部编号，升序）。"""
    out = []
    for r in prot.residues:
        d = float(mda.lib.distances.distance_array(r.atoms.positions, lig.positions).min())
        if d <= cutoff:
            out.append(int(r.resid))
    return sorted(out)


def to_canonical(pdb_resnums, offset):
    """局部 PDB 编号 → 规范 VP4 编号：VP4 = 局部 + offset。"""
    return sorted(int(r) + offset for r in pdb_resnums)


def find_best_offset(pdb_resnums, site_residues, lo=0, hi=75):
    """搜索使实测接触集命中位点残基最多的偏移，返回 (best_offset, hit, total, scores)。

    覆盖 0（VP4 全长编号，如 5CB7/4DRV/4DS0/5VX9）与 63（Rotateq 株局部编号，
    如 6K2O/6K2N）。"""
    site = set(site_residues)
    scores = {}
    for off in range(lo, hi + 1):
        canon = set(to_canonical(pdb_resnums, off))
        scores[off] = len(canon & site)
    best = max(scores, key=scores.get)
    canon = set(to_canonical(pdb_resnums, best))
    return best, scores[best], len(pdb_resnums), scores


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--pchain", required=True, help="接触糖的蛋白链")
    ap.add_argument("--lchain", required=True, help="糖所在链")
    ap.add_argument("--lres", required=True, help="糖残基名，逗号分隔，如 A2G,GAL,NAG")
    ap.add_argument("--site", required=True, help="位点名（在 config 的 sites 里）")
    ap.add_argument("--config", required=True, help="genotype_baseline.json 路径")
    ap.add_argument("--offset", type=int, default=None, help="已登记的偏移（用于告警）")
    ap.add_argument("--cutoff", type=float, default=4.0)
    args = ap.parse_args()

    cfg = json.load(open(args.config, encoding="utf-8"))
    sites = (cfg.get("VP8*") or {}).get("sites") or {}
    if args.site not in sites:
        raise SystemExit(f"config 中无位点 {args.site}；现有：{sorted(sites)}")
    site_res = sites[args.site]["residues"]

    lres = set(args.lres.split(","))
    prot, lig = split_protein_ligand(REF_PDB / f"VP8_ref_{args.pdb}.pdb",
                                     args.pchain, args.lchain, lres)
    pdb_contacts = contact_map(prot, lig, args.cutoff)
    best, hit, total, scores = find_best_offset(pdb_contacts, site_res)

    # 校验：接触集须是位点残基子集、无重复
    canon_best = to_canonical(pdb_contacts, best)
    dup = [x for x in canon_best if canon_best.count(x) > 1]
    outside = sorted(set(canon_best) - set(site_res))

    print(f"[{args.pdb}] 受体链={args.pchain} 糖链={args.lchain} 接触(≤{args.cutoff}Å) 局部残基号={pdb_contacts}")
    print(f"[{args.pdb}] 最佳偏移={best}（命中位点 {hit}/{total}）")
    if args.offset is not None and args.offset != best:
        print(f"  offset_warning: 已登记偏移 {args.offset}，但实测最佳为 {best}"
              f"（登记值命中 {scores.get(args.offset, 0)}/{total}）")
    print(f"[{args.pdb}] 规范接触集(VP4)={canon_best}")
    print(f"[{args.pdb}] 位点 {args.site} 全集={site_res}")
    subset_ok = "是" if not outside else "否"
    print(f"[{args.pdb}] 校验: 重复={dup or '无'} 越界={outside or '无'} 子集={subset_ok}")
    if outside:
        print(f"[{args.pdb}] 提示: {sorted(outside)} 在接触集内但不在位点 {args.site} 定义中，"
              f"属实测接触、非配置校验错误；登记接触集时应保证其为位点残果子集。")
    return canon_best


if __name__ == "__main__":
    main()
