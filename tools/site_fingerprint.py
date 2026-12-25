# -*- coding: utf-8 -*-
"""位点归属实测：从晶体复合物（受体+配体）直接计算 ≤4 Å 接触残基集。

用途（P10 重核）：
 1) 判定每个晶体复合物的糖结合位点归属（site 1 = P[9]/P[14] 支系；site 2 = P[8] 支系）；
 2) 检验章节报告沿用的核心残基集（6K2O 编号 154/155/172/174/184/185/209/212/216）
    是否出现在 P[9]/P[14] 的真实接触界面；
 3) 因部分结构编号被重写，按残基号整体平移搜索对齐（报告最优偏移 k）。
"""
import argparse
import json
import re
from pathlib import Path

CONTACT_CUTOFF = 4.0

SITE_REF = {
    "5CB7": ("site 1 (P[9] K8)", [101, 144, 146, 155, 187, 188, 189, 190, 191]),
    "4DRV": ("site 1 (P[14] HAL1166)", [101, 144, 146, 155, 187, 188, 189, 190]),
    "4DS0": ("site 1 (P[14] HAL1166)", [101, 144, 146, 155, 187, 188, 189, 190]),
    "6K2N-G": ("site 2 (P[8])", [81, 167, 174, 184, 185, 209, 212, 216]),
    "6K2N-H": ("site 2 (P[8])", [81, 167, 174, 184, 185, 209, 212, 216]),
}

CHAPTER_CORE = [154, 155, 172, 174, 184, 185, 209, 212, 216]
THREE2ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
             "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
             "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def read_pdb(path):
    atoms = []
    for line in Path(path).read_text(encoding="utf-8", errors="ignore").splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue
        elem = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
        if elem == "H":
            continue
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue
        atoms.append((line[21].strip() or "A", int(line[22:26]), line[26].strip(),
                      line[17:20].strip(), (x, y, z)))
    return atoms


def contacts(receptor, ligand, cutoff=CONTACT_CUTOFF):
    c2 = cutoff * cutoff
    best = {}
    for rc, rs, ic, rn, rxyz in receptor:
        rx, ry, rz = rxyz
        for lat in ligand:
            lx, ly, lz = lat[4]
            d2 = (rx - lx) ** 2 + (ry - ly) ** 2 + (rz - lz) ** 2
            if d2 <= c2:
                key = (rc, rs, ic, rn)
                d = d2 ** 0.5
                if key not in best or d < best[key]:
                    best[key] = d
    return best


def best_shift(nums, ref_nums, span=60):
    best = (0, [])
    for k in range(-span, span + 1):
        hit = sorted({n - k for n in nums} & set(ref_nums))
        if len(hit) > len(best[1]):
            best = (k, hit)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=r".ci_artifacts/run-51745381890/merged/redock_validation")
    ap.add_argument("--out", default="analysis/site_fingerprint.json")
    ap.add_argument("--cutoff", type=float, default=CONTACT_CUTOFF)
    args = ap.parse_args()

    root = Path(args.input)
    results = []
    for inst, (label, ref_nums) in SITE_REF.items():
        d = root / inst
        if not d.exists():
            c = list(root.glob(inst))
            d = c[0] if c else d
        sub = [p for p in d.iterdir() if p.is_dir()] if d.exists() else []
        if sub:
            d = sub[0]
        rp, lp = d / "receptor.pdb", d / "ligand.pdb"
        if not (rp.exists() and lp.exists()):
            print("[skip] %s" % inst)
            continue
        cmap = contacts(read_pdb(rp), read_pdb(lp), args.cutoff)
        rec = [("%s%d" % (THREE2ONE.get(rn, "X"), rs), rs, rn, d0) for (ch, rs, ic, rn), d0 in cmap.items()]
        rec.sort(key=lambda t: t[1])
        nums = [r[1] for r in rec]
        k, hit = best_shift(nums, ref_nums)
        chapter_hit = sorted(set(nums) & set(CHAPTER_CORE))
        results.append({
            "instance": inst,
            "dir": str(d),
            "site_label": label,
            "n_contacts": len(rec),
            "contact_residues": [r[0] for r in rec],
            "contact_numbers": sorted(nums),
            "min_distances": {r[0]: round(r[3], 2) for r in rec},
            "reference_numbers": ref_nums,
            "best_number_shift": k,
            "reference_hit": hit,
            "reference_recovery": round(len(hit) / len(ref_nums), 3),
            "chapter_core_hit": chapter_hit,
            "chapter_core_recovery": round(len(chapter_hit) / len(CHAPTER_CORE), 3),
        })
        print("[fp] %-7s %-24s 接触%2d ｜ 文献位点回收 %d/%d (shift=%+d) ｜ 章节核心集命中 %s"
              % (inst, label, len(rec), len(hit), len(ref_nums), k,
                 ("、".join(str(n) for n in chapter_hit) or "无")))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"cutoff_A": args.cutoff, "source": str(root), "instances": results},
                              ensure_ascii=False, indent=2), encoding="utf-8")
    print("[out] %s" % out)


if __name__ == "__main__":
    main()
