# -*- coding: utf-8 -*-
"""
场毒模型 + 晶体的 HBGA 界面接触实测（P09 的结构侧证据）

对每个体系：受体链与配体原子间最小重原子距离 ≤ cutoff（默认 4.0 Å）判定接触残基，
并单独报告"章节核心 9 残基"与"K8 site 1 残基"在本界面中的最小距离与是否成接触。

体系来源：
- 场毒：output/<strain>/04_glycan_dock/<glycan>/vina_pose.pdb（chain A 受体，chain X 配体）
- 晶体：.ci_artifacts/run-51745381890/merged/redock_validation/<target>/<chain>/receptor.pdb + ligand.pdb

输出：analysis/field_pocket_contacts.json
"""
from __future__ import annotations
import argparse, json, os, glob

THREE = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
         'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
         'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}


def load_atoms(path, receptor_chain=None, ligand_chain=None, receptor_file=True):
    """返回 (受体残基{num:(aa,[xyz...])}, 配体原子[xyz...])"""
    res, lig = {}, []
    for line in open(path, encoding="utf-8", errors="ignore"):
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        el = line[76:78].strip().upper()
        if el == "H":
            continue
        ch = line[21]
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        is_het = line.startswith("HETATM")
        if ligand_chain is not None:
            if ch == ligand_chain or (is_het and ligand_chain == "*"):
                lig.append(xyz); continue
            if receptor_chain and ch != receptor_chain:
                continue
        else:
            if is_het:
                lig.append(xyz); continue
            if receptor_chain and ch != receptor_chain:
                continue
        try:
            n = int(line[22:26])
        except ValueError:
            continue
        aa = THREE.get(line[17:20].strip(), "X")
        if n not in res:
            res[n] = (aa, [])
        res[n][1].append(xyz)
    return res, lig


def contacts(res, lig, cutoff=4.0):
    out = {}
    for n, (aa, atoms) in res.items():
        dmin = 1e9
        for a in atoms:
            for b in lig:
                d = ((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2) ** 0.5
                if d < dmin:
                    dmin = d
        out[n] = (aa, round(dmin, 2))
    hit = sorted([n for n, v in out.items() if v[1] <= cutoff])
    return out, hit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--cutoff", type=float, default=4.0)
    ap.add_argument("--glycan", default="A-HBGA")
    ap.add_argument("--crystal-root", default=".ci_artifacts/run-51745381890/merged/redock_validation")
    ap.add_argument("--chapter-core", default="154,155,172,174,184,185,209,212,216")
    ap.add_argument("--p9-site1", default="101,144,146,155,187,188,189,190,191")
    ap.add_argument("--field-mut", default="174,185,209")
    ap.add_argument("--out", default="analysis/field_pocket_contacts.json")
    a = ap.parse_args()

    core = [int(x) for x in a.chapter_core.split(",") if x.strip()]
    site1 = [int(x) for x in a.p9_site1.split(",") if x.strip()]
    muts = [int(x) for x in a.field_mut.split(",") if x.strip()]

    systems = []
    for sid in ["208162", "23511021", "32325041800134P249VP4F", "S09290"]:
        pose = os.path.join(a.root, "output", sid, "04_glycan_dock", a.glycan, "vina_pose.pdb")
        if not os.path.exists(pose):
            continue
        res, lig = load_atoms(pose, receptor_chain="A", ligand_chain="X")
        if not lig:
            continue
        tab, hit = contacts(res, lig, a.cutoff)
        systems.append({
            "system": f"model/{sid}/{a.glycan}", "kind": "field_model",
            "n_residues": len(res), "n_ligand_atoms": len(lig),
            "n_contacts": len(hit),
            "contact_residues": [f"{tab[n][0]}{n}" for n in hit],
            "core_set_measured": [{"resnum": n, "label": f"{tab[n][0]}{n}" if n in tab else None,
                                   "in_contact": n in hit,
                                   "min_dist_A": tab[n][1] if n in tab else None} for n in core],
            "p9_site1_measured": [{"resnum": n, "in_contact": n in hit,
                                   "min_dist_A": tab[n][1] if n in tab else None} for n in site1],
            "mutation_measured": [{"resnum": n, "label": f"{tab[n][0]}{n}" if n in tab else None,
                                   "in_contact": n in hit,
                                   "min_dist_A": tab[n][1] if n in tab else None} for n in muts],
        })

    # 晶体体系（重原子接触，直接从坐标读）
    for tgt, ch in [("5CB7", "B"), ("4DRV", "B"), ("4DS0", "B"), ("6K2N-G", "G"), ("6K2N-H", "H")]:
        rd = os.path.join(a.root, a.crystal_root, tgt, ch)
        rec = os.path.join(rd, "receptor.pdb"); lig_p = os.path.join(rd, "ligand.pdb")
        if not (os.path.exists(rec) and os.path.exists(lig_p)):
            continue
        res, rec_het = load_atoms(rec)
        res2, lig = load_atoms(lig_p, receptor_chain=None)
        if not lig:
            lig = [xyz for _, (aa, atoms) in res2.items() for xyz in atoms]
        if not lig:
            # ligand 文件里的原子全部当配体
            lig = [xyz for _, (aa, atoms) in res.items() for xyz in []]
        tab, hit = contacts(res, lig, a.cutoff)
        systems.append({
            "system": f"crystal/{tgt}/{ch}", "kind": "crystal",
            "n_residues": len(res), "n_ligand_atoms": len(lig),
            "n_contacts": len(hit),
            "contact_residues": [f"{tab[n][0]}{n}" for n in hit],
            "core_set_measured": [{"resnum": n, "in_contact": n in hit,
                                    "min_dist_A": tab[n][1] if n in tab else None} for n in core],
        })

    json.dump({"schema": "field_pocket_contacts/v1", "cutoff_A": a.cutoff,
               "systems": systems}, open(a.out, "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)

    for s in systems:
        print(f"\n[{s['kind']}] {s['system']}  受体残基 {s['n_residues']} 配体原子 {s['n_ligand_atoms']} 接触 {s['n_contacts']}")
        print("  接触: " + " ".join(s["contact_residues"]))
        if "mutation_measured" in s:
            print("  突变位点: " + "; ".join(
                f"{x['label']} {x['min_dist_A']} Å {'✓接触' if x['in_contact'] else '×'}" for x in s["mutation_measured"]))
        cc = [x for x in s["core_set_measured"] if x["in_contact"]]
        print(f"  章节核心9残基命中: {len(cc)}/9 " + (" ".join(str(x['resnum']) for x in cc) if cc else ""))
    print(f"\n写出 {a.out}")


if __name__ == "__main__":
    main()
