"""Vina-Carb CHI 诊断：判断 CHI 项为何恒为 0。

用法（CI 内）：
    python tools/chi_probe.py --target BLIND01_CORE2
输出：output/chi_probe/<target>/probe.json，以及 score_only.log 等证据。

检查项：
 1) VINA_CARB 环境变量与 canonicals.txt 是否可达；
 2) 配体 pdbqt 的原子名是否保留 C1/C2/C3/C4/C5/O5/C6/O6/O1/O3/O4；
 3) vina-carb --score_only 下 chi 列是否非零；
 4) 以 6K2N 晶体自带糖（标准命名，未迁移）做同口径对照。
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import redock_config as rc
import redock_validation as rv

SUGAR = ("C1", "C2", "C3", "C4", "C5", "O5", "C6", "O6", "O1", "O3", "O4")


def lig_names(pdbqt):
    names, types = [], []
    for line in open(pdbqt, encoding="utf-8", errors="ignore"):
        if line.startswith(("ATOM", "HETATM")):
            names.append(line[12:16].strip())
            types.append(line[77:79].strip() if len(line) > 78 else "")
    return names, types


def receptor_only(pdb_in, chain, out):
    keep = []
    for line in open(pdb_in, encoding="utf-8", errors="ignore"):
        if line.startswith(("ATOM", "HETATM", "TER", "END")) and line[21] == chain:
            keep.append(line)
    out.write_text("".join(keep) + "END\n", encoding="utf-8")
    return out


def score_only(bin_path, receptor, ligand, outdir, tag):
    log = Path(outdir) / ("score_only_%s.log" % tag)
    cmd = [str(bin_path), "--score_only", "--receptor", str(receptor), "--ligand", str(ligand)]
    p = subprocess.run(cmd, capture_output=True, text=True, errors="ignore", timeout=900)
    log.write_text(p.stdout + "\n--- stderr ---\n" + p.stderr, encoding="utf-8")
    chi = None
    m = re.search(r"\n\s*1\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", p.stdout)
    if m:
        chi = float(m.group(2))
    if chi is None:
        m = re.search(r"chi\s+energy[^0-9\-]*(-?\d+\.\d+)", p.stdout, re.I)
        if m:
            chi = float(m.group(1))
    return chi, str(log)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--config", default="config/redock/targets.yaml")
    ap.add_argument("--out", default="output/chi_probe")
    a = ap.parse_args()

    cfg = rc.load_config(a.config)
    t = rc.resolve_targets(cfg, a.config, {a.target})[0]
    outdir = Path(a.out) / a.target
    outdir.mkdir(parents=True, exist_ok=True)

    vc = os.environ.get("VINA_CARB", "")
    can = Path(vc) / "autodock_vina_1_1_2/src/lib/canonicals.txt" if vc else None
    probe = {
        "target": t.target_id,
        "mode": t.mode,
        "vina_carb_env": vc,
        "vina_carb_bin": str(rv.VINA_CARB_BIN),
        "canonicals_exists": bool(can and can.exists()),
    }

    pdb = Path(cfg["defaults"]["pdb_dir"]) / t.raw["pdb"]
    lig_pdb = rv.extract_ligand_pdb(pdb, t.ligand_selection.chains[0],
                                    set(t.ligand_selection.resnames),
                                    outdir / "ligand_from_pdb.pdb",
                                    resseq_ranges=t.ligand_selection.resseq_ranges,
                                    exclude_resnames=set(t.ligand_selection.exclude_resnames))
    lig_pdbqt = rv.prepare_ligand_carb(lig_pdb, outdir)
    rec_pdb = receptor_only(pdb, t.receptor_chain or "A", outdir / "receptor_only.pdb")
    rec_pdbqt = rv.prepare_receptor(rec_pdb, outdir / "rec")

    names, types = lig_names(lig_pdbqt)
    probe["ligand_atoms"] = len(names)
    probe["sugar_names_present"] = {n: (n in names) for n in SUGAR}
    probe["atom_types"] = sorted(set(types))
    probe["names_head"] = names[:14]

    chi, log = score_only(rv.VINA_CARB_BIN, rec_pdbqt, lig_pdbqt, outdir, "pred")
    probe["chi_score_only"] = chi
    probe["score_log"] = log

    ref_pdb = Path(cfg["defaults"]["pdb_dir"]) / "VP8_ref_6K2N.pdb"
    if ref_pdb.exists():
        rl = rv.extract_ligand_pdb(ref_pdb, "G", {"A2G", "GAL", "NAG"},
                                   outdir / "ref_ligand.pdb", resseq_ranges=[(1, 3)],
                                   exclude_resnames={"HOH", "GOL"})
        rq = rv.prepare_ligand_carb(rl, outdir / "ref")
        rnames, rtypes = lig_names(rq)
        probe["ref_sugar_names_present"] = {n: (n in rnames) for n in SUGAR}
        probe["ref_atom_types"] = sorted(set(rtypes))
        rchi, rlog = score_only(rv.VINA_CARB_BIN, rec_pdbqt, rq, outdir, "ref")
        probe["ref_chi_score_only"] = rchi
        probe["ref_score_log"] = rlog

    (outdir / "probe.json").write_text(json.dumps(probe, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(probe, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
