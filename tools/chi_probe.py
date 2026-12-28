"""Vina-Carb CHI 诊断（v2）：定位 CHI 恒零的真实原因，并给出"是否已修好"的判据。

用法（CI 内）：python tools/chi_probe.py --target BLIND01_CORE2

诊断链（每条都留证据，写进 probe.json）：
 1) VINA_CARB 环境变量与 canonicals.txt 可达性；
 2) 配体 PDB 是否被正确切分（单行超长记录会让下游只认出 1 个残基）；
 3) 配体 PDBQT 是否保留标准糖原子名 O5/C1/O1… 且带 ROOT/BRANCH 扭转树（torsions>0）；
 4) 真实短对接（exhaustiveness=1）日志里的 chi_energy 是否非零；
 5) 酸试验：6K2N 晶体自带 core-2 糖对自己的受体做短对接，chi 若非零说明引擎链路完好，
    此时残余问题只会落在"迁移糖位/受体"一侧，而不是打分引擎。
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


def _jsonable(obj):
    """numpy 标量（float32/int64 等）转成 Python 原生类型，避免 json 序列化报错。"""
    for attr in ("item", "tolist"):
        if hasattr(obj, attr):
            try:
                return getattr(obj, attr)()
            except Exception:
                pass
    return str(obj)


def pdb_record_stats(pdb):
    lines = open(pdb, encoding="utf-8", errors="ignore").read().splitlines()
    over = [len(ln) for ln in lines if len(ln) > 90 and ln.startswith(("ATOM", "HETATM"))]
    n_atom = sum(1 for ln in lines if ln.startswith(("ATOM", "HETATM")))
    return {"n_lines": len(lines), "n_atom_records": n_atom,
            "oversized_records": len(over), "max_len": max([len(x) for x in lines] or [0])}


def pdbqt_stats(pdbqt):
    lines = open(pdbqt, encoding="utf-8", errors="ignore").read().splitlines()
    names, types = [], []
    for ln in lines:
        if ln.startswith(("ATOM", "HETATM")):
            names.append(ln[12:16].strip())
            types.append(ln[77:79].strip() if len(ln) > 78 else "")
    tors = sum(1 for ln in lines if ln.startswith("BRANCH"))
    return {"n_atoms": len(names),
            "sugar_names_present": {n: (n in names) for n in SUGAR},
            "atom_types": sorted(set(types)),
            "n_torsions": tors,
            "torsdof": [ln for ln in lines if ln.startswith("TORSDOF")],
            "names_head": names[:12]}


def chi_from_log(log_text):
    vals = [float(m.group(1)) for m in
            re.finditer(r"chi_energy:\s*(-?\d+\.?\d*)", log_text)]
    if not vals:
        return {"n_poses": 0, "chi_energy_absmax": None, "chi_energy_vals_head": []}
    return {"n_poses": len(vals), "chi_energy_absmax": max(abs(v) for v in vals),
            "chi_energy_vals_head": vals[:5]}


def mini_dock(bin_path, receptor, ligand, center, size, log_path):
    cmd = [str(bin_path), "--receptor", str(receptor), "--ligand", str(ligand),
           "--center_x", "%.3f" % center[0], "--center_y", "%.3f" % center[1],
           "--center_z", "%.3f" % center[2],
           "--size_x", "%.1f" % size[0], "--size_y", "%.1f" % size[1],
           "--size_z", "%.1f" % size[2],
           "--exhaustiveness", "1", "--num_modes", "2", "--seed", "20261224",
           "--cpu", "2"]
    p = subprocess.run(cmd, capture_output=True, text=True, errors="ignore", timeout=1800)
    text = p.stdout + "\n--- stderr ---\n" + p.stderr
    Path(log_path).write_text(text, encoding="utf-8")
    out = chi_from_log(text)
    out["returncode"] = p.returncode
    return out


def receptor_only(pdb_in, chain, out):
    keep = []
    for line in open(pdb_in, encoding="utf-8", errors="ignore").read().splitlines():
        if len(line) < 22:
            if line.startswith(("TER", "END")):
                keep.append(line)
            continue
        if line.startswith(("ATOM", "HETATM", "TER", "END")) and line[21] == chain:
            keep.append(line)
    Path(out).write_text("\n".join(keep) + "\nEND\n", encoding="utf-8")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--config", default="config/redock/targets.yaml")
    ap.add_argument("--out", default="output/chi_probe")
    a = ap.parse_args()

    cfg = rc.load_config(a.config)
    t = rc.resolve_targets(cfg, a.config, {a.target})[0]
    outdir = Path(a.out) / a.target
    (outdir / "ref").mkdir(parents=True, exist_ok=True)

    vc = os.environ.get("VINA_CARB", "")
    can = Path(vc) / "autodock_vina_1_1_2/src/lib/canonicals.txt" if vc else None
    probe = {"target": t.target_id, "mode": t.mode,
             "vina_carb_env": vc, "vina_carb_bin": str(rv.VINA_CARB_BIN),
             "canonicals_exists": bool(can and can.exists())}

    pdb = Path(cfg["defaults"]["pdb_dir"]) / t.raw["pdb"]
    probe["pdb_input_stats"] = pdb_record_stats(pdb)
    lig_pdb = rv.extract_ligand_pdb(pdb, t.ligand_selection.chains[0],
                                    set(t.ligand_selection.resnames),
                                    outdir / "ligand_from_pdb.pdb",
                                    resseq_ranges=t.ligand_selection.resseq_ranges,
                                    exclude_resnames=set(t.ligand_selection.exclude_resnames))
    probe["ligand_pdb_stats"] = pdb_record_stats(lig_pdb)
    lig_pdbqt = rv.prepare_ligand_carb(lig_pdb, outdir)
    rec_pdb = receptor_only(pdb, t.receptor_chain or "A", outdir / "receptor_only.pdb")
    rec_pdbqt = rv.prepare_receptor(rec_pdb, outdir / "rec")
    probe["ligand_pdbqt_stats"] = pdbqt_stats(lig_pdbqt)

    center, size = rv.ligand_span_box(lig_pdb, padding=6.0, min_edge=14.0)
    probe["pred_minidock"] = mini_dock(rv.VINA_CARB_BIN, rec_pdbqt, lig_pdbqt,
                                       center, size, outdir / "minidock_pred.log")
    probe["pred_minidock"]["center"] = [round(c, 2) for c in center]
    probe["pred_minidock"]["size"] = [round(s, 2) for s in size]

    ref_pdb = Path(cfg["defaults"]["pdb_dir"]) / "VP8_ref_6K2N.pdb"
    if ref_pdb.exists():
        rl = rv.extract_ligand_pdb(ref_pdb, "G", {"A2G", "GAL", "NAG"},
                                   outdir / "ref_ligand.pdb", resseq_ranges=[(1, 3)],
                                   exclude_resnames={"HOH", "GOL"})
        probe["ref_ligand_pdb_stats"] = pdb_record_stats(rl)
        rq = rv.prepare_ligand_carb(rl, outdir / "ref")
        probe["ref_ligand_pdbqt_stats"] = pdbqt_stats(rq)
        # 酸试验：晶体糖对晶体受体（同源复合物），打通就该出非零 chi
        rrec = receptor_only(ref_pdb, "B", outdir / "ref_receptor.pdb")
        rrec_q = rv.prepare_receptor(rrec, outdir / "refrec")
        rcenter, rsize = rv.ligand_span_box(rl, padding=4.0, min_edge=12.0)
        probe["ref_minidock_acid_test"] = mini_dock(rv.VINA_CARB_BIN, rrec_q, rq,
                                                    rcenter, rsize,
                                                    outdir / "minidock_ref.log")

    verdict = "unknown"
    if probe.get("ligand_pdbqt_stats", {}).get("n_torsions", 0) == 0:
        verdict = "ligand_pdbqt_no_torsions"
    elif probe["pred_minidock"].get("chi_energy_absmax") == 0:
        verdict = "chi_zero_with_torsions"
    elif probe["pred_minidock"].get("chi_energy_absmax"):
        verdict = "chi_active"
    probe["verdict"] = verdict

    body = json.dumps(probe, ensure_ascii=False, indent=2, default=_jsonable)
    (outdir / "probe.json").write_text(body, encoding="utf-8")
    print(body)


if __name__ == "__main__":
    main()
