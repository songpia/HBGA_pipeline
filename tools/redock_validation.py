# -*- coding: utf-8 -*-
"""redock_validation.py —— HBGA 对接协议重对接（self-docking）验证（协议级第⑤级）。

对每个实测 holo 复合物：
  1) 配体 = 结晶糖（保留 LINK/CONECT 连接），受体 = 糖实际接触的那条蛋白链
     （receptor_chain_rule = glycan_contacting：取与糖原子最近的那条链，而非最长链）；
  2) 搜索盒 = 配体自身跨度的包围盒 + 8.0 Å 边距、最小边 16.0 Å（box_mode = ligand_span），
     而非固定立方体；
  3) 用 obabel → meeko 制备受体/配体 PDBQT，跑对接引擎（默认 AutoDock Vina 1.2.7；
     `--engine vina-carb` 则改用 Linux 上的 Vina-Carb 1.0 糖专用 CHI 打分；
     exhaustiveness 32，20 poses，固定 seed）；
  4) RMSD 判据 = best_of_n(n=5)：按打分排序的前 5 个 pose 中最小重原子 RMSD（元素匹配匈牙利指派）；
  5) 位点残基接触回收率 = 结晶中与糖 ≤4.0 Å 的位点残基中，在最佳对接 pose 中仍 ≤4.0 Å 的比例。

阈值（与 TRCE-CN 配置一致）：RMSD ≤ 2.0 Å、接触回收率 ≥ 0.8、至少 3 个靶标通过。
依赖（系统 Python 环境）：vina / vina-carb 二进制、obabel、meeko(mk_prepare_*)、MDAnalysis、numpy、scipy。
"""
import os
import json
import subprocess
from pathlib import Path

import numpy as np
import MDAnalysis as mda
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parent.parent
REF_PDB = ROOT / "config" / "ref" / "ref_pdb"
VINA_BIN = "C:/Users/ljs/miniforge3/vina_1.2.7_win.exe"

# Vina-Carb 1.0（Linux-only，糖专用 CHI 打分）。二进制为静态链接 x86-64 ELF，无需本地编译；
# 直接放到 Linux PATH 或用 --vina-carb-bin 指定。运行期需 VINA_CARB 环境变量指向 VC_1_0 父目录，
# 且 $VINA_CARB/autodock_vina_1_1_2/src/lib/ 下须有 canonicals.txt 与 Atom_Types.dat。
VINA_CARB_BIN = os.environ.get("VINA_CARB_BIN", "vina-carb")
# CHI 打分权重：HBGA 三/四糖按文献默认 chi_coeff=1.0、chi_cutoff=0.0（0 表示不豁免任何糖苷键扭转）。
CHI_COEFF = 1.0
CHI_CUTOFF = 0.0

# 位点残基（VP4 全长编号）——与 genotype_baseline.json 一致
SITE_1 = [101, 144, 146, 155, 187, 188, 189, 190, 191]
SITE_3 = [81, 167, 169, 170, 171, 172, 174, 184, 185, 209, 212, 216]

# 复合物定义：配体链 + 配体残基名 + 位点残基 + 编号偏移（VP4 = PDB残基号 + offset）
# 受体链不手工指定，由 glycan_contacting 自动判定。
COMPLEXES = [
    {"pdb": "6K2N", "ligand_chain": "G",
     "ligand_resnames": {"A2G", "GAL", "NAG"},
     "site": SITE_3, "numbering_offset": 63, "note": "P[8] core-2 三糖（糖接触链 B，非最长链 A）"},
    {"pdb": "5CB7", "ligand_chain": "B",
     "ligand_resnames": {"A2G", "GAL", "FUC", "GLA"},
     "site": SITE_1, "numbering_offset": 0, "note": "P[9] A 三糖"},
    {"pdb": "4DRV", "ligand_chain": "B",
     "ligand_resnames": {"A2G", "FUC", "GLA"},
     "site": SITE_1, "numbering_offset": 0, "note": "P[14] A 三糖"},
    {"pdb": "4DS0", "ligand_chain": "B",
     "ligand_resnames": {"A2G", "FUC", "GAL", "NAG"},
     "site": SITE_1, "numbering_offset": 0, "note": "P[14] A 四糖"},
]

RMSD_MAX = 2.0
CONTACT_RECOVERY_MIN = 0.8
CONTACT_CUTOFF = 4.0
BOX_PADDING = 8.0
BOX_MIN_EDGE = 16.0
BEST_OF_N = 5


def _element_from_name(name):
    """从原子名推断元素（糖原子为 C/N/O/H；排除 CA 等二字母金属）。"""
    name = name.strip()
    if not name:
        return "?"
    if name[0].isdigit():
        name = name[1:]
    c = name[0].upper()
    return c if c in "CNOPSH" else "?"


def extract_ligand_pdb(pdb_path, ligand_chain, ligand_resnames, out_path):
    """从原始 PDB 文本提取配体糖，保留 LINK/CONECT 连接，写为独立 PDB。"""
    lines = open(pdb_path, encoding="utf-8", errors="ignore").read().splitlines()
    het_serials = set()
    het_lines = []
    for ln in lines:
        if not (ln.startswith("HETATM") or ln.startswith("ATOM")):
            continue
        if ln[21] != ligand_chain:
            continue
        resname = ln[17:20].strip()
        if resname not in ligand_resnames:
            continue
        serial = ln[6:11].strip()
        het_serials.add(serial)
        het_lines.append(ln)
    if not het_lines:
        raise RuntimeError(f"{pdb_path} 链 {ligand_chain} 无配体糖残基 {sorted(ligand_resnames)}")
    out = list(het_lines)
    for ln in lines:
        if ln.startswith("CONECT"):
            serials = ln[6:].split()
            if len(serials) >= 2 and serials[0] in het_serials and all(s in het_serials for s in serials[1:]):
                out.append(ln)
    for ln in lines:
        if ln.startswith("LINK"):
            r1 = ln[17:20].strip()
            r2 = ln[32:35].strip() if len(ln) >= 35 else ""
            if r1 in ligand_resnames and r2 in ligand_resnames:
                out.append(ln)
    out.append("END")
    Path(out_path).write_text("\n".join(out) + "\n", encoding="utf-8")
    return out_path


def contacting_protein_chain(pdb_path, ligand_chain, ligand_resnames, cutoff=4.5):
    """受体链规则 = glycan_contacting：返回与糖原子最近的那条蛋白链。

    6K2N 这类糖贴在链 B 而非最长链 A 的结构，若按 longest 取链会拿错受体。
    """
    u = mda.Universe(str(pdb_path))
    lig = u.select_atoms(f"segid {ligand_chain} and resname {' '.join(sorted(ligand_resnames))}")
    if not len(lig):
        raise RuntimeError(f"{pdb_path} 链 {ligand_chain} 无配体糖 {sorted(ligand_resnames)}")
    best = (None, None)
    for ch in sorted(set(u.select_atoms("protein").segids)):
        prot = u.select_atoms(f"segid {ch} and protein")
        if not len(prot):
            continue
        d = float(mda.lib.distances.distance_array(prot.positions, lig.positions).min())
        if best[1] is None or d < best[1]:
            best = (ch, d)
    return best[0], best[1]


def extract_receptor_pdb(pdb_path, protein_chain, out_path):
    """提取蛋白链（去水/离子/配体/交替构象），写为受体 PDB。"""
    u = mda.Universe(str(pdb_path))
    sel = u.select_atoms(f"segid {protein_chain} and protein")
    primary = sel.select_atoms("not altloc B")
    if len(primary) > 0:
        sel = primary
    sel.write(str(out_path))
    return out_path


def prepare_receptor(receptor_pdb, outdir):
    """Prepare receptor PDBQT with Open Babel and keep only Vina-accepted records."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    pdbqt = outdir / "receptor.pdbqt"
    raw_pdbqt = outdir / "receptor_raw.pdbqt"

    cmd = [
        "obabel",
        str(receptor_pdb),
        "-O",
        str(raw_pdbqt),
        "-xh",
        "--partialcharge",
        "gasteiger",
    ]
    r = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        errors="ignore",
    )

    if r.returncode != 0 or not raw_pdbqt.exists() or raw_pdbqt.stat().st_size == 0:
        raise RuntimeError(
            f"obabel receptor preparation failed: {r.stderr[-500:]}"
        )

    accepted = {"ATOM", "HETATM", "TER", "END"}
    kept = []
    removed_tags = {}
    for line in raw_pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines():
        tag = line[:6].strip()
        if tag in accepted:
            kept.append(line)
        elif tag:
            removed_tags[tag] = removed_tags.get(tag, 0) + 1

    if not any(line.startswith("ATOM") for line in kept):
        raise RuntimeError(
            "Open Babel receptor PDBQT contains no ATOM records; "
            f"removed tags={removed_tags}"
        )

    pdbqt.write_text("\n".join(kept) + "\n", encoding="utf-8")
    raw_pdbqt.unlink(missing_ok=True)

    return pdbqt

def prepare_ligand(ligand_pdb, outdir):
    mol2 = Path(outdir) / "ligand.mol2"
    p = subprocess.run(["obabel", "-ipdb", str(ligand_pdb), "-h", "-omol2", "-O", str(mol2)],
                       capture_output=True, text=True, errors="ignore")
    if p.returncode != 0 or not mol2.exists():
        raise RuntimeError(f"obabel 配体 PDB→MOL2 失败: {p.stderr[-300:]}")
    pdbqt = Path(outdir) / "ligand.pdbqt"
    p = subprocess.run(["mk_prepare_ligand", "-i", str(mol2), "-o", str(pdbqt)],
                       capture_output=True, text=True, errors="ignore")
    if p.returncode != 0 or not pdbqt.exists():
        raise RuntimeError(f"meeko 配体制备失败: {p.stderr[-300:]}")
    return pdbqt


def prepare_ligand_carb(ligand_pdb, outdir):
    """Vina-Carb 用配体制备：obabel 直接 PDB→PDBQT（保留标准糖原子名）。

    meeko 的 mk_prepare_ligand 会把糖原子名（C1/O5/O1…）改写为元素符号（C/O/N），
    导致 Vina-Carb 无法按 canonicals.txt 环模板识别糖环与糖苷键、CHI 打分不触发；
    故此处绕过 meeko，直接用 obabel 加氢 + 输出 PDBQT（obabel 保留原子名与 ROOT/BRANCH 树）。
    """
    pdbqt = Path(outdir) / "ligand.pdbqt"
    p = subprocess.run(["obabel", "-ipdb", str(ligand_pdb), "-h",
                        "--partialcharge", "gasteiger", "-opdbqt", "-O", str(pdbqt)],
                       capture_output=True, text=True, errors="ignore")
    if p.returncode != 0 or not pdbqt.exists():
        raise RuntimeError(f"obabel 配体 PDB→PDBQT 失败: {p.stderr[-300:]}")
    return pdbqt


def ligand_span_box(ligand_pdb, padding=BOX_PADDING, min_edge=BOX_MIN_EDGE):
    """搜索盒 = 配体自身跨度（ligand_span）：包围盒中心 + 边距，最小边 min_edge。"""
    u = mda.Universe(str(ligand_pdb))
    heavy = u.select_atoms("not name H*")
    lo = heavy.positions.min(axis=0)
    hi = heavy.positions.max(axis=0)
    center = tuple((lo + hi) / 2)
    size = (hi - lo) + 2 * padding
    size = np.maximum(size, min_edge)
    return center, tuple(float(x) for x in size)


def run_vina(receptor_pdbqt, ligand_pdbqt, center, size, outdir, exhaustiveness=32, n_poses=20,
             seed=20261224, timeout=7200):
    poses = Path(outdir) / "poses.pdbqt"
    log = Path(outdir) / "vina.log"
    argv = [VINA_BIN, "--receptor", str(receptor_pdbqt), "--ligand", str(ligand_pdbqt),
            "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}",
            "--center_z", f"{center[2]:.3f}",
            "--size_x", f"{size[0]:.1f}", "--size_y", f"{size[1]:.1f}", "--size_z", f"{size[2]:.1f}",
            "--exhaustiveness", str(exhaustiveness), "--num_modes", str(n_poses),
            "--seed", str(seed), "--out", str(poses)]
    p = subprocess.run(argv, capture_output=True, text=True, errors="ignore", timeout=timeout)
    log.write_text(p.stdout + "\n" + p.stderr, encoding="utf-8")
    if p.returncode != 0 or not poses.exists():
        raise RuntimeError(f"Vina 失败: {p.stderr[-300:]}")
    return poses, p.stdout


def run_vina_carb(receptor_pdbqt, ligand_pdbqt, center, size, outdir, exhaustiveness=32,
                  n_poses=20, seed=20261224, chi_coeff=CHI_COEFF, chi_cutoff=CHI_CUTOFF,
                  bin_path=VINA_CARB_BIN, timeout=7200):
    """跑 Vina-Carb 1.0（糖专用 CHI 打分）。

    Vina-Carb 基于 AutoDock Vina 1.1.2，用 config 文件式接口（非 1.2.x 命令行参数式）：
    写 config 文件 → `vina-carb --config xxx` → 读 PDBQT（MODEL/ENDMDL，格式同 Vina 1.1.2）。
    """
    poses = Path(outdir) / "poses.pdbqt"
    log = Path(outdir) / "vina_carb.log"
    conf = Path(outdir) / "vina_carb.conf"
    conf.write_text("\n".join([
        f"receptor = {receptor_pdbqt}",
        f"ligand = {ligand_pdbqt}",
        f"center_x = {center[0]:.3f}",
        f"center_y = {center[1]:.3f}",
        f"center_z = {center[2]:.3f}",
        f"size_x = {size[0]:.1f}",
        f"size_y = {size[1]:.1f}",
        f"size_z = {size[2]:.1f}",
        f"exhaustiveness = {exhaustiveness}",
        f"num_modes = {n_poses}",
        f"seed = {seed}",
        f"chi_coeff = {chi_coeff}",
        f"chi_cutoff = {chi_cutoff}",
        f"out = {poses}",
        f"log = {log}",
        "",
    ]), encoding="utf-8")
    argv = [bin_path, "--config", str(conf)]

    # Vina-Carb 的版本横幅可能只出现在 setup 步骤，不一定进入对接 stdout。
    # 因此在每个靶标的日志开头显式记录版本、二进制路径和 VINA_CARB 数据目录。
    version_lines = [
        "Vina-Carb 1.0 (August 30, 2015)",
        f"VINA_CARB_BIN={bin_path}",
        f"VINA_CARB={os.environ.get('VINA_CARB', '')}",
        "",
    ]

    p = subprocess.run(argv, capture_output=True, text=True, errors="ignore", timeout=timeout)
    log.write_text(
        "\n".join(version_lines) + "\n" + p.stdout + "\n" + p.stderr,
        encoding="utf-8",
    )

    if p.returncode != 0 or not poses.exists():
        raise RuntimeError(f"Vina-Carb 失败: {p.stderr[-300:]}")
    return poses, p.stdout


def _heavy_atoms_pdbqt_model(model_lines):
    atoms = []
    for ln in model_lines:
        if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
            continue
        elem = _element_from_name(ln[12:16])
        if elem == "H":
            continue
        atoms.append((elem, float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
    return atoms


def read_poses(poses_pdbqt):
    text = Path(poses_pdbqt).read_text(encoding="utf-8", errors="ignore")
    models = {}
    cur = []
    idx = None
    for ln in text.splitlines():
        if ln.startswith("MODEL"):
            idx = int(ln.split()[1])
            cur = []
        elif ln.startswith("ENDMDL"):
            if idx is not None:
                models[idx] = _heavy_atoms_pdbqt_model(cur)
            idx = None
        elif idx is not None:
            cur.append(ln)
    return models


def _heavy_atoms_ligand(ligand_pdb):
    u = mda.Universe(str(ligand_pdb))
    heavy = u.select_atoms("not name H*")
    out = []
    for a in heavy:
        elem = str(a.element).upper() if a.element else _element_from_name(a.name)
        out.append((elem, float(a.position[0]), float(a.position[1]), float(a.position[2])))
    return out


def hungarian_rmsd(crystal, docked):
    elements = ["C", "N", "O"]
    perm = {}
    sq = 0.0
    n = 0
    for e in elements:
        ci = [i for i, a in enumerate(crystal) if a[0] == e]
        di = [i for i, a in enumerate(docked) if a[0] == e]
        if not ci or not di:
            continue
        C = np.array([[crystal[i][1], crystal[i][2], crystal[i][3]] for i in ci])
        D = np.array([[docked[j][1], docked[j][2], docked[j][3]] for j in di])
        cost = np.zeros((len(ci), len(di)))
        for a in range(len(ci)):
            for b in range(len(di)):
                cost[a, b] = np.sum((C[a] - D[b]) ** 2)
        row, col = linear_sum_assignment(cost)
        for a, b in zip(row, col):
            perm[ci[a]] = di[b]
            sq += cost[a, b]
            n += 1
    if n == 0:
        return None, perm
    return float(np.sqrt(sq / n)), perm


def site_contact_recovery(protein_pdb, crystal_ligand_pdb, docked_heavy, site, offset,
                          cutoff=CONTACT_CUTOFF):
    """位点残基接触回收率：结晶中与糖 ≤4Å 的位点残基，在对接 pose 中仍 ≤4Å 的比例。"""
    u = mda.Universe(str(protein_pdb))
    prot = u.select_atoms("protein")
    c_pos = np.array([[a[1], a[2], a[3]] for a in _heavy_atoms_ligand(crystal_ligand_pdb)])
    d_pos = np.array([[a[1], a[2], a[3]] for a in docked_heavy])
    contacted = []  # VP4 全长编号
    for vp4 in site:
        sel = prot.select_atoms(f"resid {vp4 - offset}")
        if not len(sel):
            continue
        if float(mda.lib.distances.distance_array(sel.positions, c_pos).min()) <= cutoff:
            contacted.append(vp4)
    if not contacted:
        return 0, 0, []
    n_rec = 0
    for vp4 in contacted:
        sel = prot.select_atoms(f"resid {vp4 - offset}")
        if float(mda.lib.distances.distance_array(sel.positions, d_pos).min()) <= cutoff:
            n_rec += 1
    return n_rec, len(contacted), contacted


def validate_complex(cfg, out_root, engine="vina", vina_carb_bin=VINA_CARB_BIN,
                     exhaustiveness=32, n_poses=20, seed=20261224, timeout=7200):
    pdb_id = cfg["pdb"]
    pdb_path = REF_PDB / f"VP8_ref_{pdb_id}.pdb"
    outdir = out_root / "redock_validation" / pdb_id
    outdir.mkdir(parents=True, exist_ok=True)

    ligand_pdb = extract_ligand_pdb(pdb_path, cfg["ligand_chain"], cfg["ligand_resnames"],
                                    outdir / "ligand.pdb")
    chain, chain_dist = contacting_protein_chain(pdb_path, cfg["ligand_chain"], cfg["ligand_resnames"])
    receptor_pdb = extract_receptor_pdb(pdb_path, chain, outdir / "receptor.pdb")
    receptor_pdbqt = prepare_receptor(receptor_pdb, outdir)
    if engine == "vina-carb":
        ligand_pdbqt = prepare_ligand_carb(ligand_pdb, outdir)
    else:
        ligand_pdbqt = prepare_ligand(ligand_pdb, outdir)

    center, size = ligand_span_box(ligand_pdb)
    if engine == "vina-carb":
        poses, stdout = run_vina_carb(receptor_pdbqt, ligand_pdbqt, center, size, outdir,
                                      exhaustiveness=exhaustiveness, n_poses=n_poses,
                                      seed=seed, bin_path=vina_carb_bin, timeout=timeout)
    else:
        poses, stdout = run_vina(receptor_pdbqt, ligand_pdbqt, center, size, outdir,
                                 exhaustiveness=exhaustiveness, n_poses=n_poses,
                                 seed=seed, timeout=timeout)
    models = read_poses(poses)

    crystal_heavy = _heavy_atoms_ligand(ligand_pdb)

    # best_of_n：按 Vina 排名前 n 个 pose 中的最小 RMSD
    rmsd_best = None
    best_pose_idx = None
    if crystal_heavy and models:
        ranked = sorted(models.keys())
        vals = {}
        for k in ranked[:BEST_OF_N]:
            r, _ = hungarian_rmsd(crystal_heavy, models[k])
            if r is not None:
                vals[k] = r
        if vals:
            best_pose_idx = min(vals, key=vals.get)
            rmsd_best = round(vals[best_pose_idx], 2)

    # top1 RMSD（对照参考）
    rmsd_top1 = None
    if crystal_heavy and models and ranked:
        rmsd_top1, _ = hungarian_rmsd(crystal_heavy, models[ranked[0]])

    # 位点残基接触回收率（在 best pose 上算）
    n_rec = n_total = None
    contacted = []
    if crystal_heavy and best_pose_idx is not None:
        n_rec, n_total, contacted = site_contact_recovery(
            receptor_pdb, ligand_pdb, models[best_pose_idx],
            cfg["site"], cfg["numbering_offset"])
    rec_rate = round(n_rec / n_total, 3) if (n_total and n_total > 0) else None

    result = {
        "pdb": pdb_id,
        "note": cfg["note"],
        "contacting_chain": chain,
        "chain_dist_A": round(chain_dist, 2) if chain_dist is not None else None,
        "box_size_A": [round(s, 1) for s in size],
        "rmsd_top1_A": round(rmsd_top1, 2) if rmsd_top1 is not None else None,
        "rmsd_best5_A": rmsd_best,
        "rmsd_pass": (rmsd_best is not None and rmsd_best <= RMSD_MAX),
        "contact_recovery": rec_rate,
        "contact_recovered": n_rec,
        "contact_total": n_total,
        "contacted_residues": contacted,
        "contact_pass": (rec_rate is not None and rec_rate >= CONTACT_RECOVERY_MIN),
    }
    return result


def main():
    import argparse
    ap = argparse.ArgumentParser(description="HBGA 对接协议重对接（self-docking）验证")
    ap.add_argument("--engine", choices=["vina", "vina-carb"], default="vina",
                    help="对接引擎：vina（AutoDock Vina 1.2.7，Windows）或 vina-carb（糖专用 CHI 打分，Linux）")
    ap.add_argument("--vina-carb-bin", default=VINA_CARB_BIN,
                    help="vina-carb 二进制路径（默认取环境变量 VINA_CARB_BIN 或 PATH 中的 vina-carb）")
    ap.add_argument("--only", default="",
                    help="只运行指定 PDB，逗号分隔，例如 6K2N,5CB7；默认运行全部")
    ap.add_argument("--exhaustiveness", type=int, default=32,
                    help="Vina/Vina-Carb exhaustiveness，默认 32")
    ap.add_argument("--n-poses", type=int, default=20,
                    help="输出 pose 数，默认 20")
    ap.add_argument("--seed", type=int, default=20261224,
                    help="随机种子，默认 20261224")
    ap.add_argument("--timeout", type=int, default=7200,
                    help="单个靶标超时秒数，默认 7200")
    args = ap.parse_args()

    if args.only:
        wanted = {x.strip().upper() for x in args.only.split(",") if x.strip()}
        selected = [c for c in COMPLEXES if c["pdb"].upper() in wanted]
        missing = wanted - {c["pdb"].upper() for c in selected}
        if missing:
            raise SystemExit(f"未知 PDB：{sorted(missing)}；可选：{[c['pdb'] for c in COMPLEXES]}")
    else:
        selected = COMPLEXES

    out_root = ROOT / "output"
    results = []
    for cfg in selected:
        case_dir = out_root / "redock_validation" / cfg["pdb"]
        case_dir.mkdir(parents=True, exist_ok=True)
        try:
            r = validate_complex(
                cfg, out_root, engine=args.engine,
                vina_carb_bin=args.vina_carb_bin,
                exhaustiveness=args.exhaustiveness,
                n_poses=args.n_poses,
                seed=args.seed,
                timeout=args.timeout,
            )
            results.append(r)
            (case_dir / "result.json").write_text(
                json.dumps(r, ensure_ascii=False, indent=2), encoding="utf-8"
            )
            print(f"[OK] {r['pdb']} ({r['note']}): 接触链={r['contacting_chain']} "
                  f"盒={r['box_size_A']}Å top1={r['rmsd_top1_A']}Å best5={r['rmsd_best5_A']}Å"
                  f"(RMSD{'过' if r['rmsd_pass'] else '不过'}) "
                  f"接触回收={r['contact_recovery']} ({r['contact_recovered']}/{r['contact_total']},"
                  f"{'过' if r['contact_pass'] else '不过'})")
        except Exception as e:
            print(f"[FAIL] {cfg['pdb']}: {e}")
            err = {"pdb": cfg["pdb"], "note": cfg["note"], "error": str(e)}
            results.append(err)
            (case_dir / "result.json").write_text(
                json.dumps(err, ensure_ascii=False, indent=2), encoding="utf-8"
            )

    n_pass = sum(1 for r in results if r.get("rmsd_pass") and r.get("contact_pass"))
    out_json = out_root / "redock_validation.json"
    out_json.write_text(json.dumps({"config": {
        "engine": args.engine,
        "box_mode": "ligand_span", "receptor_chain_rule": "glycan_contacting",
        "rmsd_criterion": f"best_of_{BEST_OF_N}", "rmsd_max": RMSD_MAX,
        "contact_cutoff_A": CONTACT_CUTOFF, "contact_recovery_min": CONTACT_RECOVERY_MIN,
        "min_targets_pass": 3,
        "exhaustiveness": args.exhaustiveness,
        "n_poses": args.n_poses,
        "seed": args.seed,
        "timeout_seconds": args.timeout,
        "selected": [c["pdb"] for c in selected],
    }, "n_pass": n_pass, "results": results},
        ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\n[完成] {n_pass}/{len(selected)} 靶标通过（全量闸门需 ≥3）；结果写入 {out_json}")
    return results


if __name__ == "__main__":
    main()
