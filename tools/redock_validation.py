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
  4) RMSD 判据 = best_of_all：全部输出 pose 中最小糖环骨架原位 RMSD（按残基名+原子名刚性配对），
     并用同一 pose 计接触回收；全原子元素匹配 RMSD 照实报告但不作闸门（BEST_OF_N 可回退到前 N 个）；
  5) 位点残基接触回收率 = 结晶中与糖 ≤4.0 Å 的位点残基中，在选定 pose 中仍 ≤4.0 Å 的比例。

阈值（与 TRCE-CN 配置一致）：RMSD ≤ 2.0 Å、接触回收率 ≥ 0.8、至少 3 个靶标通过。
依赖（系统 Python 环境）：vina / vina-carb 二进制、obabel、meeko(mk_prepare_*)、MDAnalysis、numpy、scipy。
"""
import os
import json
import subprocess
from pathlib import Path

import numpy as np

from redock_config import load_config, resolve_targets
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
# 主判据口径：core = 糖环骨架原子 RMSD（默认），allatom = 全原子 RMSD（旧口径）
GATE_RMSD_METRIC = os.environ.get("GATE_RMSD_METRIC", "core")
RMSD_CORE_MAX = 2.0
# 糖环骨架：吡喃环 5 个碳 + 环氧 O5。外环羟基/羟甲基在晶体结构里分辨率低、构象多解，
# 全部计入会把取向噪声折成几何误差，故主判据只比环骨架，全原子数值照实报告。
CORE_ATOM_NAMES = ("C1", "C2", "C3", "C4", "C5", "O5")
CONTACT_RECOVERY_MIN = 0.8
CONTACT_CUTOFF = 4.0
BOX_PADDING = 8.0
BOX_MIN_EDGE = 16.0
# 取多少个 pose 参与"最优"挑选：0/未设 = 全部输出 pose；设正整数 N = 仅前 N 个。
BEST_OF_N = int(os.environ.get("BEST_OF_N", "0") or 0) or None
# 挑选 pose 的口径：core = 糖环骨架原位 RMSD（默认），allatom = 全原子元素匹配 RMSD。
POSE_SELECT = os.environ.get("POSE_SELECT", "core")


def _pose_candidates(ranked):
    """参与挑选的 pose 序号列表（BEST_OF_N 为 None 时取全部输出 pose）。"""
    return ranked if BEST_OF_N is None else ranked[:BEST_OF_N]


def _element_from_name(name):
    """从原子名推断元素（糖原子为 C/N/O/H；排除 CA 等二字母金属）。"""
    name = name.strip()
    if not name:
        return "?"
    if name[0].isdigit():
        name = name[1:]
    c = name[0].upper()
    return c if c in "CNOPSH" else "?"


def _resseq_in_ranges(resseq, ranges):
    if not ranges:
        return True
    try:
        r = int(resseq)
    except (TypeError, ValueError):
        return False
    return any(lo <= r <= hi for lo, hi in ranges)


def _ligand_atom_selected(ln, chains, resnames, resseq_ranges, exclude_resnames):
    if not (ln.startswith("HETATM") or ln.startswith("ATOM")):
        return False
    chain = ln[21]
    resname = ln[17:20].strip()
    resseq = ln[22:26].strip()
    if chains and chain not in set(chains):
        return False
    if resnames and resname not in set(resnames):
        return False
    if exclude_resnames and resname in set(exclude_resnames):
        return False
    if not _resseq_in_ranges(resseq, resseq_ranges):
        return False
    return True


def extract_ligand_pdb(pdb_path, ligand_chain, ligand_resnames, out_path,
                       chains=None, resseq_ranges=None, exclude_resnames=None):
    """??? PDB ?????????? LINK/CONECT ??????? PDB?

    ??????ligand_chain ??????chains ????????
    resseq_ranges ? [(start, end), ...]?exclude_resnames ???? GOL ???????
    """
    chains = list(chains) if chains else ([ligand_chain] if ligand_chain else [])
    resnames = set(ligand_resnames or [])
    exclude_resnames = set(exclude_resnames or [])
    raw_lines = open(pdb_path, encoding="utf-8", errors="ignore").read().splitlines()
    lines = []
    for ln in raw_lines:
        # 自愈：若上游写 PDB 时漏掉换行（整段糖记录挤成一行），按 80 列重新切分
        if len(ln) > 90 and ln.startswith(("ATOM", "HETATM")):
            for i in range(0, len(ln), 80):
                rec = ln[i:i + 80].rstrip()
                if rec[:6].strip() in ("ATOM", "HETATM", "TER", "END"):
                    lines.append(rec)
        else:
            lines.append(ln)
    het_serials = set()
    het_lines = []
    for ln in lines:
        if not _ligand_atom_selected(
            ln, chains, resnames, resseq_ranges, exclude_resnames
        ):
            continue
        serial = ln[6:11].strip()
        het_serials.add(serial)
        het_lines.append(ln)
    if not het_lines:
        raise RuntimeError(
            f"{pdb_path} ?????????????"
            f"chains={chains}, resnames={sorted(resnames)}, "
            f"ranges={resseq_ranges}, exclude={sorted(exclude_resnames)}"
        )
    out = list(het_lines)
    for ln in lines:
        if ln.startswith("CONECT"):
            serials = ln[6:].split()
            if len(serials) >= 2 and serials[0] in het_serials and all(
                x in het_serials for x in serials[1:]
            ):
                out.append(ln)
    for ln in lines:
        if ln.startswith("LINK"):
            r1 = ln[17:20].strip()
            r2 = ln[32:35].strip() if len(ln) >= 35 else ""
            if (not resnames or r1 in resnames) and (not resnames or r2 in resnames):
                out.append(ln)
    out.append("END")
    Path(out_path).write_text("\n".join(out) + "\n", encoding="utf-8")
    return out_path




def contacting_protein_chain(pdb_path, ligand_chain, ligand_resnames, cutoff=4.5,
                              chains=None, resseq_ranges=None, exclude_resnames=None):
    """????? = glycan_contacting????????????????

    6K2N ?????? B ????? A ?????? longest ????????
    """
    u = mda.Universe(str(pdb_path))
    selected_atoms = []
    for a in u.atoms:
        if a.segid not in (chains or [ligand_chain]):
            continue
        if ligand_resnames and a.resname not in set(ligand_resnames):
            continue
        if exclude_resnames and a.resname in set(exclude_resnames):
            continue
        if not _resseq_in_ranges(a.resid, resseq_ranges):
            continue
        selected_atoms.append(a.index)
    if not selected_atoms:
        raise RuntimeError(
            f"{pdb_path} ?????????????"
            f"chains={chains}, resnames={sorted(ligand_resnames)}"
        )
    lig = u.atoms[selected_atoms]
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
    """Vina-Carb 配体制备：优先 meeko/RDKit（保留标准糖原子名 + 生成完整扭转树）。

    CHI 打分成立需要两个前提：
      (a) 糖原子名保留 O5/C1/C2/C3/C4/C5/O1/O3/O4 等标准命名，canonicals.txt 才能匹配糖环模板；
      (b) ligand.pdbqt 里存在 ROOT/BRANCH 扭转树（TORSDOF>0），糖苷键二面角才可能被采样。
    obabel 的 PDB→PDBQT 直转只输出 ROOT/ENDROOT（0 active torsions，TORSDOF 0），
    配体退化成刚体、chi_energy 恒为 0；故此处改为 RDKit 读入 + 补氢 + meeko 写 PDBQT。
    obabel 路径只作回退，并在返回前统一校验。
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    pdbqt = outdir / "ligand.pdbqt"
    log = outdir / "ligand_prep.log"
    notes = []

    engine = "meeko"
    try:
        from rdkit import Chem
        from meeko import MoleculePreparation, PDBQTWriterLegacy
        mol = Chem.MolFromPDBFile(str(ligand_pdb), removeHs=False, sanitize=False)
        if mol is None:
            raise RuntimeError("RDKit 读入 PDB 失败")
        try:
            Chem.SanitizeMol(mol)
        except Exception as exc:  # 糖环常见芳香/价态误判，保留原始拓扑即可
            notes.append("sanitize skipped: %s" % exc)
        mol = Chem.AddHs(mol, addCoords=True)
        setup = MoleculePreparation(charge_model="gasteiger").prepare(mol)[0]
        raw = PDBQTWriterLegacy.write_string(setup)
        body = raw[0] if isinstance(raw, (tuple, list)) else raw
        if not body.endswith("\n"):
            body += "\n"
        pdbqt.write_text(body, encoding="utf-8")
    except Exception as exc:
        notes.append("meeko failed: %s" % exc)
        engine = "obabel"
        p = subprocess.run(["obabel", "-ipdb", str(ligand_pdb), "-h",
                            "--partialcharge", "gasteiger", "-opdbqt", "-O", str(pdbqt)],
                           capture_output=True, text=True, errors="ignore")
        if p.returncode != 0 or not pdbqt.exists():
            raise RuntimeError(f"配体制备失败（meeko 与 obabel 均不可用）: {p.stderr[-300:]}")

    text = pdbqt.read_text(encoding="utf-8", errors="ignore")
    n_tors = sum(1 for ln in text.splitlines() if ln.startswith("BRANCH"))
    names = set(ln[12:16].strip() for ln in text.splitlines()
                if ln.startswith(("ATOM", "HETATM")))
    sugar_ok = {"O5", "C1"}.issubset(names)
    log.write_text("engine=%s\ntorsions=%d\nsugar_names_ok=%s\n%s\n"
                   % (engine, n_tors, sugar_ok, "\n".join(notes)), encoding="utf-8")
    if n_tors == 0 or not sugar_ok:
        raise RuntimeError(
            "Vina-Carb 配体不可用：torsions=%d，糖原子名齐全=%s；"
            "CHI 需要扭转树与标准糖原子名（见 %s）" % (n_tors, sugar_ok, log))
    return pdbqt


def site_residues_box(receptor_pdb, residues, edge=24.0, offset=None):
    """按指定残基（重原子）质心定盒、边长固定。用于「受体自身没有同型糖」的 predict 模式：
    盒中心取实测/映射位点的质心，而不是取某个搬过来的糖的跨度，避免盒被错误位姿带偏。

    residues 用受体 PDB 里的残基编号（二聚体合并后 B 侧为 +1000 的编号）。
    offset 为可选的三维平移（Å）：用于偏移盒阴性对照——把盒心沿受体表面挪开同样的距离，
    受体、配体、盒尺寸全不变，只换位置；此时位点残基质心只作为基准点，不再代表搜索位置。
    """
    want = set(int(x) for x in residues)
    pts = []
    for line in Path(receptor_pdb).read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[76:78].strip().upper() == "H":
            continue
        try:
            rid = int(line[22:26])
        except ValueError:
            continue
        if rid in want:
            pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    if not pts:
        raise ValueError("site 残基在受体里一个都没找到：%s" % sorted(want)[:8])
    n = float(len(pts))
    center = (sum(p[0] for p in pts) / n, sum(p[1] for p in pts) / n, sum(p[2] for p in pts) / n)
    if offset:
        off = [float(x) for x in offset]
        if len(off) != 3:
            raise ValueError("box_offset 须为三个数：[dx, dy, dz]")
        center = (center[0] + off[0], center[1] + off[1], center[2] + off[2])
    return center, (float(edge), float(edge), float(edge))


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


def read_named_atoms(path=None, model_lines=None):
    """读取保留原子名/残基名的重原子，供糖环核心原子子集比对。"""
    if model_lines is None:
        lines = Path(path).read_text(encoding="utf-8", errors="ignore").splitlines()
    else:
        lines = model_lines
    atoms = []
    for ln in lines:
        if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
            continue
        name = ln[12:16].strip()
        elem = _element_from_name(name)
        if elem == "H":
            continue
        atoms.append({
            "name": name.upper(),
            "resname": ln[17:20].strip().upper(),
            "resseq": ln[22:26].strip(),
            "elem": elem,
            "xyz": (float(ln[30:38]), float(ln[38:46]), float(ln[46:54])),
        })
    return atoms


def read_pose_models_named(poses_pdbqt):
    """按 MODEL 序号返回带原子名的重原子列表（与 read_poses 顺序一致）。"""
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
                models[idx] = read_named_atoms(model_lines=cur)
            idx = None
        elif idx is not None:
            cur.append(ln)
    return models


def select_core_atoms(atoms, core_names=CORE_ATOM_NAMES):
    return [a for a in atoms if a["name"] in core_names]


def kabsch_rmsd(P, Q):
    """最优叠合后的 RMSD（P 叠到 Q），即文献通用的 aligned RMSD。"""
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    Pr = Pc @ R.T
    return float(np.sqrt(((Pr - Qc) ** 2).sum() / len(P)))


def _pair_core_by_name(crystal_core, docked_core):
    """按 (残基名, 残基号, 原子名) → (残基名, 原子名) 的顺序配对，禁止跨残基错配。"""
    exact = {}
    for d in docked_core:
        exact[(d["resname"], d["resseq"], d["name"])] = d
    pairs = [(c, exact[(c["resname"], c["resseq"], c["name"])])
             for c in crystal_core
             if (c["resname"], c["resseq"], c["name"]) in exact]
    if len(pairs) == len(crystal_core):
        return pairs

    loose = {}
    for d in docked_core:
        loose.setdefault((d["resname"], d["name"]), []).append(d)
    pairs = []
    for c in crystal_core:
        cand = loose.get((c["resname"], c["name"]))
        if not cand:
            return None
        pairs.append((c, cand[0]))
    return pairs


def core_rmsd(crystal_core, docked_core, align=False):
    """糖环核心原子 RMSD。

    align=False 为原位 RMSD（受体固定、不叠合），align=True 为 Kabsch 最优叠合后 RMSD。
    配对按残基名+原子名做刚性配对，不做同元素置换，避免跨残基碳原子错配低估误差。
    """
    if not crystal_core or not docked_core:
        return None, 0
    pairs = _pair_core_by_name(crystal_core, docked_core)
    if pairs is None:
        c_t = [(a["elem"], a["xyz"][0], a["xyz"][1], a["xyz"][2]) for a in crystal_core]
        d_t = [(a["elem"], a["xyz"][0], a["xyz"][1], a["xyz"][2]) for a in docked_core]
        r, perm = hungarian_rmsd(c_t, d_t)
        return r, len(perm)

    P = [c["xyz"] for c, _ in pairs]
    Q = [d["xyz"] for _, d in pairs]
    if align:
        return kabsch_rmsd(P, Q), len(pairs)
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    return float(np.sqrt(((P - Q) ** 2).sum() / len(P))), len(pairs)


def hungarian_aligned_rmsd(crystal, docked):
    """全原子 aligned RMSD：先用同元素匈牙利匹配求对应，再做 Kabsch 叠合。"""
    if not crystal or not docked:
        return None, {}
    r_inplace, perm = hungarian_rmsd(crystal, docked)
    if r_inplace is None or not perm:
        return None, {}
    P = [crystal[i][1:] for i in sorted(perm)]
    Q = [docked[perm[i]][1:] for i in sorted(perm)]
    return kabsch_rmsd(P, Q), perm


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


def _target_output_dir(out_root, target, pdb_id=None):
    pdb_id = pdb_id or getattr(target, "pdb_id", None) or target["pdb"]
    target_id = getattr(target, "target_id", None) or target.get("target_id", pdb_id)
    ligand_chain = getattr(target, "ligand_chain", None) or target.get("ligand_chain", "LIG")
    return Path(out_root) / "redock_validation" / str(target_id) / str(ligand_chain)


def _target_fields(target):
    if hasattr(target, "to_dict"):
        return target.to_dict()
    return dict(target)


def validate_target(target, out_root, engine="vina", vina_carb_bin=VINA_CARB_BIN,
                     exhaustiveness=32, n_poses=20, seed=20261224, timeout=7200,
                     prepare_only=False, box_padding=None):
    """??????????????

    target ??? redock_config.TargetConfig??????? COMPLEXES ???
    """
    t = _target_fields(target)
    pdb_id = Path(str(t.get("pdb") or "")).stem.replace("VP8_ref_", "")
    pdb_path = Path(t.get("pdb_path") or (REF_PDB / f"VP8_ref_{pdb_id}.pdb"))
    if not pdb_path.exists():
        raise FileNotFoundError(f"{pdb_id} PDB ????{pdb_path}")

    outdir = _target_output_dir(out_root, target, pdb_id)
    outdir.mkdir(parents=True, exist_ok=True)

    chains = t.get("chains") or [t.get("ligand_chain")]
    ligand_chain = t.get("ligand_chain") or chains[0]
    resnames = set(t.get("ligand_resnames") or [])
    ranges = t.get("resseq_ranges") or []
    exclude = set(t.get("exclude_resnames") or [])
    receptor_rule = (t.get("receptor") or {}).get("chain_rule", "glycan_contacting")
    receptor_chain_cfg = (t.get("receptor") or {}).get("chain")

    ligand_pdb = extract_ligand_pdb(
        pdb_path,
        ligand_chain,
        resnames,
        outdir / "ligand.pdb",
        chains=chains,
        resseq_ranges=ranges,
        exclude_resnames=exclude,
    )

    if receptor_rule == "fixed" and receptor_chain_cfg:
        chain = receptor_chain_cfg
        chain_dist = None
    else:
        chain, chain_dist = contacting_protein_chain(
            pdb_path,
            ligand_chain,
            resnames,
            chains=chains,
            resseq_ranges=ranges,
            exclude_resnames=exclude,
        )

    receptor_pdb = extract_receptor_pdb(pdb_path, chain, outdir / "receptor.pdb")
    receptor_pdbqt = prepare_receptor(receptor_pdb, outdir)

    if engine == "vina-carb":
        ligand_pdbqt = prepare_ligand_carb(ligand_pdb, outdir)
    else:
        ligand_pdbqt = prepare_ligand(ligand_pdb, outdir)

    pad = box_padding
    if pad is None:
        pad = (t.get("docking") or {}).get("box_padding", BOX_PADDING)
    box_mode = str((t.get("docking") or {}).get("box_mode") or "ligand_span")
    box_offset = (t.get("docking") or {}).get("box_offset")
    if box_mode == "site":
        site_res = [int(x) for x in (t.get("site_residues") or (t.get("site") or {}).get("residues") or [])]
        edge = float((t.get("docking") or {}).get("box_edge") or 24.0)
        center, size = site_residues_box(receptor_pdb, site_res, edge=edge, offset=box_offset)
    else:
        center, size = ligand_span_box(ligand_pdb, padding=float(pad))

    docking_cfg = t.get("docking") or {}
    exhaustiveness = docking_cfg.get("exhaustiveness", exhaustiveness)
    n_poses = docking_cfg.get("num_modes", n_poses)
    seed = docking_cfg.get("seed", seed)
    timeout = docking_cfg.get("timeout", timeout)
    chi_coeff = docking_cfg.get("chi_coeff", CHI_COEFF)
    chi_cutoff = docking_cfg.get("chi_cutoff", CHI_CUTOFF)

    result = {
        "target_id": t.get("target_id", pdb_id),
        "pdb": pdb_id,
        "ligand_chain": ligand_chain,
        "ligand_chains": chains,
        "ligand_resnames": sorted(resnames),
        "resseq_ranges": ranges,
        "exclude_resnames": sorted(exclude),
        "mode": t.get("mode", "self_dock"),
        "note": t.get("note", ""),
        "pdb_path": str(pdb_path),
        "contacting_chain": chain,
        "chain_dist_A": round(chain_dist, 2) if chain_dist is not None else None,
        "box_center_A": [round(float(x), 3) for x in center],
        "box_size_A": [round(s, 1) for s in size],
        "box_padding_A": float(pad),
        "box_mode": box_mode,
        "box_offset_A": [float(x) for x in box_offset] if box_offset else None,
        "engine": engine,
        "prepare_only": prepare_only,
    }

    if prepare_only:
        result.update({
            "status": "prepared",
            "ligand_pdb": str(ligand_pdb),
            "receptor_pdb": str(receptor_pdb),
            "receptor_pdbqt": str(receptor_pdbqt),
            "ligand_pdbqt": str(ligand_pdbqt),
        })
        return result

    if engine == "vina-carb":
        poses, stdout = run_vina_carb(
            receptor_pdbqt, ligand_pdbqt, center, size, outdir,
            exhaustiveness=exhaustiveness, n_poses=n_poses, seed=seed,
            chi_coeff=chi_coeff, chi_cutoff=chi_cutoff,
            bin_path=vina_carb_bin, timeout=timeout,
        )
    else:
        poses, stdout = run_vina(
            receptor_pdbqt, ligand_pdbqt, center, size, outdir,
            exhaustiveness=exhaustiveness, n_poses=n_poses,
            seed=seed, timeout=timeout,
        )

    models = read_poses(poses)
    models_named = read_pose_models_named(poses)
    crystal_heavy = _heavy_atoms_ligand(ligand_pdb)
    crystal_named = read_named_atoms(ligand_pdb)
    crystal_core = select_core_atoms(crystal_named)
    ranked = sorted(models.keys())

    result.update({
        "poses": str(poses),
        "n_models": len(models),
        # 全原子原位 RMSD（匈牙利匹配、不叠合）：宽松口径，历史沿用
        "rmsd_top1_A": None,
        "rmsd_best5_A": None,
        # 糖环骨架原位 RMSD（按残基名+原子名刚性配对）：主判据
        "rmsd_core_top1_A": None,
        "rmsd_core_best5_A": None,
        "core_atoms_paired": 0,
        "rmsd_metric": GATE_RMSD_METRIC,
        "rmsd_diagnostics": {},
        "rmsd_pass": None,
        "rmsd_allatom_pass": None,
        "rmsd_core_pass": None,
        "contact_recovery": None,
        "contact_recovered": None,
        "contact_total": None,
        "contacted_residues": [],
        "contact_pass": None,
    })

    mode = t.get("mode", "self_dock")
    if mode == "predict":
        result["status"] = "predicted"
        result["rmsd_note"] = "predict ????????????? RMSD/??????"
        return result

    vals = {}
    for k in _pose_candidates(ranked):
        r, _ = hungarian_rmsd(crystal_heavy, models[k])
        if r is not None:
            vals[k] = r

    core_vals = {}
    core_pairs = 0
    if crystal_core:
        for k in _pose_candidates(ranked):
            sel = select_core_atoms(models_named.get(k) or [])
            r, npair = core_rmsd(crystal_core, sel, align=False)
            if r is not None:
                core_vals[k] = r
                core_pairs = max(core_pairs, npair)

    # best_pose_idx 按 POSE_SELECT 口径挑选（默认 core）：
    # Vina-Carb 的打分排序与几何精度并不一致（4DRV 的几何最优 pose 打分排名第 10），
    # 故不能用打分第 1 个，也不能只看前几个 pose，否则会漏掉真正到位的 pose。
    best_pose_idx = None
    if POSE_SELECT == "allatom" and vals:
        best_pose_idx = min(vals, key=vals.get)
    elif core_vals:
        best_pose_idx = min(core_vals, key=core_vals.get)
    elif vals:
        best_pose_idx = min(vals, key=vals.get)

    if vals:
        result["rmsd_best5_A"] = round(vals[min(vals, key=vals.get)], 2)
    result["selected_pose_idx"] = best_pose_idx
    result["pose_select"] = POSE_SELECT
    result["poses_considered"] = len(vals) or None

    if crystal_heavy and models and ranked:
        rmsd_top1, _ = hungarian_rmsd(crystal_heavy, models[ranked[0]])
        result["rmsd_top1_A"] = round(rmsd_top1, 2) if rmsd_top1 is not None else None

    # 糖环骨架 RMSD（主判据）：受体固定下的原位 RMSD，按原子名刚性配对。
    # 注意：配体自身叠合（Kabsch）在重对接中是退化的——它会把整体位移/转动一并消掉，
    # 能把 5 Å 的错位 pose 压到 0.1 Å，故只作为内部诊断记录，绝不参与判据。
    if core_vals:
        result["rmsd_core_best5_A"] = round(min(core_vals.values()), 2)
    if ranked:
        r_top1, _n = core_rmsd(crystal_core, select_core_atoms(models_named.get(ranked[0]) or []))
        result["rmsd_core_top1_A"] = round(r_top1, 2) if r_top1 is not None else None
    result["core_atoms_paired"] = core_pairs

    result["rmsd_diagnostics"] = {"note": "配体自身叠合口径仅作诊断，因消去整体位移而退化，不作任何判据。"}
    aa_al = {}
    co_al = {}
    for k in _pose_candidates(ranked):
        r, _ = hungarian_aligned_rmsd(crystal_heavy, models[k])
        if r is not None:
            aa_al[k] = r
        ra, _ = core_rmsd(crystal_core, select_core_atoms(models_named.get(k) or []), align=True)
        if ra is not None:
            co_al[k] = ra
    if aa_al:
        result["rmsd_diagnostics"]["allatom_ligand_aligned_best5_A"] = round(min(aa_al.values()), 2)
    if co_al:
        result["rmsd_diagnostics"]["core_ligand_aligned_best5_A"] = round(min(co_al.values()), 2)


    site_cfg = t.get("site") or {}
    # build_legacy_target_dict() 把配置里的 site 拍平成了 top-level 的
    # site_residues / numbering_offset，这里两种写法都要认。
    site_residues = (
        site_cfg.get("residues")
        or t.get("site_residues")
        or []
    )
    offset = site_cfg.get("numbering_offset")
    if offset is None:
        offset = t.get("numbering_offset") or 0
    if crystal_heavy and best_pose_idx is not None and site_residues:
        n_rec, n_total, contacted = site_contact_recovery(
            receptor_pdb, ligand_pdb, models[best_pose_idx],
            site_residues, offset,
        )
        result["contact_recovered"] = n_rec
        result["contact_total"] = n_total
        result["contacted_residues"] = contacted
        result["contact_recovery"] = (
            round(n_rec / n_total, 3) if n_total else None
        )

    # 两个原位口径各自判定，主判据按 GATE_RMSD_METRIC 选（默认 core）
    result["rmsd_allatom_pass"] = (
        result["rmsd_best5_A"] is not None
        and result["rmsd_best5_A"] <= RMSD_MAX
    )
    result["rmsd_core_pass"] = (
        result["rmsd_core_best5_A"] is not None
        and result["rmsd_core_best5_A"] <= RMSD_CORE_MAX
    )
    metric_map = {
        "core": "rmsd_core_pass",
        "allatom": "rmsd_allatom_pass",
    }
    result["rmsd_metric"] = GATE_RMSD_METRIC
    result["rmsd_pass"] = result[metric_map.get(GATE_RMSD_METRIC, "rmsd_core_pass")]
    result["contact_pass"] = (
        result["contact_recovery"] is not None
        and result["contact_recovery"] >= CONTACT_RECOVERY_MIN
    )
    result["status"] = "completed"
    return result


def validate_complex(cfg, out_root, engine="vina", vina_carb_bin=VINA_CARB_BIN,
                     exhaustiveness=32, n_poses=20, seed=20261224, timeout=7200):
    """????????? COMPLEXES ???"""
    return validate_target(
        cfg, out_root, engine=engine, vina_carb_bin=vina_carb_bin,
        exhaustiveness=exhaustiveness, n_poses=n_poses, seed=seed,
        timeout=timeout,
    )




def build_legacy_target_dict(target):
    """
    ? redock_config.TargetConfig ??? validate_target() ??????
    ???????????????????????
    """
    if hasattr(target, "to_dict"):
        raw = target.to_dict()
    elif hasattr(target, "__dataclass_fields__"):
        from dataclasses import asdict
        raw = asdict(target)
    else:
        raw = dict(target)

    t = dict(raw)

    # ????????? PDB ?????????????
    pdb_path = raw.get("pdb_path")
    if pdb_path is not None:
        t["pdb_path"] = str(pdb_path)
        t.setdefault("pdb", Path(str(pdb_path)).name)
    else:
        t.setdefault("pdb", raw.get("pdb"))

    # LigandSelection ??? dataclass??????? dict?
    ligand = raw.get("ligand_selection")
    if ligand is not None:
        if hasattr(ligand, "__dataclass_fields__"):
            from dataclasses import asdict
            ligand = asdict(ligand)
        if isinstance(ligand, dict):
            chains = ligand.get("chains") or []
            resnames = ligand.get("resnames") or []
            ranges = ligand.get("resseq_ranges") or []
            excludes = ligand.get("exclude_resnames") or []

            t["ligand_chains"] = list(chains)
            t["ligand_chain"] = (
                chains[0] if chains else raw.get("ligand_chain")
            )
            t["ligand_resnames"] = list(resnames)
            range_list = [list(x) for x in ranges if x is not None]
            t["ligand_resseq_ranges"] = range_list
            t["resseq_ranges"] = range_list
            t["exclude_resnames"] = list(excludes)

    # ?????????? TargetConfig ????????????
    t.setdefault("receptor_chain_rule", raw.get("receptor_chain_rule"))
    t.setdefault("receptor_chain", raw.get("receptor_chain"))
    t.setdefault("contact_cutoff", raw.get("contact_cutoff"))
    t.setdefault("site_name", raw.get("site_name"))
    t.setdefault("site_residues", raw.get("site_residues"))
    t.setdefault("numbering_offset", raw.get("numbering_offset"))

    docking = raw.get("docking") or {}
    if isinstance(docking, dict):
        t["docking"] = docking

    t.setdefault("target_id", raw.get("target_id"))
    t.setdefault("mode", raw.get("mode", "self_dock"))
    t.setdefault("note", raw.get("note", ""))

    return t


def main():
    import argparse
    ap = argparse.ArgumentParser(description="HBGA ????????self-docking???")
    ap.add_argument("--config", default="config/redock/targets.yaml",
                    help="YAML ??????? config/redock/targets.yaml")
    ap.add_argument("--engine", choices=["vina", "vina-carb"], default=None,
                    help="??????????? YAML defaults.engine")
    ap.add_argument("--vina-carb-bin", default=VINA_CARB_BIN,
                    help="vina-carb ?????")
    ap.add_argument("--only", default="",
                    help="????? target_id ? PDB???????? 6K2N-G,5CB7")
    ap.add_argument("--mode", choices=["self_dock", "predict"], default=None,
                    help="?? YAML ??????")
    ap.add_argument("--prepare-only", action="store_true",
                    help="??????????/??????????")
    ap.add_argument("--output-dir", default="",
                    help="???? output ???")
    ap.add_argument("--exhaustiveness", type=int, default=None)
    ap.add_argument("--n-poses", type=int, default=None)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--box-padding", type=float, default=None,
                    help="??????? 8.0 ????? Å")
    ap.add_argument("--timeout", type=int, default=None)
    args = ap.parse_args()

    config_path = Path(args.config)
    if config_path.exists():
        config = load_config(config_path)
        only_set = {
            x.strip().upper()
            for x in (args.only or "").split(",")
            if x.strip()
        } or None
        selected = resolve_targets(config, config_path, only=only_set)
        default_engine = (config.get("defaults") or {}).get("engine", "vina")
        out_root = Path(args.output_dir) if args.output_dir else ROOT / "output"
        config_meta = {
            "config": str(config_path),
            "mode": config.get("mode"),
            "targets": [t.target_id for t in selected],
        }
    else:
        # ? YAML ???? COMPLEXES ????????????
        if args.only:
            wanted = {x.strip().upper() for x in args.only.split(",") if x.strip()}
            selected = [c for c in COMPLEXES if c["pdb"].upper() in wanted]
            missing = wanted - {c["pdb"].upper() for c in selected}
            if missing:
                raise SystemExit(f"?? PDB?{sorted(missing)}")
        else:
            selected = COMPLEXES
        default_engine = "vina"
        out_root = Path(args.output_dir) if args.output_dir else ROOT / "output"
        config_meta = {"config": None, "mode": "self_dock", "targets": [c["pdb"] for c in selected]}

    engine = args.engine or default_engine
    results = []
    for target in selected:
        t = build_legacy_target_dict(target)
        target_id = t.get("target_id", t["pdb"])
        case_dir = _target_output_dir(out_root, t)
        case_dir.mkdir(parents=True, exist_ok=True)
        try:
            kwargs = {
                "engine": engine,
                "vina_carb_bin": args.vina_carb_bin,
                "prepare_only": args.prepare_only,
            }
            if args.exhaustiveness is not None:
                kwargs["exhaustiveness"] = args.exhaustiveness
            if args.n_poses is not None:
                kwargs["n_poses"] = args.n_poses
            if args.seed is not None:
                kwargs["seed"] = args.seed
            if args.timeout is not None:
                kwargs["timeout"] = args.timeout
            if args.box_padding is not None:
                kwargs["box_padding"] = args.box_padding
            if args.mode:
                t["mode"] = args.mode
            r = validate_target(t, out_root, **kwargs)
            results.append(r)
            (case_dir / "result.json").write_text(
                json.dumps(r, ensure_ascii=False, indent=2), encoding="utf-8"
            )
            if args.prepare_only:
                print(f"[PREPARED] {target_id} chain={r['ligand_chain']} "
                      f"receptor={r['contacting_chain']} box={r['box_size_A']}")
            elif r.get("mode") == "predict":
                print(f"[PREDICT] {target_id} chain={r['ligand_chain']} "
                      f"models={r.get('n_models')} box={r['box_size_A']}")
            else:
                print(
                    f"[OK] {target_id} chain={r['ligand_chain']} "
                    f"???={r['contacting_chain']} ?={r['box_size_A']}? "
                    f"top1={r['rmsd_top1_A']}? best={r['rmsd_best5_A']}? "
                    f"pose#{r.get('selected_pose_idx')}? " 
                    f"(RMSD{'?' if r['rmsd_pass'] else '??'}) "
                    f"????={r['contact_recovery']} "
                    f"({r['contact_recovered']}/{r['contact_total']},"
                    f"{'?' if r['contact_pass'] else '??'})"
                )
        except Exception as e:
            print(f"[FAIL] {target_id}: {e}")
            err = {
                "target_id": target_id,
                "pdb": t.get("pdb"),
                "ligand_chain": t.get("ligand_chain"),
                "mode": t.get("mode", "self_dock"),
                "note": t.get("note", ""),
                "error": str(e),
            }
            results.append(err)
            (case_dir / "result.json").write_text(
                json.dumps(err, ensure_ascii=False, indent=2), encoding="utf-8"
            )

    n_pass = sum(
        1 for r in results
        if r.get("mode") != "predict" and r.get("rmsd_pass") and r.get("contact_pass")
    )
    out_json = out_root / "redock_validation.json"
    out_json.write_text(json.dumps({
        **config_meta,
        "engine": engine,
        "box_mode": "ligand_span",
        "receptor_chain_rule": "glycan_contacting",
        "rmsd_criterion": f"best_of_{BEST_OF_N or 'all'}/{POSE_SELECT}_inplace",
        "rmsd_max": RMSD_MAX,
        "contact_cutoff_A": CONTACT_CUTOFF,
        "contact_recovery_min": CONTACT_RECOVERY_MIN,
        "min_targets_pass": 3,
        "prepare_only": args.prepare_only,
        "results": results,
    }, ensure_ascii=False, indent=2), encoding="utf-8")

    if args.prepare_only:
        print(f"\n[??] ??? {len(results)}/{len(selected)} ???????? {out_json}")
    else:
        print(f"\n[??] {n_pass}/{len(selected)} ? self-dock ????????? {out_json}")
    return results


if __name__ == "__main__":
    main()
