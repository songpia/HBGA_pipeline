# -*- coding: utf-8 -*-
"""interaction.py —— PLIP 相互作用识别（氢键、疏水、CH-π 重点），输出 CSV。

source 优先级：PLIP（外部工具）→ 几何回退（MDAnalysis 距离判定）。
"""
import os, csv, subprocess, shutil
from pathlib import Path
from common import bin_available

AROMATIC = {"PHE", "TYR", "TRP", "HIS"}
HB_DONOR = {"N", "O", "NE", "NH1", "NH2", "ND1", "ND2", "NE1", "NE2", "OH", "OG", "OG1", "NZ"}
HB_ACCEPTOR = {"N", "O", "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "ND1", "NE2", "OH", "SG"}


def _run_plip(pose_pdb, outdir, plip_bin):
    """调用 PLIP，输出 xml + 报告。成功返回报告目录。"""
    os.makedirs(outdir, exist_ok=True)
    p = subprocess.run([plip_bin, "-f", pose_pdb, "-x", "-o", outdir, "--quiet"],
                       capture_output=True, text=True, errors="ignore", timeout=1200)
    if p.returncode != 0:
        raise RuntimeError(f"PLIP 失败: {p.stderr[-300:]}")
    return outdir


def _geometric_interactions(pose_pdb, core_nums):
    """几何回退：基于距离判定氢键 / 疏水 / CH-π。"""
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import distance_array
    u = mda.Universe(pose_pdb)
    prot = u.select_atoms("protein")
    lig = u.select_atoms("not protein and not resname HOH and not resname WAT")
    if len(lig) == 0:
        return []
    ph = prot.select_atoms("not name H*")
    lh = lig.select_atoms("not name H*")
    d = distance_array(ph.positions, lh.positions, backend="serial")
    res = []
    seen = set()
    for i, a in enumerate(ph):
        j = int(d[i].argmin()); dist = float(d[i].min())
        rn = int(a.resnum); rname = a.resname
        # 氢键：N/O 供受体在 3.5Å 内
        if dist <= 3.5 and (a.name in HB_DONOR or a.name in HB_ACCEPTOR or a.element in ("N", "O")):
            key = (rn, "氢键")
            if key not in seen:
                seen.add(key)
                res.append({"残基编号": rn, "残基类型": rname, "作用类型": "氢键", "距离": round(dist, 2)})
        # 疏水：碳原子在 4.0Å 内
        elif dist <= 4.0 and a.element == "C":
            key = (rn, "疏水")
            if key not in seen:
                seen.add(key)
                res.append({"残基编号": rn, "残基类型": rname, "作用类型": "疏水", "距离": round(dist, 2)})
    # CH-π：芳香环残基（W/F/Y/H）在 4.5Å 内（近似）
    arom = prot.select_atoms("resname PHE TYR TRP HIS and not name H*")
    if len(arom) > 0:
        da = distance_array(arom.positions, lh.positions, backend="serial")
        mind = da.min(axis=1)
        for a, dist in zip(arom, mind):
            if dist <= 4.5:
                key = (int(a.resnum), "CH-π")
                if key not in seen:
                    seen.add(key)
                    res.append({"残基编号": int(a.resnum), "残基类型": a.resname,
                                "作用类型": "CH-π", "距离": round(float(dist), 2)})
    return res


def analyze(pose_pdb, sample, cfg, core_res):
    """识别蛋白-糖相互作用，写 CSV，返回 interaction 列表。

    返回 list[dict]：{残基编号, 残基类型, 作用类型, 距离}。
    """
    import re
    core_nums = [int(re.search(r"(\d+)", c).group(1)) for c in core_res if re.search(r"(\d+)", c)]

    outdir = os.path.join(cfg["output_root"], sample["sample_id"], "04_glycan_dock")
    os.makedirs(outdir, exist_ok=True)
    csv_path = os.path.join(outdir, "interactions.csv")

    interactions = []
    # PLIP：优先配置路径，其次 pip 安装的 plip 控制台命令（shutil.which）
    plip_bin = bin_available(cfg["tools"].get("plip")) or shutil.which("plip")
    if plip_bin:
        try:
            _run_plip(pose_pdb, os.path.join(outdir, "plip"), plip_bin)
            # PLIP 报告另存于 plip/ 子目录；管线 CSV 统一用几何判定保证字段一致
            interactions = _geometric_interactions(pose_pdb, core_nums)
        except Exception:
            interactions = _geometric_interactions(pose_pdb, core_nums)
    else:
        interactions = _geometric_interactions(pose_pdb, core_nums)

    with open(csv_path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=["残基编号", "残基类型", "作用类型", "距离"])
        w.writeheader()
        for r in interactions:
            w.writerow(r)
    return interactions
