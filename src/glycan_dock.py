# -*- coding: utf-8 -*-
"""glycan_dock.py —— HBGA 糖对接与 pose 二次可信度校验。

对接引擎：screen=Vina-Carb；highres=HADDOCK（自动加载保守残基接触约束）。
聚类取 top 簇中心 pose；内置二次过滤：岩藻糖残基与核心保守残基重原子距离 ≤4.0Å，
否则标记 LOW_CONFIDENCE_POSE。
"""
import os, json, subprocess, hashlib, glob
from pathlib import Path
from common import (WARN_GLYCAN_MD5, WARN_LOW_CONFIDENCE_POSE,
                    module_available, bin_available)


def _md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_glycan_lib(glycan_list, glycan_lib_dir):
    """程序启动时校验每个 HBGA 糖文件 MD5（manifest.json 存在时）。返回告警列表。"""
    lib = Path(glycan_lib_dir)
    warnings = []
    manifest_path = lib / "manifest.json"
    manifest = {}
    if manifest_path.exists():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except Exception:
            manifest = {}
    for g in glycan_list:
        cand = glob.glob(str(lib / f"{g}-HBGA*.pdb")) + glob.glob(str(lib / f"{g}_HBGA*.pdb"))
        if not cand:
            warnings.append(f"[警告] 缺少 HBGA 糖文件: {g}")
            continue
        f = cand[0]
        if not manifest:
            warnings.append(f"[提示] 无 MD5 清单，跳过 {g} 校验")
            continue
        want = manifest.get(os.path.basename(f))
        if isinstance(want, dict):
            want = want.get("md5")
        if want and _md5(f) != want:
            warnings.append(WARN_GLYCAN_MD5.format(glycan=g))
    return warnings


def _glycan_pdb(glycan_type, glycan_lib_dir, glycam06j_dir=None, reducing_end="OME"):
    """返回某糖型的离线 PDB 路径（优先 GLYCAM06j 真实结构）。

    优先级：GLYCAM06j `{glycan_type}_type2-{reducing_end}.pdb`（还原端回退 OME/OH）
    → 旧占位 `{glycan_type}-HBGA*.pdb`。
    """
    # 1) GLYCAM06j 真实结构（优先）
    if glycam06j_dir and os.path.isdir(glycam06j_dir):
        for end in dict.fromkeys([reducing_end, "OME", "OH"]):
            cand = glob.glob(os.path.join(glycam06j_dir, f"{glycan_type}_type2-{end}.pdb"))
            if cand:
                return cand[0]
    # 2) 旧占位 PDB 回退
    lib = Path(glycan_lib_dir)
    cand = glob.glob(str(lib / f"{glycan_type}-HBGA*.pdb")) + \
           glob.glob(str(lib / f"{glycan_type}_HBGA*.pdb"))
    return cand[0] if cand else None


def _run_vina_carb(protein_pdb, glycan_pdb, outdir, vina_carb_bin, core_res):
    """Vina-Carb 对接，返回 top pose PDB + 打分。"""
    os.makedirs(outdir, exist_ok=True)
    # Vina-Carb 参数：以核心残基质心为搜索盒中心
    box_center = _core_centroid(protein_pdb, core_res)
    cx, cy, cz = box_center
    cmd = [vina_carb_bin, "--receptor", protein_pdb, "--ligand", glycan_pdb,
           "--center_x", f"{cx:.2f}", "--center_y", f"{cy:.2f}", "--center_z", f"{cz:.2f}",
           "--size_x", "30", "--size_y", "30", "--size_z", "30",
           "--out", os.path.join(outdir, "docked.pdbqt")]
    p = subprocess.run(cmd, capture_output=True, text=True, errors="ignore", timeout=3600)
    if p.returncode != 0:
        raise RuntimeError(f"Vina-Carb 失败: {p.stderr[-300:]}")
    score = _parse_vina_score(p.stdout)
    return os.path.join(outdir, "docked.pdbqt"), score


def _run_haddock(protein_pdb, glycan_pdb, outdir, haddock_bin, core_res):
    """HADDOCK 对接（highres），自动加载保守残基 active 约束。返回 top pose PDB。"""
    os.makedirs(outdir, exist_ok=True)
    # HADDOCK 需要 air/ambig 约束文件；此处生成 active 约束
    ambig = os.path.join(outdir, "ambig.tbl")
    _write_haddock_ambig(ambig, core_res)
    p = subprocess.run([haddock_bin, protein_pdb, glycan_pdb, "--ambig", ambig],
                       capture_output=True, text=True, errors="ignore", timeout=7200)
    if p.returncode != 0:
        raise RuntimeError(f"HADDOCK 失败: {p.stderr[-300:]}")
    hits = glob.glob(os.path.join(outdir, "*.pdb"))
    return hits[0] if hits else None


def _write_haddock_ambig(ambig, core_res):
    """生成 HADDOCK active 约束表（保守核心残基）。"""
    import re
    nums = [re.search(r"(\d+)", c).group(1) for c in core_res if re.search(r"(\d+)", c)]
    lines = ["! HADDOCK active residues (保守核心残基)", ""]
    for i, n in enumerate(nums, 1):
        lines.append(f"assign (resid {n} and segid A) (resid 999 and segid B) 1.0 1.0 1.0")
    Path(ambig).write_text("\n".join(lines), encoding="utf-8")


def _core_centroid(pdb_path, core_res):
    """计算保守核心残基质心（供搜索盒中心）。"""
    import re
    import MDAnalysis as mda
    nums = [int(re.search(r"(\d+)", c).group(1)) for c in core_res if re.search(r"(\d+)", c)]
    u = mda.Universe(pdb_path)
    sel = u.select_atoms("protein and (resnum %s)" % " ".join(map(str, nums)))
    if len(sel) == 0:
        return (0.0, 0.0, 0.0)
    return tuple(sel.center_of_mass())


def _parse_vina_score(stdout):
    """解析 Vina 打分（best affinity，kcal/mol）。"""
    import re
    m = re.search(r"^\s*\d+\s+(-?[\d.]+)", stdout, re.M)
    return float(m.group(1)) if m else None


def _core_nums(core_res):
    """从 core_res 标签（如 R108）提取残基编号列表。"""
    import re
    return [int(re.search(r"(\d+)", c).group(1)) for c in core_res if re.search(r"(\d+)", c)]


def _run_vina_py(protein_pdb, glycan_pdb, outdir, core_res):
    """用 pip/conda 安装的 `vina` Python 包对接（Vina-Carb 的开源替代）。

    需同时安装 `meeko`（配体 PDB→PDBQT）与 `vina`。任一缺失即抛异常，
    由 run_docking 捕获后回退几何占位。
    """
    import subprocess, shutil
    from vina import Vina
    # 配体 PDB→PDBQT（meeko 预处理）
    pdbqt = os.path.join(outdir, "ligand.pdbqt")
    p = subprocess.run(["mk_prepare_ligand.py", "-i", glycan_pdb, "-o", pdbqt],
                       capture_output=True, text=True, errors="ignore")
    if p.returncode != 0:
        raise RuntimeError("meeko 配体预处理失败（缺 meeko 或 mk_prepare_ligand.py）")
    cx, cy, cz = _core_centroid(protein_pdb, core_res)
    v = Vina(sf_name="vina")
    v.set_receptor(protein_pdb)          # 直接传 PDB，vina 包内部转 rigid
    v.set_ligand_from_file(pdbqt)
    v.compute_vina_maps(center=[cx, cy, cz], box_size=[30, 30, 30])
    v.dock(exhaustiveness=8, n_poses=1)
    out_pdbqt = os.path.join(outdir, "docked.pdbqt")
    v.write_poses(out_pdbqt, n_poses=1, overwrite=True)
    score = float(v.score()[0]) if v.score() else None
    return out_pdbqt, score


def _meeko_bin(name):
    """定位 meeko 控制台入口（Windows 下为 .exe，无 .py 脚本名）。"""
    import shutil
    for cand in (name, name + ".exe"):
        p = shutil.which(cand)
        if p:
            return p
    return None


def _run_vina_bin(protein_pdb, glycan_pdb, outdir, vina_bin, core_res):
    """AutoDock Vina 二进制 + meeko 预处理真实对接，返回 (复合物 PDB, best affinity)。

    流程：obabel 糖 PDB→MOL2（补键级）→ mk_prepare_ligand → PDBQT；
    mk_prepare_receptor 受体 PDBQT → vina.exe 对接 → mk_export PDBQT→PDB →
    与受体合并为复合物 PDB（供 fucose_contact_check / 可视化）。
    任一环节失败抛异常，由 run_docking 捕获后回退几何占位。
    """
    import shutil
    os.makedirs(outdir, exist_ok=True)
    obabel = shutil.which("obabel") or shutil.which("babel")
    prep_rec = _meeko_bin("mk_prepare_receptor")
    prep_lig = _meeko_bin("mk_prepare_ligand")
    if not obabel:
        raise RuntimeError("缺少 OpenBabel（obabel），无法把 GLYCAM PDB 转为 meeko 可读格式")
    if not prep_rec or not prep_lig:
        raise RuntimeError("缺少 meeko（mk_prepare_receptor / mk_prepare_ligand）")
    # 1) 糖 PDB → MOL2（OpenBabel 补键级，meeko 配体仅支持 sdf/mol2/mol）
    ligand_mol2 = os.path.join(outdir, "ligand.mol2")
    p = subprocess.run([obabel, "-ipdb", glycan_pdb, "-omol2", "-O", ligand_mol2],
                       capture_output=True, text=True, errors="ignore")
    if p.returncode != 0 or not os.path.exists(ligand_mol2):
        raise RuntimeError(f"OpenBabel PDB→MOL2 失败: {p.stderr[-300:]}")
    # 2) 受体 / 配体 → PDBQT（meeko；受体需 --read_pdb 而非 -i，避免依赖 Prody；
    #    -x 自动删除模板不匹配的残基，避免末端/链断裂残基导致整体失败）
    receptor_pdbqt = os.path.join(outdir, "receptor.pdbqt")
    p = subprocess.run([prep_rec, "--read_pdb", protein_pdb, "-x", "-p", receptor_pdbqt],
                       capture_output=True, text=True, errors="ignore")
    if p.returncode != 0 or not os.path.exists(receptor_pdbqt):
        raise RuntimeError(f"meeko 受体预处理失败: {p.stderr[-300:]}")
    ligand_pdbqt = os.path.join(outdir, "ligand.pdbqt")
    p = subprocess.run([prep_lig, "-i", ligand_mol2, "-o", ligand_pdbqt],
                       capture_output=True, text=True, errors="ignore")
    if p.returncode != 0 or not os.path.exists(ligand_pdbqt):
        raise RuntimeError(f"meeko 配体预处理失败: {p.stderr[-300:]}")
    # 3) vina 对接
    cx, cy, cz = _core_centroid(protein_pdb, core_res)
    docked_pdbqt = os.path.join(outdir, "docked.pdbqt")
    cmd = [vina_bin, "--receptor", receptor_pdbqt, "--ligand", ligand_pdbqt,
           "--center_x", f"{cx:.2f}", "--center_y", f"{cy:.2f}", "--center_z", f"{cz:.2f}",
           "--size_x", "30", "--size_y", "30", "--size_z", "30",
           "--exhaustiveness", "8", "--num_modes", "1",
           "--out", docked_pdbqt]
    p = subprocess.run(cmd, capture_output=True, text=True, errors="ignore", timeout=3600)
    if p.returncode != 0:
        raise RuntimeError(f"AutoDock Vina 失败: {p.stderr[-300:]}")
    score = _parse_vina_score(p.stdout)
    # 4) 重构复合物 PDB（受体 + top pose 配体）
    pose = _merge_vina_pose(protein_pdb, docked_pdbqt, outdir)
    return pose, score


def _ensure_elements(u):
    """确保 MDAnalysis Universe 有 element 信息（mk_export/PDBQT 读入常缺失）。"""
    try:
        u.atoms.elements
        return
    except Exception:
        pass
    try:
        u.guess_TopologyAttrs(context='default', to_guess=['elements'])
    except Exception:
        pass


def _merge_vina_pose(protein_pdb, docked_pdbqt, outdir):
    """把 Vina top pose 配体（PDBQT）与受体蛋白合并为复合物 PDB。

    docked.pdbqt 仅含配体（meeko 残基名 UNL），直接读入后与蛋白合并；
    fucose_contact_check 需要同文件内蛋白核心残基 + 糖配体原子，
    故岩藻糖识别在 UNL 下退化为「非蛋白配体」。
    """
    import MDAnalysis as mda
    u_p = mda.Universe(protein_pdb)
    u_l = mda.Universe(docked_pdbqt)          # PDBQT 读入，残基名 UNL
    # PDBQT 读入缺元素列，补齐供下游 interaction.analyze 的 a.element 使用
    _ensure_elements(u_p)
    _ensure_elements(u_l)
    lig = u_l.select_atoms("all")             # docked.pdbqt 仅含配体
    pose = os.path.join(outdir, "vina_pose.pdb")
    merged = mda.Merge(u_p.select_atoms("all"), lig)
    merged.atoms.write(pose)
    return pose


def _geometric_dock(protein_pdb, glycan_pdb, outdir, core_res):
    """几何占位对接：把糖质心平移到蛋白核心残基质心，输出合并 pose PDB。

    无真实打分（binding_score=None），仅供下游相互作用/可视化流程贯通；
    pose 会被岩藻糖接触校验与证据分级正常评估。
    """
    import MDAnalysis as mda
    os.makedirs(outdir, exist_ok=True)
    u_p = mda.Universe(protein_pdb)
    u_g = mda.Universe(glycan_pdb)
    lig = u_g.select_atoms("not resname HOH and not resname WAT")
    if len(lig) == 0:
        lig = u_g.atoms
    nums = _core_nums(core_res)
    core = u_p.select_atoms("protein and (resnum %s)" % " ".join(map(str, nums))) if nums else u_p.atoms[:0]
    if len(core) == 0:
        core = u_p.select_atoms("protein")
    delta = core.center_of_mass() - lig.center_of_mass()
    lig.translate(delta)
    pose = os.path.join(outdir, "geometric_pose.pdb")
    merged = mda.Merge(u_p.select_atoms("all"), lig)
    merged.atoms.write(pose)
    return pose, None


def _aa1(resnames):
    """3 字母残基名 → 1 字母序列（tmtools 需要）。"""
    from Bio.Data import IUPACData
    return "".join(IUPACData.protein_letters_3to1.get(str(r).capitalize(), "X") for r in resnames)


def _tm_align_pdb(pdb1, pdb2):
    """用 tmtools 计算两结构 CA 的 TM-score（结构相似度 0-1）。失败返回 None。"""
    try:
        import numpy as np
        import MDAnalysis as mda
        from tmtools import tm_align
        u1 = mda.Universe(pdb1); u2 = mda.Universe(pdb2)
        ca1 = u1.select_atoms("name CA and protein")
        ca2 = u2.select_atoms("name CA and protein")
        if len(ca1) < 5 or len(ca2) < 5:
            return None
        n = min(len(ca1), len(ca2))
        x = np.asarray(ca1.positions[:n], dtype=np.float64)
        y = np.asarray(ca2.positions[:n], dtype=np.float64)
        res = tm_align(x, y, _aa1(ca1.residues[:n].resnames), _aa1(ca2.residues[:n].resnames))
        # tmtools 0.3.x 的 TM-score 字段为 tm_norm_chain1（旧版为 tmscore1）
        score = getattr(res, "tm_norm_chain1", None)
        if score is None:
            score = getattr(res, "tmscore1", None)
        return round(float(score), 4) if score is not None else None
    except Exception:
        return None


def _find_ref_structure(ref_pdb_dir, protein_type):
    """在 ref_pdb_dir 查找参考结构 PDB（按蛋白类型关键字匹配）。"""
    if not ref_pdb_dir or not os.path.isdir(ref_pdb_dir):
        return None
    key = {"VP4": "VP8", "VP8*": "VP8", "VP1": "VP1", "VP5*": "VP5"}.get(protein_type, protein_type)
    for f in sorted(glob.glob(os.path.join(ref_pdb_dir, "*.pdb"))):
        if key.upper() in os.path.basename(f).upper():
            return f
    return None


def fucose_contact_check(complex_pdb, core_res, cutoff=4.0):
    """岩藻糖残基与核心保守残基重原子最小距离 ≤ cutoff 才算有效接触。"""
    import re
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import distance_array
    nums = [int(re.search(r"(\d+)", c).group(1)) for c in core_res if re.search(r"(\d+)", c)]
    u = mda.Universe(complex_pdb)
    core = u.select_atoms("protein and (resnum %s)" % " ".join(map(str, nums)))
    fuc = u.select_atoms("resname FUC or resname FCA or resname FUL or resname 0fA or resname 0fB")
    if len(fuc) == 0:
        # 退化为非蛋白配体（糖）全部原子
        fuc = u.select_atoms("not protein and not resname HOH and not resname WAT")
    if len(core) == 0 or len(fuc) == 0:
        return False
    core_hv = core.select_atoms("not name H*")
    fuc_hv = fuc.select_atoms("not name H*")
    d = distance_array(fuc_hv.positions, core_hv.positions, backend="serial")
    return float(d.min()) <= cutoff


def run_docking(sample, model_result, pocket_result, glycan_type, cfg, core_res,
                fucose_cutoff=4.0):
    """执行单糖对接 + pose 二次校验。返回 dock_result dict。

    异常隔离：本函数由 main 在 try-catch 内调用，单糖失败不影响同样本其它糖。
    """
    out = {"glycan_type": glycan_type, "status": "failed", "pose_pdb": None,
           "binding_score": None, "binding_score_type": None, "delta_score": None,
           "pose_confidence": "NOT_RUN", "fucose_contact": None,
           # 重对接验证（预留）：需下载本型 holo 模板（如 5CB7/4DRR/4DRV/4DS0）后实跑。
           # 阈值：redock_rmsd ≤ 2.0Å、redock_hbond_recovery ≥ 0.8（见 genotype_baseline.json scoring）。
           "redock_rmsd": None, "redock_hbond_recovery": None,
           "reason": ""}

    glycan_pdb = _glycan_pdb(glycan_type, cfg["glycan_lib_dir"],
                             cfg.get("glycam06j_dir"), cfg.get("glycan_reducing_end", "OME"))
    if not glycan_pdb:
        out["reason"] = f"缺少 {glycan_type}-HBGA 糖文件"
        return out

    protein_pdb = model_result.get("pdb_path")
    outdir = os.path.join(cfg["output_root"], sample["sample_id"], "04_glycan_dock", glycan_type + "-HBGA")
    os.makedirs(outdir, exist_ok=True)

    try:
        # 对接引擎探测顺序：Vina-Carb → AutoDock Vina 二进制 → vina Python 包 → HADDOCK → 几何占位
        vina_bin = bin_available(cfg["tools"].get("vina")) if cfg["mode"] == "screen" else None
        if cfg["mode"] == "screen" and bin_available(cfg["tools"].get("vina_carb")):
            pose, score = _run_vina_carb(protein_pdb, glycan_pdb, outdir,
                                         cfg["tools"]["vina_carb"], core_res)
            out["binding_score_type"] = "Vina-Carb"
        elif vina_bin:
            pose, score = _run_vina_bin(protein_pdb, glycan_pdb, outdir,
                                        vina_bin, core_res)
            out["binding_score_type"] = "AutoDock-Vina"
        elif cfg["mode"] == "screen" and module_available("vina"):
            pose, score = _run_vina_py(protein_pdb, glycan_pdb, outdir, core_res)
            out["binding_score_type"] = "AutoDock-Vina"
        elif cfg["mode"] == "highres" and cfg["tools"].get("haddock"):
            pose = _run_haddock(protein_pdb, glycan_pdb, outdir,
                                cfg["tools"]["haddock"], core_res)
            score = None
            out["binding_score_type"] = "HADDOCK"
        else:
            pose, score = _geometric_dock(protein_pdb, glycan_pdb, outdir, core_res)
            out["binding_score_type"] = "几何占位"
            out["reason"] = "无可用对接引擎（Vina-Carb/vina/HADDOCK），使用几何占位 pose（非真实打分）"
    except Exception as e:
        # 引擎失败也回退几何占位，保证流程贯通；若几何也失败则隔离
        try:
            pose, score = _geometric_dock(protein_pdb, glycan_pdb, outdir, core_res)
            out["binding_score_type"] = "几何占位"
            out["reason"] = f"对接引擎失败({e})，回退几何占位 pose"
        except Exception as e2:
            out["reason"] = f"对接失败且几何回退失败: {e2}"
            return out

    if not pose or not os.path.exists(pose):
        out["reason"] = "对接未产出 pose"
        return out

    out["pose_pdb"] = pose
    out["binding_score"] = score
    # delta_score：与参考结构（ref_pdb_dir 中若存在）的 TM-score（结构相似度）
    ref_pdb = _find_ref_structure(cfg.get("ref_pdb_dir"), sample["protein_type"])
    if ref_pdb:
        out["delta_score"] = _tm_align_pdb(protein_pdb, ref_pdb)
    ok = fucose_contact_check(pose, core_res, fucose_cutoff)
    out["fucose_contact"] = ok
    if ok:
        out["pose_confidence"] = "CONFIDENT"
        out["status"] = "ok"
    else:
        out["pose_confidence"] = "LOW_CONFIDENCE_POSE"
        out["status"] = "ok"
        out["reason"] = WARN_LOW_CONFIDENCE_POSE.format(sample=sample["sample_id"], glycan=glycan_type)
    return out
