# -*- coding: utf-8 -*-
"""modeling.py —— 结构建模与 MolProbity 质控。

可插拔设计（适应本地无 ColabFold/Modeller 的环境）：
  source 优先级：
    1) provided  —— 已有 PDB/CIF（output/{id}/02_model/ 下），直接读入并做质控
    2) colabfold —— screen 模式 + colabfold 可用：调用本地 localcolabfold/API 预测
    3) modeller  —— highres 模式 + modeller 可用：同源建模
    4) none      —— 无结构可用：返回 available=False，由 decider 判为不可进入糖分支
"""
import os, subprocess, glob, urllib.request
from pathlib import Path
from common import module_available


def _detect_source(pdb_path):
    """预置结构的来源判定。

    若同目录带 ColabFold 的 scores json（*scores_rank_001*.json），说明该模型是
    本地 ColabFold 折叠产物，来源记为 colabfold，从而启用 pLDDT 准入闸门；
    否则记为 provided（人工提供/晶体结构）。
    """
    d = os.path.dirname(pdb_path)
    if glob.glob(os.path.join(d, "*scores_rank_001*.json")):
        return "colabfold"
    return "provided"


def _find_existing_structure(output_root, sample_id):
    """在 output/{id}/02_model/ 下查找已有 PDB/CIF。返回路径或 None。"""
    d = Path(output_root) / sample_id / "02_model"
    if not d.exists():
        return None
    for pat in ("*.pdb", "*.cif", "*.ent"):
        hits = sorted(glob.glob(str(d / pat)))
        if hits:
            return hits[0]
    return None


def _run_colabfold(fasta, outdir, colabfold_bin, n_threads=4):
    """调用 localcolabfold 预测结构。成功返回 pdb 路径。"""
    os.makedirs(outdir, exist_ok=True)
    cmd = [colabfold_bin, "batch", fasta, outdir, "--num-models", "1", "--num-recycle", "3"]
    p = subprocess.run(cmd, capture_output=True, text=True, errors="ignore")
    if p.returncode != 0:
        raise RuntimeError(f"ColabFold 运行失败: {p.stderr[-500:]}")
    hits = sorted(glob.glob(os.path.join(outdir, "*rank_001*.pdb")))
    return hits[0] if hits else None


def _run_modeller(align_file, outdir, modeller_bin):
    """调用 Modeller 同源建模（highres）。成功返回 pdb 路径。"""
    os.makedirs(outdir, exist_ok=True)
    # Modeller 需要 python 脚本驱动；此处预留调用接口，返回 None 表示需用户配置脚本
    return None


def _run_molprobity(pdb_path, molprobity_bin):
    """调用 MolProbity 质控，返回 (molprobity_score, rama_allowed)。不可用返回 (None, None)。"""
    if not molprobity_bin:
        return None, None
    try:
        p = subprocess.run([molprobity_bin, "molprobity", pdb_path],
                           capture_output=True, text=True, errors="ignore", timeout=600)
        if p.returncode != 0:
            return None, None
        txt = p.stdout + p.stderr
        mol = _parse_float(txt, r"[Mm]olprobity score\s*[=:]\s*([\d.]+)")
        rama = _parse_float(txt, r"[Rr]amachandran (?:outliers|favored)\D+([\d.]+)")
        # 若抓取到的是 outliers%，转为 allowed%
        if rama is not None and "outliers" in txt:
            rama = 100.0 - rama
        return mol, rama
    except Exception:
        return None, None


def _parse_float(txt, pattern):
    import re
    m = re.search(pattern, txt)
    return float(m.group(1)) if m else None


def _compute_plddt(pdb_path, colabfold_json):
    """从 ColabFold 输出的 scores json 读取各残基 pLDDT。不可用返回 None。"""
    # 简化：尝试在同目录找 *scores*.json
    d = os.path.dirname(pdb_path)
    cand = glob.glob(os.path.join(d, "*scores*.json"))
    if not cand:
        return None
    import json
    with open(cand[0], "r", encoding="utf-8") as f:
        data = json.load(f)
    # 结构为 {model_name: {plddt: [...]}} 或 {model_name: {"plddt": [...]}}
    plddt = None
    for v in data.values():
        if isinstance(v, dict) and "plddt" in v:
            plddt = v["plddt"]; break
        if isinstance(v, list):
            plddt = v; break
    return plddt


def _run_esmfold_api(seq, outdir):
    """网络提交 ESMFold（https://api.esmatlas.com/foldSequence/v1/pdb/）。

    免费无 key，POST 蛋白序列返回 PDB 文本（ColabFold 的本地替代方案）。
    成功返回 pdb 路径；失败抛异常，由 run_modeling 捕获后安全降级。
    """
    os.makedirs(outdir, exist_ok=True)
    url = "https://api.esmatlas.com/foldSequence/v1/pdb/"
    req = urllib.request.Request(url, data=seq.encode("ascii"), method="POST",
                                 headers={"Content-Type": "text/plain"})
    with urllib.request.urlopen(req, timeout=600) as resp:
        body = resp.read().decode("utf-8", "ignore")
    if "ATOM" not in body:
        raise RuntimeError(f"ESMFold 返回非 PDB 内容: {body[:120]!r}")
    pdb = os.path.join(outdir, "esmfold_rank1.pdb")
    with open(pdb, "w", encoding="utf-8") as f:
        f.write(body)
    return pdb


def _in_favored_region(phi, psi, resname):
    """Ramachandran favored 允许区近似判定（角度制）。

    覆盖 α 螺旋、β 折叠（psi 60~180，含 ±180 环绕）、左手螺旋三大 favored 区。
    注意 β 区 psi 上限必须到 180（Ramachandran 图在 ±180 处环绕），
    否则会误判 psi 150~180 的合法 β-sheet 构象为 outlier。
    """
    res = (resname or "").upper()
    if res == "GLY":
        # Gly 无侧链、允许区最广，仅排除右上禁区（phi 30~90 且 psi -150~-90）
        return not (30 <= phi <= 90 and -150 <= psi <= -90)
    if res == "PRO":
        # Pro 的 phi 受吡咯烷环限制，favored 区窄
        return -75 <= phi <= -20 and -55 <= psi <= 130
    # 一般残基：右手 α/β 区 + 左手螺旋区
    if -180 <= phi <= -20:
        if 60 <= psi <= 180 or -180 <= psi <= -60:
            return True  # β 折叠区
        if -60 <= psi <= 30:
            return True  # α 螺旋区
        return False
    if 20 <= phi <= 180 and -60 <= psi <= 60:
        return True  # 左手螺旋区
    return False


def _qc_biopython(pdb_path):
    """MolProbity 缺失时的开源质控替代（MDAnalysis 计算 phi/psi + 严重冲突）。

    返回 (molprobity_score_approx, rama_favored_pct)。
    - rama_favored：phi/psi 落入 favored 允许区比例（近似 Ramachandran allowed%）；
    - molprobity_score_approx：由严重冲突（非共价重原子 <2.2Å）按
      0.426*ln(1+clashscore/1000原子) 近似。任何一步失败返回 (None, None)。
    """
    try:
        import math
        import MDAnalysis as mda
        from MDAnalysis.analysis.dihedrals import Ramachandran
        from MDAnalysis.lib.distances import self_capped_distance
        u = mda.Universe(pdb_path)
        prot = u.select_atoms("protein")
        if len(prot) == 0:
            return None, None
        # Ramachandran allowed%（跳过链首/尾残基，与 MDAnalysis 行为一致）
        rama = Ramachandran(prot).run()
        angles = rama.results.angles
        arr = angles[0] if angles.ndim == 3 else angles
        reslist = list(prot.residues)
        n = len(arr)
        use = reslist[1:-1] if n == len(reslist) - 2 else reslist[:n]
        favored = total = 0
        for i, ang in enumerate(arr):
            phi, psi = float(ang[0]), float(ang[1])
            if phi != phi or psi != psi:  # NaN
                continue
            total += 1
            resname = str(use[i].resname) if i < len(use) else ""
            if _in_favored_region(phi, psi, resname):
                favored += 1
        rama_pct = (100.0 * favored / total) if total else None
        # 严重冲突计数（非共价重原子 <2.2Å）
        heavy = prot.select_atoms("not name H*")
        n_atoms = len(heavy)
        pairs, dist = self_capped_distance(heavy.positions, 2.2, box=None)
        clashes = 0
        for (i, j), d in zip(pairs, dist):
            if i >= j:
                continue
            if d < 1.6:  # 共价键长（约 1.4~1.5Å），不计入冲突
                continue
            clashes += 1
        clashscore = clashes * 1000.0 / n_atoms if n_atoms else 0.0
        mol_score = 0.426 * math.log1p(clashscore) if clashscore > 0 else 0.0
        return round(mol_score, 3), round(rama_pct, 1) if rama_pct is not None else None
    except Exception:
        return None, None


def run_modeling(sample, cfg):
    """执行结构建模 + 质控，返回 model_result dict。

    cfg: 来自 config.yaml 的 {mode, tools, output_root, n_threads}。
    """
    output_root = cfg["output_root"]
    sample_id = sample["sample_id"]
    result = {"available": False, "source": "none", "pdb_path": None,
              "molprobity_score": None, "rama_allowed": None,
              "plddt": None, "reason": ""}

    pdb = _find_existing_structure(output_root, sample_id)
    source = "none"

    colabfold_bin = cfg["tools"].get("colabfold") if cfg["tools"] else None
    if pdb is None and cfg["mode"] == "screen" and colabfold_bin:
        try:
            fa = _write_fasta(sample, output_root)
            pdb = _run_colabfold(fa, os.path.join(output_root, sample_id, "02_model"),
                                 colabfold_bin, cfg.get("n_threads", 4))
            source = "colabfold"
        except Exception as e:
            result["reason"] = f"ColabFold 失败: {e}"
    elif pdb is None and cfg["mode"] == "screen" and cfg.get("use_esmfold_network", True):
        # ColabFold 本地不可用 → 网络 ESMFold 替代（免费 API）
        try:
            pdb = _run_esmfold_api(sample["active_seq"],
                                   os.path.join(output_root, sample_id, "02_model"))
            source = "esmfold"
        except Exception as e:
            result["reason"] = f"ESMFold 网络预测失败: {e}"
    elif pdb is None and cfg["mode"] == "highres" and cfg["tools"].get("modeller"):
        pdb = _run_modeller(None, os.path.join(output_root, sample_id, "02_model"),
                            cfg["tools"]["modeller"])
        source = "modeller" if pdb else "none"
    elif pdb is not None:
        source = _detect_source(pdb)

    if pdb is None or not os.path.exists(pdb):
        result["reason"] = result["reason"] or "无可用结构（未提供 PDB/CIF 且外部建模工具不可用）"
        return result

    result["available"] = True
    result["source"] = source
    result["pdb_path"] = pdb
    # MolProbity 优先；缺失时用开源质控替代（MDAnalysis Ramachandran + clashscore）
    mol, rama = _run_molprobity(pdb, cfg["tools"].get("molprobity"))
    if mol is None and rama is None:
        mol, rama = _qc_biopython(pdb)
    result["molprobity_score"] = mol
    result["rama_allowed"] = rama
    if source == "colabfold":
        result["plddt"] = _compute_plddt(pdb, None)
    return result


def _write_fasta(sample, output_root):
    """把候选结构域序列写为临时 FASTA，供 ColabFold 使用。"""
    d = Path(output_root) / sample["sample_id"] / "01_seq"
    d.mkdir(parents=True, exist_ok=True)
    fa = d / "active.fasta"
    fa.write_text(f">{sample['sample_id']}\n{sample['active_seq']}\n", encoding="utf-8")
    return str(fa)
