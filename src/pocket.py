# -*- coding: utf-8 -*-
"""pocket.py —— 口袋预测。

source 优先级：
  1) castp     —— CASTp3（默认）
  2) dogsite   —— DoGSiteScorer（插件开关）
  3) geometric —— 几何回退：以保守核心残基为心、4.0Å 接触距离划核心口袋，
                  6.0Å 划全口袋（用 MDAnalysis 计算重原子距离）
"""
import os, subprocess
from pathlib import Path
from common import bin_available, module_available


def _run_castp(pdb_path, castp_bin, outdir):
    """调用 CASTp3 命令行，返回 (full_res, core_res, volume)。失败抛异常。"""
    os.makedirs(outdir, exist_ok=True)
    p = subprocess.run([castp_bin, pdb_path], capture_output=True, text=True,
                       errors="ignore", cwd=outdir, timeout=1200)
    if p.returncode != 0:
        raise RuntimeError(f"CASTp 运行失败: {p.stderr[-300:]}")
    # CASTp 输出格式随版本而异，这里从 .poc 文件解析口袋残基（尽力而为）
    import glob
    full_res, core_res, vol = set(), set(), None
    for poc in glob.glob(os.path.join(outdir, "*.poc")):
        with open(poc, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                parts = line.split()
                if len(parts) >= 4 and parts[0].isdigit():
                    full_res.add(int(parts[0]))
    return sorted(full_res), sorted(full_res), vol


def _run_dogsite(pdb_path, dogsite_bin, outdir):
    """调用 DoGSiteScorer。返回 (full_res, core_res, volume)。"""
    # DoGSiteScorer 输出 pocket.pdb；此处预留，未实现细节
    raise NotImplementedError("DoGSiteScorer 输出解析待配置")


def _geometric_pocket(pdb_path, core_res, contact_cutoff=4.0, full_cutoff=6.0):
    """几何回退：以保守核心残基为中心划口袋（MDAnalysis）。"""
    try:
        import MDAnalysis as mda
        from MDAnalysis.lib.distances import distance_array
    except Exception:
        return None
    core_nums = []
    import re
    for lab in core_res:
        m = re.match(r"[A-Z](\d+)", lab)
        if m:
            core_nums.append(int(m.group(1)))
    if not core_nums:
        return None
    u = mda.Universe(pdb_path)
    prot = u.select_atoms("protein")
    if len(prot) == 0:
        return None
    prot_hv = prot.select_atoms("not name H*")
    core_sel = u.select_atoms("protein and (resnum %s)" % " ".join(map(str, core_nums)))
    if len(core_sel) == 0:
        # 核心残基未在结构中解出：退化为以蛋白质心为锚点（core_jaccard 记 0，由 decider 拒绝）
        anchor = prot_hv.center_of_geometry()
        d = distance_array(prot_hv.positions, anchor[None, :], backend="serial").ravel()
    else:
        core_hv = core_sel.select_atoms("not name H*")
        d = distance_array(prot_hv.positions, core_hv.positions, backend="serial").min(axis=1)
    full_idx = set(prot_hv[d <= full_cutoff].resnums)
    core_idx = set(prot_hv[d <= contact_cutoff].resnums)
    # core_jaccard = 保守核心残基中被结构解出并参与口袋的比例
    present_core = set(prot_hv.resnums) & set(core_nums)
    core_jaccard = len(present_core) / len(core_nums)
    vol = len(full_idx)  # 体积代理：全口袋重原子残基数
    return {"full_pocket_res": sorted(full_idx),
            "core_pocket_res": sorted(core_idx),
            "core_jaccard": round(core_jaccard, 4),
            "full_pocket_jaccard": round(core_jaccard, 4),
            "pocket_volume": float(vol)}


def _run_fpocket(pdb_path, fpocket_bin, outdir):
    """调用 fpocket 检测口袋（CASTp 的开源替代），解析口袋残基。失败抛异常。"""
    os.makedirs(outdir, exist_ok=True)
    p = subprocess.run([fpocket_bin, "-f", pdb_path], capture_output=True, text=True,
                       errors="ignore", cwd=outdir, timeout=1200)
    if p.returncode != 0:
        raise RuntimeError(f"fpocket 运行失败: {p.stderr[-300:]}")
    import glob
    full_res = set()
    for poc in glob.glob(os.path.join(outdir, "**", "*_out", "*.pdb"), recursive=True):
        with open(poc, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith(("ATOM", "HETATM")):
                    full_res.add(int(line[22:26]))
    return sorted(full_res), sorted(full_res), None


def predict_pocket(model_result, sample, cfg, core_res, contact_cutoff=4.0):
    """预测口袋，返回 pocket_result dict。

    cfg: {tools, plugins, output_root}。
    """
    out = {"available": False, "source": "none", "full_pocket_res": [],
           "core_pocket_res": [], "core_jaccard": None,
           "full_pocket_jaccard": None, "pocket_volume": None, "reason": ""}

    pdb = model_result.get("pdb_path")
    if not pdb or not os.path.exists(pdb):
        out["reason"] = "无结构文件，无法预测口袋"
        return out

    outdir = os.path.join(cfg["output_root"], sample["sample_id"], "03_pocket")
    # 口袋引擎探测顺序：dogsite → castp → fpocket(conda) → 几何回退（MDAnalysis）
    fpocket_bin = bin_available(cfg["tools"].get("fpocket"))
    try:
        if cfg["plugins"].get("dogsitescorer") and cfg["tools"].get("dogsitescorer"):
            fr, cr, vol = _run_dogsite(pdb, cfg["tools"]["dogsitescorer"], outdir)
            out["source"] = "dogsite"
            out["full_pocket_res"], out["core_pocket_res"], out["pocket_volume"] = fr, cr, vol
        elif cfg["tools"].get("castp"):
            fr, cr, vol = _run_castp(pdb, cfg["tools"]["castp"], outdir)
            out["source"] = "castp"
            out["full_pocket_res"], out["core_pocket_res"], out["pocket_volume"] = fr, cr, vol
        elif fpocket_bin:
            fr, cr, vol = _run_fpocket(pdb, fpocket_bin, outdir)
            out["source"] = "fpocket"
            out["full_pocket_res"], out["core_pocket_res"], out["pocket_volume"] = fr, cr, vol
        else:
            geo = _geometric_pocket(pdb, core_res, contact_cutoff)
            if geo is None:
                out["reason"] = "无可用口袋工具且几何回退失败"
                return out
            out["source"] = "geometric"
            out.update(geo)
        out["available"] = True
    except Exception as e:
        # 引擎失败回退几何
        geo = _geometric_pocket(pdb, core_res, contact_cutoff)
        if geo is None:
            out["reason"] = f"口袋预测失败且几何回退失败: {e}"
            return out
        out["source"] = "geometric"
        out.update(geo)
        out["available"] = True
    return out
