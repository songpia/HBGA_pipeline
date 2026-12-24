# -*- coding: utf-8 -*-
"""viz.py —— 可视化渲染。

source 优先级：ChimeraX（headless，读 cxc 模板填充）→ py3Dmol → Matplotlib 示意图。
渲染参数外置（白底 / silhouette / supersample / 300dpi / SVG+PNG）。
默认输出：cartoon 总图 + binding_detail 结合细节图（PASS 样本才有后者）。
"""
import os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "Microsoft YaHei", "axes.unicode_minus": False})

from common import PROTEIN_COLOR, GLYCAN_COLOR, CORE_COLOR, MUT_COLOR, POCKET_COLOR


def _fill_template(template, params):
    """填充 cxc 模板占位符。"""
    txt = Path(template).read_text(encoding="utf-8")
    for k, v in params.items():
        txt = txt.replace("{{%s}}" % k, str(v))
    return txt


def _run_chimerax(cxc_path, chimerax_bin):
    """ChimeraX headless 渲染。"""
    import subprocess
    p = subprocess.run([chimerax_bin, "--nogui", "--script", cxc_path],
                       capture_output=True, text=True, errors="ignore", timeout=1800)
    return p.returncode == 0


def _chimerax_render(template_name, params, out_prefix, chimerax_bin, template_dir, dpi=300):
    """用 ChimeraX 渲染，产出 SVG + PNG。返回 (svg, png) 路径。"""
    tpl = os.path.join(template_dir, template_name)
    svg = out_prefix + ".svg"
    png = out_prefix + ".png"
    params = dict(params)
    params["SVG_PATH"] = svg
    params["PNG_PATH"] = png
    cxc = out_prefix + ".cxc"
    Path(cxc).write_text(_fill_template(tpl, params), encoding="utf-8")
    if _run_chimerax(cxc, chimerax_bin):
        return svg, png
    return None, None


def _schematic_domain(sample, out_prefix, kind="cartoon"):
    """Matplotlib 回退：线性结构域 / 突变 / 口袋示意图。"""
    seq = sample.get("active_seq", "")
    muts = sample.get("mutations", [])
    L = max(len(seq), 1)
    fig, ax = plt.subplots(figsize=(10, 2.6))
    # 结构域条
    ax.barh(0, L, 0.5, color=PROTEIN_COLOR, alpha=0.8)
    # 口袋区域（核心口袋近似 = 突变/核心周围）
    ax.barh(0, L, 0.2, color=POCKET_COLOR, alpha=0.5)
    # 突变位点
    for m in muts:
        col = MUT_COLOR if not m["in_core"] else CORE_COLOR
        ax.plot(m["pos"], 0.02, marker="^", color=col, markersize=8)
    ax.set_xlim(0, L + 2)
    ax.set_ylim(-0.6, 0.6)
    ax.set_yticks([])
    ax.set_xlabel("残基位置")
    title = f"{sample['sample_id']} {sample['protein_type']} {sample['genotype']}（示意，非真实三维结构）"
    if kind == "binding_detail":
        title = f"{sample['sample_id']} 结合模式示意（示意，非真实三维结构）"
    ax.set_title(title, fontsize=10)
    png = out_prefix + ".png"
    fig.savefig(png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return None, png


def _schematic_interactions(sample, interactions, out_prefix):
    """Matplotlib 回退：相互作用残基条形图。"""
    if not interactions:
        return None, None
    types = [r["作用类型"] for r in interactions]
    colors = {"氢键": "#2E8B57", "CH-π": "#C00000", "疏水": "#808080"}
    fig, ax = plt.subplots(figsize=(8, max(2.5, 0.4 * len(interactions) + 1)))
    y = range(len(interactions))
    ax.barh(list(y), [1] * len(interactions),
            color=[colors.get(t, "#999") for t in types], alpha=0.8)
    ax.set_yticks(list(y))
    ax.set_yticklabels([f"{r['残基编号']}({r['残基类型']}) {r['作用类型']} {r['距离']}Å"
                        for r in interactions], fontsize=8)
    ax.set_xlim(0, 1)
    ax.set_xticks([])
    ax.set_title(f"{sample['sample_id']} 相互作用（示意）", fontsize=10)
    png = out_prefix + ".png"
    fig.savefig(png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return None, png


def _find_structure_pdb(output_root, sample_id):
    """在 output/{id}/02_model 下查找结构 PDB（供 py3Dmol 渲染）。"""
    import glob
    for pat in ("*.pdb", "*.cif"):
        hits = sorted(glob.glob(os.path.join(output_root, sample_id, "02_model", pat)))
        if hits:
            return hits[0]
    return None


def _find_pose_pdb(output_root, sample_id, glycan_type):
    """在 output/{id}/04_glycan_dock/{glycan}-HBGA 下查找 pose PDB。"""
    import glob
    d = os.path.join(output_root, sample_id, "04_glycan_dock", glycan_type + "-HBGA")
    hits = sorted(glob.glob(os.path.join(d, "*.pdb"))) + sorted(glob.glob(os.path.join(d, "*.pdbqt")))
    return hits[0] if hits else None


def _py3dmol_render(pdb_path, prefix, styles):
    """用 py3Dmol 渲染 3D 结构为 PNG（失败返回 None），并写交互式 HTML。"""
    import base64
    try:
        import py3Dmol
        with open(pdb_path, "r", encoding="utf-8", errors="ignore") as f:
            txt = f.read()
        view = py3Dmol.view(width=900, height=640)
        view.addModel(txt, "pdb")
        for sel, style in styles:
            view.setStyle(sel, style)
        view.setBackgroundColor("white")
        view.zoomTo()
        view.write_html(prefix + ".html")
        data = view.png()  # 可能返回 bytes 或 data URI
        if not data:
            return None
        if isinstance(data, str):
            if data.startswith("data:image"):
                data = base64.b64decode(data.split(",", 1)[1])
            else:
                data = data.encode("latin-1")
        png = prefix + ".png"
        with open(png, "wb") as fh:
            fh.write(data)
        return png
    except Exception:
        return None


def render_cartoon(sample, cfg):
    """渲染蛋白卡通总图。返回 {svg, png} 路径。"""
    outdir = os.path.join(cfg["output_root"], sample["sample_id"], "05_figure")
    os.makedirs(outdir, exist_ok=True)
    prefix = os.path.join(outdir, f"{sample['sample_id']}_cartoon")
    if cfg["tools"].get("chimerax"):
        params = {"PDB_PATH": "", "BG": cfg["render"]["bg"],
                  "SILHOUETTE": "true" if cfg["render"].get("silhouette") else "false",
                  "SUPERSAMPLE": "3" if cfg["render"].get("supersample") else "1",
                  "PROTEIN_COLOR": PROTEIN_COLOR,
                  "MUT_SELECT_AND_COLOR": "", "POCKET_SELECT_AND_COLOR": "",
                  "DOMAIN_LABELS": ""}
        svg, png = _chimerax_render("cartoon.cxc", params, prefix,
                                    cfg["tools"]["chimerax"], cfg["template_dir"])
        if svg:
            return {"svg": svg, "png": png}
    # py3Dmol 开源替代（ChimeraX 缺失时）
    pdb = _find_structure_pdb(cfg["output_root"], sample["sample_id"])
    if pdb:
        png = _py3dmol_render(pdb, prefix, [({"chain": ""}, {"cartoon": {"color": PROTEIN_COLOR}})])
        if png:
            return {"svg": None, "png": png}
    svg, png = _schematic_domain(sample, prefix, kind="cartoon")
    return {"svg": svg, "png": png}


def render_binding_detail(sample, glycan_type, interactions, cfg):
    """渲染 HBGA 结合细节图（仅 PASS 样本）。返回 {svg, png} 路径。"""
    outdir = os.path.join(cfg["output_root"], sample["sample_id"], "05_figure")
    os.makedirs(outdir, exist_ok=True)
    prefix = os.path.join(outdir, f"{sample['sample_id']}_{glycan_type}-HBGA_binding_detail")
    if cfg["tools"].get("chimerax"):
        params = {"PDB_PATH": "", "BG": cfg["render"]["bg"],
                  "SILHOUETTE": "true", "SUPERSAMPLE": "3",
                  "PROTEIN_COLOR": PROTEIN_COLOR, "GLYCAN_COLOR": GLYCAN_COLOR,
                  "CORE_COLOR": CORE_COLOR, "GLYCAN_RES": "hetatm",
                  "CORE_RES": "", "INTERACTION_DASHES": "", "VIEW_RES": ""}
        svg, png = _chimerax_render("binding_detail.cxc", params, prefix,
                                    cfg["tools"]["chimerax"], cfg["template_dir"])
        if svg:
            return {"svg": svg, "png": png}
    # py3Dmol 开源替代（ChimeraX 缺失时）：蛋白卡通 + 糖 stick
    pose = _find_pose_pdb(cfg["output_root"], sample["sample_id"], glycan_type)
    if pose:
        png = _py3dmol_render(pose, prefix, [
            ({"chain": ""}, {"cartoon": {"color": PROTEIN_COLOR}}),
            ({"resn": ["FUC", "GAL", "NAG", "NGN"]}, {"stick": {"colorscheme": "Jmol"}}),
        ])
        if png:
            return {"svg": None, "png": png}
    svg, png = _schematic_interactions(sample, interactions, prefix)
    if png is None:
        svg, png = _schematic_domain(sample, prefix, kind="binding_detail")
    return {"svg": svg, "png": png}
