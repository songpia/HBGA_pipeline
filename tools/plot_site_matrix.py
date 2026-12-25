# -*- coding: utf-8 -*-
"""跨基因型 VP8*-糖界面接触矩阵图（公开发表级版式）

输入：analysis/hbga_site_frame.json
输出：analysis/figures/hbga_site_matrix.png
"""
from __future__ import annotations
import argparse, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap

# 中文字体（Windows：微软雅黑/黑体；缺失时退回 DejaVu）
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC",
                                  "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

SHORT = {
    "5CB7": "P[9] K8 +A 三糖", "4DRV": "P[14] HAL1166 +A 三糖", "4DS0": "P[14] HAL1166 +A 四糖",
    "3SIT": "P[7] CRW-8 +唾液酸糖", "6K2O": "P[8] +Le b", "6K2N": "P[8] +core-2",
    "7JHZ": "P[8] +糖", "7KHU": "P[4] +糖", "5VX5": "P[4] +LNFP1", "5VX9": "P[6] RV3 +LNFP1",
    "6OAI": "P[6] +LNFP", "7KI5": "P[6] +LNT", "5VKS": "P[19] +LNF", "5VKI": "P[19] +黏蛋白糖",
    "5YMS": "P[19] +糖", "5YMT": "P[19] +糖", "9JAK": "P[28] +LNFP-I",
    "25HV": "GpC VP8*", "5ZHO": "GpC VP8* +A 型", "4YG6": "新生儿型 VP8*", "4YG0": "新生儿型 VP8*",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default="analysis/hbga_site_frame.json")
    ap.add_argument("--out", default="analysis/figures/hbga_site_matrix.png")
    a = ap.parse_args()
    d = json.load(open(a.input, encoding="utf-8"))
    recs = d["records"]

    # 以 (pdb, chain) 为单位，只保留每条目接触数最多的一条链代表
    best = {}
    for r in recs:
        k = r["pdb"]
        if k not in best or r["n_contacts"] > best[k]["n_contacts"]:
            best[k] = r
    order = sorted(best.values(), key=lambda r: (
        {"site1": 0, "site2": 1, "other": 2}[r["site"]], r["genotype"], r["pdb"]))

    cols = sorted({x for r in order for x in r["contacts_vp4"]})
    M = np.zeros((len(order), len(cols)))
    for i, r in enumerate(order):
        for j, c in enumerate(cols):
            if c in r["contacts_vp4"]:
                M[i, j] = 1

    s1 = set(d["site1_set"]); s2 = set(d["site2_set"])
    fig_h = 0.36 * len(order) + 2.2
    fig, ax = plt.subplots(figsize=(max(7.5, 0.34 * len(cols) + 3.4), fig_h))
    cmap = ListedColormap(["#FFFFFF", "#1f6fb4"])
    ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=1, interpolation="nearest")

    for j, c in enumerate(cols):
        if c in s1:
            ax.add_patch(plt.Rectangle((j - .5, -0.5), 1, len(order), fill=False,
                                       edgecolor="#c0392b", lw=1.6, zorder=3))
        elif c in s2:
            ax.add_patch(plt.Rectangle((j - .5, -0.5), 1, len(order), fill=False,
                                       edgecolor="#e67e22", lw=1.2, ls="--", zorder=3))

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([str(c) for c in cols], fontsize=7, rotation=90)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{r['pdb']}  {SHORT.get(r['pdb'], r['genotype'])}"
                        f"{'' if r['site']=='site1' else ''}" for r in order], fontsize=8)
    ax.set_xlabel("VP4 公共编号（5CB7 自身编号 = VP4 编号；6K2O +63 = VP4）", fontsize=9)
    ax.set_title("轮状病毒 VP8*–HBGA 界面接触矩阵（21 个晶体复合物，≤4.0 Å 重原子，实测坐标）",
                 fontsize=11, pad=14)
    ax.axvline(-0.5, color="none")
    # 分区分隔线
    y_split = sum(1 for r in order if r["site"] == "site1") - 0.5
    if 0 < y_split < len(order):
        ax.axhline(y_split, color="#555555", lw=1.2)
    n1 = sum(1 for r in order if r["site"] == "site1")
    if n1:
        ax.text(-0.30, 1 - (n1 / 2) / len(order), "site 1 支系  P[9] / P[14] / P[7]",
                transform=ax.transAxes, rotation=90, ha="center", va="center",
                fontsize=9, color="#c0392b", fontweight="bold")
    if len(order) - n1:
        ax.text(-0.30, 1 - (n1 + (len(order) - n1) / 2) / len(order),
                "site 2 支系  P[8] / P[4] / P[6] / P[19] / P[28]",
                transform=ax.transAxes, rotation=90, ha="center", va="center",
                fontsize=9, color="#b9610c", fontweight="bold")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)

    from matplotlib.patches import Patch
    handles = [Patch(facecolor="#1f6fb4", label="≤4.0 Å 重原子接触"),
               Patch(facecolor="none", edgecolor="#c0392b", lw=1.6, label="site 1 锚点残基"),
               Patch(facecolor="none", edgecolor="#e67e22", lw=1.2, ls="--", label="site 2 锚点残基")]
    ax.legend(handles=handles, loc="upper right", frameon=True, framealpha=0.92,
              fontsize=8, borderpad=0.5)
    fig.tight_layout(rect=[0.03, 0.03, 1, 1])
    fig.savefig(a.out, dpi=300, bbox_inches="tight")
    print(f"[fig] {a.out}  行 {len(order)} 列 {len(cols)}")


if __name__ == "__main__":
    main()
