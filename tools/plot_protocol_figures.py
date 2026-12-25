#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成报告用图：四糖型结合能谱系图 + 打分-几何关系分面图。

图 A（glycan_energy_spectrum.png）：方法C 的四糖型打分，按株分组，低置信 pose 用斜线填充，
      标注 A 型的 ΔΔG 与"偏好阈值 1.0 kcal/mol"。
图 B（score_vs_geometry.png）：逐实例的"打分 × 核心 RMSD"散点，标出打分第一与几何最优两条 pose，
      并给出 Spearman ρ，用于展示打分排序与几何精度脱钩。

用法：
    python tools/plot_protocol_figures.py --facts analysis/chapter_report_facts.yaml \
        --input output/ensemble --outdir analysis/figures
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import types
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
for _n in ["MDAnalysis", "MDAnalysis.coordinates", "MDAnalysis.coordinates.PDB",
           "MDAnalysis.lib", "MDAnalysis.lib.distances"]:
    sys.modules.setdefault(_n, types.ModuleType(_n))
sys.modules["MDAnalysis"].Universe = object  # type: ignore[attr-defined]

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["axes.linewidth"] = 0.9

GLYCANS = ["A", "B", "H", "LeY"]
COLORS = {"A": "#1f6fd0", "B": "#e8850c", "H": "#2e9e64", "LeY": "#7b52ab"}
PREF_THRESHOLD = 1.0


def read_scores(pdbqt: Path) -> dict[int, float]:
    scores, idx, pending = {}, 0, None
    for ln in pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("MODEL"):
            idx += 1
            continue
        if "VINA RESULT" in ln:
            try:
                scores[idx or 1] = float(ln.split(":")[1].split()[0])
            except Exception:
                pass
    return scores


def spearman(a, b):
    if len(a) < 3:
        return None
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    ra -= ra.mean(); rb -= rb.mean()
    den = math.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / den) if den else None


def fig_glycan(facts: dict, out: Path) -> None:
    import redock_validation as rv
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.9), dpi=200,
                            gridspec_kw={"width_ratios": [2.5, 1]})
    ax = axes[0]
    strains = facts["glycan_scores"]
    x = np.arange(len(strains))
    w = 0.19
    for gi, g in enumerate(GLYCANS):
        vals, lows = [], []
        for s in strains:
            vals.append(s[g]); lows.append(g in s["low_confidence"])
        pos = x + (gi - 1.5) * w
        bars = ax.bar(pos, vals, w, color=COLORS[g], edgecolor="k", linewidth=0.4,
                      label=g, zorder=3)
        for b, low in zip(bars, lows):
            if low:
                b.set_hatch("///"); b.set_alpha(0.55)
        for p, v in zip(pos, vals):
            ax.text(p, v - 0.12, f"{v:.2f}", ha="center", va="top", fontsize=7.4, rotation=90)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{s['ptype']}\n{s['strain'][:14]}" for s in strains], fontsize=9)
    ax.set_ylabel("AutoDock Vina 打分 (kcal/mol，越负越强)", fontsize=10)
    ax.set_title("(a) 方法C：P[8]/P[9]/P[14] 的 A/B/H/LeY 四糖型结合能谱", fontsize=11)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_ylim(min(v for s in strains for g in GLYCANS for v in [s[g]]) - 0.9, 0.35)
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=COLORS[g], edgecolor="k", linewidth=0.4) for g in GLYCANS]
    ax.legend(handles, GLYCANS, ncol=4, fontsize=8.6, frameon=False, loc="upper right")
    ax.text(0.01, 0.02, "斜线 = 低置信 pose（*）；不参与糖型偏好排序", transform=ax.transAxes, va="bottom", ha="left", fontsize=8.2, color="#444")
    ax.grid(axis="y", alpha=0.25, zorder=0)

    # (b) 高置信糖型内部的极差 + 偏好阈值
    ax = axes[1]
    spans, labels = [], []
    for s in strains:
        hi = [s[g] for g in GLYCANS if g not in s["low_confidence"]]
        spans.append(max(hi) - min(hi))
        labels.append(s["ptype"].split("（")[0])
    ax.barh(np.arange(len(spans)), spans, color="#9aa7b4", edgecolor="k", linewidth=0.4, height=0.55)
    ax.axvline(PREF_THRESHOLD, color="#c0392b", ls="--", lw=1.1)
    ax.text(PREF_THRESHOLD + 0.03, -0.55, f"偏好阈值 {PREF_THRESHOLD} kcal/mol", fontsize=8, color="#c0392b")
    for i, v in enumerate(spans):
        ax.text(v + 0.03, i, f"{v:.3f}", va="center", fontsize=8.4)
    ax.set_yticks(np.arange(len(spans)))
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel("高置信糖型间的打分极差 (kcal/mol)", fontsize=9.5)
    ax.set_title("(b) 各型别内部糖型偏好的可辨识度", fontsize=11)
    ax.set_xlim(0, max(max(spans), PREF_THRESHOLD) * 1.35)
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, facecolor="white")
    print(f"[fig] {out}")


def fig_score_geometry(root: Path, out: Path) -> None:
    import redock_validation as rv
    panels = []
    for res in sorted(root.rglob("result.json")):
        d = res.parent
        j = json.loads(res.read_text(encoding="utf-8"))
        if j.get("status") not in {None, "completed"}:
            continue
        crystal = rv.select_core_atoms(rv.read_named_atoms(d / "ligand.pdb"))
        models = rv.read_pose_models_named(d / "poses.pdbqt")
        scores = read_scores(d / "poses.pdbqt")
        core = {}
        for k in sorted(models):
            r, _ = rv.core_rmsd(crystal, rv.select_core_atoms(models[k]))
            if r is not None:
                core[k] = float(r)
        key = f"{d.parent.name}/{d.name}"
        scored = [k for k in core if k in scores]
        panels.append(dict(label=key, x=[scores[k] for k in scored], y=[core[k] for k in scored],
                           keys=scored, top1=min(scored, key=lambda k: scores[k]),
                           best=min(scored, key=lambda k: core[k]),
                           rho=spearman([-scores[k] for k in scored], [core[k] for k in scored])))

    n = len(panels)
    ncol = 3 if n > 3 else n
    nrow = (n + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.5 * nrow), dpi=200, squeeze=False)
    flat = [ax for row in axes for ax in row]
    for ax in flat[n:]:
        ax.axis("off")
    for ax, p in zip(flat, panels):
        ax.scatter(p["x"], p["y"], s=46, c="#9aa7b4", edgecolors="k", linewidths=0.4,
                   zorder=2, label="全部 pose")
        i1 = p["keys"].index(p["top1"]); ib = p["keys"].index(p["best"])
        ax.scatter(p["x"][i1], p["y"][i1], s=120, marker="^", c="#c0392b", edgecolors="k",
                   linewidths=0.6, zorder=3, label="打分第一")
        ax.scatter(p["x"][ib], p["y"][ib], s=120, marker="*", c="#2e9e64", edgecolors="k",
                   linewidths=0.6, zorder=3, label="几何最优")
        ax.axhline(2.0, color="#1f6fd0", ls="--", lw=1.0)
        ax.set_yscale("log")
        ax.set_ylim(max(0.5, min(p["y"]) * 0.7), max(p["y"]) * 1.35)
        ax.set_title(f"{p['label']}\nρ = {p['rho']:+.2f} (n={len(p['x'])})", fontsize=10)
        ax.set_xlabel("打分 (kcal/mol)", fontsize=9)
        if ax is flat[0]:
            ax.set_ylabel("糖环核心原位 RMSD (Å，对数轴)", fontsize=9)
            ax.legend(fontsize=7.6, frameon=False, loc="upper left")
        ax.grid(alpha=0.2)
        ax.text(0.98, 0.03, "蓝虚线 = 2.0 Å 阈值", transform=ax.transAxes, ha="right",
                fontsize=7.4, color="#1f6fd0")
    fig.suptitle("(B) 逐实例：打分排序与几何精度的脱钩（每个点是一条 pose）", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, facecolor="white", bbox_inches="tight")
    print(f"[fig] {out}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--facts", default="analysis/chapter_report_facts.yaml")
    ap.add_argument("--input", default="output/ensemble")
    ap.add_argument("--outdir", default="analysis/figures")
    args = ap.parse_args()
    outdir = Path(args.outdir)
    facts = yaml.safe_load(Path(args.facts).read_text(encoding="utf-8"))
    fig_glycan(facts, outdir / "glycan_energy_spectrum.png")
    root = Path(args.input)
    if root.exists():
        fig_score_geometry(root, outdir / "score_vs_geometry.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
