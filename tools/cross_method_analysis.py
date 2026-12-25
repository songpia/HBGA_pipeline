#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""方法 A × 方法 B 交叉核验分析（协议 v1.0 的执行体）。

方法 A（几何-接触）：全部 pose 按糖环核心 RMSD 选最优，读 result.json 里的接触回收与双闸门结论。
方法 B（打分-能量）：直接解析 poses.pdbqt 的 REMARK VINA RESULT 打分，给出打分最优 pose、
                   方法 A 选中 pose 的打分名次、ΔE(kcal/mol) 与 score-core 秩相关。

输出：cross_method.json / cross_method.md / cross_method_quadrant.png

用法：
    python tools/cross_method_analysis.py --input output/ensemble --output analysis
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import types
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))

for _n in ["MDAnalysis", "MDAnalysis.coordinates", "MDAnalysis.coordinates.PDB",
           "MDAnalysis.lib", "MDAnalysis.lib.distances"]:
    sys.modules.setdefault(_n, types.ModuleType(_n))
sys.modules["MDAnalysis"].Universe = object  # type: ignore[attr-defined]
try:
    import redock_validation as rv  # noqa: E402
except Exception as exc:  # pragma: no cover
    raise SystemExit(f"无法导入 redock_validation：{exc}")


DELTA_E_MAX = 1.5  # 与方法 B 协议一致


def read_scores(pdbqt: Path) -> dict[int, float]:
    """返回 {model_index: score}；score 取 REMARK VINA RESULT 第一列。"""
    scores: dict[int, float] = {}
    idx = 0
    pending = None
    for ln in pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("MODEL"):
            idx += 1
            pending = None
            continue
        if "VINA RESULT" in ln:
            try:
                pending = float(ln.split()[-4])  # REMARK VINA RESULT: s d1 d2
            except Exception:
                try:
                    pending = float(ln.split(":")[1].split()[0])
                except Exception:
                    pending = None
        if pending is not None:
            scores[idx or 1] = pending
    return scores


def spearman(a: list[float], b: list[float]) -> float | None:
    if len(a) < 3:
        return None
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    ra -= ra.mean(); rb -= rb.mean()
    den = math.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / den) if den else None


def instance_rows(root: Path) -> list[dict]:
    rows = []
    for res in sorted(root.rglob("result.json")):
        d = res.parent
        j = json.loads(res.read_text(encoding="utf-8"))
        if j.get("status") not in {None, "completed"}:
            continue
        crystal = rv.select_core_atoms(rv.read_named_atoms(d / "ligand.pdb"))
        models = rv.read_pose_models_named(d / "poses.pdbqt")
        scores = read_scores(d / "poses.pdbqt")

        core_by_pose: dict[int, float] = {}
        for k in sorted(models):
            r, _ = rv.core_rmsd(crystal, rv.select_core_atoms(models[k]))
            if r is not None:
                core_by_pose[k] = round(float(r), 3)

        sel = j.get("selected_pose_idx") or min(core_by_pose, key=core_by_pose.get)
        core_sel = core_by_pose.get(sel)
        a_pass = bool(j.get("rmsd_pass")) and bool(j.get("contact_pass"))

        # 方法 B
        scored = {k: v for k, v in scores.items() if k in core_by_pose}
        top1 = min(scored, key=scored.get) if scored else None
        rank_sel = None
        if top1 is not None and sel in scored:
            rank_sel = sorted(scored, key=scored.get).index(sel) + 1
        delta_e = (round(scored[sel] - scored[top1], 2)
                   if top1 is not None and sel in scored else None)
        rho = spearman([-scored[k] for k in scored if k in core_by_pose],
                       [core_by_pose[k] for k in scored if k in core_by_pose])

        if a_pass and (delta_e is not None and delta_e <= DELTA_E_MAX):
            q = "Q1_一致"
        elif a_pass:
            q = "Q2_仅几何"
        elif delta_e is not None and delta_e <= DELTA_E_MAX:
            q = "Q3_打分无判别力"
        else:
            q = "Q4_双重否证"

        rows.append({
            "instance": f"{d.parent.name}/{d.name}",
            "box_padding_A": j.get("box_padding_A"),
            "box_size_A": j.get("box_size_A"),
            "A_core_rmsd": core_sel,
            "A_allatom_rmsd": j.get("rmsd_best5_A", j.get("rmsd_core_best5_A")),
            "A_contact_recovery": j.get("contact_recovery"),
            "A_contact": f"{j.get('contact_recovered')}/{j.get('contact_total')}",
            "A_pass": a_pass,
            "A_selected_pose": sel,
            "B_top1_pose": top1,
            "B_top1_score": round(scored[top1], 2) if top1 is not None else None,
            "B_selected_score": round(scored[sel], 2) if sel in scored else None,
            "B_selected_rank": rank_sel,
            "B_delta_E": delta_e,
            "B_rho": round(rho, 2) if rho is not None else None,
            "quadrant": q,
            "n_poses": len(core_by_pose),
            "core_range": [min(core_by_pose.values()), max(core_by_pose.values())],
            "ensemble_source": j.get("ensemble_source"),
        })
    return rows


def plot_quadrant(rows: list[dict], out: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    fig, ax = plt.subplots(figsize=(8.2, 5.6), dpi=190)
    ax.axvline(2.0, color="#c0392b", lw=1.2, ls="--")
    ax.axhline(DELTA_E_MAX, color="#2c7fb8", lw=1.2, ls="--")
    ax.axhspan(0, DELTA_E_MAX, xmin=0, xmax=1, color="#eef6fb", zorder=0)
    colors = {"Q1_一致": "#2e9e64", "Q2_仅几何": "#e8a33d",
              "Q3_打分无判别力": "#7b52ab", "Q4_双重否证": "#c0392b"}
    for r in rows:
        if r["A_core_rmsd"] is None or r["B_delta_E"] is None:
            continue
        ax.scatter(r["A_core_rmsd"], max(r["B_delta_E"], 0.02), s=130,
                   c=colors[r["quadrant"]], edgecolors="k", linewidths=0.6, zorder=3)
        ax.annotate(r["instance"], (r["A_core_rmsd"], max(r["B_delta_E"], 0.02)),
                    textcoords="offset points", xytext=(8, 6), fontsize=9)
    ax.set_xlabel("方法A：糖环核心原位 RMSD (Å)　阈值 2.0", fontsize=10.5)
    ax.set_ylabel("方法B：选中 pose 相对打分最优的 ΔE (kcal/mol)　阈值 1.5", fontsize=10.5)
    ax.set_title("方法A × 方法B 交叉核验象限图", fontsize=12.5)
    ax.set_xlim(0, max([r["A_core_rmsd"] for r in rows if r["A_core_rmsd"]] + [5]) * 1.15)
    ax.set_ylim(0, max([r["B_delta_E"] for r in rows if r["B_delta_E"]] + [DELTA_E_MAX]) * 1.25)
    handles = [plt.Line2D([], [], marker="o", ls="", markerfacecolor=c, markeredgecolor="k",
                          markersize=9, label=k) for k, c in colors.items()]
    ax.legend(handles=handles, loc="upper right", fontsize=9, frameon=False)
    ax.grid(alpha=0.25)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out, facecolor="white")
    print(f"[plot] wrote {out}")


def write_markdown(rows: list[dict], md: Path, protocol_version: str) -> None:
    lines = [
        f"# 糖结合双方法交叉核验（协议 v{protocol_version}）", "",
        "方法 A：几何-接触双闸门（核心 RMSD ≤2.0 Å 且 接触回收 ≥0.8）；"
        f"方法 B：Vina-Carb 打分 ΔE ≤{DELTA_E_MAX} kcal/mol 视为能量等价。", "",
        "| 实例 | 盒 padding | 核心 RMSD (Å) | 全原子 (Å) | 接触回收 | A 判定 | 打分最优 pose | A选中 pose | A选中名次 | ΔE (kcal/mol) | ρ(打分,几何) | 象限 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in rows:
        lines.append(
            f"| {r['instance']} | {r['box_padding_A']} | {r['A_core_rmsd']} | {r['A_allatom_rmsd']} | "
            f"{r['A_contact_recovery']} ({r['A_contact']}) | {'过' if r['A_pass'] else '未过'} | "
            f"#{r['B_top1_pose']} ({r['B_top1_score']}) | #{r['A_selected_pose']} ({r['B_selected_score']}) | "
            f"{r['B_selected_rank']} | {r['B_delta_E']} | {r['B_rho']} | {r['quadrant']} |")
    n_q1 = sum(1 for r in rows if r["quadrant"] == "Q1_一致")
    lines += ["", f"Q1（双方法一致、可作为结合模式结论）：**{n_q1}/{len(rows)}**", ""]
    md.parent.mkdir(parents=True, exist_ok=True)
    md.write_text("\n".join(lines), encoding="utf-8")
    print(f"[md] wrote {md}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default="output/ensemble", help="含 redock_validation/<T>/<C>/ 的结果树")
    ap.add_argument("--output", default="analysis")
    ap.add_argument("--protocol", default="config/analysis/protocol_v1.yaml")
    args = ap.parse_args()

    import yaml
    proto = yaml.safe_load(Path(args.protocol).read_text(encoding="utf-8"))
    rows = instance_rows(Path(args.input))
    if not rows:
        print("未找到可用实例结果", file=sys.stderr)
        return 2

    out = Path(args.output)
    payload = {"protocol_version": proto["protocol"]["version"],
               "delta_e_max_kcal_mol": DELTA_E_MAX, "instances": rows,
               "n_Q1": sum(1 for r in rows if r["quadrant"] == "Q1_一致"),
               "n_instances": len(rows)}
    out.mkdir(parents=True, exist_ok=True)
    (out / "cross_method.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                                           encoding="utf-8")
    if len(rows) >= 3:
        plot_quadrant(rows, out / "cross_method_quadrant.png")
    write_markdown(rows, out / "cross_method.md", proto["protocol"]["version"])
    for r in rows:
        print(f"[A×B] {r['instance']:<12} core={r['A_core_rmsd']} contact={r['A_contact_recovery']} "
              f"ΔE={r['B_delta_E']} rank_sel={r['B_selected_rank']} → {r['quadrant']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
