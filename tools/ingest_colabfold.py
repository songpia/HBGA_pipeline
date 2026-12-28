#!/usr/bin/env python
"""Ingest ColabFold / AlphaFold3 model outputs into the HBGA_pipeline analysis layer.

做什么
------
1. 在 artifact 目录（zip 或已解包目录）里找每个株的最佳模型（*rank_001*.pdb）；
2. 从 CA 原子的 B-factor 列读 pLDDT，给出均值/最小/低置信窗口统计；
3. 把最佳模型复制到 output/<株号>/02_model/colabfold_model.pdb（不覆盖 modeller_model.pdb）；
4. 写出 analysis/colabfold_models.json 与 analysis/colabfold_models.md。

编号口径（必须显式声明）
-------------------------
ColabFold 输出按“截短后序列”从 1 编号，截短起点是保守基序 LDGPYQP，
因此这些残基号不是 VP4 编号。在 P14（场毒序列回核苷酸层重抽、确认读框）关闭前，
本脚本只报 motif-relative 位置，并把 vp4_numbering 标为 provisional。
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import shutil
import statistics
from typing import Dict, List, Optional

GRADE_BANDS = (
    (90.0, "very_high"),
    (80.0, "confident"),
    (70.0, "low"),
    (0.0, "very_low"),
)


def grade(mean_plddt: Optional[float]) -> str:
    if mean_plddt is None:
        return "unknown"
    for cut, name in GRADE_BANDS:
        if mean_plddt >= cut:
            return name
    return "unknown"


def parse_ca_plddt(pdb_path: str) -> List[Dict[str, object]]:
    """Return per-residue CA pLDDT records: chain/resseq/resname/plddt."""
    records: List[Dict[str, object]] = []
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            if line[12:16].strip() != "CA":
                continue
            try:
                plddt = float(line[60:66])
            except ValueError:
                continue
            records.append(
                {
                    "chain": line[21].strip() or "_",
                    "resseq": int(line[22:26]),
                    "resname": line[17:20].strip(),
                    "plddt": round(plddt, 2),
                }
            )
    return records


def low_confidence_windows(records: List[Dict[str, object]], window: int = 10) -> List[Dict[str, object]]:
    if len(records) < window:
        return []
    wins = []
    for i in range(0, len(records) - window + 1):
        seg = records[i : i + window]
        mean_val = statistics.fmean(float(r["plddt"]) for r in seg)
        wins.append(
            {
                "start_resseq": seg[0]["resseq"],
                "end_resseq": seg[-1]["resseq"],
                "mean_plddt": round(mean_val, 2),
            }
        )
    wins.sort(key=lambda w: w["mean_plddt"])
    return wins[:3]


def summarize_model(pdb_path: str) -> Dict[str, object]:
    records = parse_ca_plddt(pdb_path)
    if not records:
        return {"pdb": os.path.basename(pdb_path), "n_residues": 0}
    vals = [float(r["plddt"]) for r in records]
    return {
        "pdb": os.path.basename(pdb_path),
        "n_residues": len(vals),
        "mean_plddt": round(statistics.fmean(vals), 2),
        "median_plddt": round(statistics.median(vals), 2),
        "min_plddt": round(min(vals), 2),
        "max_plddt": round(max(vals), 2),
        "n_below_70": sum(1 for v in vals if v < 70),
        "n_below_50": sum(1 for v in vals if v < 50),
        "low_confidence_windows": low_confidence_windows(records),
        "residues": records,
    }


def strain_from_pdb(pdb_path: str) -> str:
    base = os.path.basename(pdb_path)
    # ColabFold 命名：<name>_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb
    for sep in ("_unrelaxed_", "_relaxed_", "_scores_"):
        if sep in base:
            return base.split(sep)[0]
    # 退而求其次：用所在目录名（artifact 解包后是 output/colabfold/<strain>/）
    return os.path.basename(os.path.dirname(pdb_path))


def collect_best_models(root: str) -> Dict[str, str]:
    best: Dict[str, str] = {}
    for path in glob.glob(os.path.join(root, "**", "*.pdb"), recursive=True):
        if "rank_001" not in os.path.basename(path):
            continue
        strain = strain_from_pdb(path)
        if strain not in best:
            best[strain] = path
        else:
            # 同名多份时取文件更大的（通常带 relax 的更完整）
            if os.path.getsize(path) > os.path.getsize(best[strain]):
                best[strain] = path
    return best


def main() -> int:
    ap = argparse.ArgumentParser(description="Ingest ColabFold/AF3 models into HBGA_pipeline analysis layer")
    ap.add_argument("--artifact-root", action="append", required=True,
                    help="artifact 根目录（zip 解包后的目录），可重复传入")
    ap.add_argument("--model-root", default="output",
                    help="最佳模型复制到的 output 根目录（默认 output）")
    ap.add_argument("--out", default="analysis/colabfold_models.json")
    ap.add_argument("--md", default="analysis/colabfold_models.md")
    ap.add_argument("--no-copy", action="store_true", help="只统计，不复制模型")
    args = ap.parse_args()

    found: Dict[str, str] = {}
    for root in args.artifact_root:
        if not os.path.isdir(root):
            print("[warn] 跳过不存在的目录: %s" % root)
            continue
        for strain, path in collect_best_models(root).items():
            found.setdefault(strain, path)

    if not found:
        print("[error] 没有找到 rank_001 模型，检查 artifact 是否下载完整")
        return 2

    prev_models: Dict[str, object] = {}
    if os.path.exists(args.out):
        try:
            with open(args.out, "r", encoding="utf-8") as fh:
                prev = json.load(fh)
            if isinstance(prev, dict) and isinstance(prev.get("models"), dict):
                prev_models = prev["models"]
        except Exception as exc:  # 旧文件损坏不应阻断本次入库
            print("[warn] 读取既有 %s 失败，将覆盖写: %s" % (args.out, exc))

    payload: Dict[str, object] = {
        "schema": "hbga.colabfold_models/v1",
        "tool": "ColabFold 1.5.5（alphafold2_ptm / alphafold2_multimer_v3）",
        "numbering_note": (
            "ColabFold 输出为截短序列 1..N 编号，起点是保守基序 LDGPYQP；"
            "并非 VP4 编号。P14 关闭前 vp4_numbering 一律 provisional。"
        ),
        "vp4_numbering": "provisional",
        "models": {},
    }

    gates: Dict[str, str] = {}
    for root in args.artifact_root:
        if not os.path.isdir(root):
            continue
        for gpath in glob.glob(os.path.join(root, "**", "gate.json"), recursive=True):
            strain = os.path.basename(os.path.dirname(gpath))
            gates.setdefault(strain, gpath)

    rows = []
    for strain, path in sorted(found.items()):
        info = summarize_model(path)
        info["grade"] = grade(info.get("mean_plddt"))
        info["source_pdb"] = path
        info["motif_anchor"] = "LDGPYQP (trimmed sequence index 0)"
        gate_path = gates.get(strain)
        if gate_path:
            try:
                with open(gate_path, "r", encoding="utf-8") as fh:
                    gate_data = json.load(fh)
                info["pTM"] = gate_data.get("pTM")
                info["gate_passed"] = gate_data.get("usable_as_structure_evidence")
                info["gate_source"] = gate_path
            except Exception as exc:
                print("[warn] 读取 %s 失败: %s" % (gate_path, exc))
        payload["models"][strain] = info

        if not args.no_copy and info.get("n_residues"):
            dest_dir = os.path.join(args.model_root, strain, "02_model")
            os.makedirs(dest_dir, exist_ok=True)
            dest = os.path.join(dest_dir, "colabfold_model.pdb")
            shutil.copyfile(path, dest)
            info["copied_to"] = dest
            print("[copy] %s -> %s" % (os.path.basename(path), dest))

        rows.append((strain, info))

    # 单次运行只有一个 matrix 命中，若直接覆盖会把其他株的记录丢掉；
    # 这里把既有 json 里本次未涉及的株并入，保证 analysis/ 是"累计"口径。
    for strain, info in prev_models.items():
        if strain in payload["models"]:
            continue
        payload["models"][strain] = info
        rows.append((strain, info))
    rows.sort(key=lambda item: item[0])

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2)

    lines = [
        "# ColabFold 模型置信度汇总",
        "",
        "- 工具: ColabFold 1.5.5（alphafold2_ptm / alphafold2_multimer_v3，GitHub Actions ubuntu runner, CPU）",
        "- MSA 口径: 单序列 或 自建 MSA（UniProt 同源 + FAMSA 比对，msa_mode=self_msa），不使用公共 MSA 服务器",
        "- 编号口径: 截短序列 1..N（起点 LDGPYQP），**不是 VP4 编号**，P14 关闭前为 provisional",
        "- pLDDT 取自 PDB 的 CA 原子 B-factor 列",
        "",
        "| 株号 | 残基数 | 平均 pLDDT | 中位 | 最低 | <70 | <50 | pTM | 置信等级 |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for strain, info in rows:
        lines.append(
            "| %s | %s | %s | %s | %s | %s | %s | %s | %s |"
            % (
                strain,
                info.get("n_residues", 0),
                info.get("mean_plddt", "-"),
                info.get("median_plddt", "-"),
                info.get("min_plddt", "-"),
                info.get("n_below_70", "-"),
                info.get("n_below_50", "-"),
                info.get("pTM", "-"),
                info.get("grade", "unknown"),
            )
        )
    lines.append("")
    for strain, info in rows:
        wins = info.get("low_confidence_windows") or []
        if not wins:
            continue
        lines.append("**%s 最低置信窗口（10 残基滑窗，截短编号）**：" % strain)
        for w in wins:
            lines.append("- %s–%s，平均 pLDDT %.2f" % (w["start_resseq"], w["end_resseq"], w["mean_plddt"]))
        lines.append("")

    with open(args.md, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    for strain, info in rows:
        print(
            "[sum] %-24s n=%3s mean=%6s min=%6s <70=%3s grade=%s"
            % (
                strain,
                info.get("n_residues", 0),
                info.get("mean_plddt", "-"),
                info.get("min_plddt", "-"),
                info.get("n_below_70", "-"),
                info.get("grade", "unknown"),
            )
        )
    print("[out] %s" % args.out)
    print("[out] %s" % args.md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
