#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""合并多个单靶标 redock_validation 结果。

GitHub Actions 矩阵会为每个 PDB 单独运行，每个靶标在
output/redock_validation/<PDB>/result.json 下写入结果。本脚本按
redock_validation.COMPLEXES 的顺序合并为 output/redock_validation.json。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS_DIR))

from redock_validation import (  # noqa: E402
    BEST_OF_N,
    CONTACT_CUTOFF,
    CONTACT_RECOVERY_MIN,
    COMPLEXES,
    RMSD_MAX,
)


def main() -> int:
    parser = argparse.ArgumentParser(description="合并单靶标重对接结果")
    parser.add_argument("--input-root", default="output/redock_validation",
                        help="包含各 PDB 子目录的结果根目录")
    parser.add_argument("--output", default="output/redock_validation.json",
                        help="合并后的 JSON 路径")
    args = parser.parse_args()

    root = Path(args.input_root)
    by_pdb: dict[str, dict] = {}

    for result_path in sorted(root.glob("*/result.json")):
        try:
            item = json.loads(result_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            print(f"跳过无法解析的结果文件 {result_path}: {exc}", file=sys.stderr)
            continue
        pdb = item.get("pdb")
        if not pdb:
            print(f"跳过缺少 pdb 的结果文件 {result_path}", file=sys.stderr)
            continue
        by_pdb[pdb.upper()] = item

    results = []
    for cfg in COMPLEXES:
        pdb = cfg["pdb"].upper()
        if pdb in by_pdb:
            results.append(by_pdb[pdb])
        else:
            results.append({
                "pdb": cfg["pdb"],
                "note": cfg.get("note", ""),
                "error": "矩阵任务未上传该靶标结果",
            })

    n_pass = sum(
        1 for r in results
        if r.get("rmsd_pass") and r.get("contact_pass")
    )
    payload = {
        "config": {
            "engine": "vina-carb",
            "box_mode": "ligand_span",
            "receptor_chain_rule": "glycan_contacting",
            "rmsd_criterion": f"best_of_{BEST_OF_N}",
            "rmsd_max": RMSD_MAX,
            "contact_cutoff_A": CONTACT_CUTOFF,
            "contact_recovery_min": CONTACT_RECOVERY_MIN,
            "min_targets_pass": 3,
            "matrix": True,
        },
        "n_pass": n_pass,
        "results": results,
    }

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(f"合并 {len(results)} 个靶标结果，n_pass={n_pass}；写入 {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
