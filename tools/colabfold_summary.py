#!/usr/bin/env python
"""CI 侧：从一个 ColabFold 输出目录里读出 pLDDT 统计，写 <out_dir>/summary.json。

放在 tools/ 而不是内联在 workflow 里，原因有两个：
1) GitHub Actions 的 run 块里 heredoc 的结束标记必须顶格，会与 YAML 缩进冲突；
2) 本机与 CI 共用同一段统计逻辑，口径不会漂移。
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import statistics
from typing import List


def ca_plddt(pdb_path: str) -> List[float]:
    vals: List[float] = []
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                try:
                    vals.append(float(line[60:66]))
                except ValueError:
                    continue
    return vals


def summarize(out_dir: str, strain: str) -> dict:
    pdbs = sorted(glob.glob(os.path.join(out_dir, "*rank_001*.pdb")))
    summary = {
        "strain": strain,
        "rank001_pdb": None,
        "mean_plddt": None,
        "median_plddt": None,
        "min_plddt": None,
        "n_residues": 0,
        "n_below_70": 0,
        "n_below_50": 0,
        "n_pdb_files": len(glob.glob(os.path.join(out_dir, "*.pdb"))),
    }
    if not pdbs:
        return summary
    vals = ca_plddt(pdbs[0])
    if not vals:
        return summary
    summary.update(
        {
            "rank001_pdb": os.path.basename(pdbs[0]),
            "mean_plddt": round(statistics.fmean(vals), 2),
            "median_plddt": round(statistics.median(vals), 2),
            "min_plddt": round(min(vals), 2),
            "n_residues": len(vals),
            "n_below_70": sum(1 for v in vals if v < 70),
            "n_below_50": sum(1 for v in vals if v < 50),
        }
    )
    return summary


def main() -> int:
    ap = argparse.ArgumentParser(description="Summarize ColabFold pLDDT for one strain")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--strain", required=True)
    ap.add_argument("--json", default="", help="额外写出路径（默认写到 <out-dir>/summary.json）")
    args = ap.parse_args()

    summary = summarize(args.out_dir, args.strain)
    target = args.json or os.path.join(args.out_dir, "summary.json")
    parent = os.path.dirname(target)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(target, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
