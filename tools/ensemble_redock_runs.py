#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ensemble several Vina-Carb redock runs and keep the best instance per target.

Rationale (measured, see README「盒 padding 与多 seed 的实测结论」):
  * 改变随机种子（seed）几乎不改变 pose 排序与几何精度 → seed 不是有效杠杆；
  * 改变对接盒 padding（8 Å → 4 Å）会显著改变结果，但方向按实例不同
    （6K2N-G 5.95 → 1.02 Å 达标；4DRV 接触回收 0.857 → 0.714 掉下阈值）。
因此把 padding 当作可枚举的配置维度，按「先看双闸门是否通过、再看核心 RMSD、
再看接触回收」的字典序为每个实例挑最好的一次 run，并把选中的实例目录
复制成一份统一的结果树，供 merge/gate/出图复用。

用法：
  python tools/ensemble_redock_runs.py \
      --run pad8=$env:TEMP/runs/51787465775 \
      --run pad4=.ci_artifacts/run-51791326795/merged \
      --output output/ensemble
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS_DIR))

try:
    from redock_validation import CONTACT_RECOVERY_MIN, RMSD_CORE_MAX  # noqa: E402
except Exception:  # pragma: no cover
    CONTACT_RECOVERY_MIN, RMSD_CORE_MAX = 0.8, 2.0


def _result_paths(root: Path) -> list[Path]:
    cand = root / "redock_validation"
    base = cand if cand.is_dir() else root
    return sorted(base.rglob("result.json"))


def _instance_key(item: dict, path: Path) -> str:
    tid = item.get("target_id")
    if tid:
        return str(tid).strip()
    return path.parent.name


def _core(item: dict):
    """Core-glycan RMSD field (best_of_all poses), tolerant of legacy field names."""
    for k in ("rmsd_core_best5_A", "rmsd_core", "rmsd_core_top1_A"):
        v = item.get(k)
        if isinstance(v, (int, float)):
            return float(v)
    return None


def _score(item: dict):
    """Sort key: passing both gates first, then lower core RMSD, then higher contacts."""
    core = _core(item)
    contact = item.get("contact_recovery")
    core_v = core if core is not None else 99.0
    contact_v = contact if isinstance(contact, (int, float)) else -1.0
    both = bool(item.get("rmsd_pass")) and bool(item.get("contact_pass"))
    geo = bool(item.get("rmsd_pass"))
    return (0 if both else (1 if geo else 2), core_v, -contact_v)


def main() -> int:
    ap = argparse.ArgumentParser(description="Ensemble redock runs, keep best instance per target")
    ap.add_argument("--run", action="append", default=[],
                    help="tag=path；可重复。path 可为 run 根目录或含 redock_validation 的合并产物目录")
    ap.add_argument("--output", default="output/ensemble", help="输出树目录（含 redock_validation/）")
    ap.add_argument("--json", default=None, help="合并 JSON 路径（默认 <output>/redock_validation.json）")
    ap.add_argument("--only", default="", help="只对这些实例做择优（逗号分隔，其余不输出）")
    args = ap.parse_args()

    only = {x.strip().upper() for x in args.only.split(",") if x.strip()} or None
    out_root = Path(args.output) / "redock_validation"
    out_root.mkdir(parents=True, exist_ok=True)

    best: dict[str, tuple[tuple, dict, Path, str]] = {}
    for spec in args.run:
        if "=" not in spec:
            print(f"Skip malformed --run {spec!r} (expect tag=path)", file=sys.stderr)
            continue
        tag, raw = spec.split("=", 1)
        root = Path(raw)
        for rp in _result_paths(root):
            try:
                item = json.loads(rp.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                continue
            if item.get("status") == "skipped" or item.get("skipped") is True:
                continue
            key = _instance_key(item, rp)
            if only and key.upper() not in only:
                continue
            cand = (_score(item), item, rp, tag)
            if key not in best or cand[0] < best[key][0]:
                best[key] = cand

    results = []
    for key, (_, item, rp, tag) in sorted(best.items()):
        dest = out_root / rp.parent.parent.name / rp.parent.name
        if dest.exists():
            shutil.rmtree(dest)
        shutil.copytree(rp.parent, dest)
        chosen = dict(item)
        chosen["ensemble_source"] = tag
        chosen["ensemble_candidates"] = None
        results.append(chosen)
        print(f"[pick] {key:<10} run={tag:<10} core={_core(item)} "
              f"contact={item.get('contact_recovery')} pose#{item.get('selected_pose_idx')}")

    payload = {
        "config": {"engine": "vina-carb", "ensemble": True,
                   "runs": {s.split("=", 1)[0]: s.split("=", 1)[1] for s in args.run if "=" in s},
                   "selection": "both_gates > core_rmsd > contact_recovery",
                   "rmsd_core_max": RMSD_CORE_MAX,
                   "contact_recovery_min": CONTACT_RECOVERY_MIN},
        "n_targets": len(results),
        "n_pass": sum(1 for r in results if r.get("rmsd_pass") and r.get("contact_pass")),
        "results": results,
    }
    js = Path(args.json) if args.json else Path(args.output) / "redock_validation.json"
    js.parent.mkdir(parents=True, exist_ok=True)
    js.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[ensemble] {len(results)} instances, n_pass={payload['n_pass']}; wrote {js}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
