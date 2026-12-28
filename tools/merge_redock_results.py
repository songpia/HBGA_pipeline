#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Merge per-instance redock results into output/redock_validation.json.

The script supports both legacy layouts:
  output/redock_validation/<PDB>/result.json
and config-driven instance layouts:
  output/redock_validation/<TARGET>/<CHAIN>/result.json

It also supports YAML target definitions through redock_config.resolve_targets().
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS_DIR))

try:
    from redock_validation import (  # noqa: E402
        BEST_OF_N,
        CONTACT_CUTOFF,
        CONTACT_RECOVERY_MIN,
        CORE_ATOM_NAMES,
        GATE_RMSD_METRIC,
        POSE_SELECT,
        RMSD_CORE_MAX,
        RMSD_MAX,
    )
except Exception:  # 只合并结果时不应被 MDAnalysis 等重依赖阻断
    # 与 tools/redock_validation.py 的默认值保持一致；
    # 实际判据仍以 config/redock/targets.yaml 的 defaults 为准（见 _config_defaults）
    BEST_OF_N = None  # None = 全部输出 pose
    POSE_SELECT = "core"
    CONTACT_CUTOFF = 4.0
    CONTACT_RECOVERY_MIN = 0.8
    RMSD_MAX = 2.0
    RMSD_CORE_MAX = 2.0
    CORE_ATOM_NAMES = ("C1", "C2", "C3", "C4", "C5", "O5")
    GATE_RMSD_METRIC = "core"
    print(
        "[merge] 未能导入 redock_validation，改用内置默认判据 "
        f"(RMSD_MAX={RMSD_MAX}, CONTACT_RECOVERY_MIN={CONTACT_RECOVERY_MIN}, "
        f"CONTACT_CUTOFF={CONTACT_CUTOFF}, BEST_OF_N={BEST_OF_N})",
        file=sys.stderr,
    )

try:
    from redock_config import load_config, resolve_targets  # noqa: E402
except Exception:  # pragma: no cover - fallback for incomplete checkout
    load_config = None
    resolve_targets = None


def _target_id(item: dict, result_path: Path) -> str:
    """Return a stable instance ID.

    Prefer explicit target_id. For legacy results, use PDB. For nested
    instance directories, fall back to the parent directory name.
    """
    target_id = item.get("target_id")
    if target_id:
        return str(target_id).strip()

    pdb = item.get("pdb")
    if pdb:
        return str(pdb).strip()

    return result_path.parent.parent.name


def _is_error_item(item: dict) -> bool:
    return bool(item.get("error")) or item.get("status") in {"failed", "error"}


def _load_yaml_targets(config_path: Path | None) -> list[dict]:
    if not config_path or not config_path.exists():
        return []
    if load_config is None or resolve_targets is None:
        return []

    config = load_config(config_path)
    targets = resolve_targets(config, config_path)
    return [
        {
            "target_id": t.target_id,
            "pdb": t.pdb_path.stem.replace("VP8_ref_", "") if t.pdb_path else None,
            "parent_target_id": getattr(t, "parent_target_id", None),
            "ligand_chains": list(t.ligand_selection.chains or []),
            "note": t.note or "",
        }
        for t in targets
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description="Merge config-driven redock results")
    parser.add_argument(
        "--input-root",
        default="output/redock_validation",
        help="Root containing per-target result directories",
    )
    parser.add_argument(
        "--output",
        default="output/redock_validation.json",
        help="Merged JSON path",
    )
    parser.add_argument(
        "--config",
        default="config/redock/targets.yaml",
        help="YAML target config used to define expected instances",
    )
    parser.add_argument(
        "--only",
        default=os.environ.get("ONLY_INSTANCE", ""),
        help="Comma list of instances actually requested; others are marked skipped "
             "(default from env ONLY_INSTANCE)",
    )
    args = parser.parse_args()
    only_set = {
        x.strip().upper() for x in (args.only or "").split(",") if x.strip()
    } or None

    root = Path(args.input_root)
    if not root.exists():
        print(f"Input root does not exist: {root}", file=sys.stderr)
        return 2

    # Recursively find result.json. This supports both:
    #   <root>/6K2N/result.json
    #   <root>/6K2N-H/H/result.json
    by_id: dict[str, dict] = {}
    result_paths = sorted(root.rglob("result.json"))

    for result_path in result_paths:
        try:
            item = json.loads(result_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            print(f"Skip invalid JSON {result_path}: {exc}", file=sys.stderr)
            continue

        target_id = _target_id(item, result_path)
        if not target_id:
            print(f"Skip result without target ID: {result_path}", file=sys.stderr)
            continue

        # If both a legacy and nested copy exist, prefer the one with a
        # completed status and a more specific nested path.
        old = by_id.get(target_id.upper())
        if old is None:
            by_id[target_id.upper()] = item
            continue

        old_completed = old.get("status") == "completed"
        new_completed = item.get("status") == "completed"
        old_depth = len(result_path.parent.parts)
        new_depth = len(result_path.parent.parts)

        if (new_completed and not old_completed) or (
            new_completed == old_completed and new_depth > old_depth
        ):
            by_id[target_id.upper()] = item

    yaml_targets = _load_yaml_targets(Path(args.config))

    results: list[dict] = []
    seen: set[str] = set()

    # First preserve YAML-defined instance order.
    for cfg in yaml_targets:
        target_id = str(cfg.get("target_id") or "").strip()
        if not target_id:
            continue
        key = target_id.upper()
        seen.add(key)

        if key in by_id:
            item = by_id[key]
            # Add useful metadata without overwriting runtime fields.
            item.setdefault("target_id", target_id)
            item.setdefault("parent_target_id", cfg.get("parent_target_id"))
            item.setdefault("config_ligand_chains", cfg.get("ligand_chains"))
            results.append(item)
        else:
            skipped = bool(only_set) and key not in only_set
            results.append(
                {
                    "target_id": target_id,
                    "pdb": cfg.get("pdb"),
                    "parent_target_id": cfg.get("parent_target_id"),
                    "ligand_chains": cfg.get("ligand_chains"),
                    "note": cfg.get("note", ""),
                    "status": "skipped" if skipped else "missing",
                    "skipped": skipped,
                    **({} if skipped else {"error": "Matrix job did not upload a result.json"}),
                }
            )

    # Include any unexpected results, e.g. manually run targets or legacy PDBs.
    for key, item in sorted(by_id.items()):
        if key in seen:
            continue
        results.append(item)
        seen.add(key)

    def is_pass(r: dict) -> bool:
        # predict 模式（预测受体 + 迁移配体）按协议不产出 RMSD/接触回收指标，
        # status 写 predicted；若仍按 rmsd_pass/contact_pass 判，则永远不可能通过，
        # 会把“必须 2/2 通过”的闸门分母变成死结。
        # CHI 非零证据仍由 check_redock_gate.py 的 evidence 段独立硬判，此处不放宽。
        if r.get("mode") == "predict":
            return r.get("status") == "predicted" and not _is_error_item(r)
        return (
            not _is_error_item(r)
            and r.get("rmsd_pass") is True
            and r.get("contact_pass") is True
        )

    def is_skipped(r: dict) -> bool:
        return r.get("status") == "skipped" or r.get("skipped") is True

    n_pass = sum(1 for r in results if is_pass(r))
    n_completed = sum(1 for r in results if r.get("status") == "completed")
    n_predicted = sum(1 for r in results if r.get("status") == "predicted")
    n_failed = sum(1 for r in results if _is_error_item(r))
    n_prepared = sum(1 for r in results if r.get("status") == "prepared")
    n_skipped = sum(1 for r in results if is_skipped(r))
    n_evaluated = len(results) - n_skipped

    # 结论色只对“本次指定的目标实例”判定（判据作用域收窄）。
    # 指定来源：--only（ONLY_INSTANCE）；未指定时退化为本次全部可判实例。
    # 意外出现的额外结果仍登记在 results 中，但不参与 n_requested_* 与闸门结论。
    keys_of = lambda r: {
        str(r.get("target_id") or "").upper(),
        str(r.get("pdb") or "").upper(),
    }
    if only_set:
        requested = [r for r in results if keys_of(r) & only_set and not is_skipped(r)]
        matched_ids = set()
        for r in requested:
            matched_ids |= keys_of(r) & only_set
        missing_requested = sorted(only_set - matched_ids)
        scope = "only"
    else:
        requested = [r for r in results if not is_skipped(r)]
        missing_requested = []
        scope = "all"
    requested_ids = [
        r.get("target_id") or r.get("pdb") for r in requested
    ]
    n_requested = len(requested)
    n_requested_completed = sum(1 for r in requested if r.get("status") == "completed")
    n_requested_pass = sum(1 for r in requested if is_pass(r))
    min_requested_pass = min(3, n_requested) if n_requested else 3
    if scope == "only" and missing_requested:
        gate_conclusion = "incomplete"
    elif n_requested == 0:
        gate_conclusion = "no_requested_instance"
    elif n_requested_completed < n_requested:
        gate_conclusion = "incomplete"
    elif n_requested_pass >= min_requested_pass:
        gate_conclusion = "pass"
    else:
        gate_conclusion = "fail"

    payload = {
        "config": {
            "engine": "vina-carb",
            "box_mode": "ligand_span",
            "receptor_chain_rule": "glycan_contacting",
            "rmsd_criterion": f"best_of_{BEST_OF_N or 'all'}/{GATE_RMSD_METRIC}_inplace",
            "pose_select": globals().get("POSE_SELECT", "core"),
            "rmsd_note": (
                "主判据为受体固定下的糖环骨架原位 RMSD（C1-C5+O5，按残基名+原子名刚性配对）；"
                "候选 pose 为全部输出 pose（best_of_all），按主判据口径挑选并计接触回收；"
                "全原子原位 RMSD 照实报告。配体自身叠合的 RMSD 会消去整体位移而退化，不作判据。"
            ),
            "rmsd_metric": GATE_RMSD_METRIC,
            "rmsd_max": RMSD_MAX,
            "rmsd_core_max": RMSD_CORE_MAX,
            "rmsd_core_atoms": list(CORE_ATOM_NAMES),
            "contact_cutoff_A": CONTACT_CUTOFF,
            "contact_recovery_min": CONTACT_RECOVERY_MIN,
            "min_targets_pass": min_requested_pass,
            "matrix": True,
            "target_source": args.config,
            "gate_scope": scope,
            "gate_scope_note": (
                "结论色只对本次指定实例判定：--only 给定则只判其列出的实例，"
                "意外出现的额外结果只登记、不参与闸门；未给定则判本次全部可判实例。"
            ),
        },
        "n_targets": len(results),
        "n_evaluated": n_evaluated,
        "n_skipped": n_skipped,
        "n_completed": n_completed,
        "n_predicted": n_predicted,
        "n_prepared": n_prepared,
        "n_failed": n_failed,
        "n_pass": n_pass,
        "n_requested": n_requested,
        "n_requested_completed": n_requested_completed,
        "n_requested_pass": n_requested_pass,
        "min_requested_pass": min_requested_pass,
        "requested_ids": requested_ids,
        "requested_missing": missing_requested,
        "gate_conclusion": gate_conclusion,
        "results": results,
    }

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(
        f"Merged {len(results)} target results; "
        f"completed={n_completed}, predicted={n_predicted}, prepared={n_prepared}, "
        f"failed={n_failed}, n_pass={n_pass}; wrote {output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
