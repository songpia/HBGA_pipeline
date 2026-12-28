#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""检查 Vina-Carb 重对接结果、CHI 日志证据和糖原子名保留情况。

用法：
    python tools/check_redock_gate.py \
        --json output/redock_validation.json \
        --output-dir output/redock_validation

默认只报告，不因为 RMSD/接触回收未达标而失败。CI 中可通过环境变量开启硬闸门：
    REQUIRE_GATE=true
    REQUIRE_CHI_EVIDENCE=true
    REQUIRE_NONZERO_CHI=true
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

# Vina-Carb 1.0 的表头分两行：
#   mode | affinity | chi | affinity | dist from best mode
#        | (kcal/mol) | energy | - chi | rmsd l.b. | rmsd u.b.
CHI_HEADER_RE = re.compile(
    r"mode\s*\|\s*affinity\s*\|\s*chi\s*\|", re.IGNORECASE
)
CHI_ENERGY_SUBHEADER_RE = re.compile(
    r"\(kcal/mol\)\s*\|\s*energy\s*\|\s*-?\s*chi", re.IGNORECASE
)
CHI_STDOUT_RE = re.compile(
    r"BEFORE corresponding chi_energy:\s*([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)"
)
# Vina 1.1.2 结果表：mode, affinity, chi energy, affinity-chi, rmsd lb, rmsd ub。
TABLE_ROW_RE = re.compile(
    r"^\s*\d+\s+[-+]?\d+(?:\.\d+)?\s+"
    r"([-+]?\d+(?:\.\d+)?)\s+[-+]?\d+(?:\.\d+)?"
)
SUGAR_ATOM_NAMES = {
    "C1", "C2", "C3", "C4", "C5", "O1", "O2", "O3", "O4", "O5", "N2",
}

# 判定“这是一个实例目录”的文件标记。
INSTANCE_MARKERS = ("result.json", "vina_carb.log", "ligand.pdbqt")


def find_case_dirs(out_dir: Path) -> list[Path]:
    """递归发现实例目录，兼容新旧两种布局。

    旧布局：<out_dir>/<PDB>/vina_carb.log
    配置化：<out_dir>/<TARGET>/<CHAIN>/vina_carb.log

    凡是自身直接含有 result.json、vina_carb.log 或 ligand.pdbqt 的目录，
    即视为实例目录，不再向下展开，避免把同一实例重复统计。
    """
    out_dir = Path(out_dir)
    if not out_dir.exists():
        return []

    case_dirs: list[Path] = []
    for path in sorted(p for p in out_dir.rglob("*") if p.is_dir()):
        if any((path / name).exists() for name in INSTANCE_MARKERS):
            case_dirs.append(path)
    return case_dirs


def iter_result_files(out_dir: Path) -> list[Path]:
    """递归列出所有 result.json。"""
    out_dir = Path(out_dir)
    if not out_dir.exists():
        return []
    return sorted(out_dir.rglob("result.json"))


def load_result_rows(out_dir: Path) -> tuple[list[dict], list[Path]]:
    """从各实例 result.json 读取结果行，用于没有合并 JSON 时的自发现。"""
    rows: list[dict] = []
    files: list[Path] = []
    for path in iter_result_files(out_dir):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            continue
        if not isinstance(data, dict):
            continue
        files.append(path)
        rows.append(data)
    return rows, files


def env_bool(name: str, default: bool = False) -> bool:
    return os.getenv(name, str(default)).strip().lower() in {
        "1", "true", "yes", "on",
    }


def scan_vina_carb_log(log_path: Path) -> dict:
    text = log_path.read_text(encoding="utf-8", errors="ignore")
    chi_values: list[float] = []

    for line in text.splitlines():
        match = TABLE_ROW_RE.match(line)
        if match:
            try:
                chi_values.append(float(match.group(1)))
            except ValueError:
                pass

    for match in CHI_STDOUT_RE.finditer(text):
        try:
            chi_values.append(float(match.group(1)))
        except ValueError:
            pass

    return {
        "log": str(log_path),
        "version_ok": "Vina-Carb 1.0" in text,
        "chi_header_ok": bool(
            CHI_HEADER_RE.search(text) and CHI_ENERGY_SUBHEADER_RE.search(text)
        ),
        "chi_value_count": len(chi_values),
        "chi_abs_max": max((abs(v) for v in chi_values), default=0.0),
        "nonzero_chi": any(abs(v) > 1e-6 for v in chi_values),
    }


def scan_ligand_pdbqt(pdbqt_path: Path) -> list[str]:
    if not pdbqt_path.exists():
        return []
    names: set[str] = set()
    for line in pdbqt_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        # PDB 固定列：原子名位于第 13–16 列（0-based 12:16）。
        name = line[12:16].strip()
        if name in SUGAR_ATOM_NAMES:
            names.add(name)
    return sorted(names)


def write_markdown_summary(path: Path, payload: dict) -> None:
    lines = [
        "# Vina-Carb 重对接闸门检查",
        "",
        f"- 引擎：`{payload.get('engine', 'unknown')}`",
        f"- 通过靶标：**{payload.get('n_pass', 0)}/{payload.get('n_total', 0)}**"
        f"（要求至少 {payload.get('min_pass', 3)} 个）",
        f"- 本次未运行的实例：{payload.get('n_skipped', 0)} 个（不计入分母）",
        f"- 硬闸门：{'开启' if payload.get('require_gate') else '仅报告'}",
        f"- CHI 日志证据：{'要求' if payload.get('require_chi_evidence') else '未强制'}",
        f"- 非零 CHI 能量：{'要求' if payload.get('require_nonzero_chi') else '未强制'}",
        "",
        "## 靶标结果",
        "",
        "| PDB | 糖环核心 RMSD (Å, 最优pose) | 全原子 RMSD (Å) | 判据 | 最优pose | 接触回收 | 接触数 | 错误 |",
        "|---|---:|---|---:|---:|---:|---:|---|",
    ]
    for row in payload.get("results", []):
        if row.get("status") == "skipped" or row.get("skipped") is True:
            label = row.get("target_id") or row.get("pdb", "?")
            lines.append(f"| {label} | - | - | 未运行 | - | - | - | 本次 only 过滤跳过 |")
            continue
        if row.get("error"):
            lines.append(
                f"| {row.get('pdb', '?')} | - | - | 错误 | - | - | - | "
                f"{str(row.get('error')).replace('|', '/')} |"
            )
            continue
        probe = payload.get("probe") or {}
        metric = row.get("rmsd_metric") or probe.get("rmsd_metric") or "core"
        core = row.get("rmsd_core_best5_A", "-")
        allatom = row.get("rmsd_best5_A", "-")
        label = row.get("target_id") or row.get("label") or row.get("pdb", "?")
        if row.get("ligand_chain"):
            label = f"{label}/{row['ligand_chain']}"
        lines.append(
            f"| {label} | {core} | {allatom} | "
            f"{'通过' if row.get('rmsd_pass') else '未过'} ({metric}) | "
            f"{row.get('selected_pose_idx', '-')} | "
            f"{row.get('contact_recovery', '-')} | "
            f"{row.get('contact_recovered', '-')}/{row.get('contact_total', '-')} | - |"
        )

    lines.extend(["", "## CHI 与糖原子名证据", "", "| 靶标 | 版本 | CHI 表头 | CHI 值数 | 最大绝对值 | 非零 | 糖原子名 |",
                  "|---|---|---|---:|---:|---|---|"])
    for evidence in payload.get("evidence", []):
        atoms = ", ".join(evidence.get("sugar_atom_names", [])) or "未识别"
        lines.append(
            f"| {evidence.get('label') or evidence.get('pdb', '?')} | "
            f"{'是' if evidence.get('version_ok') else '否'} | "
            f"{'是' if evidence.get('chi_header_ok') else '否'} | "
            f"{evidence.get('chi_value_count', 0)} | "
            f"{evidence.get('chi_abs_max', 0.0):.6g} | "
            f"{'是' if evidence.get('nonzero_chi') else '否'} | {atoms} |"
        )

    if payload.get("failures"):
        lines.extend(["", "## 失败项", ""])
        lines.extend(f"- {item}" for item in payload["failures"])

    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="检查 Vina-Carb 重对接结果")
    parser.add_argument("--json", default=None)
    parser.add_argument("--output-dir", default="output/redock_validation")
    parser.add_argument("--min-pass", type=int, default=3)
    parser.add_argument("--require-gate", action="store_true",
                        default=env_bool("REQUIRE_GATE", False))
    parser.add_argument(
        "--gate-scope",
        choices=["off", "targets-only", "all"],
        default=os.getenv("GATE_SCOPE", "targets-only").strip().lower() or "targets-only",
        help="硬闸门判定范围：off=只报告；targets-only=只判 --gate-targets 指定实例"
             "（默认，未给 targets 时退化为 all）；all=判本次全部实例",
    )
    parser.add_argument(
        "--gate-targets",
        default=os.getenv("GATE_TARGETS", ""),
        help="逗号分隔的目标实例 id 或 PDB，如 BLIND01_CORE2,BLIND05_CORE2",
    )
    parser.add_argument("--require-chi-evidence", action="store_true",
                        default=env_bool("REQUIRE_CHI_EVIDENCE", False))
    parser.add_argument("--require-nonzero-chi", action="store_true",
                        default=env_bool("REQUIRE_NONZERO_CHI", False))
    parser.add_argument(
        "--chi-evidence-mode",
        choices=["fail", "warn"],
        default=os.getenv("CHI_EVIDENCE_MODE", "fail").strip().lower() or "fail",
        help="CHI 证据缺失时的处置：fail=判失败（默认）；warn=记为警告、不改变退出码",
    )
    args = parser.parse_args()

    gate_targets = [t.strip() for t in (args.gate_targets or "").split(",") if t.strip()]
    if not gate_targets:
        # 未显式给 --gate-targets 时，回落到本次实际派发的实例列表（ONLY_INSTANCE），
        # 使闸门范围与“本次指定目标”一致，不被同目录里历史遗留的实例拉偏。
        gate_targets = [
            t.strip() for t in os.getenv("ONLY_INSTANCE", "").split(",") if t.strip()
        ]
    if args.require_gate and args.gate_scope != "off":
        gate_scope = "targets-only" if (args.gate_scope == "targets-only" and gate_targets) else "all"
    else:
        gate_scope = "off"
    print(f"[gate] scope={gate_scope} targets={gate_targets or ['*']}")

    json_path = Path(args.json) if args.json else None
    out_dir = Path(args.output_dir)
    failures: list[str] = []
    warnings: list[str] = []

    def evidence_issue(msg: str) -> None:
        """证据类问题按 --chi-evidence-mode 分流：fail 记失败，warn 记警告。"""
        if args.chi_evidence_mode == "warn":
            warnings.append(msg)
        else:
            failures.append(msg)

    data: dict = {"config": {}, "results": [], "n_pass": 0}

    if json_path is not None and json_path.exists():
        data = json.loads(json_path.read_text(encoding="utf-8"))
    else:
        # 没有合并 JSON，或指定的 JSON 不存在：改为在输出目录内递归发现实例结果。
        rows, files = load_result_rows(out_dir)
        print(f"[gate] 递归发现 {len(files)} 个 result.json（{out_dir}）")
        for path in files:
            try:
                rel = path.relative_to(out_dir)
            except ValueError:
                rel = path
            print(f"[gate] result: {rel}")

        if files:
            data = {"config": {}, "results": rows, "n_pass": 0}
            if json_path is not None:
                print(f"[gate] 未找到 {json_path}，改用实例 result.json 自发现")
        elif json_path is not None:
            failures.append(f"缺少结果文件：{json_path}")

    results = data.get("results", [])

    def _skipped(row):
        return row.get("status") == "skipped" or row.get("skipped") is True

    def _pass(row):
        """实例级通过判定，与 merge_redock_results.py::is_pass 保持同一口径。

        predict 模式（预测受体 + 迁移配体）按协议不产出 RMSD/接触回收，
        result.json 记 status=predicted；若按 rmsd_pass/contact_pass 判则永不通过。
        CHI 非零证据仍由下面 evidence 段的 REQUIRE_NONZERO_CHI 独立硬判。
        """
        if row.get("mode") == "predict":
            return row.get("status") == "predicted" and not row.get("error")
        return bool(row.get("rmsd_pass")) and bool(row.get("contact_pass"))

    evaluated = [row for row in results if not _skipped(row)]
    skipped = [row for row in results if _skipped(row)]
    n_pass = int(data.get("n_pass", 0))
    n_pass = sum(1 for row in evaluated if _pass(row))
    n_total = len(evaluated)
    min_pass = min(args.min_pass, n_total) if n_total else args.min_pass

    if gate_scope != "off":
        if gate_scope == "targets-only":
            def _hit(row):
                keys = {str(row.get("target_id") or ""), str(row.get("pdb") or "")}
                return any(t in keys for t in gate_targets)

            considered = [row for row in evaluated if _hit(row)]
            missing = [t for t in gate_targets
                       if not any(t in {str(row.get("target_id") or ""), str(row.get("pdb") or "")}
                                  for row in evaluated)]
            if missing:
                failures.append(f"闸门范围内实例未出现在结果中：{', '.join(missing)}")
            min_pass = len(considered)
            if not considered:
                failures.append("闸门范围内没有任何可判实例")
        else:
            considered = evaluated
            min_pass = min(args.min_pass, n_total) if n_total else args.min_pass

        print(f"[gate] 判定实例 {len(considered)} 个，要求通过 {min_pass} 个")
        n_pass = sum(1 for row in considered if _pass(row))
        if n_pass < min_pass:
            failures.append(
                f"通过靶标 {n_pass}/{len(considered)}（scope={gate_scope}），少于要求的 {min_pass}"
            )
        for row in considered:
            pdb = row.get("pdb", "?")
            name = f"{row.get('target_id') or pdb}/{row['ligand_chain']}" if row.get("ligand_chain") else pdb
            if row.get("error"):
                failures.append(f"{name} 运行失败：{row['error']}")
                continue
            if _pass(row):
                continue
            if row.get("mode") == "predict":
                failures.append(
                    f"{name} predict 实例未完成：status={row.get('status')} "
                    "（predict 模式只认运行完成 + CHI 非零证据，不产出 RMSD/接触回收）"
                )
                continue
            if not row.get("rmsd_pass"):
                failures.append(
                    f"{name} 糖环核心 RMSD 未过：{row.get('rmsd_core_best5_A')} Å "
                    f"(全原子 {row.get('rmsd_best5_A')} Å, pose#{row.get('selected_pose_idx')})"
                )
            if not row.get("contact_pass"):
                failures.append(
                    f"{name} 接触回收未过：{row.get('contact_recovery')}"
                )
    else:
        n_pass = sum(1 for row in evaluated if _pass(row))

    evidence = []
    case_dirs = find_case_dirs(out_dir)
    for case_dir in case_dirs:
        try:
            label = str(case_dir.relative_to(out_dir))
        except ValueError:
            label = str(case_dir)
        log_path = case_dir / "vina_carb.log"
        pdbqt_path = case_dir / "ligand.pdbqt"
        item = {
            "pdb": case_dir.name,
            "case_dir": str(case_dir),
            "label": label,
            "log_exists": log_path.exists(),
            "sugar_atom_names": scan_ligand_pdbqt(pdbqt_path),
        }
        if log_path.exists():
            item.update(scan_vina_carb_log(log_path))
        else:
            item.update({
                "version_ok": False,
                "chi_header_ok": False,
                "chi_value_count": 0,
                "chi_abs_max": 0.0,
                "nonzero_chi": False,
            })
        evidence.append(item)

        if args.require_chi_evidence:
            if not log_path.exists():
                evidence_issue(f"{label} 缺少 vina_carb.log")
            else:
                if not item["version_ok"]:
                    evidence_issue(
                        f"{label} 日志未识别到 Vina-Carb 版本标识"
                    )
                if not item["chi_header_ok"]:
                    evidence_issue(
                        f"{label} 日志缺少 chi energy 结果表"
                    )
                if not item["sugar_atom_names"]:
                    evidence_issue(
                        f"{label} 的 ligand.pdbqt 未保留标准糖原子名"
                    )
        if args.require_nonzero_chi and not item["nonzero_chi"]:
            failures.append(
                f"{label} 未发现非零 CHI 能量；"
                "需检查糖环识别、糖苷键扭转和 VINA_CARB 数据路径"
            )

    if args.require_chi_evidence and not case_dirs:
        evidence_issue(f"未在输出目录下发现任何实例目录：{out_dir}")

    payload = {
        "engine": data.get("config", {}).get("engine"),
        "rmsd_metric": data.get("config", {}).get("rmsd_metric", "core"),
        "rmsd_core_max": data.get("config", {}).get("rmsd_core_max"),
        "rmsd_allatom_max": data.get("config", {}).get("rmsd_max"),
        "contact_recovery_min": data.get("config", {}).get("contact_recovery_min"),
        "n_pass": n_pass,
        "n_total": n_total,
        "n_skipped": len(skipped),
        "min_pass": min_pass,
        "require_gate": gate_scope != "off",
        "gate_scope": gate_scope,
        "gate_targets": gate_targets,
        "require_chi_evidence": args.require_chi_evidence,
        "require_nonzero_chi": args.require_nonzero_chi,
        "results": results,
        "evidence": evidence,
        "failures": failures,
        "warnings": warnings,
        "chi_evidence_mode": args.chi_evidence_mode,
    }

    # 摘要写到 --output-dir 的父目录（CI 中即 output/，本地传绝对目录时也能写）
    summary_dir = out_dir.parent if str(out_dir) not in {"", "."} else Path("output")
    summary_json = summary_dir / "redock_gate_summary.json"
    summary_md = summary_dir / "redock_gate_summary.md"
    summary_json.parent.mkdir(parents=True, exist_ok=True)
    summary_json.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    write_markdown_summary(summary_md, payload)

    print(f"[gate] {n_pass}/{n_total} 靶标通过"
          + (f"（另有 {len(skipped)} 个实例本次未运行，已排除）" if skipped else "")
          + f"；证据目录 {len(evidence)} 个")
    for item in evidence:
        print(
            f"[evidence] {item.get('label') or item['pdb']}: "
            f"version={item.get('version_ok')}, "
            f"chi_header={item.get('chi_header_ok')}, "
            f"chi_values={item.get('chi_value_count')}, "
            f"nonzero={item.get('nonzero_chi')}, "
            f"sugar_atoms={','.join(item.get('sugar_atom_names', [])) or 'none'}"
        )
    if warnings:
        print("[gate] 警告项（不改变退出码）：", file=sys.stderr)
        for warning in warnings:
            print(f" - {warning}", file=sys.stderr)
    if failures:
        print("\n[gate] 失败项：", file=sys.stderr)
        for failure in failures:
            print(f" - {failure}", file=sys.stderr)
        return 1

    print("[gate] 检查通过（或当前为仅报告模式）。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
