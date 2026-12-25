#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""协议漂移审计：确认 config/analysis/protocol_v1.yaml 与「代码常量 + redock YAML」一致。

协议是"长期固定"的唯一权威。任何一侧单独改了阈值、powse 池或盒参数，
这里必须报 DRIFT 并以非零退出码结束，避免静默漂移。

用法：
    python tools/protocol_audit.py --protocol config/analysis/protocol_v1.yaml
退出码 0 = 一致；1 = 存在漂移。
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import yaml

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent


def _const_from_source(src: Path, name: str):
    """从源码里读 `NAME = ...` 的常量字面值，避免导入重依赖（MDAnalysis）。"""
    text = src.read_text(encoding="utf-8", errors="ignore")
    m = re.search(rf"^[*\s]*{name}\s*=\s*(.+)$", text, flags=re.M)
    if not m:
        return None
    raw = m.group(1).split("#")[0].strip()
    try:
        return json.loads(raw.replace("'", '"'))
    except Exception:
        return raw


def _names(raw):
    """把元组/列表字面值或字符串统一成名称列表。"""
    if isinstance(raw, (list, tuple)):
        return [str(x) for x in raw]
    if raw is None:
        return []
    return [s.strip(" '\"()") for s in str(raw).split(",") if s.strip(" '\"()")]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--protocol", default=str(REPO / "config/analysis/protocol_v1.yaml"))
    ap.add_argument("--validation-py", default=str(TOOLS / "redock_validation.py"))
    ap.add_argument("--redock-yaml", default=str(REPO / "config/redock/targets.yaml"))
    ap.add_argument("--workflow", default=str(REPO / ".github/workflows/vina-carb-redock.yml"))
    args = ap.parse_args()

    proto = yaml.safe_load(Path(args.protocol).read_text(encoding="utf-8"))
    A, B = proto["methods"]["A_geometry_contact"], proto["methods"]["B_score_energy"]
    val = Path(args.validation_py)
    cfg = yaml.safe_load(Path(args.redock_yaml).read_text(encoding="utf-8"))
    d, v, dock = cfg.get("defaults", {}), cfg.get("validation", {}), A["docking_params"]

    checks: list[dict] = []

    def check(name, pv, cv, ok, source=""):
        checks.append({"item": name, "protocol": pv, "code": cv, "ok": bool(ok), "source": source})

    # ---- 判据（代码常量）
    check("核心糖环原子集", A["core_atoms"], list(_names(_const_from_source(val, "CORE_ATOM_NAMES"))),
          _names(_const_from_source(val, "CORE_ATOM_NAMES")) == A["core_atoms"], "redock_validation.py")
    check("核心 RMSD 阈值 (Å)", A["core_rmsd_max_A"], _const_from_source(val, "RMSD_CORE_MAX"),
          float(_const_from_source(val, "RMSD_CORE_MAX")) == float(A["core_rmsd_max_A"]), "redock_validation.py")
    check("接触距离阈值 (Å)", A["contact_cutoff_A"], _const_from_source(val, "CONTACT_CUTOFF"),
          float(_const_from_source(val, "CONTACT_CUTOFF")) == float(A["contact_cutoff_A"]), "redock_validation.py")
    check("接触回收阈值", A["contact_recovery_min"], _const_from_source(val, "CONTACT_RECOVERY_MIN"),
          float(_const_from_source(val, "CONTACT_RECOVERY_MIN")) == float(A["contact_recovery_min"]), "redock_validation.py")
    bof = _const_from_source(val, "BEST_OF_N")
    check("pose 池（全部 pose）", A["pose_pool"], str(bof),
          str(bof) in {"None", "0", "0.0"} or "or None" in str(bof), "redock_validation.py")
    check("pose 选择口径", A["pose_select"], str(_const_from_source(val, "POSE_SELECT")),
          "core" in str(_const_from_source(val, "POSE_SELECT")), "redock_validation.py")
    check("闸门主判据", A["pose_select"], str(_const_from_source(val, "GATE_RMSD_METRIC")),
          "core" in str(_const_from_source(val, "GATE_RMSD_METRIC")), "redock_validation.py")

    # ---- 盒与对接参数（redock YAML）
    check("默认盒 padding (Å)", A["box"]["default_padding_A"], d.get("box_padding"),
          float(d.get("box_padding", -1)) == float(A["box"]["default_padding_A"]), "targets.yaml")
    check("盒最小边长 (Å)", A["box"]["min_edge_A"], d.get("box_min_edge"),
          float(d.get("box_min_edge", -1)) == float(A["box"]["min_edge_A"]), "targets.yaml")
    check("引擎", A["engine"], cfg.get("engine"), str(cfg.get("engine")) == A["engine"], "targets.yaml")
    for key in ("exhaustiveness", "n_poses", "chi_coeff", "chi_cutoff"):
        check(f"对接参数 {key}", dock[key], d.get(key),
              float(d.get(key, -1)) == float(dock[key]), "targets.yaml")

    # ---- 判定口径（validation 段）
    vr = v.get("rmsd", {})
    check("判定主口径 primary", "core", vr.get("primary"), vr.get("primary") == "core", "targets.yaml")
    check("core_max 与协议一致", A["core_rmsd_max_A"], vr.get("core_max"),
          float(vr.get("core_max", -1)) == float(A["core_rmsd_max_A"]), "targets.yaml")
    check("候选 pose 范围 best_of", "all", vr.get("best_of"),
          str(vr.get("best_of")) in {"all", "None"}, "targets.yaml")
    check("select 口径", "core", vr.get("select"), vr.get("select") == "core", "targets.yaml")
    check("接触回收 min_recovery", A["contact_recovery_min"], v.get("contact", {}).get("min_recovery"),
          float(v.get("contact", {}).get("min_recovery", -1)) == float(A["contact_recovery_min"]), "targets.yaml")
    # defaults.best_of_n 是遗留字段，若存在且不为 0/all 就会与 best_of_all 语义冲突
    legacy = d.get("best_of_n")
    check("遗留 defaults.best_of_n 不冲突", "未使用", legacy,
          legacy in (None, 0, "all"), "targets.yaml")

    # ---- CI 入口
    wf = Path(args.workflow)
    if wf.exists():
        text = wf.read_text(encoding="utf-8", errors="ignore")
        check("workflow 暴露 box_padding", True, "inputs.box_padding", "box_padding" in text, "workflow")
        check("workflow 暴露 seed", True, "inputs.seed", "seed" in text, "workflow")
        check("workflow 透传 ONLY_INSTANCE", True, "Merge ONLY_INSTANCE", "ONLY_INSTANCE" in text, "workflow")

    drift = [c for c in checks if not c["ok"]]
    payload = {"protocol_version": proto["protocol"]["version"],
               "checks": checks, "n_checks": len(checks), "n_drift": len(drift)}
    out = Path(args.protocol).parent / "protocol_audit.json"
    out.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    for c in checks:
        print(f"[{'OK   ' if c['ok'] else 'DRIFT'}] {c['item']:<26} 协议={c['protocol']} 实际={c['code']} ({c['source']})")
    print(f"[audit] {len(checks) - len(drift)}/{len(checks)} 项一致；写 {out}")
    return 0 if not drift else 1


if __name__ == "__main__":
    raise SystemExit(main())
