# -*- coding: utf-8 -*-
"""ColabFold 产物置信度闸门：均值 pLDDT >= 70 且 pTM >= 0.6 才认为可作结构证据。

读取 <out-dir>/summary.json（pLDDT 统计）与 <out-dir>/log.txt（pTM，来自 colabfold 日志），
写出 <out-dir>/gate.json，未达标时打印 GitHub Actions 的 ::warning::（默认不使 job 失败，
以便照常保存产物；加 --strict 则非零退出）。
"""
import argparse
import glob
import json
import os
import re
import sys

MIN_PLDDT = 70.0
MIN_PTM = 0.6


def read_summary(out_dir):
    p = os.path.join(out_dir, "summary.json")
    if not os.path.isfile(p):
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def read_ptm(out_dir):
    logs = sorted(glob.glob(os.path.join(out_dir, "*.txt"))) + sorted(glob.glob(os.path.join(out_dir, "**", "log.txt"), recursive=True))
    vals = []
    for p in logs:
        try:
            with open(p, encoding="utf-8", errors="replace") as f:
                vals += [float(x) for x in re.findall(r"pTM=(\d+\.\d+)", f.read())]
        except OSError:
            continue
    return max(vals) if vals else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--strain", default="")
    ap.add_argument("--min-plddt", type=float, default=MIN_PLDDT)
    ap.add_argument("--min-ptm", type=float, default=MIN_PTM)
    ap.add_argument("--strict", action="store_true")
    a = ap.parse_args()

    s = read_summary(a.out_dir)
    ptm = read_ptm(a.out_dir)
    mean = s.get("mean_plddt") if s else None
    reasons = []
    if mean is None:
        reasons.append("缺少 summary.json 或 mean_plddt")
    elif mean < a.min_plddt:
        reasons.append("均值 pLDDT %.2f < %.0f" % (mean, a.min_plddt))
    if ptm is None:
        reasons.append("日志中未取到 pTM")
    elif ptm < a.min_ptm:
        reasons.append("pTM %.3f < %.1f" % (ptm, a.min_ptm))

    ok = not reasons
    rec = {
        "strain": a.strain or os.path.basename(os.path.normpath(a.out_dir)),
        "mean_plddt": mean,
        "median_plddt": s.get("median_plddt") if s else None,
        "min_plddt": s.get("min_plddt") if s else None,
        "n_residues": s.get("n_residues") if s else None,
        "n_below_70": s.get("n_below_70") if s else None,
        "pTM": ptm,
        "thresholds": {"mean_plddt": a.min_plddt, "pTM": a.min_ptm},
        "usable_as_structure_evidence": ok,
        "reasons": reasons,
        "note": "即便通过也只作旁证：盒中心仍须由型别自有晶体的 <=4 A 接触集质心定义（protocol v1.4）",
    }
    out = os.path.join(a.out_dir, "gate.json")
    os.makedirs(a.out_dir, exist_ok=True)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(rec, f, ensure_ascii=False, indent=2)

    print("[%s] pLDDT=%s pTM=%s -> %s" % (rec["strain"], mean, ptm, "PASS" if ok else "FAIL: " + "; ".join(reasons)))
    if not ok:
        print("::warning::ColabFold 置信度不达标（%s），该模型不得用于口袋/盒中心判定" % "; ".join(reasons))
    return 0 if (ok or not a.strict) else 1


if __name__ == "__main__":
    sys.exit(main())
