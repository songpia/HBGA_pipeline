# -*- coding: utf-8 -*-
r"""入库前置检查：年份轴核查 + 外源参考闸门，一次跑完并给一个合并结论。

顺序固定：①年份轴核查（year_axis_check.py）②外源参考分档（ingest_gate.py）。
两步都写各自的明细 CSV，外加一份合并摘要 precheck_summary.json：
  year_need_review    需人工核条数
  gate_A              疑似参考误入条数（A 档，须逐条追源）
  verdict             pass / block

用法
----
  python ingest_precheck.py --list 序列清单.xlsx --fasta-dir 02_FASTA --refs 03_参考株 --out-dir out [--allow-review]
  python ingest_precheck.py --selftest

默认在 year_need_review>0 或 gate_A>0 时退出码 1（拦截入库，待人工核）；--allow-review 只告警不拦截。
--selftest 只跑两脚本的内置自测（均为公开合成样例），不读私有数据。
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
YEAR = os.path.join(HERE, "year_axis_check.py")
GATE = os.path.join(HERE, "ingest_gate.py")


def run(cmd):
    print("[precheck] " + " ".join(cmd))
    return subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", help="序列清单.xlsx（年份核查用）")
    ap.add_argument("--fasta-dir", help="02_FASTA 目录（闸门用）")
    ap.add_argument("--refs", help="03_参考株 目录")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--allow-review", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()

    if a.selftest:
        rc1 = run([sys.executable, YEAR, "--selftest"]).returncode
        rc2 = run([sys.executable, GATE, "--selftest"]).returncode
        print(f"[selftest] year={rc1} gate={rc2}")
        return 0 if (rc1 == 0 and rc2 == 0) else 1

    if not (a.list and a.fasta_dir and a.refs):
        ap.error("需要 --list / --fasta-dir / --refs")
    os.makedirs(a.out_dir, exist_ok=True)
    y_csv = os.path.join(a.out_dir, "year_axis_check.csv")
    g_csv = os.path.join(a.out_dir, "gate.csv")

    r1 = run([sys.executable, YEAR, "--list", a.list, "--out", y_csv])
    print(r1.stdout.strip())
    if r1.returncode not in (0, 1):
        print(r1.stderr, file=sys.stderr)
        return 2
    r2 = run([sys.executable, GATE, "--fasta-dir", a.fasta_dir, "--refs", a.refs, "--out", g_csv])
    print(r2.stdout.strip())
    if r2.returncode != 0:
        print(r2.stderr, file=sys.stderr)
        return 2

    import pandas as pd
    need = int((pd.read_csv(y_csv)["判定"] == "需人工核").sum())
    gate = pd.read_csv(g_csv)
    band_col = "band" if "band" in gate.columns else None
    nA = int((gate[band_col] == "A").sum()) if band_col else -1
    verdict = "pass" if (need == 0 and nA == 0) else ("warn" if a.allow_review else "block")
    summary = {"year_need_review": need, "gate_A": nA, "gate_total": int(len(gate)), "verdict": verdict}
    with open(os.path.join(a.out_dir, "precheck_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print("[precheck] " + json.dumps(summary, ensure_ascii=False))
    return 0 if verdict != "block" else 1


if __name__ == "__main__":
    sys.exit(main())
