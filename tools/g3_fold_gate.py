"""闸门：折叠结果的可用性判定（单体与复合物两套判据）。

单体（mode=monomer）：mean pLDDT >= 70 且 pTM >= 0.6
复合物（mode=complex）：mean pLDDT > 70 且 链间 PAE 均值 < 8 且 ipTM >= 0.6
  （E74 是否落在界面另有本地脚本判定，CI 侧只判模型质量）

结论写入 <out-dir>/gate.json，同时打印到日志；不因未过闸门而使作业失败，
避免丢 artifact——未过闸门的结果一律不进报告结论。
"""
from __future__ import annotations

import argparse
import glob
import json
import os

import numpy as np


def mean(xs):
    return float(np.mean(xs)) if xs else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--strain", required=True)
    ap.add_argument("--mode", default="monomer", choices=["monomer", "complex", "trimer-complex"])
    a = ap.parse_args()

    sc = sorted(glob.glob(os.path.join(a.out_dir, "*scores*rank_001*.json")))
    if not sc:
        rec = {"strain": a.strain, "mode": a.mode, "status": "no_output"}
        dst = os.path.join(a.out_dir, "gate.json")
        os.makedirs(a.out_dir, exist_ok=True)
        json.dump(rec, open(dst, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
        print(f"::warning::{a.strain}: 无 scores json，判为 no_output")
        return 0

    d = json.load(open(sc[0], encoding="utf-8"))
    plddt = mean(d.get("plddt") or [])
    ptm = d.get("ptm")
    iptm = d.get("iptm")
    pae = d.get("pae")
    pae_mean = pae_max = None
    if isinstance(pae, list):
        arr = np.array(pae, dtype=float)
        pae_mean, pae_max = float(arr.mean()), float(arr.max())

    if a.mode in ("complex", "trimer-complex"):
        ok = bool(plddt and plddt > 70 and (pae_mean is not None and pae_mean < 8) and (iptm or 0) >= 0.6)
        crit = "pLDDT>70 且 PAE均值<8 且 ipTM>=0.6"
    else:
        ok = bool(plddt and plddt >= 70 and (ptm or 0) >= 0.6)
        crit = "pLDDT>=70 且 pTM>=0.6"

    rec = {"strain": a.strain, "mode": a.mode, "file": os.path.basename(sc[0]),
           "plddt_mean": None if plddt is None else round(plddt, 1),
           "ptm": ptm, "iptm": iptm,
           "pae_mean": None if pae_mean is None else round(pae_mean, 2),
           "pae_max": None if pae_max is None else round(pae_max, 2),
           "criteria": crit, "gate_pass": ok}
    json.dump(rec, open(os.path.join(a.out_dir, "gate.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=2)

    line = (f"{a.strain}/{a.mode}: pLDDT={rec['plddt_mean']} pTM={ptm} ipTM={iptm} "
            f"PAE={rec['pae_mean']}/{rec['pae_max']} -> {'PASS' if ok else 'FAIL'}")
    print(line)
    if ok:
        print(f"::notice::{line}")
    else:
        print(f"::warning::{line}（未过闸门：{crit}）")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
