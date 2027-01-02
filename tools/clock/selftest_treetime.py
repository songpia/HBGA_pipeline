#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""TreeTime 端到端自测（合成数据，不碰临床序列）——专防 API 用法回退。

要防的两件事（都真出过）：
1. `run(relax=True, frac=0.5)` 会被 **kwargs 吞掉，静默跑成严格钟，
   「松弛钟」一列其实是严格钟的重复，看起来像同输入漂移；
2. `run()` 默认遇内部错误直接 sys.exit(2)，库调用不传
   raise_uncaught_exceptions=True 会带走整个进程。

断言四条：
  a. treetime 可导入（未装则跳过并返回 0，供本地无依赖环境使用）
  b. 严格钟速率与合成真值（4e-3）落在 3 倍内——合成数据的真值已知，这是硬断言
  c. 松弛钟能跑出正速率，且 relaxed_clock 参数确实被传入
  d. tMRCA 落在 1950—2020 的合理区间（根位置未退化）

注：不要在理想数据上断言「松弛钟 ≠ 严格钟」——数据完全符合严格钟时，
松弛钟（slack 先验）本就应回落到严格钟，两者相同是正确行为而不是 bug。
判断松弛参数是否生效，看 res['relaxed_clock'] 是否被传递、以及真实噪声数据上
是否出现分支速率异质性。
"""
from __future__ import annotations

import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import clock_core as cc          # noqa: E402
import treetime_runner as ttr    # noqa: E402


def build_synthetic(rate=4.0e-3, L=800, points=(1985.5, 1997.5, 2009.5, 2021.5),
                    per_point=6, seed=7):
    rng = np.random.default_rng(seed)
    tpl = np.array(list("".join(rng.choice(list("ACGT"), size=L).tolist())))
    bases = np.array(["A", "C", "G", "T"])
    seqs, years = {}, []
    k = 0
    for t in points:
        for _ in range(per_point):
            n_mut = rng.poisson(rate * (t - points[0]) * L)
            s = tpl.copy()
            for p in rng.choice(L, size=min(n_mut, L), replace=False):
                alt = bases[bases != s[p]]
                s[p] = alt[rng.integers(0, 3)]
            seqs[f"t{k:03d}"] = "".join(s.tolist())
            years.append(t)
            k += 1
    return seqs, np.array(years, dtype=float)


def main(argv=None):
    TreeTime, status = ttr._ensure_import([os.environ.get("CLOCK_TREETIME_LIB", "")])
    if TreeTime is None:
        print(f"[treetime] 跳过：{status}")
        return 0
    seqs, years = build_synthetic()
    X, kept, _, _ = cc.build_matrix(seqs, 0.5)
    years = years[:len(kept)]
    names = [f"t{k:03d}" for k in range(len(kept))]
    D = cc.fill_missing(cc.jc_correct(cc.p_distance(X, 100)))
    tree = cc.nj_tree(D, names)
    cc.floor_negative_branches(tree, 1e-6)
    with tempfile.TemporaryDirectory() as td:
        nwk = os.path.join(td, "syn.nwk")
        fa = os.path.join(td, "syn.fasta")
        cc.write_newick(tree, nwk)
        letters = {0: "A", 1: "C", 2: "G", 3: "T"}
        with open(fa, "w", encoding="utf-8") as fh:
            for k in range(len(kept)):
                s = "".join(letters.get(int(v), "N") if v >= 0 else "-" for v in X[k])
                fh.write(f">{names[k]}\n{s}\n")
        dates = {names[k]: float(years[k]) for k in range(len(kept))}
        res = ttr.run(nwk, fa, dates, repeats=2, extra_sys_paths=None)

    if not res.get("available"):
        print("[treetime] 不可用，跳过")
        return 0
    strict = res.get("strict") or {}
    relaxed = res.get("relaxed") or {}
    s_rate = strict.get("rate_median") or 0
    r_med = relaxed.get("rate_median") or 0
    t_lo, t_hi = strict.get("tmrca_min"), strict.get("tmrca_max")
    ok_b = 0 < s_rate and (s_rate / 4.0e-3) <= 3.0 and (s_rate / 4.0e-3) >= 0.33
    ok_c = r_med > 0 and res.get("relaxed_clock", {}).get("coupling") == 0.5
    ok_d = bool(t_lo) and 1950 <= t_lo <= 2020
    ok = ok_b and ok_c and ok_d
    print(f"[treetime] 严格 {s_rate:.3e}（真值 4.0e-3，{s_rate / 4.0e-3:.2f}×）；"
          f"松弛 {r_med:.3e}；tMRCA {t_lo}—{t_hi} -> {'OK' if ok else 'FAIL'}")
    print(f"[treetime] 速率对真值={ok_b} 参数生效={ok_c} tMRCA合理={ok_d}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
