#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""M10-clock：TreeTime 封装（严格钟＋松弛钟，各自多次重复以测自身漂移）。

为什么必须重复跑（本期实测教训）：
TreeTime 0.12 在「年度中点日期＋邻接法树＋每株 <900 nt」的输入上，同一份数据
重复运行会给出相差 2 倍的速率、相差四十余年的 tMRCA。这不是参数没设对，
而是输入的信息量不足（时钟回归自由度只剩「年数−1」）。封装因此把
「重复运行的一致性」当成一等的输出量，交给 clock_gate 判定，
而不是挑一次结果写进报告。

依赖是可选的：未装 phylo-treetime 时 status=unavailable，不抛异常，
其余链路（自建体检、门控、台账）照常跑完。

调用示例
    from treetime_runner import run as run_treetime
    res = run_treetime(nwk_path, fasta_path, dates_dict, repeats=3,
                       relaxed_frac=0.5, seed=20270102,
                       extra_sys_paths=[r"...\\_staging\\pylibs"])
"""
from __future__ import annotations

import importlib
import os
import sys

import numpy as np


def _ensure_import(extra_paths=None):
    """返回 (TreeTime, status)。extra_paths 用于 --target 方式安装的目录。"""
    for p in (extra_paths or []):
        if p and os.path.isdir(p) and p not in sys.path:
            sys.path.insert(0, p)
    try:
        mod = importlib.import_module("treetime")
        return getattr(mod, "TreeTime"), "ok"
    except Exception as exc:  # 未安装 / 依赖缺失
        return None, f"unavailable: {exc!r}"[:200]


def _one_run(TreeTime, nwk, fasta, dates, relaxed_clock=None, seed=None,
             gtr="JC69", time_marginal="only-final"):
    """单次运行。relaxed_clock=None 即严格钟；否则 {'slack':x,'coupling':y}。

    两个必须记住的 API 坑（0.12.1 实测）：
    1. 松弛钟参数是 `run(relaxed_clock={'slack':..,'coupling':..})`；
       旧写法 `run(relax=True, frac=0.5)` 会被 **kwargs 吞掉而静默无效——
       结果就是「松弛钟」其实又跑了一遍严格钟，看起来像「同输入漂移」。
       CLI 的 --relax 是 nargs=2（slack coupling），slack 越大约束越强，
       coupling=0 为不相关时钟，官方示例值 1.0 0.5。
    2. run() 默认会把内部异常打印后直接 sys.exit(2)，库调用必须传
       raise_uncaught_exceptions=True，否则一个片段的失败会带走整个进程。
    """
    if seed is not None:
        np.random.seed(int(seed) % (2 ** 32 - 1))
    tt = TreeTime(tree=nwk, aln=fasta, dates=dict(dates), gtr="JC69", verbose=0)
    kw = dict(root="best", time_marginal="only-final",
              raise_uncaught_exceptions=True)
    if relaxed_clock:
        kw["relaxed_clock"] = dict(relaxed_clock)
    tt.run(**kw)
    rate = float(tt.date2dist.clock_rate)
    nodes = [c for c in tt.tree.find_clades()
             if getattr(c, "numdate", None) is not None]
    tmrca = min(float(c.numdate) for c in nodes) if nodes else float("nan")
    tips = tt.tree.get_terminals()
    dv = np.array([float(t.numdate) for t in tips])
    dd = np.array([tt.tree.distance(tt.tree.root, t) for t in tips])
    r2 = float(np.corrcoef(dv, dd)[0, 1] ** 2) if len(dv) > 2 else float("nan")
    n_neg = sum(1 for c in tt.tree.find_clades()
                if c.branch_length is not None and c.branch_length < 0)
    return dict(rate=rate, tmrca=tmrca, r2_rtt=r2, n_neg_branch=n_neg,
                tree_length=float(tt.tree.total_branch_length()),
                n_nodes=len(list(tt.tree.find_clades())))


def _summarize(runs):
    rates = [r["rate"] for r in runs if r and np.isfinite(r.get("rate", np.nan))]
    ts = [r["tmrca"] for r in runs if r and np.isfinite(r.get("tmrca", np.nan))]
    if not rates:
        return dict(n_ok=0, rate_median=None, rate_min=None, rate_max=None,
                    drift_ratio=None, tmrca_min=None, tmrca_max=None,
                    tmrca_span=None)
    drift = (max(rates) / min(rates)) if min(rates) > 0 else float("inf")
    return dict(n_ok=len(rates), rate_median=float(np.median(rates)),
                rate_min=float(min(rates)), rate_max=float(max(rates)),
                drift_ratio=float(drift),
                tmrca_min=float(min(ts)) if ts else None,
                tmrca_max=float(max(ts)) if ts else None,
                tmrca_span=float(max(ts) - min(ts)) if ts else None)


def run(nwk, fasta, dates, repeats=3, relaxed_slack=1.0, relaxed_coupling=0.5,
        seed=20270102, extra_sys_paths=None):
    """跑严格/松弛各 repeats 次。dates 必须是 dict{taxon: 十进制年}。"""
    TreeTime, status = _ensure_import(extra_sys_paths)
    if TreeTime is None:
        return dict(status=status, available=False, strict=None, relaxed=None,
                    spread_ratio=None, note="未安装 phylo-treetime，M10 仅出体检与门控")
    out = dict(status="ok", available=True, repeats=int(repeats),
               relaxed_clock=dict(slack=float(relaxed_slack),
                                  coupling=float(relaxed_coupling)),
               strict_runs=[], relaxed_runs=[],
               errors=[])
    relax_arg = dict(slack=float(relaxed_slack), coupling=float(relaxed_coupling))
    for mode in ("strict", "relaxed"):
        bag = []
        for k in range(int(repeats)):
            try:
                bag.append(_one_run(TreeTime, nwk, fasta, dates,
                                    relaxed_clock=(relax_arg if mode == "relaxed" else None),
                                    seed=seed + k))
            except Exception as exc:
                out["errors"].append(dict(mode=mode, repeat=k, error=repr(exc)[:300]))
                bag.append(None)
        out[mode + "_runs"] = bag
        out[mode] = _summarize([b for b in bag if b])
    s_med = (out["strict"] or {}).get("rate_median")
    r_med = (out["relaxed"] or {}).get("rate_median")
    if s_med and r_med:
        ratio = max(s_med, r_med) / min(s_med, r_med)
        out["spread_ratio"] = float(ratio)
        out["faster_clock"] = "relaxed" if r_med < s_med else "strict"
    else:
        out["spread_ratio"] = None
        out["faster_clock"] = None
    out["neg_branch_total"] = int(sum(
        (b or {}).get("n_neg_branch", 0) for b in out["strict_runs"] + out["relaxed_runs"]))
    return out


def self_drift(res):
    """取两模式中较大的漂移比，作为「自身是否收敛」的唯一判据。"""
    vals = [(res.get(m) or {}).get("drift_ratio") for m in ("strict", "relaxed")]
    vals = [v for v in vals if v and np.isfinite(v)]
    return float(max(vals)) if vals else None


if __name__ == "__main__":
    print("本模块为库；命令行入口见 run_clock.py")
    TreeTime, status = _ensure_import([os.environ.get("CLOCK_TREETIME_LIB", "")])
    print("treetime:", status)
