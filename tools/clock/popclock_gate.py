#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""M11-popclock：PyEvoMotion 的触发门控（只判「能不能用」，不跑模型）。

PyEvoMotion（Goiriz L et al., Bioinformatics 2026, 42(3):btag085；PyPI/GitHub 同名）
拟合的是**群体层面**的时序分子钟（带时间依赖噪声的 SDE 模型），要回答的是
「群体进化速率是否偏离布朗运动」，不是「某型别何时起源」。它需要
「单分组足够多的时序序列 × 足够密的时间分箱」，参数才可辨识；
千—百万条量级是它的设计区间，不是硬门槛，但每箱样本太少时高斯噪声与
速率两项会互吃，估计不可信。

本期（轮状每型别 62—212 条、时间轴仅年度且缺年）判定的直接原因就是
分箱后每箱数十条，不满足 min_sequences_per_bin；因此模块默认 enabled=false，
只在数据长到触发条件后才启用，避免「为了用工具而用工具」。

门控四条（与 config/clock/clock_v1.yaml 的 popclock.trigger 对应）：
  1. 有效序列数 ≥ min_effective_sequences
  2. 时间分箱后每箱 ≥ min_sequences_per_bin
  3. 有效分箱数 ≥ min_bins
  4. 缺年跨度 ≤ max_year_gap（0 表示不得缺年）
"""
from __future__ import annotations

import numpy as np


def bin_counts(years, bin_width=0.5, origin=None):
    """按 bin_width 年分箱计数。years 为十进制年（如 2021.5）。"""
    ys = np.asarray(years, dtype=float)
    if ys.size == 0:
        return {}
    o = float(origin) if origin is not None else float(np.floor(ys.min() / bin_width) * bin_width)
    idx = np.floor((ys - o) / bin_width).astype(int)
    out = {}
    for k in sorted(set(idx.tolist())):
        out[round(o + k * bin_width, 3)] = int((idx == k).sum())
    return out


def evaluate(years, cfg, enabled=None):
    p = cfg["popclock"]
    trig = p["trigger"]
    enabled = bool(p.get("enabled", False)) if enabled is None else bool(enabled)
    ys = sorted({float(y) + 0.5 for y in years})
    n = len(years)
    bins = bin_counts(years, float(trig["bin_width_years"]))
    populated = [c for c in bins.values() if c >= int(trig["min_sequences_per_bin"])]
    gaps = []
    if ys:
        ints = sorted({int(y) for y in ys})
        if len(ints) >= 2:
            gaps = [y for y in range(ints[0], ints[-1] + 1) if y not in ints]
    checks = [
        dict(item="effective_sequences", ok=n >= int(trig["min_effective_sequences"]),
             have=n, need=int(trig["min_effective_sequences"])),
        dict(item="per_bin", ok=bool(populated),
             have=(max(bins.values()) if bins else 0),
             need=int(trig["min_sequences_per_bin"])),
        dict(item="n_bins", ok=len(populated) >= int(trig["min_bins"]),
             have=len(populated), need=int(trig["min_bins"])),
        dict(item="year_gap", ok=len(gaps) <= int(trig["max_year_gap"]),
             have=len(gaps), need=int(trig["max_year_gap"])),
    ]
    eligible = all(c["ok"] for c in checks)
    run = bool(enabled and eligible)
    if not enabled:
        verdict = "未启用：config/clock/clock_v1.yaml 的 popclock.enabled=false"
    elif not eligible:
        verdict = "不可用：" + "；".join(
            f"{c['item']} 实测 {c['have']} 需 {c['need']}" for c in checks if not c["ok"])
    else:
        verdict = "可启用：四项触发条件全过，仅回答群体速率是否偏离布朗运动"
    return dict(enabled=enabled, eligible=eligible, run=run, verdict=verdict,
                checks=checks, bins={str(k): v for k, v in bins.items()},
                n=int(n), question_scope=p.get("question_scope", ""),
                tool=p.get("tool"), reference=p.get("reference"))


if __name__ == "__main__":
    import json
    import sys
    from clock_core import load_config
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    cfg = load_config(os.path.join(here, "..", "..", "config", "clock", "clock_v1.yaml"))
    demo_years = [2021] * 3 + [2023] * 4 + [2024] * 10 + [2025] * 12
    print(json.dumps(evaluate(demo_years, cfg), ensure_ascii=False, indent=1))
