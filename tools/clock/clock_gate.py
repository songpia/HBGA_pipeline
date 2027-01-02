#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""采信判定（tier）——把「算出来的数」变成「允许写进报告的话」。

四档，判定顺序即优先级，命中即停（后面的条件不再看）：

  not_applicable   n < min_n                      样本量不够，不进分析
  insufficient     1 前置条件有硬阻断
                   2 自建无正斜率解（严格钟不成立）
                   3 自身漂移 > max_self_drift_ratio（同一输入跑出来的速率差太多）
                   4 严格/松弛中位速率比 > max_clock_spread_ratio
  magnitude_only   5 未装 TreeTime，只有自建
                   6 两实现相差 > max_impl_ratio
                   7 自建 R² < min_r2_self 或置换 P > max_perm_p
                   8 tMRCA 区间宽 > max_tmrca_ci_width
  reportable       全过：两实现一致、自身收敛、前置条件全过

关键约束：**自建 root-to-tip 结构上不可能单独支撑 reportable**——
它的回归把「同一年内的群体多态」当成时间深度，斜率系统性偏大，
必须有外部实现（TreeTime）在 3 倍内相互印证才允许报点估计。
"""
from __future__ import annotations


def _reason(code, detail):
    return dict(code=code, detail=detail)


def decide(rec, cfg):
    """rec 需含：n, self{rate,r2,p_perm,rate_ci,tmrca_ci,tmrca,has_solution},
    tt{available, strict{rate_median,drift_ratio}, relaxed{...}, spread_ratio},
    readiness{hard_fail, ready}, neg_branch_frac。
    """
    g = cfg["gate"]
    reasons = []
    n = int(rec.get("n") or 0)
    if n < int(g["min_n"]):
        return dict(tier="not_applicable", reasons=[
            _reason("small_n", f"n={n} < 最低 {g['min_n']}")],
            numbers=dict(n=n))

    rd = rec.get("readiness") or {}
    if rd.get("hard_fail"):
        return dict(tier="insufficient", reasons=[
            _reason("readiness:" + k, "前置条件未过") for k in rd["hard_fail"]],
            numbers=dict(n=n, readiness=rd.get("summary")))

    sc = rec.get("self") or {}
    if not sc.get("has_solution"):
        return dict(tier="insufficient", reasons=[
            _reason("no_positive_root", "自建 root-to-tip 无正斜率解，严格时钟不成立")],
            numbers=dict(n=n))

    tt = rec.get("tt") or {}
    if tt.get("available"):
        drift = max([v for v in [(tt.get("strict") or {}).get("drift_ratio"),
                                 (tt.get("relaxed") or {}).get("drift_ratio")]
                     if v] or [0.0])
        if drift > float(g["max_self_drift_ratio"]):
            return dict(tier="insufficient", reasons=[
                _reason("not_converged",
                        f"TreeTime 同输入重复运行速率漂移 {drift:.2f}×，"
                        f"超过 {g['max_self_drift_ratio']}×，自身不收敛")],
                numbers=dict(n=n, drift=drift))
        spread = tt.get("spread_ratio")
        if spread and spread > float(g["max_clock_spread_ratio"]):
            return dict(tier="insufficient", reasons=[
                _reason("clock_spread",
                        f"严格与松弛中位速率相差 {spread:.2f}×，"
                        f"超过 {g['max_clock_spread_ratio']}×")],
                numbers=dict(n=n, spread=spread))
    else:
        reasons.append(_reason("treetime_unavailable", tt.get("status") or "未安装"))

    # 到这里已可判断「是否只能报量级」
    pw = rec.get("self_pairwise") or {}
    self_impl = None
    if sc.get("rate") and pw.get("rate"):
        self_impl = max(sc["rate"], pw["rate"]) / min(sc["rate"], pw["rate"])
        if self_impl > float(g.get("max_self_impl_ratio", 2.5)):
            reasons.append(_reason(
                "self_inconsistent",
                f"自建定根法 {sc['rate']:.2e} 与定根无关成对回归 {pw['rate']:.2e} 相差 "
                f"{self_impl:.1f}×，超过 {g.get('max_self_impl_ratio', 2.5)}×；"
                "定根法与拓扑耦合过强，只作体检"))

    impl_ratio = None
    if sc.get("rate") and tt.get("available"):
        med = (tt.get("strict") or {}).get("rate_median")
        if med:
            impl_ratio = max(sc["rate"], med) / min(sc["rate"], med)
            if impl_ratio > float(g["max_impl_ratio"]):
                reasons.append(_reason(
                    "impl_mismatch",
                    f"自建 {sc['rate']:.2e} 与 TreeTime {med:.2e} 相差 {impl_ratio:.1f}×，"
                    f"超过 {g['max_impl_ratio']}×，只作量级参考"))

    if (sc.get("r2") is not None and sc["r2"] < float(g["min_r2_self"])):
        reasons.append(_reason("low_r2", f"自建 R²={sc['r2']:.3f} < {g['min_r2_self']}"))
    if (sc.get("p_perm") is not None and sc["p_perm"] > float(g["max_perm_p"])):
        reasons.append(_reason("weak_signal",
                              f"年份置换 P={sc['p_perm']:.3f} > {g['max_perm_p']}，无时钟信号"))

    width = None
    tci = sc.get("tmrca_ci") or [None, None]
    if tci[0] is not None and tci[1] is not None:
        width = float(tci[1] - tci[0])
        if width > float(g["max_tmrca_ci_width"]):
            reasons.append(_reason(
                "tmrca_imprecise",
                f"tMRCA 区间宽 {width:.1f} 年 > {g['max_tmrca_ci_width']} 年；"
                "速率可报量级，tMRCA 不报"))

    tier = "magnitude_only" if reasons else "reportable"
    numbers = dict(n=n, impl_ratio=impl_ratio, self_impl_ratio=self_impl,
                   tmrca_width=width,
                   drift=(max([v for v in [(tt.get("strict") or {}).get("drift_ratio"),
                                           (tt.get("relaxed") or {}).get("drift_ratio")]
                              if v] or [None])) if tt.get("available") else None,
                   spread=tt.get("spread_ratio"))
    return dict(tier=tier, reasons=reasons, numbers=numbers)


TIER_TEXT = {
    "reportable": "可报：给点估计与区间",
    "magnitude_only": "只报量级：可写 10^-3 量级与相对关系，不写点估计与 tMRCA",
    "insufficient": "判别力不足：正文写「本期不估计」并注明阻断项",
    "not_applicable": "不进入分析：样本量或时间轴不支持",
}


def statement(tier, fragment_label, rate=None, tmrca=None):
    """给正文用的标准话术，避免各处手写不一致。"""
    if tier == "reportable":
        return (f"{fragment_label}：替代速率 {rate:.2e} 次/位点/年，"
                f"tMRCA 约 {tmrca:.1f}（两实现一致、自身收敛）")
    if tier == "magnitude_only":
        return (f"{fragment_label}：速率在 10^-3 次/位点/年量级，"
                "仅供量级参考，不报点估计与 tMRCA")
    if tier == "insufficient":
        return f"{fragment_label}：本期判别力不足，不估计速率与 tMRCA"
    return f"{fragment_label}：样本量或时间轴不支持，不进入分析"


if __name__ == "__main__":
    import json
    cfg = dict(gate=dict(min_n=30, max_self_drift_ratio=1.3, max_clock_spread_ratio=2.0,
                         max_impl_ratio=3.0, min_r2_self=0.2, max_perm_p=0.05,
                         max_tmrca_ci_width=20.0))
    demo = dict(n=212, readiness=dict(hard_fail=["ml_topology", "date_precision"]),
                self=dict(has_solution=True, rate=3.53e-3, r2=0.074, p_perm=0.001,
                          tmrca=2016.3, tmrca_ci=[2008.9, 2018.9]),
                tt=dict(available=True, strict=dict(rate_median=5.2e-4, drift_ratio=2.3),
                        relaxed=dict(rate_median=3.1e-4, drift_ratio=2.0),
                        spread_ratio=1.7),
                neg_branch_frac=0.113)
    print(json.dumps(decide(demo, cfg), ensure_ascii=False, indent=1))
