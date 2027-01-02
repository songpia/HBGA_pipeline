#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""前置条件检查（readiness checklist）——回答「这份数据能不能出可报的分子钟结论」。

四条硬条件按优先级排列（与报告附录 C 一致），缺任何一条即判 insufficient，
不进入「可报」档，无论速率算出来多漂亮：

  1. date_precision    采样日期需逐日或逐月；仅年度（year+0.5 中点）＝阻断
  2. year_coverage     年轴不得缺年；缺年＝阻断
  3. ml_topology       需 ML 树（IQ-TREE/FastTree/RAxML）；邻接法＝阻断
  4. jc_correction     p 距离需经 JC 校正；未校正＝阻断

taxon_linkage（序列号能否回连个案库）不阻断，只记告警——它影响的是
「按发病日期加权」等增强分析能否做，不影响时钟本身。

每项输出 {item, label, status, hard, detail}；status ∈ pass / fail / warn / na。
"""
from __future__ import annotations

DATE_PATTERNS = {
    "daily": "逐日（YYYY-MM-DD）",
    "monthly": "逐月（YYYY-MM）",
    "yearly": "仅年度（YYYY，取 year+0.5）",
}


def check_date_precision(precision):
    prec = (precision or "yearly").lower()
    ok = prec in ("daily", "monthly")
    return dict(item="date_precision", label="采样日期精度", hard=True,
                status="pass" if ok else "fail",
                detail=f"{DATE_PATTERNS.get(prec, prec)}"
                       + ("" if ok else "；年度中点使时钟回归只剩「年数−1」个自由度"))


def check_year_coverage(years, gaps):
    ok = not gaps
    return dict(item="year_coverage", label="年轴完整性", hard=True,
                status="pass" if ok else "fail",
                detail="年轴连续" if ok else "缺年 " + "、".join(str(g) for g in gaps)
                       + f"（覆盖 {min(years)}—{max(years)}）")


def check_topology(source, neg_frac=0.0, max_neg_frac=0.10):
    src = (source or "nj").lower()
    if src == "ml":
        if neg_frac > max_neg_frac:
            return dict(item="ml_topology", label="拓扑质量", hard=True, status="fail",
                        detail=f"ML 树但负枝长占 {neg_frac:.1%}，超过 {max_neg_frac:.0%}")
        return dict(item="ml_topology", label="拓扑质量", hard=True, status="pass",
                    detail=f"ML 拓扑；负枝长 {neg_frac:.1%}")
    return dict(item="ml_topology", label="拓扑质量", hard=True, status="fail",
                detail=f"{src.upper()} 拓扑（负枝长 {neg_frac:.1%}）；"
                       "邻接法无模型似然，负枝长只能抬到 floor，长枝吸引不可控")


def check_jc(corrected, saturation_pairs=0, total_pairs=1):
    if not corrected:
        return dict(item="jc_correction", label="距离校正", hard=True, status="fail",
                    detail="p 距离未校正；多重打击使远缘对系统性低估")
    frac = saturation_pairs / max(1, total_pairs)
    if frac > 0.05:
        return dict(item="jc_correction", label="距离校正", hard=True, status="fail",
                    detail=f"已做 JC，但 {frac:.1%} 的对已进入饱和区（p≥0.75），"
                           "远缘关系不可用；只允许型内分析")
    return dict(item="jc_correction", label="距离校正", hard=True, status="pass",
                detail=f"JC 已校正；饱和对占 {frac:.1%}")


def check_linkage(rate, min_rate=0.05):
    if rate is None:
        return dict(item="taxon_linkage", label="个案回连", hard=False, status="na",
                    detail="未评估")
    ok = rate >= min_rate
    return dict(item="taxon_linkage", label="个案回连", hard=False,
                status="pass" if ok else "warn",
                detail=f"序列号与个案库回连率 {rate:.1%}"
                       + ("" if ok else "；无法按发病日期加权，只能用年份中点"))


def build(precision="yearly", years=None, gaps=None, topology="nj", neg_frac=0.0,
          jc_corrected=False, saturation_pairs=0, total_pairs=1,
          linkage_rate=None, max_neg_frac=0.10):
    items = [
        check_date_precision(precision),
        check_year_coverage(years or [0], gaps or []),
        check_topology(topology, neg_frac, max_neg_frac),
        check_jc(jc_corrected, saturation_pairs, total_pairs),
        check_linkage(linkage_rate),
    ]
    hard_fail = [i["item"] for i in items if i["hard"] and i["status"] == "fail"]
    return dict(items=items, hard_fail=hard_fail, ready=not hard_fail,
                summary=("前置条件全过" if not hard_fail
                         else "阻断项：" + "、".join(hard_fail)))


if __name__ == "__main__":
    import json
    demo = build(precision="yearly", years=[2021, 2023, 2024, 2025],
                 gaps=[2022], topology="nj", neg_frac=0.113,
                 jc_corrected=False, linkage_rate=0.0)
    print(json.dumps(demo, ensure_ascii=False, indent=1))
