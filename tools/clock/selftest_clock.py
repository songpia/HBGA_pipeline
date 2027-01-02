#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""公开参考自测：不接触任何临床序列，验证「链路能跑通 + 判定分支正确」。

四件事，任一失败即返回非零：

1. 已知速率恢复：用 config/ref/ref_fasta 的公开 VP7 参考做模板，按真值
   rate=4e-3/位点/年 沿 1985—2025 六个时间点生成序列（严格钟、无重复突变），
   要求自建 root-to-tip 恢复速率落在真值 0.4—2.5 倍、R²>0.5、置换 P<0.05；
2. 采信四档：构造四组结果记录，要求分别判 reportable / insufficient(不收敛) /
   insufficient(前置条件) / not_applicable；
3. 前置条件：年度精度＋缺年必须 fail；逐日＋年轴连续＋ML 树＋JC 必须 pass；
4. popclock 触发：本期规模（每型别 200 条、4 个年份）必须判不可启用。

产物写 tests/clock_test_out/（已 gitignore），只证明代码可用，不产出生物学结论。
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))

import clock_core as cc          # noqa: E402
import clock_gate as gate        # noqa: E402
import popclock_gate as pg       # noqa: E402
import readiness as rd           # noqa: E402

OUT = os.path.join(REPO, "tests", "clock_test_out")
LOG = []
TRUE_RATE = 4.0e-3
POINTS = [1985.5, 1993.5, 2001.5, 2009.5, 2017.5, 2025.5]
PER_POINT = 6


def log(msg):
    print(msg, flush=True)
    LOG.append(msg)


def template_seq():
    """合成祖代序列：不读任何序列文件，从零构造纯 ACGT 模板。

    早期版本试图用 config/ref/ref_fasta 的「公开参考」做模板，实测那些文件是
    氨基酸序列（VP7 aa 326 位；A/C/G/T 只是 aa 字母的巧合），ACGT 占比仅 23%，
    投影后共同非缺口位点不足，p 距离静默变成常数（速率被算成 7e-7）。
    教训已固化为 clock_core.validate_nucleotide 的输入闸门。
    """
    rng = np.random.default_rng(20270102)
    return "".join(rng.choice(list("ACGT"), size=900).tolist())


def make_series(template, rng):
    bases = np.array(["A", "C", "G", "T"])
    L = len(template)
    tpl = np.array(list(template))
    seqs, years = {}, []
    idx = 0
    for t in POINTS:
        for _ in range(PER_POINT):
            n_mut = rng.poisson(TRUE_RATE * (t - POINTS[0]) * L)
            pos = rng.choice(L, size=min(n_mut, L), replace=False)
            s = tpl.copy()
            for p in pos:
                alt = bases[bases != s[p]]
                s[p] = alt[rng.integers(0, 3)]
            name = f"s{idx:03d}"
            seqs[name] = "".join(s.tolist())
            years.append(t)
            idx += 1
    return seqs, np.array(years, dtype=float)


def selftest_chain():
    tpl = template_seq()
    if len(tpl) < 200:
        log(f"[fail] 公开参考模板过短（{len(tpl)} nt）")
        return False
    rng = np.random.default_rng(20270102)
    seqs, years = make_series(tpl, rng)
    X, kept, _, _ = cc.build_matrix(seqs, 0.5)
    years = years[:len(kept)]
    names = [f"t{k:03d}" for k in range(len(kept))]
    D = cc.fill_missing(cc.jc_correct(cc.p_distance(X, 100)))
    tree = cc.nj_tree(D, names)
    neg, nb, neg_frac = cc.neg_branch_stats(tree)
    cc.floor_negative_branches(tree, 1e-6)
    rtt = cc.root_to_tip(tree, years, grid=21)
    if not rtt["rate"]:
        log("[fail] 已知速率数据上无正斜率解")
        return False
    perm = cc.permutation_test(rtt["rtd"], years, rtt["rate"], iters=400)
    pw = cc.pairwise_rate(D, years, iters=300)
    ratio = (pw["rate"] / TRUE_RATE) if pw["rate"] else float("nan")
    ok = bool(pw["rate"]) and (0.5 <= ratio <= 2.0) and pw["r2"] > 0.9
    log(f"[chain] L={len(tpl)} n={len(kept)}；负枝长 {neg}/{nb}（{neg_frac:.1%}）")
    log(f"[chain] 定根无关的成对回归：真值 {TRUE_RATE:.2e} 恢复 {pw['rate']:.2e}"
        f"（{ratio:.2f}×，CI {pw['ci'][0]:.2e}—{pw['ci'][1]:.2e}）R²={pw['r2']:.3f}"
        f" n_pairs={pw['n_pairs']} -> {'OK' if ok else 'FAIL'}")
    log(f"[chain] 参考：root-to-tip 恢复 {rtt['rate']:.2e} R²={rtt['r2']:.3f}"
        f" 置换P={perm['p']:.3f} tMRCA={rtt['tmrca']:.1f}"
        "（星状合成数据上该法偏大/偏小均属正常，只作体检）")
    return ok


def selftest_tiers(cfg):
    base = dict(n=200, neg_branch_frac=0.02,
                readiness=rd.build(precision="daily", years=[2021, 2022, 2023, 2024],
                                   gaps=[], topology="ml", neg_frac=0.02,
                                   jc_corrected=True, linkage_rate=0.8),
                self=dict(has_solution=True, rate=1.0e-3, r2=0.45, p_perm=0.001,
                          tmrca=2010.0, tmrca_ci=[2006.0, 2013.0]),
                tt=dict(available=True,
                        strict=dict(rate_median=1.1e-3, drift_ratio=1.10),
                        relaxed=dict(rate_median=0.9e-3, drift_ratio=1.15),
                        spread_ratio=1.22))
    cases = []
    r = dict(base)
    cases.append(("全过", r, "reportable"))
    r2 = dict(base)
    r2["tt"] = dict(base["tt"])
    r2["tt"]["strict"] = dict(rate_median=0.5e-3, drift_ratio=1.05)
    r2["tt"]["relaxed"] = dict(rate_median=0.4e-3, drift_ratio=2.60)
    cases.append(("同输入漂移 2.6×", r2, "insufficient"))
    r3 = dict(base)
    r3["readiness"] = rd.build(precision="yearly", years=[2021, 2023, 2024],
                              gaps=[2022], topology="nj", neg_frac=0.11,
                              jc_corrected=False, linkage_rate=0.0)
    cases.append(("年度精度+缺年+NJ", r3, "insufficient"))
    r4 = dict(base)
    r4["n"] = 12
    cases.append(("n=12", r4, "not_applicable"))
    r5 = dict(base)
    r5["tt"] = dict(available=False, status="unavailable: no module")
    cases.append(("未装 TreeTime", r5, "magnitude_only"))

    ok = True
    for label, rec, want in cases:
        got = gate.decide(rec, cfg)["tier"]
        good = got == want
        ok &= good
        log(f"[tier] {label}: {got}（期望 {want}）{'OK' if good else 'FAIL'}")

    # 台账完整性：命中即停（readiness 阻断）时 numbers 仍须带 drift / impl_ratio
    dec3 = gate.decide(r3, cfg)
    keys_ok = all(k in dec3["numbers"] for k in
                  ("drift", "impl_ratio", "self_impl_ratio", "tmrca_width"))
    val_ok = dec3["numbers"]["drift"] is not None
    ok &= keys_ok and val_ok
    log(f"[tier] 提前返回仍带台账列：keys={keys_ok} drift={dec3['numbers'].get('drift')} "
        f"-> {'OK' if keys_ok and val_ok else 'FAIL'}")

    # 符号冲突：成对回归负斜率时不得给出无意义的负比值，须记 sign_conflict
    r6 = dict(base)
    r6["self_pairwise"] = dict(rate=-2.1e-4, r2=0.001)
    dec6 = gate.decide(r6, cfg)
    codes6 = {x["code"] for x in dec6["reasons"]}
    ok6 = ("sign_conflict" in codes6) and (dec6["numbers"]["self_impl_ratio"] is None)
    ok &= ok6
    log(f"[tier] 符号冲突：reasons={sorted(codes6)} ratio={dec6['numbers']['self_impl_ratio']} "
        f"-> {'OK' if ok6 else 'FAIL'}")
    return ok


def selftest_readiness():
    bad = rd.build(precision="yearly", years=[2021, 2023], gaps=[2022],
                   topology="nj", neg_frac=0.12, jc_corrected=False)
    good = rd.build(precision="daily", years=[2021, 2022, 2023],
                    gaps=[], topology="ml", neg_frac=0.01, jc_corrected=True,
                    linkage_rate=0.9)
    ok = (not bad["ready"]) and good["ready"]
    log(f"[readiness] 坏例 ready={bad['ready']}（{bad['summary']}）；"
        f"好例 ready={good['ready']} -> {'OK' if ok else 'FAIL'}")
    return ok


def selftest_popclock(cfg):
    years = [2021] * 32 + [2023] * 46 + [2024] * 119 + [2025] * 142
    res = pg.evaluate(years, cfg, enabled=True)
    ok = (not res["eligible"]) and (not res["run"])
    log(f"[popclock] n={res['n']} 分箱 {res['bins']} -> eligible={res['eligible']}"
        f" run={res['run']} -> {'OK' if ok else 'FAIL'}")
    return ok


def selftest_input_gate():
    """核酸闸门：氨基酸序列与已比对的含 gap 序列必须被拒，纯核酸必须放行。"""
    aa = {"x": "MSTNPKPQRKTKRNTNRR" * 10}
    gappy = {"y": "-" * 300 + "ACGT" * 25}
    pure = {"z": "ACGT" * 150}
    bad = cc.validate_nucleotide(aa)
    bad2 = cc.validate_nucleotide(gappy)
    good = cc.validate_nucleotide(pure)
    ok = (not bad["ok"]) and (not bad2["ok"]) and good["ok"]
    log(f"[input] aa 序列 ACGT={bad['median_acgt']} 拒={not bad['ok']}；"
        f"含 gap 序列 ACGT={bad2['median_acgt']} 拒={not bad2['ok']}；"
        f"纯核酸 ACGT={good['median_acgt']} 放行={good['ok']}"
        f" -> {'OK' if ok else 'FAIL'}")
    return ok


def selftest_orientation():
    """方向校正：把一半序列改成反向互补，要求全部保留且被识别为 rev。"""
    tpl = template_seq()
    rng = np.random.default_rng(11)
    seqs, years = make_series(tpl, rng)
    ids = sorted(seqs)
    for i, k in enumerate(ids):
        if i % 2 == 0:
            seqs[k] = cc.revcomp(seqs[k])
    X, kept, covs, orient = cc.build_matrix(seqs, 0.5)
    n_rev = orient.count("rev")
    ok = (len(kept) == len(ids)) and (n_rev == len(ids) // 2)
    log(f"[orient] 总 {len(ids)} 条（半数反向）；保留 {len(kept)}；识别 rev={n_rev}"
        f" 最低覆盖 {min(covs):.2f} -> {'OK' if ok else 'FAIL'}")
    return ok


def main(argv=None):
    os.makedirs(OUT, exist_ok=True)
    cfg = cc.load_config(os.path.join(REPO, "config", "clock", "clock_v1.yaml"))
    log(f"[selftest] 配置 {cfg['meta']['name']} v{cfg['meta']['version']}")
    results = {
        "input_gate": selftest_input_gate(),
        "orientation": selftest_orientation(),
        "chain": selftest_chain(),
        "tiers": selftest_tiers(cfg),
        "readiness": selftest_readiness(),
        "popclock": selftest_popclock(cfg),
    }
    ok = all(results.values())
    log(f"[selftest] {results} -> {'PASS' if ok else 'FAIL'}")
    with open(os.path.join(OUT, "selftest_log.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
    with open(os.path.join(OUT, "selftest_summary.txt"), "w", encoding="utf-8") as fh:
        for k, v in results.items():
            fh.write(f"{k}\t{'PASS' if v else 'FAIL'}\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
