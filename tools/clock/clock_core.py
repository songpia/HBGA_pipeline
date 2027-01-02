#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""分子钟核心算法（无 IO 副作用，除显式的 newick / dates 写出）。

设计原则（对应报告附录 C 的四条归因）：
1. 距离与拓扑分离：p 距离只算一次，经 JC 校正后供邻接法建树；
2. 定根不猜：TempEst 式 best-fitting root，在每条枝上枚举 21 个候选根，
   取 R² 最大且斜率 > 0 的解（无正斜率解即「严格时钟不成立」，返回 None）；
3. 不确定性两轴分开：年份置换检验（判时钟是否存在）与 bootstrap（判速率精度）；
4. 负枝长不静默：统计占比，写 newick 前统一抬到 floor，占比随结果一起出。

本模块产出的速率**只作体检与量级**，能否采信由 clock_gate 判定。
"""
from __future__ import annotations

import json
import os

import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

ENC = {"A": 0, "C": 1, "G": 2, "T": 3}
FLOOR = 1.0e-6


def load_config(path):
    import yaml
    with open(path, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def acgt_fraction(seq):
    if not seq:
        return 0.0
    return sum(1 for c in seq if c in "ACGT") / len(seq)


def validate_nucleotide(seqs, min_acgt=0.85):
    """输入必须是核酸。氨基酸序列（A/C/G/T 只是 aa 字母的巧合）或大面积缺口的
    比对文件会让 p 距离静默变成常数——本期实测踩过，故前置拦截而不是事后发现。

    返回 dict(ok, n_bad, bad:[(id, acgt_fraction)], median_acgt)。
    """
    fr = [(sid, acgt_fraction(s)) for sid, s in seqs.items()]
    bad = [(sid, round(f, 3)) for sid, f in fr if f < min_acgt]
    med = float(np.median([f for _, f in fr])) if fr else 0.0
    return dict(ok=not bad, n_bad=len(bad), bad=bad[:5],
                median_acgt=round(med, 3), min_acgt=min_acgt,
                hint=("" if not bad else
                      "疑似氨基酸序列或已比对序列（含大量 gap/N）；"
                      "请传入原始核酸 fasta，或先去 gap 再做投影"))


def read_fasta(path):
    out = {}
    for rec in SeqIO.parse(path, "fasta"):
        sid = rec.description.split("|")[0].strip()
        out[sid] = str(rec.seq).upper()
    return out


def make_aligner():
    al = PairwiseAligner()
    al.mode = "global"
    al.match_score = 2
    al.mismatch_score = -3
    al.open_gap_score = -6
    al.extend_gap_score = -1
    al.target_end_gap_score = 0.0
    al.query_end_gap_score = 0.0
    return al


def encode(s):
    return np.array([ENC.get(c, -1) for c in s], dtype=np.int8)


def project(template, seq, aligner=None):
    """把 seq 全局比对到 template 上，返回 (编码向量, 覆盖长度)。缺口记 -1。"""
    al = aligner or make_aligner()
    arr = np.full(len(template), -1, dtype=np.int8)
    try:
        aln = al.align(template, seq)[0]
    except Exception:
        return arr, 0
    co = np.array(aln.coordinates)
    trow, qrow = co[0], co[1]
    cov = 0
    for k in range(len(trow) - 1):
        t0, t1 = int(trow[k]), int(trow[k + 1])
        q0, q1 = int(qrow[k]), int(qrow[k + 1])
        if t1 <= t0 or q1 <= q0 or t1 - t0 != q1 - q0:
            continue
        arr[t0:t1] = encode(seq[q0:q1])
        cov += t1 - t0
    return arr, cov


COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def build_matrix(seqs, min_coverage=0.5, aligner=None, auto_revcomp=True):
    """以最长序列为模板对齐，返回 (X, kept_ids, coverage_list, orientations)。

    必须做方向校正：监测库里的 VP7/VP4 片段正反两向测序都真实存在。
    实测 VP7 G9 146 条中有 23 条、G8 111 条中有 15 条是反向链，正向投影覆盖为 0；
    这些序列若按正向进入距离矩阵，只会被 fill_missing 填成中位数，把距离矩阵
    静默污染（这是本期「速率差 5—75 倍」的来源之一，不只是日期精度问题）。
    做法：逐条取覆盖更大的方向；若过半序列都需要反向，则判定模板本身反了，
    整体翻转一次。
    """
    al = aligner or make_aligner()
    ids = sorted(seqs, key=lambda k: -len(seqs[k]))
    template = seqs[ids[0]]

    def orient_pass(tpl, flip_template=False):
        tpl_use = revcomp(tpl) if flip_template else tpl
        X = np.zeros((len(ids), len(tpl_use)), dtype=np.int8)
        covs, orient = [], []
        for i, sid in enumerate(ids):
            f, cf = project(tpl_use, seqs[sid], al)
            if auto_revcomp:
                r, cr = project(tpl_use, revcomp(seqs[sid]), al)
                if cr > cf:
                    X[i], covs_now = r, cr
                    orient.append("rev")
                else:
                    X[i], covs_now = f, cf
                    orient.append("fwd")
            else:
                X[i], covs_now = f, cf
                orient.append("fwd")
            covs.append(covs_now / max(1, len(tpl_use)))
        return X, covs, orient

    X, covs, orient = orient_pass(template)
    if auto_revcomp and orient and orient.count("rev") > len(orient) / 2:
        X, covs, orient = orient_pass(template, flip_template=True)
        orient = ["rev" if o == "fwd" else "fwd" for o in orient]
    keep = np.array([c >= min_coverage for c in covs])
    return (X[keep], [sid for sid, k in zip(ids, keep) if k],
            [round(c, 3) for c in covs], [o for o, k in zip(orient, keep) if k])


def p_distance(X, min_shared=300):
    """成对 p 距离：分母为共同非缺口位点。无足够共享位点记 NaN。"""
    V = (X >= 0).astype(np.float32)
    shared = V @ V.T
    Xc = np.where(X >= 0, X, 0)
    eq = np.zeros(shared.shape, dtype=np.float32)
    for k in range(4):
        A = (Xc == k).astype(np.float32) * V
        eq += A @ A.T
    with np.errstate(invalid="ignore", divide="ignore"):
        P = (shared - eq) / shared
    P[shared < min_shared] = np.nan
    np.fill_diagonal(P, 0.0)
    return P


def jc_correct(P):
    """Jukes-Cantor 校正：d = -3/4 ln(1 - 4/3 p)。p≥0.75 处饱和，置 NaN。"""
    Q = P.astype(np.float64).copy()
    with np.errstate(invalid="ignore", divide="ignore"):
        np.fill_diagonal(Q, 0.0)
        Q = np.where(Q < 0.75, -0.75 * np.log(np.clip(1.0 - 4.0 / 3.0 * Q, 1e-9, None)), np.nan)
    np.fill_diagonal(Q, 0.0)
    return Q


def fill_missing(D):
    Q = D.copy()
    med = np.nanmedian(Q, axis=1)
    med = np.where(np.isnan(med), 1.0e-3, med)
    idx = np.where(np.isnan(Q))
    Q[idx] = med[idx[0]]
    np.fill_diagonal(Q, 0.0)
    return Q


def nj_tree(D, names):
    n = len(names)
    dm = DistanceMatrix(names, [[float(D[i, j]) for j in range(i + 1)] for i in range(n)])
    return DistanceTreeConstructor().nj(dm)


def neg_branch_stats(tree):
    lens = [c.branch_length or 0.0 for c in tree.find_clades()]
    neg = [L for L in lens if L < 0]
    return len(neg), len(lens), (len(neg) / len(lens) if lens else 0.0)


def floor_negative_branches(tree, floor=FLOOR):
    n = 0
    for c in tree.find_clades():
        if c.branch_length is not None and c.branch_length < floor:
            c.branch_length = floor
            n += 1
    return n


def fit_r2(x, y):
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef
    ss_res = float(((y - pred) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return r2, coef


def root_to_tip(tree, years, grid=21, require_positive=True):
    """TempEst 式定根：枚举每条枝上 grid 个位置，取 R² 最大且斜率 > 0 的解。

    返回 dict(r2, rate, intercept, tmrca, root_edge, f, rtd)；无正斜率解时 rate=None。
    """
    tips = tree.get_terminals()
    dist = {}
    for node in tree.find_clades():
        dist[id(node)] = np.array([tree.distance(node, t) for t in tips])
    best = None
    for parent in tree.find_clades():
        for child in parent.clades:
            L = child.branch_length or 0.0
            if L <= 0:
                continue
            cside = {id(x) for x in child.get_terminals()}
            on_child = np.array([id(t) in cside for t in tips])
            for f in np.linspace(0.0, 1.0, grid):
                vec = np.where(on_child, dist[id(child)] + (1 - f) * L, dist[id(parent)] + f * L)
                r2, coef = fit_r2(years, vec)
                if require_positive and coef[0] <= 0:
                    continue
                if np.isfinite(r2) and (best is None or r2 > best[0]):
                    best = (r2, coef, vec, float(f), str(parent.name), str(child.name))
    if best is None:
        return dict(r2=None, rate=None, intercept=None, tmrca=None,
                    root_edge=None, f=None, rtd=None)
    r2, coef, vec, f, pn, cn = best
    b, a = float(coef[0]), float(coef[1])
    return dict(r2=float(r2), rate=b, intercept=a, tmrca=(-a / b if b > 0 else None),
                root_edge=[pn, cn], f=round(f, 2), rtd=vec)


def permutation_test(rtd, years, observed_rate, iters=1000, seed=20270102):
    """年份置换：打乱采样年后重估斜率，与观测斜率比较，给双侧 P。"""
    rng = np.random.default_rng(seed)
    null = np.empty(iters)
    for k in range(iters):
        _, coef = fit_r2(rng.permutation(years), rtd)
        null[k] = coef[0]
    p = float((np.abs(null) >= abs(observed_rate)).mean())
    return dict(p=p, null_median=float(np.median(null)), null_sd=float(np.std(null)))


def bootstrap_rate(rtd, years, iters=500, seed=20270103):
    rng = np.random.default_rng(seed)
    rates, tmrca, bad = [], [], 0
    n = len(years)
    for _ in range(iters):
        idx = rng.integers(0, n, n)
        _, coef = fit_r2(years[idx], rtd[idx])
        if coef[0] > 0:
            rates.append(float(coef[0]))
            tmrca.append(float(-coef[1] / coef[0]))
        else:
            bad += 1
    ci = (float(np.percentile(rates, 2.5)), float(np.percentile(rates, 97.5))) if rates else (None, None)
    tci = (float(np.percentile(tmrca, 2.5)), float(np.percentile(tmrca, 97.5))) if tmrca else (None, None)
    return dict(rate_ci=list(ci), tmrca_ci=list(tci), n_ok=len(rates), n_neg=bad)


def pairwise_rate(D, years, iters=500, seed=20270104):
    """定根无关的交叉验证：d_ij = rate*(t_i + t_j) − 2·rate·t_root，斜率即速率。

    root-to-tip 依赖拓扑与定根，星状或噪声较大的树会系统性偏；成对回归只用
    距离与采样年，不受定根影响，两者一致才说明速率不是拓扑假象。
    """
    n = len(years)
    iu = np.triu_indices(n, k=1)
    d = np.asarray(D, dtype=float)[iu]
    x = (years[:, None] + years[None, :])[iu]
    ok = np.isfinite(d) & np.isfinite(x)
    d, x = d[ok], x[ok]
    if d.size < 10:
        return dict(rate=None, ci=[None, None], r2=None, tmrca=None, n_pairs=int(d.size))
    _, coef = fit_r2(x, d)
    rate = float(coef[0])
    tmrca = float(-coef[1] / (2.0 * coef[0])) if coef[0] > 0 else None
    pred = coef[0] * x + coef[1]
    ss = float(((d - pred) ** 2).sum())
    st = float(((d - d.mean()) ** 2).sum())
    r2 = 1.0 - ss / st if st > 0 else float("nan")
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(iters):
        idx = rng.integers(0, d.size, d.size)
        _, c2 = fit_r2(x[idx], d[idx])
        if c2[0] > 0:
            boots.append(float(c2[0]))
    ci = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))] if boots else [None, None]
    return dict(rate=rate, ci=ci, r2=float(r2), tmrca=tmrca, n_pairs=int(d.size),
                n_boot=len(boots))


def write_newick(tree, path):
    from Bio import Phylo
    tree.root.branch_length = None
    Phylo.write(tree, path, "newick")


def year_midpoint(years):
    """年度中点时间轴：year + 0.5。缺日期精度时的唯一可用轴。"""
    return np.array([float(y) + 0.5 for y in years])


def year_gaps(years):
    ys = sorted({int(y) for y in years})
    if len(ys) < 2:
        return []
    return [y for y in range(ys[0], ys[-1] + 1) if y not in ys]


def save_json(obj, path):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=1, default=str)
