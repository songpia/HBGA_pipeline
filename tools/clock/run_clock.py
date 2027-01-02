#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""M10-clock / M11-popclock 统一入口：体检 + 外部复算 + 采信判定 + 台账。

用法
  # 全量（读 config 里 enabled 的片段，数据目录用环境变量）
  set CLOCK_DATA_DIR=D:\\path\\to\\seq_and_typing
  python tools/clock/run_clock.py

  # 指定片段与输出目录
  python tools/clock/run_clock.py --fragments VP4_P8,VP7_G8 --out output/clock/r1

  # 只跑门控（不建树不算数，用已有 report.json 复核）
  python tools/clock/run_clock.py --recheck output/clock/r1/report.json

  # 公开参考自测（不碰临床数据）
  python tools/clock/run_clock.py --selftest

输出（--out，默认 output/clock/<时间戳>）
  report.json     每片段完整结果（体检、TreeTime、readiness、tier、话术）
  ledger.csv      追加一行一片段：tier、速率、漂移、实现比、阻断项
  treetime/<id>.* treetime 输入（fasta/nwk/dates），便于复算

退出码：0 正常；2 有片段判 insufficient 且带 --fail-on-insufficient；3 输入/参数错误。
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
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
import treetime_runner as ttr    # noqa: E402

LETTERS = {0: "A", 1: "C", 2: "G", 3: "T"}


# ── 输入解析 ────────────────────────────────────────────
def resolve_data_path(value, data_dir):
    if not value:
        return None
    return value if os.path.isabs(value) else os.path.join(data_dir or "", value)


def date_precision(values, field):
    """从字段名与取值形态判精度：daily / monthly / yearly。"""
    v = [str(x) for x in values if str(x) not in ("", "nan", "None")]
    if not v:
        return "yearly"
    has_day = any(len(x) >= 10 and x[4] in "-/" and x[7] in "-/" for x in v)
    has_month = any(len(x) in (7, 6) and x[4] in "-/" for x in v)
    if has_day or "日" in field or "date" in field.lower():
        return "daily"
    if has_month:
        return "monthly"
    return "yearly"


def decimal_year(value, precision):
    """把采样时间转成十进制年。仅年度时取 year+0.5（中点），与报告口径一致。"""
    s = str(value).strip()
    if precision == "yearly" or len(s) == 4:
        try:
            return float(int(float(s))) + 0.5
        except Exception:
            return float("nan")
    s2 = s.replace("/", "-")
    try:
        d = dt.date.fromisoformat(s2[:10]) if len(s2) >= 10 else None
        if d is None:
            return float(int(s2[:4])) + 0.5
        return d.year + (d.timetuple().tm_yday - 0.5) / 366.0
    except Exception:
        return float(int(s2[:4])) + 0.5


def load_fragment(frag, data_dir, fasta_override=None):
    import pandas as pd
    from Bio import SeqIO
    fa = fasta_override or resolve_data_path(frag["fasta"], data_dir)
    dpath = resolve_data_path(frag["dates_csv"], data_dir)
    if not fa or not os.path.exists(fa):
        raise FileNotFoundError(f"fasta 不存在：{fa}")
    if not dpath or not os.path.exists(dpath):
        raise FileNotFoundError(f"分型明细不存在：{dpath}")
    lo, hi = frag["length_range"]
    seqs = {}
    for rec in SeqIO.parse(fa, "fasta"):
        sid = rec.description.split("|")[0].strip()
        s = str(rec.seq).upper()
        if lo <= len(s) <= hi:
            seqs[sid] = s
    d = pd.read_csv(dpath, dtype=str)
    tf = frag["taxon_field"]
    if tf not in d.columns:
        raise KeyError(f"{dpath} 缺字段 {tf}；现有 {list(d.columns)}")
    d = d[d[tf].isin(seqs)].copy()
    cf = frag.get("confidence_field")
    if cf and cf in d.columns:
        d = d[d[cf].isin(frag.get("keep_confidence") or [])]
    sf = frag.get("strata_field")
    strata = frag.get("strata") or []
    if sf and sf in d.columns and strata:
        d = d[d[sf].isin(strata)]
    d["seq"] = d[tf].map(seqs)
    return d.reset_index(drop=True), dpath


def run_one(frag, cfg, data_dir, out_dir, repeats, linkage_rate=None, fasta_override=None):
    import pandas as pd
    rec = dict(fragment=frag["id"], label=frag.get("label", frag["id"]))
    d, dpath = load_fragment(frag, data_dir, fasta_override)
    if len(d) < 3:
        return dict(**rec, n=int(len(d)), tier="not_applicable",
                    statement=gate.statement("not_applicable", rec["label"]),
                    reasons=[dict(code="empty", detail="过滤后无可用序列")])
    prec = date_precision(d[frag["date_field"]].tolist(), frag["date_field"])
    years_int = []
    for v in d[frag["date_field"]].tolist():
        y = decimal_year(v, prec)
        years_int.append(int(np.floor(y)) if np.isfinite(y) else None)
    d["numdate"] = [decimal_year(v, prec) for v in d[frag["date_field"]].tolist()]
    d = d[np.isfinite(d["numdate"])].reset_index(drop=True)
    years = d["numdate"].values.astype(float)

    seqs = {sid: s for sid, s in zip(d[frag["taxon_field"]], d["seq"])}
    X, kept, covs, orient = cc.build_matrix(seqs, float(frag.get("min_coverage", 0.5)))
    d = d[d[frag["taxon_field"]].isin(kept)].reset_index(drop=True)
    years = d["numdate"].values.astype(float)
    n = len(kept)
    rec["n"] = int(n)
    rec["kept_n"] = n
    rec["revcomp_n"] = int(orient.count("rev"))
    rec["cov_fail_n"] = int(sum(1 for c in covs if c < float(frag.get("min_coverage", 0.5))))
    rec["site_length"] = int(X.shape[1])
    rec["years"] = sorted({int(np.floor(y)) for y in years})
    rec["year_gaps"] = cc.year_gaps(years)

    names = [f"t{k:03d}" for k in range(n)]
    P = cc.p_distance(X, int(frag.get("min_shared_sites", 300)))
    sat = int(np.nansum(P >= 0.75))
    tot = int(np.isfinite(P).sum() - n) // 2 if n > 1 else 1
    D = cc.fill_missing(cc.jc_correct(P))
    tree = cc.nj_tree(D, names)
    neg, nb, neg_frac = cc.neg_branch_stats(tree)
    cc.floor_negative_branches(tree, float(cfg["topology"]["nj_newick_zero_floor"]))
    rec["neg_branch"] = dict(count=neg, total=nb, frac=round(neg_frac, 4))

    tt_dir = os.path.join(out_dir, "treetime")
    os.makedirs(tt_dir, exist_ok=True)
    nwk = os.path.join(tt_dir, f"{frag['id']}.nwk")
    fa_out = os.path.join(tt_dir, f"{frag['id']}.fasta")
    cc.write_newick(tree, nwk)
    with open(fa_out, "w", encoding="utf-8") as fh:
        for k in range(n):
            s = "".join(LETTERS.get(int(v), "N") if v >= 0 else "-" for v in X[k])
            fh.write(f">{names[k]}\n{s}\n")
    dates = {names[k]: float(years[k]) for k in range(n)}

    # 自建体检（不进结论）
    rtt = cc.root_to_tip(tree, years, grid=21, require_positive=True)
    selfrec = dict(has_solution=bool(rtt["rate"]), rate=rtt["rate"], r2=rtt["r2"],
                   tmrca=rtt["tmrca"], rate_ci=[None, None], tmrca_ci=[None, None],
                   p_perm=None, root_edge=rtt["root_edge"])
    if rtt["rate"]:
        perm = cc.permutation_test(rtt["rtd"], years, rtt["rate"], iters=1000)
        bs = cc.bootstrap_rate(rtt["rtd"], years, iters=500)
        selfrec.update(p_perm=perm["p"], rate_ci=bs["rate_ci"], tmrca_ci=bs["tmrca_ci"],
                       n_boot_ok=bs["n_ok"], n_boot_neg=bs["n_neg"])
    rec["self"] = selfrec
    rec["self_pairwise"] = cc.pairwise_rate(D, years, iters=500)

    # 外部复算
    tcfg = cfg.get("treetime") or {}
    tt = ttr.run(nwk, fa_out, dates, repeats=repeats,
                 relaxed_slack=float(tcfg.get("relaxed_slack", 1.0)),
                 relaxed_coupling=float(tcfg.get("relaxed_coupling", 0.5)),
                 seed=20270102,
                 extra_sys_paths=[os.environ.get("CLOCK_TREETIME_LIB", "")])
    tt.pop("strict_runs", None)
    tt.pop("relaxed_runs", None)
    rec["tt"] = tt

    # 前置条件
    topology = "ml" if os.path.exists(nwk.replace(".nwk", ".iqtree")) else "nj"
    rec["topology_source"] = topology
    rec["readiness"] = rd.build(
        precision=prec, years=rec["years"], gaps=rec["year_gaps"],
        topology=topology, neg_frac=neg_frac, jc_corrected=True,
        saturation_pairs=sat, total_pairs=max(1, tot), linkage_rate=linkage_rate,
        max_neg_frac=float(cfg["gate"]["max_neg_branch_frac"]))
    rec["date_precision"] = prec

    dec = gate.decide(rec, cfg)
    rec.update(tier=dec["tier"], tier_text=gate.TIER_TEXT[dec["tier"]],
               reasons=dec["reasons"], gate_numbers=dec["numbers"])
    rec["statement"] = gate.statement(dec["tier"], rec["label"],
                                      rec["self"].get("rate"), rec["self"].get("tmrca"))
    rec["popclock"] = pg.evaluate(d["numdate"].tolist(), cfg)
    rec["inputs"] = dict(fasta=fa_out, newick=nwk, dates_csv=dpath)
    return rec


# ── 台账 ────────────────────────────────────────────────
LEDGER_COLS = ["run_at", "fragment", "n", "tier", "rate_self", "r2_self", "p_perm",
               "tmrca_self", "tt_strict_rate", "tt_drift", "impl_ratio",
               "neg_branch_frac", "date_precision", "topology", "readiness",
               "popclock", "reasons"]


def append_ledger(path, recs):
    new = not os.path.exists(path)
    with open(path, "a", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=LEDGER_COLS)
        if new:
            w.writeheader()
        for r in recs:
            tt = r.get("tt") or {}
            w.writerow(dict(
                run_at=dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
                fragment=r.get("fragment"), n=r.get("n"), tier=r.get("tier"),
                rate_self=_fmt(r.get("self", {}).get("rate")),
                r2_self=_fmt(r.get("self", {}).get("r2"), 3),
                p_perm=_fmt(r.get("self", {}).get("p_perm"), 3),
                tmrca_self=_fmt(r.get("self", {}).get("tmrca"), 1),
                tt_strict_rate=_fmt((tt.get("strict") or {}).get("rate_median")),
                tt_drift=_fmt(r.get("gate_numbers", {}).get("drift"), 2),
                impl_ratio=_fmt(r.get("gate_numbers", {}).get("impl_ratio"), 1),
                neg_branch_frac=_fmt((r.get("neg_branch") or {}).get("frac"), 3),
                date_precision=r.get("date_precision"), topology=r.get("topology_source"),
                readiness=(r.get("readiness") or {}).get("summary"),
                popclock=(r.get("popclock") or {}).get("verdict"),
                reasons=";".join(x["code"] for x in (r.get("reasons") or []))))


def _fmt(v, nd=3):
    if v is None:
        return ""
    try:
        if abs(float(v)) < 1e-2:
            return f"{float(v):.3e}"
        return f"{float(v):.{nd}f}"
    except Exception:
        return str(v)


# ── 主流程 ──────────────────────────────────────────────
def main(argv=None):
    ap = argparse.ArgumentParser(description="M10-clock / M11-popclock")
    ap.add_argument("--config", default=os.path.join(REPO, "config", "clock", "clock_v1.yaml"))
    ap.add_argument("--data-dir", default=os.environ.get("CLOCK_DATA_DIR", ""))
    ap.add_argument("--fasta-dir", default="", help="覆盖 config 中 fasta 所在目录")
    ap.add_argument("--fragments", default="", help="逗号分隔的片段 id；缺省跑 config 里 enabled 的")
    ap.add_argument("--out", default="")
    ap.add_argument("--repeats", type=int, default=0, help="TreeTime 重复次数；缺省取 config")
    ap.add_argument("--linkage-rate", type=float, default=None)
    ap.add_argument("--fail-on-insufficient", action="store_true")
    ap.add_argument("--recheck", default="", help="对已有 report.json 重跑判定，不重新计算")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)

    if args.selftest:
        import selftest_clock
        return selftest_clock.main([])

    cfg = cc.load_config(args.config)
    g = cfg["gate"]
    repeats = args.repeats or int(g["repeat_runs"])

    if args.recheck:
        import json
        with open(args.recheck, "r", encoding="utf-8") as fh:
            rep = json.load(fh)
        changed = 0
        for r in rep.get("fragments", []):
            new = gate.decide(r, cfg)
            if new["tier"] != r.get("tier"):
                r["tier"], r["tier_text"] = new["tier"], gate.TIER_TEXT[new["tier"]]
                r["reasons"] = new["reasons"]
                r["statement"] = gate.statement(new["tier"], r.get("label"),
                                                (r.get("self") or {}).get("rate"),
                                                (r.get("self") or {}).get("tmrca"))
                changed += 1
        cc.save_json(rep, args.recheck)
        print(f"[clock] 复核完成，tier 变更 {changed} 条 -> {args.recheck}")
        return 0

    frags = [f for f in cfg["fragments"] if f.get("enabled", True)]
    if args.fragments:
        want = {x.strip() for x in args.fragments.split(",") if x.strip()}
        frags = [f for f in cfg["fragments"] if f["id"] in want]
    if not frags:
        print("[clock] 没有可跑片段：检查 config 的 enabled 或 --fragments", file=sys.stderr)
        return 3

    stamp = dt.datetime.now().strftime("%Y%m%d_%H%M")
    out_dir = args.out or os.path.join(REPO, cfg["output"]["dir"], stamp)
    os.makedirs(out_dir, exist_ok=True)

    recs = []
    for frag in frags:
        ov = None
        if args.fasta_dir:
            ov = os.path.join(args.fasta_dir, os.path.basename(frag["fasta"]))
        try:
            r = run_one(frag, cfg, args.data_dir, out_dir, repeats,
                        linkage_rate=args.linkage_rate, fasta_override=ov)
        except (FileNotFoundError, KeyError, ValueError) as exc:
            print(f"[clock] {frag['id']} 跳过：{exc}", file=sys.stderr)
            continue
        recs.append(r)
        print(f"[clock] {r['fragment']} n={r.get('n')} tier={r.get('tier')} "
              f"rate={_fmt((r.get('self') or {}).get('rate'))} "
              f"drift={_fmt((r.get('gate_numbers') or {}).get('drift'), 2)} "
              f"-> {r.get('statement')}", flush=True)

    if not recs:
        print("[clock] 全部片段因输入缺失跳过", file=sys.stderr)
        return 3

    rep = dict(config=os.path.relpath(args.config, REPO),
               generated=dt.datetime.now().isoformat(timespec="seconds"),
               data_dir=args.data_dir, repeats=repeats, fragments=recs)
    cc.save_json(rep, os.path.join(out_dir, "report.json"))
    if cfg["output"].get("write_ledger", True):
        append_ledger(os.path.join(out_dir, "ledger.csv"), recs)
        append_ledger(os.path.join(REPO, cfg["output"]["dir"], "ledger.csv"), recs)
    print(f"[clock] 报告 {os.path.join(out_dir, 'report.json')}")

    bad = [r["fragment"] for r in recs if r["tier"] == "insufficient"]
    if args.fail_on_insufficient and bad:
        print("[clock] 以下片段判别力不足：" + "、".join(bad), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
