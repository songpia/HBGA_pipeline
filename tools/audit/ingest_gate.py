#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""02_FASTA 入库前闸门（命名筛查 + 序列指纹 + 来源追溯）——回答「这条记录是自有株、还是参考序列」。

为什么要第四列（来源追溯）：k=21 覆盖度 c 只能证明「与某参考高度一致」，证明不了「是参考」。
同基因型参考株与临床序列在保守扩增子区段可以 100% 一致——实测四川两条 628/633 nt 的 VP4 片段
对 OR756347 是精确子串、c=1.0000，但 01_原始序列 里有对应临床记录（24511024-VP4），按 c 单独
判就会误剔。所以定案要把「命中的原始记录本身是不是就叫登录号」一起看。

c 只分档，不定案
  A   c >= --c-copy（默认 0.9999）   逐碱基级命中
  B   0.99 <= c < 0.9999
  C   0.95 <= c < 0.99
  D   0.90 <= c < 0.95
  -   c < 0.90                      自有株

四项标志
  exact_substring   查询是参考的精确子串（同框、端点落在参考内部）
  same_length       |len(查询) - len(参考)| <= 3
  raw_clinical      在 --raw-dir 里能追到来源，且来源 header 不含登录号
  raw_reference     能追到来源，但来源 header 含登录号（连原始归档都被参考污染）

定案
  A 且（无来源 或 来源为参考名） -> 参考误入候选（可剔）
  A 且 来源为临床记录            -> 同谱系（自有株，标注，不剔）
  B/C/D                          -> 同谱系（标注）
  其余                            -> 自有株

用法
  python tools/audit/ingest_gate.py --fasta-dir 02_FASTA --refs 03_参考株 \\
      --raw-dir 01_原始序列 --out gate_report.csv
  python tools/audit/ingest_gate.py --selftest        # 只用仓库自带公开参考

退出码：0 正常；2 检出参考误入候选且加了 --fail-on-copy；3 参数/输入错误。
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import re
import sys

K = 21
# 登录号只认带版本号或下划线前缀两种形态；样本号 S09290 这种不算（避免把自有株当参考）
ACC_PAT = re.compile(r"\b([A-Z]{2,3}_\d{5,6}(?:\.\d+)?|[A-Z]{1,2}\d{5,6}\.\d+)\b")
DESC_PAT = re.compile(r"complete\s+(genome|cds|sequence)|mRNA|segment\s+\d+", re.I)
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path):
    name, buf = None, []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def kmers(seq, k=K):
    seq = seq.upper()
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def coverage(qk, rk):
    return 0.0 if not qk else len(qk & rk) / len(qk)


def load_seqs(patterns):
    out = []
    for pat in patterns:
        paths = []
        for p in glob.glob(pat, recursive=True):
            if os.path.isdir(p):
                for ext in ("*.fasta", "*.fa", "*.fna", "*.FASTA"):
                    paths.extend(sorted(glob.glob(os.path.join(p, "**", ext), recursive=True)))
            else:
                paths.append(p)
        for p in paths:
            out.extend((os.path.basename(p), nm, sq.upper()) for nm, sq in read_fasta(p))
    return out


def band_of(c, c_copy):
    if c >= c_copy:
        return "A"
    if c >= 0.99:
        return "B"
    if c >= 0.95:
        return "C"
    if c >= 0.90:
        return "D"
    return "-"


def decide(band, raw_kind):
    if band != "A":
        return "同谱系" if band in ("B", "C", "D") else "自有株"
    if raw_kind == "clinical":
        return "同谱系"
    return "参考误入候选"


def naming_hit(header):
    m = ACC_PAT.search(header)
    d = DESC_PAT.search(header)
    hit = []
    if m:
        hit.append("accession:" + m.group(1))
    if d:
        hit.append("descriptor:" + d.group(0)[:20])
    return ";".join(hit)


def main(argv=None):
    ap = argparse.ArgumentParser(description="02_FASTA 入库前闸门（含来源追溯）")
    ap.add_argument("--fasta-dir", nargs="+", default=[])
    ap.add_argument("--refs", nargs="+", default=[])
    ap.add_argument("--raw-dir", nargs="*", default=[], help="原始序列归档（来源追溯，可缺省）")
    ap.add_argument("--out", default="gate_report.csv")
    ap.add_argument("--c-copy", type=float, default=0.9999)
    ap.add_argument("--c-flag", type=float, default=0.90)
    ap.add_argument("--fail-on-copy", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)

    if args.selftest:
        return selftest()
    if not args.fasta_dir or not args.refs:
        ap.print_help()
        return 3

    refs = load_seqs(args.refs)
    if not refs:
        print("[gate] 参考集为空", file=sys.stderr)
        return 3
    ref_idx = [(nm, sq, kmers(sq)) for _, nm, sq in refs]

    raw_idx = []
    if args.raw_dir:
        raw = load_seqs(args.raw_dir)
        raw_idx = [(nm, kmers(sq), ACC_PAT.search(nm) is not None) for _, nm, sq in raw]
        print(f"[gate] 原始归档记录 {len(raw_idx)} 条（来源追溯用）")

    files = []
    for p in args.fasta_dir:
        if os.path.isdir(p):
            for ext in ("*.fasta", "*.fa", "*.fna"):
                files.extend(sorted(glob.glob(os.path.join(p, "**", ext), recursive=True)))
        else:
            files.extend(sorted(glob.glob(p)))
    if not files:
        print("[gate] 未找到待检 fasta", file=sys.stderr)
        return 3

    rows, counts = [], {}
    for path in files:
        for header, seq in read_fasta(path):
            seq = seq.upper()
            qk = kmers(seq)
            if not qk:
                continue
            qk_rc = kmers(revcomp(seq))
            best = (None, 0.0)
            for nm, sq, rk in ref_idx:
                c = max(coverage(qk, rk), coverage(qk_rc, rk))
                if c > best[1]:
                    best = ((nm, sq), c)
            if best[0] is None:
                ref_nm, ref_sq, c = "", "", 0.0
            else:
                (ref_nm, ref_sq), c = best
            band = band_of(c, args.c_copy)
            flags = []
            if band == "A":
                if ref_sq.find(seq) >= 0 or ref_sq.find(revcomp(seq)) >= 0:
                    flags.append("exact_substring")
                if abs(len(ref_sq) - len(seq)) <= 3:
                    flags.append("same_length")
            raw_kind = ""
            if band == "A" and raw_idx:
                probe = qk if len(qk) <= len(qk_rc) else qk_rc
                for rnm, rk, is_ref in raw_idx:
                    if coverage(probe, rk) >= 0.98:
                        raw_kind = "reference" if is_ref else "clinical"
                        flags.append("raw_" + raw_kind)
                        break
            dec = decide(band, raw_kind)
            rows.append(dict(file=os.path.relpath(path), id=header[:90], length=len(seq),
                             name_hit=naming_hit(header), best_ref=ref_nm[:60],
                             c=round(c, 4), band=band, flags=";".join(flags),
                             decision=dec,
                             action="剔除" if dec == "参考误入候选" else
                                    ("标注（同谱系）" if dec == "同谱系" else "保留")))
            counts[dec] = counts.get(dec, 0) + 1

    out = args.out
    with open(out, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=["file", "id", "length", "name_hit", "best_ref",
                                           "c", "band", "flags", "decision", "action"])
        w.writeheader()
        w.writerows(rows)
    print(f"[gate] 记录 {len(rows)} 条；" +
          "；".join(f"{k} {v}" for k, v in sorted(counts.items())) + f"；报告 {out}")
    if args.fail_on_copy and counts.get("参考误入候选"):
        print("[gate] 检出参考误入候选，按 --fail-on-copy 中止入库", file=sys.stderr)
        return 2
    return 0


def selftest():
    """只用仓库自带公开参考：整条拷贝无来源应判候选剔除；归档来源是临床记录则应翻案为同谱系；
    2%/10% 替换应判自有株；命名筛查不能把样本号当登录号。"""
    here = os.path.dirname(os.path.abspath(__file__))
    refs = load_seqs([os.path.join(here, "..", "..", "config", "ref", "ref_fasta", "*.fasta")])
    if not refs:
        print("[selftest] 找不到 config/ref/ref_fasta/*.fasta", file=sys.stderr)
        return 3
    _, _, seq0 = refs[0]
    ref_idx = [(nm, sq, kmers(sq)) for _, nm, sq in refs]

    def c_of(q):
        qk, qk_rc = kmers(q), kmers(revcomp(q))
        return max(max(coverage(qk, rk), coverage(qk_rc, rk)) for _, _, rk in ref_idx)

    def mut(step, alt):
        s = list(seq0)
        for i in range(0, len(s), step):
            s[i] = alt if s[i].upper() != alt.upper() else ("C" if alt == "A" else "A")
        return "".join(s)

    cases = [
        ("整条拷贝、归档无来源", seq0, "", "参考误入候选"),
        ("整条拷贝、归档来源为临床记录", seq0, "clinical", "同谱系"),
        ("整条拷贝、归档来源为参考名记录", seq0, "reference", "参考误入候选"),
        ("2% 替换", mut(50, "A"), "", "自有株"),
        ("10% 替换", mut(10, "G"), "", "自有株"),
    ]
    ok = True
    for label, q, raw_kind, want in cases:
        c = c_of(q)
        got = decide(band_of(c, 0.9999), raw_kind)
        good = got == want
        ok &= good
        print(f"[selftest] {label}: c={c:.3f} band={band_of(c, 0.9999)} -> {got}"
              f"（期望 {want}）{'OK' if good else 'FAIL'}")
    named = bool(ACC_PAT.search("MN908947.3 complete genome"))
    nohit = not ACC_PAT.search("S15363|2025|四川|轮状病毒|VP4|25511001")
    print(f"[selftest] 命名筛查：带版本号登录号{'命中' if named else '未命中'}；"
          f"样本号{'不命中' if nohit else '误命中'}")
    ok &= named and nohit
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
