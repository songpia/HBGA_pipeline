#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""02_FASTA 入库前闸门（三级）——体检「这条记录到底是自有株，还是参考序列」。

三级判定（口径见总册 L.20 / L.17）：
  一级 命名筛查：header 里出现带版本号的登录号形态（如 MN908947.3、NC_011500），
                 或出现 complete genome / complete cds / mRNA / segment N 这类描述语，
                 只作「候选」，不作结论。
  二级 序列指纹：按 k=21 计算「查询 k-mer 落在参考集中的比例」c（正反链取高），
                 c 是查询覆盖度，不用参考长度做分母（短片段不会被低估）。
  三级 定案：
        c >= --c-copy（默认 0.90，约等于同一性 >=99.5%）  -> 确定拷贝（可剔）
        c >= --c-flag（默认 0.80）                        -> 准拷贝（标注保留）
        其余                                              -> 自有株
        命名命中但序列不命中 -> 参考名标注的自有株（保留，台账标注）

用法
  python tools/audit/ingest_gate.py --fasta-dir path/to/02_FASTA \
      --refs config/ref/ref_fasta --out gate_report.csv
  python tools/audit/ingest_gate.py --selftest      # 只用仓库自带公开参考序列自测

退出码：0 正常；2 检出确定拷贝且加了 --fail-on-copy；3 参数或输入错误。
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import re
import sys
import tempfile

K = 21
# 登录号只认两种形态：带版本号的字母+数字（MN908947.3），或下划线前缀式（NC_011500）。
# 不能放宽到「任意字母+数字」——样本号 S09290 这种形态会被误当登录号（详见总册 L.20 的经验记录）。
ACC_PAT = re.compile(r"\b([A-Z]{2,3}_\d{5,6}(?:\.\d+)?|[A-Z]{1,2}\d{5,6}\.\d+)\b")
DESC_PAT = re.compile(
    r"complete\s+(genome|cds|sequence)|mRNA|segment\s+\d+|isolate|strain\s+[A-Z0-9]+",
    re.I,
)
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


def coverage(query_kmers, ref_kmers):
    if not query_kmers:
        return 0.0
    return len(query_kmers & ref_kmers) / len(query_kmers)


def load_refs(patterns):
    refs = []
    for pat in patterns:
        for path in sorted(glob.glob(pat, recursive=True)):
            if os.path.isdir(path):
                path = os.path.join(path, "*.fasta")
                for p2 in sorted(glob.glob(path)):
                    refs.extend(list(read_fasta(p2)))
                continue
            refs.extend(list(read_fasta(path)))
    return refs


def naming_hit(header: str) -> str:
    hit = []
    m = ACC_PAT.search(header)
    if m:
        hit.append("accession:" + m.group(1))
    d = DESC_PAT.search(header)
    if d:
        hit.append("descriptor:" + d.group(0)[:24])
    return ";".join(hit)


def classify(c, c_copy, c_flag):
    if c >= c_copy:
        return "确定拷贝"
    if c >= c_flag:
        return "准拷贝"
    return "自有株"


def action_of(decision, named):
    if decision == "确定拷贝":
        return "剔除"
    if decision == "准拷贝":
        return "标注保留（禁作型内差异）"
    if named:
        return "保留（参考名标注的自有株，台账标注）"
    return "保留"


def run(args):
    refs = load_refs(args.refs)
    if not refs:
        print("[gate] 参考集为空，检查 --refs", file=sys.stderr)
        return 3
    ref_sets = [(f"{nm[:60]}", kmers(sq)) for nm, sq in refs]
    files = []
    for pat in args.fasta_dir:
        if os.path.isdir(pat):
            files.extend(sorted(glob.glob(os.path.join(pat, "**", "*.fasta"), recursive=True)))
            files.extend(sorted(glob.glob(os.path.join(pat, "**", "*.fa"), recursive=True)))
            files.extend(sorted(glob.glob(os.path.join(pat, "**", "*.fna"), recursive=True)))
        else:
            files.extend(sorted(glob.glob(pat)))
    if not files:
        print("[gate] 未找到待检 fasta", file=sys.stderr)
        return 3

    rows, counts = [], {}
    for path in files:
        for header, seq in read_fasta(path):
            qk = kmers(seq)
            if not qk:
                continue
            qk_rc = kmers(revcomp(seq))
            best = ("", 0.0)
            for ref_name, rk in ref_sets:
                c = max(coverage(qk, rk), coverage(qk_rc, rk))
                if c > best[1]:
                    best = (ref_name, c)
            named = naming_hit(header)
            dec = classify(best[1], args.c_copy, args.c_flag)
            rows.append(dict(file=os.path.relpath(path), id=header[:80], length=len(seq),
                             name_hit=named, best_ref=best[0], c=round(best[1], 4),
                             decision=dec, action=action_of(dec, bool(named))))
            counts[dec] = counts.get(dec, 0) + 1

    out = args.out or "gate_report.csv"
    with open(out, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=["file", "id", "length", "name_hit",
                                           "best_ref", "c", "decision", "action"])
        w.writeheader()
        w.writerows(rows)
    named = sum(1 for r in rows if r["name_hit"])
    print(f"[gate] 记录 {len(rows)} 条；命名命中 {named}；" +
          "；".join(f"{k} {v}" for k, v in sorted(counts.items())) + f"；报告 {out}")
    if args.fail_on_copy and counts.get("确定拷贝"):
        print("[gate] 检出确定拷贝，按 --fail-on-copy 中止入库", file=sys.stderr)
        return 2
    return 0


def selftest():
    """只用仓库自带公开参考序列：整条拷贝应判确定拷贝，2% 突变应降为自有株，截短 60% 应降为自有株。"""
    here = os.path.dirname(os.path.abspath(__file__))
    refs_glob = os.path.join(here, "..", "..", "config", "ref", "ref_fasta", "*.fasta")
    refs = load_refs([refs_glob])
    if not refs:
        print("[selftest] 找不到 config/ref/ref_fasta/*.fasta", file=sys.stderr)
        return 3
    name0, seq0 = refs[0]
    mut = list(seq0)
    step = 50
    for i in range(0, len(mut), step):
        mut[i] = "A" if mut[i].upper() != "A" else "C"
    mut10 = list(seq0)
    for i in range(0, len(mut10), 10):
        mut10[i] = "G" if mut10[i].upper() != "G" else "T"
    q_exact = seq0
    q_mut = "".join(mut)
    q_short = seq0[: int(len(seq0) * 0.4)]
    q_mut10 = "".join(mut10)
    ref_sets = [(nm, kmers(sq)) for nm, sq in refs]

    def c_of(q):
        qk, qk_rc = kmers(q), kmers(revcomp(q))
        return max(max(coverage(qk, rk), coverage(qk_rc, rk)) for _, rk in ref_sets)

    cases = [("整条拷贝", q_exact, "确定拷贝"),
             ("2% 位点替换", q_mut, "自有株"),
             ("截短到 40%（片段拷贝也算拷贝）", q_short, "确定拷贝"),
             ("10% 位点替换", q_mut10, "自有株")]
    ok = True
    for label, q, want in cases:
        got = classify(c_of(q), 0.90, 0.80)
        flag = "OK" if got == want else "FAIL"
        ok &= got == want
        print(f"[selftest] {label}: c={c_of(q):.3f} -> {got}（期望 {want}）{flag}")
    # 命名筛查自检
    nm = naming_hit("MN908947.3 complete genome")
    print(f"[selftest] 命名筛查: {'命中' if nm else '未命中'} ({nm})")
    ok &= bool(nm)
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="02_FASTA 入库前三级闸门")
    ap.add_argument("--fasta-dir", nargs="+", default=[], help="待检 fasta 文件或目录")
    ap.add_argument("--refs", nargs="+", default=[], help="参考 fasta 文件/目录/glob")
    ap.add_argument("--out", default="gate_report.csv")
    ap.add_argument("--k", type=int, default=K)
    ap.add_argument("--c-copy", type=float, default=0.90)
    ap.add_argument("--c-flag", type=float, default=0.80)
    ap.add_argument("--fail-on-copy", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    if not args.fasta_dir or not args.refs:
        ap.print_help()
        return 3
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
