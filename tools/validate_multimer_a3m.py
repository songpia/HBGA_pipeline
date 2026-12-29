# -*- coding: utf-8 -*-
"""校验 colabfold 多链 a3m：每条唯一链的 unpaired MSA 必须非空。

背景：2026-12-27 的 trimer-complex 作业在 colabfold 1.6.3 上直接抛出
`ValueError: MSA 0 must contain at least one sequence`。原因是该四链 a3m 里
所有覆盖第 1 段的比对行同时覆盖了其它段（sum(has_aa) > 1），于是全部被分到
paired 桶，chain0 的 unpaired 桶为空。本脚本复刻 colabfold batch.py 的
_split_by_aln / 分桶逻辑，在真正开跑之前就把这类格式问题拦下来。

用法：python tools/validate_multimer_a3m.py <a3m>
退出码：0 通过；1 不通过。
"""
import sys


def split_by_aln(s, qlens):
    """复刻 colabfold 1.6.3 batch.py::unserialize_msa 内部的 _split_by_aln"""
    segs = [""] * len(qlens)
    has = [False] * len(qlens)
    k = 0
    aln = 0
    start = 0
    cur = False
    for i, c in enumerate(s):
        if k >= len(qlens):
            break
        if not ("a" <= c <= "z"):
            if c != "-" and ("A" <= c <= "Z"):
                cur = True
            aln += 1
            if aln == qlens[k]:
                segs[k] = s[start:i + 1]
                has[k] = cur
                k += 1
                aln = 0
                start = i + 1
                cur = False
    return segs, has


def main(path):
    lines = [l for l in open(path, encoding="utf-8") if l.strip()]
    if not lines[0].startswith("#"):
        print("单链 a3m，跳过多链校验")
        return 0
    hdr = lines[0][1:].rstrip("\n")
    if "\t" not in hdr:
        print("FAIL: 缺少 tab 分隔的 cardinality 段")
        return 1
    qlens = [int(x) for x in hdr.split("\t")[0].split(",")]
    card = [int(x) for x in hdr.split("\t")[1].split(",")]
    if len(qlens) != len(card):
        print(f"FAIL: 段长 {len(qlens)} 个、拷贝数 {len(card)} 个，不匹配")
        return 1

    unpaired = [[] for _ in qlens]
    paired = [[] for _ in qlens]
    query_seq = lines[2].rstrip("\n") if len(lines) > 2 else ""
    for i in range(1, len(lines) - 1, 2):
        segs, has = split_by_aln(lines[i + 1].rstrip("\n"), qlens)
        tgt = paired if sum(has) > 1 else unpaired
        for j, sg in enumerate(segs):
            if has[j]:
                tgt[j].append(sg)

    ok = True
    for j in range(len(qlens)):
        n_up, n_pa = len(unpaired[j]), len(paired[j])
        flag = "OK " if n_up > 0 else "FAIL"
        print(f"[{flag}] chain{j}: unpaired={n_up} paired={n_pa} cardinality={card[j]} len={qlens[j]}")
        if n_up == 0:
            ok = False
    total = sum(l * c for l, c in zip(qlens, card))
    expect_q = sum(qlens)  # 查询行只写唯一链的拼接（拷贝数由 cardinality 表达）
    print(f"总残基数={total} 段长={qlens} 拷贝数={card} 查询行长度={len(query_seq)} 应为={expect_q}")
    if len(query_seq) != expect_q:
        print("FAIL: 查询行长度与所有段长之和不一致")
        ok = False
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
