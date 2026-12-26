# -*- coding: utf-8 -*-
"""统一序列同一性实现（批次 A1）。任何分析脚本必须从这里取 identity，禁止各自实现。

四种口径，函数返回全部字段，调用方必须显式选用其一并在输出里写明 `identity_method`：
  identity_aligned = 一致残基 / 对齐列数（不含 gap 列）      —— 主判据
  identity_minlen  = 一致残基 / 较短序列全长                 —— 历史口径（报告表 7-1）
  identity_spanmin = 一致残基 / min(比对跨度A, 比对跨度B)     —— parse_refs 历史口径
  coverage         = min(跨度A/len(A), 跨度B/len(B))          —— 门限必带的覆盖率

两套比对引擎（名称显式，不要混用）：
  align_linear : BLOSUM62 + 线性 gap(-2)，无 affine 罚分，= parse_refs 历史算法
  align_affine : BLOSUM62 + gap_open(-8)/gap_extend(-1)，= genotype/matrix 历史算法

门限（协议 v1.3.4 identity_borrow_policy）：
  >=0.85 同型别可借；0.60-0.85 仅区域级；<0.60 禁用
"""
import json
import os
import re
import sys
import time

SCHEMA_VERSION = "1.1.0"

# ---------------- BLOSUM62 ----------------
_ORDER = "ARNDCQEGHILKMFPSTWYV"
_ROWS = {
    "A": "4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0",
    "R": "-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3",
    "N": "-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3",
    "D": "-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3",
    "C": "0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1",
    "Q": "-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2",
    "E": "-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2",
    "G": "0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3",
    "H": "-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3",
    "I": "-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3",
    "L": "-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1",
    "K": "-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2",
    "M": "-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 -1 -1 -2 -1 -1 -1 1 0",
    "F": "-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1",
    "P": "-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2",
    "S": "1 -1 1 0 -1 0 0 0 1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2",
    "T": "0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0",
    "W": "-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3",
    "Y": "-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 1 3 -3 -2 -2 2 7 -1",
    "V": "0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4",
}
MAT = {a: {_ORDER[j]: int(v) for j, v in enumerate(_ROWS[a].split())} for a in _ORDER}


def _score(a, b):
    row = MAT.get(a)
    return -1 if row is None else row.get(b, -1)


def _finish(al, bl, method):
    """由对齐串统计所有口径。"""
    same = sum(1 for x, y in zip(al, bl) if x != "-" and y != "-" and x == y)
    comp = sum(1 for x, y in zip(al, bl) if x != "-" and y != "-")
    span_a = sum(1 for x in al if x != "-")
    span_b = sum(1 for x in bl if x != "-")
    return {
        "method": method,
        "same": same,
        "n_aligned_cols": comp,
        "span_a": span_a,
        "span_b": span_b,
        "identity_aligned": round(same / comp, 4) if comp else 0.0,
        "identity_minlen": round(same / min(len(al.replace("-", "")), len(bl.replace("-", ""))), 4)
        if al and bl else 0.0,
        "identity_spanmin": round(same / min(span_a, span_b), 4) if min(span_a, span_b) else 0.0,
        "n_gap_a": len(al) - span_a,
        "n_gap_b": len(bl) - span_b,
        "aln_len": len(al),
    }


def align_linear(a, b, gap=-2):
    """Smith-Waterman 局部比对，BLOSUM62 + 线性 gap（parse_refs 历史算法）。"""
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return _finish("", "", "linear")
    H = [[0] * (m + 1) for _ in range(n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        ai = a[i - 1]
        row, prow = H[i], H[i - 1]
        for j in range(1, m + 1):
            v = max(0, prow[j - 1] + _score(ai, b[j - 1]), prow[j] + gap, row[j - 1] + gap)
            row[j] = v
            if v > best:
                best, bi, bj = v, i, j
    i, j, al, bl = bi, bj, [], []
    while i > 0 and j > 0 and H[i][j] > 0:
        d = _score(a[i - 1], b[j - 1])
        if H[i][j] == H[i - 1][j - 1] + d:
            al.append(a[i - 1]); bl.append(b[j - 1]); i -= 1; j -= 1
        elif H[i][j] == H[i - 1][j] + gap:
            al.append(a[i - 1]); bl.append("-"); i -= 1
        else:
            al.append("-"); bl.append(b[j - 1]); j -= 1
    out = _finish("".join(reversed(al)), "".join(reversed(bl)), "linear")
    out["score"] = best
    return out


def align_affine(a, b, gap_open=-8, gap_extend=-1):
    """Smith-Waterman 局部比对，BLOSUM62 + affine gap（genotype/matrix 历史算法）。"""
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return _finish("", "", "affine")
    H = [[0] * (m + 1) for _ in range(n + 1)]
    E = [[0] * (m + 1) for _ in range(n + 1)]
    F = [[0] * (m + 1) for _ in range(n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            E[i][j] = max(H[i][j - 1] + gap_open, E[i][j - 1] + gap_extend)
            F[i][j] = max(H[i - 1][j] + gap_open, F[i - 1][j] + gap_extend)
            v = max(0, H[i - 1][j - 1] + _score(a[i - 1], b[j - 1]), E[i][j], F[i][j])
            H[i][j] = v
            if v > best:
                best, bi, bj = v, i, j
    i, j, al, bl = bi, bj, [], []
    while i > 0 and j > 0 and H[i][j] > 0:
        if H[i][j] == H[i - 1][j - 1] + _score(a[i - 1], b[j - 1]):
            al.append(a[i - 1]); bl.append(b[j - 1]); i -= 1; j -= 1
        elif H[i][j] == E[i][j]:
            al.append(a[i - 1]); bl.append("-"); j -= 1
        else:
            al.append("-"); bl.append(b[j - 1]); i -= 1
    out = _finish("".join(reversed(al)), "".join(reversed(bl)), "affine")
    out["score"] = best
    return out


def compare(a, b, method="affine"):
    """返回 4 个口径 + 借用等级 + 覆盖率。"""
    r = align_affine(a, b) if method == "affine" else align_linear(a, b)
    la, lb = len(a), len(b)
    cov_a = r["span_a"] / la if la else 0.0
    cov_b = r["span_b"] / lb if lb else 0.0
    r["coverage"] = round(min(cov_a, cov_b), 4)
    r["tier"] = tier(r["identity_aligned"], r["coverage"])
    return r


def tier(ident_aligned, coverage, min_cov=0.80):
    """协议 v1.3.4 的三级借用门限。"""
    if coverage < min_cov:
        return "禁用（覆盖率不足）"
    if ident_aligned >= 0.85:
        return "同型别可借"
    if ident_aligned >= 0.60:
        return "仅区域级"
    return "禁用"


def read_fasta(path):
    recs, head, buf = [], None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if head is not None:
                    recs.append((head, "".join(buf)))
                head, buf = line[1:], []
            elif line:
                buf.append(line)
    if head is not None:
        recs.append((head, "".join(buf)))
    return recs


def as_nt(seq):
    """核酸规范化：大写、U→T，并返回清晰度统计。"""
    raw = seq.strip().upper().replace(" ", "").replace("\r", "").replace("\n", "")
    nt = raw.replace("U", "T")
    clean = re.sub(r"[^ACGTN]", "", nt)
    return {
        "nt": clean,
        "len": len(nt),
        "nt_ratio": round(len(clean) / len(nt), 4) if nt else 0.0,
        "non_nt": sorted(set(re.sub(r"[ACGTN]", "", nt)))[:10],
        "n_ambiguous": len(re.findall(r"[RYKMSWBDHVN]", clean)),
    }


def parse_meta(text, pattern, default=None):
    m = re.search(pattern, text)
    return m.group(1) if m else default


def run_meta(script, argv, **extra):
    """统一的 run 元数据（A6）：schema、时间、参数、git commit。"""
    meta = {
        "schema_version": SCHEMA_VERSION,
        "script": os.path.basename(script),
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "argv": list(argv),
    }
    try:
        import subfile_git  # noqa: F401  (占位，避免误报)
    except Exception:
        pass
    meta.update(extra)
    return meta


def git_commit(repo_dir):
    """尽力取当前 commit；取不到返回空串，绝不因此中断。"""
    try:
        head = os.path.join(repo_dir, ".git", "HEAD")
        with open(head, encoding="utf-8") as fh:
            ref = fh.read().strip()
        if ref.startswith("ref:"):
            p = os.path.join(repo_dir, ".git", ref.split(" ", 1)[1].strip())
            with open(p, encoding="utf-8") as fh:
                return fh.read().strip()[:12]
        return ref[:12]
    except Exception:
        return ""


def write_json(path, payload):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=1)
    return path


def finish(payload, out_path, allow_reject=True):
    """写盘 + 汇总 + 退出码（A6）。返回退出码。"""
    s = payload.get("summary", {})
    write_json(out_path, payload)
    print("[ok] %s" % out_path)
    print("[summary] ok=%d partial=%d rejected=%d excluded=%d"
          % (s.get("n_ok", 0), s.get("n_partial", 0), s.get("n_rejected", 0), s.get("n_excluded", 0)))
    if (not allow_reject) and s.get("n_rejected", 0) > 0:
        print("[fail] 有 %d 条记录被拒绝，见 status_reason" % s["n_rejected"])
        return 1
    return 0
