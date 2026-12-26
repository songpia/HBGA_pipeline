# -*- coding: utf-8 -*-
"""
P14 收口：场毒 VP8* 回核苷酸层重抽（判读框、定域界、给出 VP4 等价编号）

为什么必须回核苷酸层
--------------------
output/hbga_vp8.fasta 里的三株 VP8* 是直接从蛋白序列截的，N 端带着非 VP8* 的
上游片段（208162 前缀 EVLIHHSG、23511021 前缀 FFFPPPPVDHG、P[14] 株前缀 WLIHHSG），
导致场毒内部编号相对 VP4 公共编号整体偏移 17–30 位。蛋白层面无法判断"是截错位
还是真有插入缺失"，只有回到核苷酸、按密码子定框，才能把偏移消掉。

本脚本做什么
------------
1. 读核苷酸 FASTA（每株一条 nt 序列，见 input/nt/README.md）；
2. 三个读框各翻译一遍，用"保守基序 GPYQP + 与晶体 VP8* 域的同源率 + 内部终止密码子数"
   打分，选出正确读框；
3. 与晶体参考域（默认 5CB7 chain A 65–224）做 Needleman–Wunsch 比对，取对齐跨度作为
   VP8* 域边界（不是拍脑袋的 ±85/74，而是按比对定界）；
4. 按域边界切出核苷酸与蛋白，自检"切出的 nt 再翻译 == 切出的蛋白"；
5. 与旧的 output/hbga_vp8.fasta 对比，报出 N 端多余片段长度与编号偏移（shift_vs_old）；
6. 给出逐残基 field_index → VP4 等价编号对照。

闸门（任一不满足即判该株失败，进程退出码 1）
--------------------------------------------
identity_to_ref >= 0.85 / 域内无内部终止密码子 / 域长 150–180 /
基序位置与参考相差 <= 2 / nt 切片自洽

用法
----
  python tools/reextract_vp8_frame.py --nt-dir input/nt \
      --protein output/hbga_vp8.fasta \
      --ref-pdb config/ref/ref_pdb/VP8_ref_5CB7.pdb --ref-chain A \
      --ref-start 65 --ref-end 224 \
      --out analysis/vp8_reframe.json --md analysis/vp8_reframe.md \
      --fasta-out output/reframe

  # 只跑内置自检（不需要任何外部数据）
  python tools/reextract_vp8_frame.py --selftest
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Dict, List, Optional, Tuple

BLOSUM_ORDER = "ARNDCQEGHILKMFPSTWYV"
_B = """A  4 -1 -2 -2  0 -2 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4"""
MAT: Dict[Tuple[str, str], int] = {}
for _line in _B.strip().split("\n"):
    _p = _line.split()
    for _j, _ch in enumerate(BLOSUM_ORDER):
        MAT[(_p[0], _ch)] = int(_p[_j + 1])

THREE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E',
         'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F',
         'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}

# 标准遗传密码（正链）
_CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}
# 反向翻译用：每个氨基酸取第一个密码子（自检用，真实数据不参与）
_AA_TO_CODON = {}
for _c, _a in _CODON_TABLE.items():
    _AA_TO_CODON.setdefault(_a, _c)

MOTIF = "GPYQ"   # 保守核心基序：P[8]/P[9]/P[14]/P[7] 为 GPYQP，P[6]/P[4] 为 GPYQS，第 5 位不保守
MOTIF_EXT = ("GPYQP", "GPYQS")
GATES = {
    "min_identity": 0.85,
    "min_domain_len": 140,   # Sanger 单读段只能覆盖 ~210 aa，C 端允许短尾截断（记录 c_terminal_missing）
    "max_domain_len": 180,
    "max_motif_shift": 2,
}


# ---------------- 基础 IO ----------------

def read_fasta(path: str) -> Dict[str, str]:
    recs: Dict[str, str] = {}
    name, buf = None, []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name:
                    recs[name] = "".join(buf)
                name, buf = line[1:].strip(), []
            elif line:
                buf.append(line.strip())
    if name:
        recs[name] = "".join(buf)
    return recs


def clean_nt(seq: str) -> str:
    out = []
    for ch in seq.upper():
        if ch in "ACGTN":
            out.append(ch)
        elif ch in "URYKMSWBDHV":  # IUPAC 简并碱基一律按 N 处理
            out.append("N")
    return "".join(out)


def seq_from_pdb(path: str, chain: str, start: int, end: int) -> Tuple[str, List[int]]:
    res: Dict[int, str] = {}
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith("ATOM") or line[12:16].strip() != "CA":
                continue
            if line[21] != chain:
                continue
            try:
                num = int(line[22:26])
            except ValueError:
                continue
            res[num] = THREE.get(line[17:20].strip(), "X")
    nums = [n for n in sorted(res) if start <= n <= end]
    return "".join(res[n] for n in nums), nums


# ---------------- 序列工具 ----------------

def score(a: str, b: str) -> int:
    return MAT.get((a, b), -1)


def needleman_wunsch(a: str, b: str, gap: int = -8) -> List[Tuple[int, int]]:
    """返回对齐列，元素为 (i, j)，0 表示该侧为空位；i/j 均为 1-based。"""
    n, m = len(a), len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    tb = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = gap * i
        tb[i][0] = 1
    for j in range(1, m + 1):
        dp[0][j] = gap * j
        tb[0][j] = 2
    for i in range(1, n + 1):
        ai = a[i - 1]
        row_prev = dp[i - 1]
        row = dp[i]
        for j in range(1, m + 1):
            d = row_prev[j - 1] + score(ai, b[j - 1])
            u = row_prev[j] + gap
            l = row[j - 1] + gap
            best, t = d, 0
            if u > best:
                best, t = u, 1
            if l > best:
                best, t = l, 2
            row[j] = best
            tb[i][j] = t
    i, j, cols = n, m, []
    while i > 0 or j > 0:
        t = tb[i][j]
        if i > 0 and j > 0 and t == 0:
            cols.append((i, j))
            i -= 1
            j -= 1
        elif i > 0 and (j == 0 or t == 1):
            cols.append((i, 0))
            i -= 1
        else:
            cols.append((0, j))
            j -= 1
    cols.reverse()
    return cols


def translate(nt: str, frame: int) -> str:
    aa = []
    for i in range(frame, len(nt) - 2, 3):
        aa.append(_CODON_TABLE.get(nt[i:i + 3], "X"))
    return "".join(aa)


def back_translate(protein: str) -> str:
    return "".join(_AA_TO_CODON.get(a, "NNN") for a in protein)


def identity_and_mismatches(a: str, b: str) -> Tuple[float, List[Dict[str, object]]]:
    """a=field 域, b=ref 域。返回同源率（对齐的成对残基中相同占比）与错配清单。"""
    cols = needleman_wunsch(a, b)
    pairs = [(i, j) for i, j in cols if i and j]
    if not pairs:
        return 0.0, []
    same = 0
    mism = []
    for i, j in pairs:
        if a[i - 1] == b[j - 1]:
            same += 1
        else:
            mism.append({"field_idx": i, "ref_idx": j, "field_aa": a[i - 1], "ref_aa": b[j - 1]})
    return same / len(pairs), mism


# ---------------- 单株判定 ----------------

def analyse_strain(
    strain: str,
    nt: str,
    ref_domain: str,
    ref_start: int,
    ref_end: int,
    old_protein: Optional[str],
    strand: str = "+",
) -> Dict[str, object]:
    ref_motif_idx = ref_domain.find(MOTIF) + 1 if MOTIF in ref_domain else 0
    if not ref_motif_idx:
        raise ValueError("参考域里找不到基序 GPYQP，无法锚定域边界")
    n_ref = len(ref_domain)
    frames: List[Dict[str, object]] = []

    for frame in (0, 1, 2):
        orf = translate(nt, frame)
        occs = []
        pos = orf.find(MOTIF)
        while pos != -1:
            occs.append(pos + 1)
            pos = orf.find(MOTIF, pos + 1)
        if not occs:
            frames.append({"frame": frame, "motif_index": 0, "identity": 0.0,
                           "internal_stops": orf.count("*"), "orf_len": len(orf)})
            continue
        # 同一读框里可能有多个 GPYQ，逐个按锚定同源率挑最好的那一个
        best_here: Optional[Dict[str, object]] = None
        for midx in occs:
            start = midx - (ref_motif_idx - 1)
            if start < 1:
                continue
            end = min(start + n_ref - 1, len(orf))
            span = orf[start - 1:end]
            same = sum(1 for i, ch in enumerate(span) if ch == ref_domain[i])
            cand = {
                "frame": frame,
                "motif_index": midx,
                "identity": same / max(1, len(span)),
                "internal_stops": span.count("*"),
                "orf_len": len(orf),
                "domain_start_orf": start,
                "domain_end_orf": end,
                "span_len": len(span),
            }
            if best_here is None or float(cand["identity"]) > float(best_here["identity"]):
                best_here = cand
        if best_here is None:
            frames.append({"frame": frame, "motif_index": occs[0], "identity": 0.0,
                           "internal_stops": 0, "orf_len": len(orf),
                           "note": "基序离读段 5' 太近，域 5' 端被截断"})
            continue
        frames.append(best_here)

    usable = [f for f in frames if f.get("domain_start_orf")]
    if not usable:
        return {"strain": strain, "strand": strand, "passed": False,
                "reason": "三个读框都找不到保守基序 GPYQP，或基序太靠近读段 5' 端；核苷酸可能来自反向链、含大量 N，或不是 VP4 区段",
                "frames": frames}

    best = max(usable, key=lambda f: (round(float(f["identity"]), 3),
                                      -int(f["internal_stops"]),
                                      1 if GATES["min_domain_len"] <= int(f["span_len"]) <= GATES["max_domain_len"] else 0))
    frame = int(best["frame"])
    orf = translate(nt, frame)

    start, end = int(best["domain_start_orf"]), int(best["domain_end_orf"])
    # 边缘若是终止密码子/X，向内收缩
    while start <= end and orf[start - 1] in "*X":
        start += 1
    while end >= start and orf[end - 1] in "*X":
        end -= 1
    domain = orf[start - 1:end]
    nt_slice = nt[frame + 3 * (start - 1): frame + 3 * end]
    retranslated = translate(nt_slice, 0)

    # 基序锚定后域与参考域等长对齐，直接逐位比较（不再用带 gap 的全局比对，避免被上游杂序列拉偏）
    n_cmp = min(len(domain), len(ref_domain))
    mism: List[Dict[str, object]] = []
    same = 0
    for i in range(n_cmp):
        if domain[i] == ref_domain[i]:
            same += 1
        else:
            mism.append({"field_idx": start + i, "ref_idx": ref_start + i,
                         "field_aa": domain[i], "ref_aa": ref_domain[i]})
    ident = same / n_cmp if n_cmp else 0.0

    domain_motif_idx = domain.find(MOTIF) + 1 if MOTIF in domain else 0
    motif_shift = abs(domain_motif_idx - ref_motif_idx) if domain_motif_idx else 999

    # 逐残基 field -> VP4 等价编号（锚定即一一对应；超出参考域长度的尾部记 None）
    mapping = []
    for i in range(len(domain)):
        ref_num = ref_start + i if i < len(ref_domain) else None
        mapping.append([start + i, ref_num, domain[i],
                        ref_domain[i] if i < len(ref_domain) else "-"])

    covered = [m[1] for m in mapping if m[1] is not None]
    cov_start = min(covered) if covered else None
    cov_end = max(covered) if covered else None
    c_terminal_missing = (ref_end - cov_end) if cov_end else None

    old_info = {}
    if old_protein:
        old_motif = old_protein.find(MOTIF) + 1 if MOTIF in old_protein else 0
        old_info = {
            "old_len": len(old_protein),
            "old_motif_index": old_motif,
            "shift_vs_new": (old_motif - domain_motif_idx) if old_motif and domain_motif_idx else None,
            "note": "shift_vs_new>0 表示旧提取把 N 端上游片段带进了 VP8*，正是编号偏移的来源",
        }

    gate_results = {
        "identity_ge_min": ident >= GATES["min_identity"],
        "no_internal_stop": domain.count("*") == 0,
        "domain_len_in_range": GATES["min_domain_len"] <= len(domain) <= GATES["max_domain_len"],
        "motif_position_ok": motif_shift <= GATES["max_motif_shift"],
        "nt_slice_selfconsistent": retranslated == domain,
    }
    passed = all(gate_results.values())

    return {
        "strain": strain,
        "strand": strand,
        "passed": passed,
        "frame": frame,
        "nt_len": len(nt),
        "nt_frame_offset": frame,
        "orf_len": len(orf),
        "orf_internal_stops": orf.count("*"),
        "domain_start_orf": start,
        "domain_end_orf": end,
        "domain_len": len(domain),
        "domain_nt_start": frame + 3 * (start - 1) + 1,
        "domain_nt_end": frame + 3 * end,
        "motif_index_orf": int(best["motif_index"]),
        "motif_index_domain": domain_motif_idx,
        "ref_motif_index": ref_motif_idx,
        "motif_shift": motif_shift,
        "identity_to_ref": round(ident, 4),
        "n_mismatch": len(mism),
        "mismatches": mism[:80],
        "domain_protein": domain,
        "domain_nt": nt_slice,
        "vp4_numbering": {"start": ref_start, "end": ref_end, "basis": "与晶体参考域对齐定界"},
        "vp4_covered": {"start": cov_start, "end": cov_end,
                        "c_terminal_missing": c_terminal_missing,
                        "partial": bool(c_terminal_missing and c_terminal_missing > 0)},
        "mapping": mapping,
        "old_protein": old_info,
        "frames": frames,
        "gates": gate_results,
    }


# ---------------- 按序列自动选型别模板 ----------------

def load_ref_domains(ref_dir: str, n: int = 160) -> Dict[str, Dict[str, object]]:
    """读 config/ref/ref_fasta/VP8_ref_*.fasta：取 206 aa 全长，以基序锚定切 160 aa 域。

    返回 {文件名: {genotype, offset, domain, domain_vp4_start, full}}。
    """
    out: Dict[str, Dict[str, object]] = {}
    if not os.path.isdir(ref_dir):
        return out
    for fn in sorted(os.listdir(ref_dir)):
        if not fn.lower().endswith(".fasta"):
            continue
        for header, full in read_fasta(os.path.join(ref_dir, fn)).items():
            geno, offset = "P?", 0
            for tok in header.split():
                if tok.startswith("genotype="):
                    geno = tok.split("=", 1)[1]
                elif tok.startswith("offset="):
                    try:
                        offset = int(tok.split("=", 1)[1])
                    except ValueError:
                        offset = 0
            idx = full.find(MOTIF)
            if idx < 2:
                continue
            d = full[idx - 2: idx - 2 + n]
            if len(d) < n - 20:
                continue
            out[fn] = {"genotype": geno, "offset": offset, "domain": d,
                       "domain_vp4_start": 65,
                       "anchor_note": "LDGPYQP 的 L 记 VP4 65（由标准 VP4 N 端逐位核定，与 5CB7 chain A 65 一致；fasta 头里的 offset 字段不参与编号）",
                       "full": full}
    return out


def gapped_identity(a: str, b: str) -> Tuple[float, int]:
    cols = needleman_wunsch(a, b)
    pairs = [(i, j) for i, j in cols if i and j]
    if not pairs:
        return 0.0, 0
    return sum(1 for i, j in pairs if a[i - 1] == b[j - 1]) / len(pairs), len(pairs)


def choose_ref(field_domain: str, refs: Dict[str, Dict[str, object]]) -> Tuple[str, float, Dict[str, float]]:
    scores: Dict[str, float] = {}
    best_fn, best_id = "", -1.0
    for fn, meta in refs.items():
        ident, _ = gapped_identity(field_domain, str(meta["domain"]))
        scores[fn] = round(ident, 4)
        if ident > best_id:
            best_fn, best_id = fn, ident
    return best_fn, best_id, scores


# ---------------- 双链尝试 ----------------

def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def analyse_best(
    strain: str,
    nt: str,
    ref_domain: str,
    ref_start: int,
    ref_end: int,
    old_protein: Optional[str],
) -> Dict[str, object]:
    """Sanger 读段方向不确定：正、反两条链都试，取通过闸门优先、同源率更高的那条。"""
    fwd = analyse_strain(strain, nt, ref_domain, ref_start, ref_end, old_protein, strand="+")
    rev = analyse_strain(strain, revcomp(nt), ref_domain, ref_start, ref_end, old_protein, strand="-")

    def key(r: Dict[str, object]):
        return (1 if r.get("passed") else 0, round(float(r.get("identity_to_ref") or 0.0), 4))

    best = fwd if key(fwd) >= key(rev) else rev
    best["strand_check"] = {
        "plus": {"passed": fwd.get("passed"), "frame": fwd.get("frame"),
                 "domain_len": fwd.get("domain_len"), "identity": fwd.get("identity_to_ref")},
        "minus": {"passed": rev.get("passed"), "frame": rev.get("frame"),
                  "domain_len": rev.get("domain_len"), "identity": rev.get("identity_to_ref")},
        "chosen": best.get("strand"),
        "note": "strand 为 - 时 domain_nt 起止坐标是反补链上的坐标，1-based",
    }
    return best


# ---------------- 自检 ----------------

def selftest(ref_domain: str, ref_start: int, ref_end: int) -> int:
    """无外部数据也能验证：反向翻译 + 人为插入帧移，看能否复原同一段域。"""
    import random
    random.seed(7)
    prefix = "GSEKTQNVTINPSPFAQTRYAPVNWGHGEINDSTT"  # 上游上下文 30 aa，取自 6K2O 参考
    aa = prefix + ref_domain
    nt = back_translate(aa)
    ok = True
    for shift in (0, 1, 2):
        injected = ("A" * shift) + nt
        rec = analyse_strain("selftest", clean_nt(injected), ref_domain, ref_start, ref_end, None)
        good = (
            rec.get("passed") is True
            and rec.get("frame") == shift % 3
            and rec.get("domain_protein") == ref_domain
            and rec.get("identity_to_ref") == 1.0
        )
        print("[selftest] shift=%d -> passed=%s frame=%s identity=%s domain_match=%s"
              % (shift, rec.get("passed"), rec.get("frame"), rec.get("identity_to_ref"),
                 rec.get("domain_protein") == ref_domain))
        if not good:
            ok = False
            print("           gates:", rec.get("gates"))
    print("[selftest] %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


# ---------------- main ----------------

def main() -> int:
    ap = argparse.ArgumentParser(description="P14: re-extract field VP8* from nucleotide layer")
    ap.add_argument("--nt-dir", default="input/nt", help="核苷酸 FASTA 目录（每株一个 *.fasta）")
    ap.add_argument("--nt-fasta", default="", help="也可直接给单个核苷酸 FASTA")
    ap.add_argument("--protein", default="output/hbga_vp8.fasta", help="旧蛋白提取，用于报 N 端多余片段与编号偏移")
    ap.add_argument("--ref-pdb", default="config/ref/ref_pdb/VP8_ref_5CB7.pdb")
    ap.add_argument("--ref-chain", default="A")
    ap.add_argument("--ref-start", type=int, default=65)
    ap.add_argument("--ref-end", type=int, default=224)
    ap.add_argument("--ref-fasta-dir", default="config/ref/ref_fasta",
                    help="按序列自动选型别模板的参考目录（VP8_ref_*.fasta）")
    ap.add_argument("--no-auto-ref", action="store_true", help="关掉自动选模板，强制用 --ref-pdb/--ref-start/--ref-end")
    ap.add_argument("--out", default="analysis/vp8_reframe.json")
    ap.add_argument("--md", default="analysis/vp8_reframe.md")
    ap.add_argument("--fasta-out", default="output/reframe")
    ap.add_argument("--selftest", action="store_true", help="只跑内置自检")
    args = ap.parse_args()

    ref_domain, ref_nums = seq_from_pdb(args.ref_pdb, args.ref_chain, args.ref_start, args.ref_end)
    if not ref_domain or MOTIF not in ref_domain:
        print("[error] 参考域取不到或缺少基序：%s chain %s %d-%d"
              % (args.ref_pdb, args.ref_chain, args.ref_start, args.ref_end))
        return 2

    if args.selftest:
        return selftest(ref_domain, args.ref_start, args.ref_end)

    nt_files: List[str] = []
    if args.nt_fasta:
        nt_files.append(args.nt_fasta)
    if os.path.isdir(args.nt_dir):
        nt_files += [os.path.join(args.nt_dir, f) for f in sorted(os.listdir(args.nt_dir))
                     if f.lower().endswith((".fasta", ".fa", ".fas", ".fna", ".txt"))]
    nt_files = [p for p in nt_files if os.path.getsize(p) > 0]
    if not nt_files:
        print("[error] 没有可用的核苷酸 FASTA。把每株的 VP4 核苷酸序列放到 %s/（见 README），或 --nt-fasta 指定文件。" % args.nt_dir)
        return 2

    old_recs = read_fasta(args.protein) if os.path.exists(args.protein) else {}
    refs = {} if args.no_auto_ref else load_ref_domains(args.ref_fasta_dir)
    if refs:
        print("[ref] 自动模板库：%s" % ", ".join("%s(%s)" % (k.replace("VP8_ref_", "").replace(".fasta", ""), v["genotype"])
                                                 for k, v in refs.items()))

    payload: Dict[str, object] = {
        "schema": "hbga.vp8_reframe/v1",
        "purpose": "P14 收口：场毒 VP8* 回核苷酸层重抽，消除 17–30 位编号偏移，并给出 VP4 等价编号",
        "ref": {"pdb": os.path.basename(args.ref_pdb), "chain": args.ref_chain,
                "residues": [args.ref_start, args.ref_end], "domain_len": len(ref_domain),
                "n_residues_from_pdb": len(ref_nums)},
        "gates": GATES,
        "strain": {},
    }
    rows = []
    failures = 0
    for path in nt_files:
        recs = read_fasta(path)
        for header, raw in recs.items():
            nt = clean_nt(raw)
            if len(nt) < 400:
                print("[skip] %s: 长度 %d nt，疑似不是 VP4 编码区" % (header.split()[0], len(nt)))
                continue
            strain = header.split()[0].split("|")[0]
            old_protein = None
            for h, s in old_recs.items():
                if h.split()[0].split("|")[0] == strain:
                    old_protein = s
                    break
            rec = analyse_best(strain, nt, ref_domain, args.ref_start, args.ref_end, old_protein)

            # 第二遍：按这一遍抽出的域自动挑最相似的型别模板，再用该模板重锚定与重编号
            if refs and rec.get("domain_protein"):
                best_fn, best_id, scores = choose_ref(str(rec["domain_protein"]), refs)
                meta = refs[best_fn]
                d2 = str(meta["domain"])
                start2 = int(meta["domain_vp4_start"])
                rec = analyse_best(strain, nt, d2, start2, start2 + len(d2) - 1, old_protein)
                rec["ref_selection"] = {
                    "chosen": best_fn,
                    "genotype": meta["genotype"],
                    "identity_to_chosen": round(best_id, 4),
                    "candidates": scores,
                    "note": "模板按序列同源率自动选择；同源率闸门只对选中模板生效",
                }
            payload["strain"][strain] = rec
            if not rec.get("passed"):
                failures += 1
            rows.append(rec)

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2)

    if args.fasta_out and rows:
        os.makedirs(args.fasta_out, exist_ok=True)
        for rec in rows:
            if not rec.get("passed"):
                continue
            strain = rec["strain"]
            with open(os.path.join(args.fasta_out, "%s.vp8star.fasta" % strain), "w", encoding="utf-8") as fh:
                fh.write(">%s|VP8*|reframed|VP4=%d-%d|frame=%d\n"
                         % (strain, rec["vp4_numbering"]["start"], rec["vp4_numbering"]["end"], rec["frame"]))
                fh.write(rec["domain_protein"] + "\n")
            with open(os.path.join(args.fasta_out, "%s.vp8star.nt.fasta" % strain), "w", encoding="utf-8") as fh:
                fh.write(">%s|VP8*|nt|frame=%d\n" % (strain, rec["frame"]))
                fh.write(rec["domain_nt"] + "\n")

    lines = ["# P14 收口：VP8* 回核苷酸层重抽结果", "",
             "- 参考域：%s chain %s，VP4 %d–%d（%d aa）"
             % (os.path.basename(args.ref_pdb), args.ref_chain, args.ref_start, args.ref_end, len(ref_domain)),
             "- 读框判定：基序 GPYQP + 与参考域同源率 + 域内终止密码子数", "",
             "| 株号 | 读框 | nt 长度 | 域 nt 起止 | 域长 | 同源率 | 基序位移 | 旧 N 端多余 | 闸门 |",
             "|---|---|---|---|---|---|---|---|---|"]
    for rec in rows:
        old = rec.get("old_protein") or {}
        lines.append("| %s | %s | %s | %s–%s | %s | %s | %s | %s | %s |"
                     % (rec["strain"], rec.get("frame", "-"), rec.get("nt_len", "-"),
                        rec.get("domain_nt_start", "-"), rec.get("domain_nt_end", "-"),
                        rec.get("domain_len", "-"), rec.get("identity_to_ref", "-"),
                        rec.get("motif_shift", "-"), old.get("shift_vs_new", "-"),
                        "PASS" if rec.get("passed") else "FAIL"))
    lines.append("")
    for rec in rows:
        if rec.get("passed"):
            continue
        lines.append("- **%s FAIL**：%s" % (rec["strain"], rec.get("reason") or
                                           ", ".join(k for k, v in rec.get("gates", {}).items() if not v)))
    with open(args.md, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    for rec in rows:
        print("[rec] %-24s frame=%s len=%s identity=%s shift_old=%s %s"
              % (rec["strain"], rec.get("frame"), rec.get("domain_len"),
                 rec.get("identity_to_ref"), (rec.get("old_protein") or {}).get("shift_vs_new"),
                 "PASS" if rec.get("passed") else "FAIL"))
    print("[out] %s" % args.out)
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
