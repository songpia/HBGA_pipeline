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

MOTIF = "GPYQP"
GATES = {
    "min_identity": 0.85,
    "min_domain_len": 150,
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
) -> Dict[str, object]:
    ref_motif_idx = ref_domain.find(MOTIF) + 1 if MOTIF in ref_domain else 0
    frames: List[Dict[str, object]] = []

    for frame in (0, 1, 2):
        orf = translate(nt, frame)
        if MOTIF not in orf:
            frames.append({"frame": frame, "motif_index": 0, "identity": 0.0,
                           "internal_stops": orf.count("*"), "orf_len": len(orf)})
            continue
        cols = needleman_wunsch(orf, ref_domain)
        pairs = [(i, j) for i, j in cols if i and j]
        if not pairs:
            frames.append({"frame": frame, "motif_index": 0, "identity": 0.0,
                           "internal_stops": orf.count("*"), "orf_len": len(orf)})
            continue
        same = sum(1 for i, j in pairs if orf[i - 1] == ref_domain[j - 1])
        d_start = min(i for i, _ in pairs)
        d_end = max(i for i, _ in pairs)
        span = orf[d_start - 1:d_end]
        frames.append({
            "frame": frame,
            "motif_index": orf.find(MOTIF) + 1,
            "identity": same / len(pairs),
            "internal_stops": span.count("*"),
            "orf_len": len(orf),
            "domain_start_orf": d_start,
            "domain_end_orf": d_end,
            "span_len": len(span),
        })

    usable = [f for f in frames if f["motif_index"]]
    if not usable:
        return {"strain": strain, "passed": False,
                "reason": "三个读框都找不到保守基序 GPYQP；核苷酸可能来自反向链、含大量 N，或不是 VP4 区段",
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

    ident, mism = identity_and_mismatches(domain, ref_domain)
    domain_motif_idx = domain.find(MOTIF) + 1 if MOTIF in domain else 0
    motif_shift = abs(domain_motif_idx - ref_motif_idx) if domain_motif_idx else 999

    # 逐残基 field -> VP4 等价编号
    cols = needleman_wunsch(domain, ref_domain)
    mapping = []
    for i, j in cols:
        if i and j:
            mapping.append([start + i - 1, ref_start + j - 1, domain[i - 1], ref_domain[j - 1]])
        elif i:
            mapping.append([start + i - 1, None, domain[i - 1], "-"])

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
        "mapping": mapping,
        "old_protein": old_info,
        "frames": frames,
        "gates": gate_results,
    }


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
            rec = analyse_strain(strain, nt, ref_domain, args.ref_start, args.ref_end, old_protein)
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
