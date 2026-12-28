# -*- coding: utf-8 -*-
"""genotyping.py —— 型别闸门（六级串行第 ① 级），支持"未知型别"盲测。

三种输入情形：
  1) 标签已给（如 "P[8]" / "GII.4"）：
     标签必须由自有序列证据支撑，否则 BLOCK/REWRITE（原有行为，未改动判据）。
  2) 标签为 UNKNOWN / AUTO / 空：
     走盲测定型。用同一套参考序列打分，只有
       一致率 ≥85% 且 与次优差 ≥10 个百分点 且 参考覆盖 ≥80%
     才输出 GENOTYPE_AUTO_ASSIGNED（INFO，并带 assign 字段供 main.py 采用）；
     60–85% 或差距不足 → GENOTYPE_ASSIGN_UNCONFIRMED（REWRITE，不赋值）；
     <60% → GENOTYPE_INSUFFICIENT（REWRITE，不赋值）。
  3) 参考集为空 → GENOTYPING_EVIDENCE_MISSING（BLOCK）。

参考序列来源两级：
  - baseline["typing_refs"][蛋白类型][基因型] = 参考 fasta 文件名（仅用于定型，
    不绑定模板/位点，因此可以登记 P[4] 这类"能定型但没有本型模板"的型别）；
  - baseline[蛋白类型].genotypes[*].templates 主 holo 模板自身的 VP8* 序列（原口径兜底）。
"""
from __future__ import annotations

import os
import re

from Bio import Align
from Bio import SeqIO

BLOCK, REWRITE, INFO, PASS = 'BLOCK', 'REWRITE', 'INFO', 'PASS'

UNKNOWN_LABELS = {'', 'UNKNOWN', 'AUTO', 'NA', 'N/A', 'NONE', 'UNASSIGNED', 'UNRESOLVED'}
ASSIGN_IDENTITY = 85.0     # 与协议 identity_borrow_policy「同型别可借」同门槛
ASSIGN_MARGIN = 10.0       # 百分点
REGION_IDENTITY = 60.0     # 「仅区域级」
MIN_REF_COVERAGE = 0.80    # 参考序列自身被覆盖比例

# VP1 P 结构域坐标（与 config.yaml domains.VP1.P_domain 一致）
VP1_P_START, VP1_P_END = 225, 530


def _align_stats(q: str, r: str) -> dict:
    """全局比对氨基酸一致率（%），并回报双方的覆盖跨度。"""
    if not q or not r:
        return {'identity': 0.0, 'ref_cov': 0.0, 'q_cov': 0.0, 'n_pairs': 0}
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -1
    a = aligner.align(q, r)[0]
    aq, ar = str(a[0]), str(a[1])
    ident = sum(1 for x, y in zip(aq, ar) if x == y and x != '-')
    pairs = sum(1 for x, y in zip(aq, ar) if x != '-' and y != '-')
    ref_cols = sum(1 for y in ar if y != '-')
    q_cols = sum(1 for x in aq if x != '-')
    return {
        'identity': (100.0 * ident / pairs) if pairs else 0.0,
        'ref_cov': ref_cols / len(r),
        'q_cov': q_cols / len(q),
        'n_pairs': pairs,
    }


def _aa_identity(q: str, r: str) -> float:
    """保留旧接口：仅返回一致率（%）。"""
    return _align_stats(q, r)['identity']


def _load_first(path: str) -> str:
    rec = next(SeqIO.parse(path, 'fasta'), None)
    return str(rec.seq) if rec else ''


def reference_sequences(baseline: dict, ref_fasta_dir: str, protein_type: str) -> dict[str, str]:
    """返回 {基因型: 参考序列}；typing_refs 优先，模板派生兜底。"""
    key = 'VP8*' if protein_type in ('VP4', 'VP8*') else protein_type
    out: dict[str, str] = {}

    typing_refs = (((baseline or {}).get('typing_refs') or {}).get(key) or {})
    for geno, fname in typing_refs.items():
        fp = os.path.join(ref_fasta_dir, fname)
        if os.path.exists(fp):
            seq = _load_first(fp)
            if seq:
                out[geno] = seq

    block = (baseline or {}).get(key) or {}
    for geno, entry in (block.get('genotypes') or {}).items():
        if geno in out:
            continue
        prim = None
        for t in (entry.get('templates') or []):
            pdb = t.get('pdb') if isinstance(t, dict) else t
            state = t.get('state', 'holo') if isinstance(t, dict) else 'holo'
            if state != 'apo':
                prim = pdb
                break
        if not prim:
            continue
        fp = os.path.join(ref_fasta_dir, f"VP8_ref_{prim}.fasta")
        if os.path.exists(fp):
            seq = _load_first(fp)
            if seq:
                out[geno] = seq
    return out


def _normalize_label(label: str, protein_type: str) -> str:
    text = str(label or '').strip()
    if protein_type in ('VP4', 'VP8*'):
        m = re.search(r'P\s*\[\s*(\d+)\s*\]', text)
        return f'P[{m.group(1)}]' if m else text
    return text.upper()


def _is_unknown(label: str) -> bool:
    return str(label or '').strip().upper() in UNKNOWN_LABELS


def _query_for(protein_type: str, seq: str) -> str:
    if protein_type == 'VP1':
        return seq[VP1_P_START - 1:VP1_P_END]
    return seq


def check_genotyping(sample: dict, baseline: dict, ref_fasta_dir: str,
                     genotyping_cfg: dict | None = None) -> list[dict]:
    """对单个样本做型别闸门 / 盲测定型，返回 finding 列表。

    finding: {code, level, message, required, assign?}
    """
    cfg = genotyping_cfg or {}
    min_margin = float(cfg.get('min_margin', ASSIGN_MARGIN))
    pt = sample.get('protein_type', '')
    if pt not in ('VP4', 'VP8*', 'VP1'):
        return []

    refs = reference_sequences(baseline, ref_fasta_dir, pt)
    if not refs:
        return [{'code': 'GENOTYPING_EVIDENCE_MISSING', 'level': BLOCK,
                 'message': '无任何基因型参考序列可比，型别无法由自有序列支撑',
                 'required': '补充各基因型参考序列（typing_refs）'}]

    query = _query_for(pt, sample.get('seq', ''))
    scored = sorted((({'genotype': g, **_align_stats(query, r)}) for g, r in refs.items()),
                    key=lambda d: -d['identity'])
    covered = [d for d in scored if d['ref_cov'] >= MIN_REF_COVERAGE] or scored
    best = covered[0]
    second = covered[1] if len(covered) > 1 else {'genotype': '-', 'identity': 0.0}
    margin = best['identity'] - second['identity']
    sid = sample.get('sample_id')
    label = sample.get('genotype', '')

    # ---- 情形 2：未知标签 → 盲测定型 ----
    if _is_unknown(label):
        if best['identity'] >= ASSIGN_IDENTITY and margin >= ASSIGN_MARGIN:
            return [{'code': 'GENOTYPE_AUTO_ASSIGNED', 'level': INFO,
                     'assign': best['genotype'],
                     'message': (f'{sid} 无型别标签，序列与 {best["genotype"]} 参考一致率 '
                                 f'{best["identity"]:.2f}%（次优 {second["genotype"]} '
                                 f'{second["identity"]:.2f}%，差 {margin:.2f} 个百分点，参考覆盖 '
                                 f'{best["ref_cov"]*100:.0f}%），自动定为本型'),
                     'required': ''}]
        if best['identity'] >= REGION_IDENTITY:
            return [{'code': 'GENOTYPE_ASSIGN_UNCONFIRMED', 'level': REWRITE,
                     'message': (f'{sid} 无型别标签；最佳 {best["genotype"]} {best["identity"]:.2f}% 与次优 '
                                 f'{second["genotype"]} {second["identity"]:.2f}% 仅差 {margin:.2f} 个百分点'
                                 f'（或未达 {ASSIGN_IDENTITY:.0f}% 门槛），只能到区域级，不能定为本型'),
                     'required': '补全长 VP4 或全基因组分型；或补该候选型的参考序列后再绑定位点/模板'}]
        return [{'code': 'GENOTYPE_INSUFFICIENT', 'level': REWRITE,
                 'message': (f'{sid} 无型别标签；与全部参考的一致率均 <{REGION_IDENTITY:.0f}%'
                             f'（最佳 {best["genotype"]} {best["identity"]:.2f}%），当前参考集不覆盖该序列'),
                 'required': '扩充参考集（该基因群/基因型）或改用全基因组/分型专用方法'}]

    # ---- 情形 1：标签已给 → 标签必须被自有序列支撑（原判据） ----
    label_g = _normalize_label(label, pt)
    findings: list[dict] = []
    if best['genotype'] != label_g and margin >= min_margin:
        findings.append({
            'code': 'LABEL_GENOTYPE_INCONSISTENT', 'level': BLOCK,
            'message': (f'{sid} 标签为 {label}，但自有序列与 {best["genotype"]} 参考一致率 '
                        f'{best["identity"]:.2f}% 最高（次优 {second["genotype"]} '
                        f'{second["identity"]:.2f}%，差 {margin:.2f} 个百分点）'),
            'required': f'按序列定型结果 {best["genotype"]} 重新绑定模板与口袋残基集，再建模/注释'})
    elif best['genotype'] == label_g and best['identity'] >= REGION_IDENTITY and margin < min_margin:
        findings.append({
            'code': 'GENOTYPE_MARGIN_THIN', 'level': REWRITE,
            'message': (f'{sid} 最佳 {best["genotype"]} {best["identity"]:.2f}% 与次优 '
                        f'{second["genotype"]} {second["identity"]:.2f}% 仅差 {margin:.2f} 个百分点'),
            'required': f'差值需 >= {min_margin:.0f} 个百分点，或补全长 VP4/全基因组分型'})
    elif best['genotype'] != label_g:
        findings.append({
            'code': 'GENOTYPE_MARGIN_THIN', 'level': REWRITE,
            'message': (f'{sid} 最佳 {best["genotype"]} {best["identity"]:.2f}% 与次优 '
                        f'{second["genotype"]} {second["identity"]:.2f}% 仅差 {margin:.2f} 个百分点，且未达定型门槛'),
            'required': f'差值需 >= {min_margin:.0f} 个百分点，或补全长 VP4/全基因组分型'})
    return findings
