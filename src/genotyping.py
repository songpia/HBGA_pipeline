# -*- coding: utf-8 -*-
"""genotyping.py —— 型别标签闸门（六级串行第 ① 级）。

标签必须由「自有序列证据」支撑：把 query 与各基因型模板自身的 VP8* 参考序列
逐一比对，取最高/次高一致率，判：
  - 最佳匹配基因型 != 标签基因型 且 差 ≥ 阈值  -> LABEL_GENOTYPE_INCONSISTENT（阻断）
  - 最佳/次高差距过小                              -> GENOTYPE_MARGIN_THIN（须改写）
  - 无任何参考可比                                -> GENOTYPING_EVIDENCE_MISSING（阻断）

阻断项会经 main.py 级联到建模/对接/结论，避免「标签错 → 模板错 → 口袋错 → 结论错」。
"""
from __future__ import annotations

import os
from pathlib import Path

from Bio import SeqIO
from Bio import Align

BLOCK, REWRITE, PASS = 'BLOCK', 'REWRITE', 'PASS'


def _aa_identity(q: str, r: str) -> float:
    """全局比对氨基酸一致率（%）。"""
    if not q or not r:
        return 0.0
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -1
    a = aligner.align(q, r)[0]
    aq, ar = str(a[0]), str(a[1])
    ident = sum(1 for x, y in zip(aq, ar) if x == y and x != '-')
    pairs = sum(1 for x, y in zip(aq, ar) if x != '-' and y != '-')
    return 100.0 * ident / pairs if pairs else 0.0


def reference_sequences(baseline: dict, ref_fasta_dir: str, protein_type: str) -> dict[str, str]:
    """返回 {基因型: 参考序列}。参考 = 该基因型主 holo 模板自身的 VP8* 序列。

    baseline 结构：{蛋白类型: {genotypes: {基因型: {templates: [{pdb, state, ...}]}}}}
    """
    key = 'VP8*' if protein_type in ('VP4', 'VP8*') else protein_type
    block = (baseline or {}).get(key) or {}
    out = {}
    for geno, entry in (block.get('genotypes') or {}).items():
        tpls = entry.get('templates') or []
        prim = None
        for t in tpls:
            pdb = t.get('pdb') if isinstance(t, dict) else t
            state = t.get('state', 'holo') if isinstance(t, dict) else 'holo'
            if state != 'apo':
                prim = pdb
                break
        if not prim:
            continue
        fp = os.path.join(ref_fasta_dir, f"VP8_ref_{prim}.fasta")
        if os.path.exists(fp):
            rec = next(SeqIO.parse(fp, 'fasta'), None)
            if rec:
                out[geno] = str(rec.seq)
    return out


def check_genotyping(sample: dict, baseline: dict, ref_fasta_dir: str,
                     genotyping_cfg: dict | None = None) -> list[dict]:
    """对单个样本做型别标签闸门，返回 finding 列表。

    sample 需含 protein_type、genotype、seq（或 act_seq）。
    finding: {code, level, message, required}
    """
    cfg = genotyping_cfg or {}
    min_margin = float(cfg.get('min_margin', 10.0))
    pt = sample.get('protein_type', '')
    if pt not in ('VP4', 'VP8*'):
        return []  # 非轮状 VP8* 不在此闸门范围

    refs = reference_sequences(baseline, ref_fasta_dir, pt)
    if not refs:
        return [{'code': 'GENOTYPING_EVIDENCE_MISSING', 'level': BLOCK,
                 'message': '无任何基因型模板参考序列可比，型别标签无法由自有序列支撑',
                 'required': '补充各基因型模板的 VP8* 参考序列'}]

    query = sample.get('seq', '')
    scored = sorted(((g, _aa_identity(query, r)) for g, r in refs.items()),
                    key=lambda kv: -kv[1])
    (best_g, best_i), (second_g, second_i) = scored[0], scored[1] if len(scored) > 1 else (None, 0.0)

    findings = []
    label = sample.get('genotype', '')
    if best_g != label and (best_i - second_i) >= min_margin:
        findings.append({
            'code': 'LABEL_GENOTYPE_INCONSISTENT', 'level': BLOCK,
            'message': (f'{sample.get("sample_id")} 标签为 {label}，但自有序列与 '
                        f'{best_g} 模板参考一致率 {best_i:.2f}% 最高（次优 {second_g} '
                        f'{second_i:.2f}%，差 {best_i - second_i:.2f} 个百分点）'),
            'required': f'按序列定型结果 {best_g} 重新绑定模板与口袋残基集，再建模/注释'})
    elif best_g == label and best_i >= min_margin + second_i:
        pass  # 标签与最佳一致，且差距足够
    elif best_i - second_i < min_margin:
        findings.append({
            'code': 'GENOTYPE_MARGIN_THIN', 'level': REWRITE,
            'message': (f'{sample.get("sample_id")} 最佳 {best_g} {best_i:.2f}% 与次优 '
                        f'{second_g} {second_i:.2f}% 仅差 {best_i - second_i:.2f} 个百分点'),
            'required': f'差值需 >= {min_margin} 个百分点，或补全长 VP4/全基因组分型'})

    return findings
