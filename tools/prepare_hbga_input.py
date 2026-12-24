# -*- coding: utf-8 -*-
"""prepare_hbga_input.py —— 把进化/分型筛出的目标序列整理成 HBGA 管线输入 FASTA。

管线输入格式：>sample_id|protein_type|genotype，seq 为【氨基酸】序列。
  - 轮状 VP4 研究株（VP8* 区段） -> protein_type=VP8*，genotype 带 P 型
  - 诺如全长 VP1（从全基因组提取） -> protein_type=VP1，genotype=GI/GII 粗分

输出：output/hbga_input.fasta（供 main.py --fasta 使用）
"""
import os
import re
import sys
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = r'C:\Users\ljs\Documents\Trae-CN\default'
EVO = os.path.join(ROOT, 'gastro_virus_surveillance', 'output', 'evolution')
VP4_FA = os.path.join(EVO, 'VP4_入选.fasta')
NOV_VP1_FA = os.path.join(EVO, 'NoV_VP1_提取.fasta')
REF_VP1_AA = os.path.join(ROOT, '专题分析', '诺如病毒', 'ref', 'GII4_VA387_VP1_full.fasta')
OUT = os.path.join(ROOT, 'HBGA_pipeline', 'output', 'hbga_input.fasta')


def translate(nt):
    """最长 ORF 翻译（+/- 链）。"""
    def _orf(s):
        best = ''
        for f in range(3):
            t = s[f:]
            t = t[:len(t) - len(t) % 3]
            aa = str(Seq(t).translate())
            for seg in aa.split('*'):
                if len(seg) > len(best):
                    best = seg
        return best
    fwd = _orf(nt)
    rev = _orf(str(Seq(nt).reverse_complement()))
    return fwd if len(fwd) >= len(rev) else rev


def extract_ptype(name):
    m = re.search(r'P\s*\[?(\d+)\]?', name)
    return f'P[{m.group(1)}]' if m else 'P[?]'


def nov_genogroup(prot, ref_aa):
    """粗略判 GI/GII：与 GII.4 全长参考同一性。"""
    from Bio import Align
    a = Align.PairwiseAligner()
    a.mode = 'global'
    a.open_gap_score = -10
    a.extend_gap_score = -0.5
    aln = a.align(prot, ref_aa)[0]
    ident = sum(1 for x, y in zip(aln[0], aln[1]) if x == y and x != '-') / max(len(aln[0]), 1)
    return 'GII' if ident >= 0.55 else 'GI'


def main():
    ref_aa = str(next(SeqIO.parse(REF_VP1_AA, 'fasta')).seq).upper()
    recs_out = []

    # 1) 轮状 VP8*（研究株）
    for r in SeqIO.parse(VP4_FA, 'fasta'):
        if '|ref|' in r.id:
            continue
        prot = translate(str(r.seq))
        if len(prot) < 100:
            continue
        ptype = extract_ptype(r.id)
        num = r.id.split('|')[-1]
        recs_out.append(SeqIO.SeqRecord(Seq(prot), id=f'{num}|VP8*|{ptype}', description=''))

    # 2) 诺如 VP1（全长）
    for r in SeqIO.parse(NOV_VP1_FA, 'fasta'):
        prot = translate(str(r.seq))
        if len(prot) < 300:
            continue
        gg = nov_genogroup(prot, ref_aa)
        num = r.id.split('|')[0]
        recs_out.append(SeqIO.SeqRecord(Seq(prot), id=f'{num}|VP1|{gg}', description=''))

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    SeqIO.write(recs_out, OUT, 'fasta')
    n8 = sum(1 for r in recs_out if '|VP8*|' in r.id)
    n1 = sum(1 for r in recs_out if '|VP1|' in r.id)
    print(f'[完成] 写入 {OUT}')
    print(f'  VP8*: {n8} 条；VP1: {n1} 条；合计 {len(recs_out)} 条')


if __name__ == '__main__':
    main()
