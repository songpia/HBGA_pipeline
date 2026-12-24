# -*- coding: utf-8 -*-
"""extract_template_refs.py —— 生成「按基因型模板自身序列」的突变注释参考 FASTA。

以 Wa VP8*（config/ref/ref_fasta/VP8_ref.fasta，206 aa = VP8* 结构域 aa26-231）为统一
坐标框架。模板蛋白链残基编号与 VP4 全长编号的关系用「偏移量」直接换算（5CB7/4DRV 的
残基号 = VP4 全长；6K2O 为 VP4 = 残基号 + 63），把模板序列放置到对应区段：
  - 模板覆盖区用模板自身序列；
  - 两端未覆盖区用 Wa 序列补齐。

产物：config/ref/ref_fasta/VP8_ref_<PDB>.fasta（206 aa，VP8* 结构域坐标，ref_offset=26）。
"""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from Bio import SeqIO
from Bio.Seq import Seq

REF_PDB = ROOT / "config" / "ref" / "ref_pdb"
REF_FASTA = ROOT / "config" / "ref" / "ref_fasta"

AA3 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q',
       'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K',
       'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W',
       'TYR': 'Y', 'VAL': 'V'}

# 基因型 -> (模板 PDB, 蛋白链, VP4全长 = 残基号 + offset)
TEMPLATES = {
    'P[8]':  ('6K2O', 'A', 63),
    'P[6]':  ('5VX9', 'A', 0),
    'P[9]':  ('5CB7', 'A', 0),
    'P[14]': ('4DRV', 'A', 0),
}


def chain_sequence(pdb_path, chain):
    """提取蛋白链单字母序列与残基编号列表。"""
    import MDAnalysis as mda
    u = mda.Universe(str(pdb_path))
    sel = u.select_atoms(f'segid {chain} and protein')
    seq = ''.join(AA3.get(str(r.resname), 'X') for r in sel.residues)
    nums = [int(r.resid) for r in sel.residues]
    return seq, nums


def place_by_resnum(wa_seq, tpl_seq, tpl_nums, offset):
    """按 VP4全长 = 残基号 + offset 把模板序列放置到 Wa VP8* 框架。"""
    wa_list = list(wa_seq)
    replaced = in_range = 0
    for aa, rn in zip(tpl_seq, tpl_nums):
        vp4 = rn + offset
        dom = vp4 - 25  # VP4 全长 -> VP8* 域位置
        if 1 <= dom <= len(wa_list):
            in_range += 1
            if wa_list[dom - 1] != aa:
                wa_list[dom - 1] = aa
                replaced += 1
    return ''.join(wa_list), replaced, in_range, len(tpl_seq)


def main():
    wa = str(next(SeqIO.parse(str(REF_FASTA / "VP8_ref.fasta"), "fasta")).seq)
    print(f'Wa VP8* 结构域长度: {len(wa)}')

    for geno, (code, chain, offset) in TEMPLATES.items():
        pdb_path = REF_PDB / f"VP8_ref_{code}.pdb"
        tpl_seq, tpl_nums = chain_sequence(pdb_path, chain)
        hybrid, replaced, in_range, total = place_by_resnum(wa, tpl_seq, tpl_nums, offset)
        out = REF_FASTA / f"VP8_ref_{code}.fasta"
        SeqIO.write(SeqIO.SeqRecord(seq=Seq(hybrid), id=f"VP8_ref_{code}",
                                    description=f"genotype={geno} template={code} chain={chain} offset={offset}"),
                    str(out), "fasta")
        print(f'{geno} ({code}{chain}): 模板 {total} aa, 残基号 {min(tpl_nums)}..{max(tpl_nums)}, '
              f'offset={offset} -> VP4 {min(tpl_nums)+offset}..{max(tpl_nums)+offset}, '
              f'覆盖 {in_range}/{total}, 替换 {replaced} 残基 -> {out}')


if __name__ == "__main__":
    main()
