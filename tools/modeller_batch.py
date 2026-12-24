# -*- coding: utf-8 -*-
"""modeller_batch.py —— 用 Modeller 对目标序列做同源建模（本地，license key 已配置）。

模板映射（按基因型，与 genotype_baseline.json 一致）：
  - VP8* / VP4（轮状）：
      P[8]  -> 6K2O（Rotateq P[8] VP8* + LNFP1，site_3）
      P[9]  -> 5CB7（K8 VP8* + A 三糖，site_1，诱导契合用结合态）
      P[14] -> 4DRV（HAL1166 VP8* + A 三糖，1.5Å，site_1）
  - VP1 -> P 结构域(aa225-530) -> 模板 VP1_ref_2OBR.pdb（诺如 GII.4 P 域 + HBGA）

产物：output/{sample_id}/02_model/modeller_model.pdb
      随后 HBGA 管线以 use_esmfold_network=false 运行时，会经「provided」模式直接读取。

用法（用 hbga 环境 python，含 modeller）：
  python tools/modeller_batch.py output/hbga_input.fasta
"""
import os
import sys
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'src'))

# 配置 Modeller license key（本机环境变量；key 来自用户 salilab 授权邮件）
os.environ.setdefault('KEY_MODELLER', 'MODELIRANJE')

from modeller import Environ, Alignment, Model, log
from modeller.automodel import AutoModel

from seq_proc import read_input, cut_domain, active_domain, extract_p_type

TEMPLATE_DIR = os.path.join(ROOT, 'config', 'ref', 'ref_pdb')

# 轮状 VP8* 基因型 → (模板 PDB ID, 蛋白链)
VP8_GENOTYPE_TEMPLATE = {
    'P[8]':  ('6K2O', 'A'),
    'P[6]':  ('5VX9', 'A'),
    'P[9]':  ('5CB7', 'A'),
    'P[14]': ('4DRV', 'A'),
}

# 诺如 VP1 → (模板 PDB ID, 蛋白链)
VP1_TEMPLATE = ('2OBR', 'A')

DOMAINS = {
    'VP4': {'VP8_star': [26, 231], 'VP5_star': [232, -1]},
    'VP1': {'S_domain': [1, 224], 'P_domain': [225, 530]},
}


def _clean_template_chain(template_pdb, chain, out_path):
    """只保留模板蛋白链（去水/配体/离子），写为干净 PDB 供 Modeller 使用。"""
    import MDAnalysis as mda
    u = mda.Universe(template_pdb)
    sel = u.select_atoms(f'segid {chain} and protein')
    if len(sel) == 0:
        raise RuntimeError(f'{template_pdb} 无 segid {chain} 蛋白原子')
    sel.write(out_path)
    return out_path


def build_model(target_seq, template_pdb, template_code, chain, out_dir):
    """单条目标序列 -> 同源建模 -> 返回模型 PDB 路径。"""
    os.makedirs(out_dir, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(out_dir)
    try:
        clean_pdb = template_code + '.pdb'
        _clean_template_chain(template_pdb, chain, clean_pdb)
        env = Environ()
        aln = Alignment(env)
        mdl = Model(env, file=clean_pdb)
        aln.append_model(mdl, align_codes=template_code, atom_files=clean_pdb)
        aln.append_sequence(target_seq)
        aln[-1].code = 'target'
        aln.align2d(max_gap_length=50)
        ali = f'target-{template_code}.ali'
        aln.write(file=ali, alignment_format='PIR')

        a = AutoModel(env, alnfile=ali, knowns=template_code, sequence='target')
        a.starting_model = 1
        a.ending_model = 1
        a.make()
        pdb = os.path.join(out_dir, 'target.B99990001.pdb')
        final = None
        if os.path.exists(pdb):
            final = os.path.join(out_dir, 'modeller_model.pdb')
            shutil.move(pdb, final)
        # 清理模板与 Modeller 临时文件，只留 modeller_model.pdb（避免管线误用模板 PDB）
        for fn in os.listdir(out_dir):
            if fn != 'modeller_model.pdb':
                try:
                    os.remove(os.path.join(out_dir, fn))
                except OSError:
                    pass
        return final
    finally:
        os.chdir(cwd)


def resolve_template(sample):
    """按蛋白类型 + 基因型解析模板。返回 (template_pdb, template_code, chain) 或 None。"""
    pt = sample['protein_type']
    if pt in ('VP4', 'VP8*'):
        p_type = extract_p_type(sample.get('genotype', ''))
        tpl = VP8_GENOTYPE_TEMPLATE.get(p_type)
        if not tpl:
            return None
        code, chain = tpl
        return os.path.join(TEMPLATE_DIR, f'VP8_ref_{code}.pdb'), code, chain
    if pt == 'VP1':
        code, chain = VP1_TEMPLATE
        return os.path.join(TEMPLATE_DIR, f'VP1_ref_{code}.pdb'), code, chain
    return None


def main(fasta_path):
    log.verbose()
    samples = read_input(fasta_path=fasta_path)
    output_root = os.path.join(ROOT, 'output')
    ok = fail = skip = 0
    seen = set()
    for s in samples:
        sid = s['sample_id']
        pt = s['protein_type']
        key = (sid, pt)
        if key in seen:
            continue  # 去重（同一株可能在输入中重复）
        seen.add(key)
        tpl = resolve_template(s)
        if not tpl:
            print(f'[跳过] {sid} ({pt}, {s.get("genotype")}): 无对应基因型模板')
            skip += 1
            continue
        template_pdb, code, chain = tpl
        if not os.path.exists(template_pdb):
            print(f'[跳过] {sid} ({pt}): 模板 {template_pdb} 不存在')
            skip += 1
            continue
        cut = cut_domain(pt, s['seq'].upper(), DOMAINS)
        act = active_domain(pt, cut['segments'])
        act_seq = cut['segments'].get(act, '')
        out_dir = os.path.join(output_root, sid, '02_model')
        try:
            pdb = build_model(act_seq, template_pdb, code, chain, out_dir)
            if pdb:
                print(f'[OK] {sid} ({pt}, {s.get("genotype")}) -> 模板 {code} -> {pdb} ({len(act_seq)}aa)')
                ok += 1
            else:
                print(f'[失败] {sid} ({pt}): 未生成模型')
                fail += 1
        except Exception as e:
            print(f'[错误] {sid} ({pt}): {e}')
            fail += 1
    print(f'[完成] 成功 {ok} / 失败 {fail} / 跳过 {skip} / 去重后共 {len(seen)}')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, 'output', 'hbga_input.fasta'))
