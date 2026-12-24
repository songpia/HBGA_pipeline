# -*- coding: utf-8 -*-
"""prepare_hbga_subset.py —— 生成 HBGA 3D 分析「精简子集」清单 + 输入 fasta。

入选规则：
  1) 轮状 VP8*：P[8]（唯一校准 HBGA）+ P[9]（A 型 HBGA，R154K，标记未校准）；
  2) 诺如 VP1：GII 且核心结合位点（S343/T344/R345/D374）相对 GII.4 发生变异，
     按「核心位点变异签名」聚类，每组取代表株（≤3 条/组）。

输出：output/hbga_subset.fasta + 打印清单。
"""
import csv
import os
from collections import Counter, defaultdict
from Bio import SeqIO

BASE = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output'
INPUT_FA = os.path.join(BASE, 'hbga_input.fasta')
CSV = r'C:\Users\ljs\Documents\Trae-CN\default\gastro_virus_surveillance\output\evolution\HBGA_VP1_位点突变.csv'
OUT_FA = os.path.join(BASE, 'hbga_subset.fasta')


def main():
    recs = list(SeqIO.parse(INPUT_FA, 'fasta'))
    by_id = {r.id.split('|')[0]: r for r in recs}
    geno = {r.id.split('|')[0]: r.id.split('|')[2] for r in recs}

    # 1) VP8*：P[8] + P[9]（同一标本多片段去重，取最长）
    v8 = [r for r in recs if '|VP8*|' in r.id and r.id.split('|')[2] in ('P[8]', 'P[9]')]
    best = {}
    for r in v8:
        key = (r.id.split('|')[0], r.id.split('|')[2])
        if key not in best or len(r.seq) > len(best[key].seq):
            best[key] = r
    v8 = sorted(best.values(), key=lambda r: r.id.split('|')[2])

    # 2) VP1：GII + 核心变异，按签名聚类
    rows = list(csv.DictReader(open(CSV, encoding='utf-8-sig')))
    groups = defaultdict(list)
    for r in rows:
        sid = r['毒株'].split('|')[0]
        if geno.get(sid) != 'GII':
            continue
        core = [m for m in r['HBGA位点突变'].split('; ') if '核心' in m]
        if not core:
            continue
        sig = tuple(m.split('(')[0] for m in core)
        groups[sig].append((sid, r['长度aa']))

    subset = list(v8)
    chosen_v1 = []
    for sig, members in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        reps = members[:3]  # 每组最多 3 条代表
        chosen_v1.extend(reps)
        subset.extend([by_id[sid] for sid, _ in reps])

    SeqIO.write(subset, OUT_FA, 'fasta')

    # 打印清单
    print(f'=== 精简子集清单（共 {len(subset)} 条）===')
    print(f'\n【轮状 VP8*】{len(v8)} 条：')
    for r in v8:
        print(f'  {r.id}')
    print(f'\n【诺如 VP1】{len(chosen_v1)} 条（GII 核心位点变异，按签名聚类取代表）：')
    for sig, members in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        reps = members[:3]
        tag = f"（组内 {len(members)} 条，取 {len(reps)} 代表）"
        print(f'  {",".join(sig)} {tag}:')
        for sid, L in reps:
            print(f'    - {sid} ({L}aa)')
    print(f'\n已写入 {OUT_FA}')


if __name__ == '__main__':
    main()
