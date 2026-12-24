# -*- coding: utf-8 -*-
"""compose_vp8_per_strain.py —— 每株 VP8* 按图13 格式拼「结构 + 四糖口袋结合 + 能量」。"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib import rcParams

rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'Arial']
rcParams['axes.unicode_minus'] = False

BASE = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output'
COLORS = {'A': '#2E5C8A', 'B': '#ED7D31', 'H': '#70AD47', 'LeY': '#8B5FBF'}

strains = [
    dict(sid='208162', dir='208162', label='P[8]（基线）',
         scores={'A': -6.296, 'B': -7.595, 'H': -7.171, 'LeY': -6.185}),
    dict(sid='23511021', dir='23511021', label='P[9]（3 核心突变）',
         scores={'A': -4.337, 'B': -4.217, 'H': -4.584, 'LeY': -4.668}),
    dict(sid='32325041800134P249VP4F', dir='32325041800134P249VP4F', label='P[14]（A 型对照）',
         scores={'A': -6.976, 'B': -6.617, 'H': -6.969, 'LeY': -6.619}),
]
glycans = ['A', 'B', 'H', 'LeY']

for st in strains:
    d = os.path.join(BASE, st['dir'], '05_figure')
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    panels = [
        (axes[0, 0], 'a', '结构图\n(突变位点)', st['sid'] + '_structure.png'),
        (axes[0, 1], 'b', '结合图 · A 型', st['sid'] + '_binding_A.png'),
        (axes[0, 2], 'c', '结合图 · B 型', st['sid'] + '_binding_B.png'),
        (axes[1, 0], 'd', '结合图 · H 型', st['sid'] + '_binding_H.png'),
        (axes[1, 1], 'e', '结合图 · LeY 型', st['sid'] + '_binding_LeY.png'),
    ]
    for ax, letter, title, fname in panels:
        ax.imshow(mpimg.imread(os.path.join(d, fname)))
        ax.set_axis_off()
        ax.text(0.012, 0.985, letter, transform=ax.transAxes, fontsize=22,
                fontweight='bold', va='top', ha='left', color='black')
        ax.set_title(title, fontsize=13, pad=6)

    # (f) 四糖型结合能柱状图
    ax = axes[1, 2]
    bars = ax.bar(glycans, [st['scores'][g] for g in glycans],
                  color=[COLORS[g] for g in glycans], edgecolor='black', linewidth=0.7)
    for b, v in zip(bars, [st['scores'][g] for g in glycans]):
        ax.text(b.get_x() + b.get_width() / 2, v - 0.05, f'{v:.2f}',
                ha='center', va='top', fontsize=9, fontweight='bold')
    ax.axhline(0, color='gray', linewidth=0.8)
    ax.set_ylim(-8.2, 0.2)
    ax.set_ylabel('结合能 (kcal/mol)', fontsize=11)
    ax.set_title('四糖型结合能', fontsize=13, pad=6)
    ax.text(0.02, 0.985, 'f', transform=ax.transAxes, fontsize=22,
            fontweight='bold', va='top', ha='left', color='black')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    fig.suptitle('轮状病毒 VP8* %s 结构-糖结合分析' % st['label'],
                 fontsize=16, fontweight='bold', y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(d, '%s_figure_combined.png' % st['sid'])
    fig.savefig(out, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('完成:', out)
