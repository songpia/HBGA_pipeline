# -*- coding: utf-8 -*-
"""compose_vp8_figure.py —— VP8* 三株 × 四糖型 完整多面板 Figure。"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib import rcParams

rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'Arial']
rcParams['axes.unicode_minus'] = False

BASE = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output'
FIG = {
    'P8': os.path.join(BASE, '208162', '05_figure'),
    'P9': os.path.join(BASE, '23511021', '05_figure'),
    'P14': os.path.join(BASE, '32325041800134P249VP4F', '05_figure'),
}
OUT = os.path.join(BASE, 'VP8_strains_figure_combined.png')

# 行：三株；列：结构 + A/B/H/LeY 四种糖
strains = [
    ('P[8]（基线）', 'P8', '208162_cartoon.png', '208162_{g}-HBGA_binding_detail.png'),
    ('P[9]（3 核心突变）', 'P9', 'VP8_P9_structure.png', '23511021_{g}-HBGA_binding_detail.png'),
    ('P[14]（对照）', 'P14', '32325041800134P249VP4F_cartoon.png', '32325041800134P249VP4F_{g}-HBGA_binding_detail.png'),
]
glycans = ['A', 'B', 'H', 'LeY']
score = {
    ('P8', 'A'): '−6.30', ('P8', 'B'): '−7.60*', ('P8', 'H'): '−7.17*', ('P8', 'LeY'): '−6.19',
    ('P9', 'A'): '−4.34', ('P9', 'B'): '−4.22*', ('P9', 'H'): '−4.58*', ('P9', 'LeY'): '−4.67',
    ('P14', 'A'): '−6.98', ('P14', 'B'): '−6.62', ('P14', 'H'): '−6.97', ('P14', 'LeY'): '−6.62',
}

fig = plt.figure(figsize=(19, 15))
gs = fig.add_gridspec(4, 5, height_ratios=[1, 1, 1, 0.85], hspace=0.42, wspace=0.18)

letters = 'abcdefghijklmnop'
idx = 0
for r, (label, key, struct, pat) in enumerate(strains):
    # 结构面板（第 0 列）
    ax = fig.add_subplot(gs[r, 0])
    ax.imshow(mpimg.imread(os.path.join(FIG[key], struct)))
    ax.set_axis_off()
    ax.text(0.012, 0.985, letters[idx], transform=ax.transAxes, fontsize=18,
            fontweight='bold', va='top', ha='left', color='black')
    ax.set_title(f'{label}\n结构', fontsize=11, pad=4)
    idx += 1
    # 四糖结合面板（第 1–4 列）
    for c, g in enumerate(glycans):
        ax = fig.add_subplot(gs[r, c + 1])
        ax.imshow(mpimg.imread(os.path.join(FIG[key], pat.format(g=g))))
        ax.set_axis_off()
        ax.text(0.012, 0.985, letters[idx], transform=ax.transAxes, fontsize=18,
                fontweight='bold', va='top', ha='left', color='black')
        ax.set_title(f'{g} 型 · {score[(key, g)]}', fontsize=11, pad=4)
        idx += 1

# 底部能量对比（跨全宽）
ax = fig.add_subplot(gs[3, :])
ax.imshow(mpimg.imread(os.path.join(FIG['P9'], 'VP8_binding_energy.png')))
ax.set_axis_off()
ax.text(0.005, 0.985, letters[idx], transform=ax.transAxes, fontsize=18,
        fontweight='bold', va='top', ha='left', color='black')

fig.suptitle('轮状病毒 VP8* 三株与四种 HBGA 的结构-糖结合分析',
             fontsize=17, fontweight='bold', y=0.995)
fig.savefig(OUT, dpi=300, bbox_inches='tight', facecolor='white')
print('完整拼接图完成:', OUT)
