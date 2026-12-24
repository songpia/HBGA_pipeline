# -*- coding: utf-8 -*-
"""plot_vp8_energy.py —— 三株 VP8* 四糖型结合能分组柱状图。"""
import csv
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams

BASE = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output'
SUMMARY = os.path.join(BASE, 'summary.csv')
OUT = os.path.join(BASE, '23511021', '05_figure', 'VP8_binding_energy.png')

rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'Arial']
rcParams['axes.unicode_minus'] = False

strains = [
    ('208162', 'P[8]'),
    ('23511021', 'P[9]\n(3核心突变)'),
    ('32325041800134P249VP4F', 'P[14]'),
]
glycans = ['A', 'B', 'H', 'LeY']
colors = {'A': '#2E5C8A', 'B': '#ED7D31', 'H': '#70AD47', 'LeY': '#8B5FBF'}

scores = {}
with open(SUMMARY, encoding='utf-8-sig') as f:
    for r in csv.DictReader(f):
        if r['sample_id'] in dict(strains):
            try:
                scores[(r['sample_id'], r['glycan_type'])] = float(r['binding_score'])
            except (KeyError, ValueError):
                pass

x = np.arange(len(strains))
w = 0.2
fig, ax = plt.subplots(figsize=(7, 4.8), dpi=300)
for i, g in enumerate(glycans):
    vals = [scores.get((sid, g), 0.0) for sid, _ in strains]
    bars = ax.bar(x + (i - 1.5) * w, vals, w, label=g,
                  color=colors[g], edgecolor='black', linewidth=0.7)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v - 0.06, f'{v:.2f}',
                ha='center', va='top', fontsize=8, fontweight='bold')

ax.axhline(0, color='gray', linewidth=0.8)
ax.set_ylabel('结合能 (kcal/mol)', fontsize=12)
ax.set_xlabel('VP8* 毒株（P 型）', fontsize=12)
ax.set_title('轮状病毒 VP8* 与四种 HBGA 的结合能\n（AutoDock Vina，越负结合越强）', fontsize=13)
ax.set_xticks(x)
ax.set_xticklabels([s[1] for s in strains], fontsize=11)
ax.set_ylim(-8.2, 0.3)
ax.legend(title='HBGA 糖型', fontsize=10, title_fontsize=10)
ax.tick_params(labelsize=10)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

fig.tight_layout()
fig.savefig(OUT, dpi=300, bbox_inches='tight')
print('结合能图:', OUT)
