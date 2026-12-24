# -*- coding: utf-8 -*-
"""plot_s09290_energy.py —— S09290 四糖型结合能对比柱状图。"""
import csv
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams

BASE = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output'
SUMMARY = os.path.join(BASE, 'summary.csv')
OUT = os.path.join(BASE, 'S09290', '05_figure', 'S09290_binding_energy.png')

rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'Arial']
rcParams['axes.unicode_minus'] = False

# 读取 S09290 各糖型结合能
order = ['A', 'B', 'H', 'LeY']
scores = {}
with open(SUMMARY, encoding='utf-8-sig') as f:
    for r in csv.DictReader(f):
        if r['sample_id'] == 'S09290':
            g = r['glycan_type']
            try:
                scores[g] = float(r['binding_score'])
            except (KeyError, ValueError):
                pass

vals = [scores.get(g, 0.0) for g in order]

fig, ax = plt.subplots(figsize=(6, 4.5), dpi=300)
bars = ax.bar(order, vals, width=0.55,
              color=['#2E5C8A', '#ED7D31', '#70AD47', '#8B5FBF'],
              edgecolor='black', linewidth=0.8)
ax.axhline(0, color='gray', linewidth=0.8)
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width() / 2, v - 0.08,
            f'{v:.2f}', ha='center', va='top', fontsize=12, fontweight='bold')

ax.set_ylabel('结合能 (kcal/mol)', fontsize=13)
ax.set_xlabel('HBGA 糖型', fontsize=13)
ax.set_title('S09290 VP1 与四种 HBGA 的结合能\n（AutoDock Vina，越负结合越强）',
             fontsize=13)
ax.set_ylim(min(vals) - 0.5, 0.3)
ax.tick_params(labelsize=12)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

fig.tight_layout()
fig.savefig(OUT, dpi=300, bbox_inches='tight')
print('结合能柱状图完成:', OUT)
