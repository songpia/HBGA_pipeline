# -*- coding: utf-8 -*-
"""compose_s09290_figure.py —— 拼接 6 张图为一张多面板 Figure（a–f）。"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib import rcParams

rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'Arial']
rcParams['axes.unicode_minus'] = False

FIGDIR = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output\S09290\05_figure'
OUT = os.path.join(FIGDIR, 'S09290_figure_combined.png')

panels = [
    ('a', '结构图\n(突变位点)', 'S09290_structure.png'),
    ('b', '结合图 · A 型', 'S09290_binding_A.png'),
    ('c', '结合图 · B 型', 'S09290_binding_B.png'),
    ('d', '结合图 · H 型', 'S09290_binding_H.png'),
    ('e', '结合图 · LeY 型', 'S09290_binding_LeY.png'),
    ('f', '四糖型结合能', 'S09290_binding_energy.png'),
]

fig, axes = plt.subplots(2, 3, figsize=(15, 10))
for ax, (letter, title, fname) in zip(axes.ravel(), panels):
    img = mpimg.imread(os.path.join(FIGDIR, fname))
    ax.imshow(img)
    ax.set_axis_off()
    # 左上角子图编号
    ax.text(0.012, 0.985, letter, transform=ax.transAxes,
            fontsize=22, fontweight='bold', va='top', ha='left',
            color='black')
    # 面板标题（顶部居中，仅前 5 个结构/结合图加，柱状图自带标题）
    if letter != 'f':
        ax.set_title(title, fontsize=13, pad=6)

fig.suptitle('S09290（诺如病毒 VP1）结构-糖结合分析',
             fontsize=16, fontweight='bold', y=0.99)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(OUT, dpi=300, bbox_inches='tight', facecolor='white')
print('拼接图完成:', OUT)
