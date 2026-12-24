# -*- coding: utf-8 -*-
"""render_s09290.py —— PyMOL 渲染 S09290 发表级结构图 + 4 糖型结合图。

模型 resnum 为 P 结构域局部编号(1-306)，全长 = 局部 + 224。
关键残基（局部编号）：
  150 = S374D（核心口袋 + 文献功能位点）
  165 = Y389I（文献功能位点）
  171 = N395D（文献功能位点）
"""
import os
import pymol
from pymol import cmd

pymol.finish_launching(['pymol', '-cq'])

BASE = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output\S09290'
MODEL = os.path.join(BASE, '02_model', 'modeller_model.pdb')
DOCK = os.path.join(BASE, '04_glycan_dock')
OUT = os.path.join(BASE, '05_figure')

MUT = 'resi 150+165+171'
BIND = 'resi 53+54+55+58+102+103+104+110+116+119+120'

GLYCANS = ['A', 'B', 'H', 'LeY']


def _style():
    cmd.bg_color('white')
    cmd.set('ray_opaque_background', 1)
    cmd.set('ray_shadows', 1)
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('cartoon_transparency', 0.0)
    cmd.set('stick_ball', 0)
    cmd.set('stick_radius', 0.16)


def _label_mutations():
    """给三处突变残基的 CA 加文字标签。"""
    for resi, txt in [(150, 'S374D'), (165, 'Y389I'), (171, 'N395D')]:
        sel = f'resi {resi} and name CA'
        cmd.label(sel, f'"{txt}"')
        cmd.set('label_color', 'firebrick', sel)
        cmd.set('label_size', 26, sel)


def render_structure():
    cmd.reinitialize()
    _style()
    cmd.load(MODEL, 's')
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer')
    cmd.color('gray85', 'polymer')
    cmd.select('mut', f'{MUT} and polymer')
    cmd.show('sticks', 'mut')
    cmd.util.cnc('mut')
    cmd.color('firebrick', 'mut and elem C')
    cmd.set('stick_radius', 0.22, 'mut')
    _label_mutations()
    cmd.zoom('mut', 5)
    cmd.ray(2000, 2000)
    cmd.png(os.path.join(OUT, 'S09290_structure.png'), dpi=300)
    print('结构图完成:', os.path.join(OUT, 'S09290_structure.png'))


def render_binding(gly):
    cmd.reinitialize()
    _style()
    pose = os.path.join(DOCK, f'{gly}-HBGA', 'vina_pose.pdb')
    cmd.load(pose, 'c')
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer')
    cmd.color('lightblue', 'polymer')
    # 糖配体棍棒（元素着色）
    cmd.show('sticks', 'resn UNL')
    cmd.util.cnc('resn UNL')
    cmd.color('cyan', 'resn UNL and elem C')
    cmd.color('red', 'resn UNL and elem O')
    cmd.color('blue', 'resn UNL and elem N')
    cmd.set('stick_radius', 0.24, 'resn UNL')
    # 结合残基（黄）
    cmd.select('bind', f'{BIND} and polymer')
    cmd.show('sticks', 'bind')
    cmd.util.cnc('bind')
    cmd.color('yellow', 'bind and elem C')
    # 突变残基（红）
    cmd.select('mut', f'{MUT} and polymer')
    cmd.show('sticks', 'mut')
    cmd.util.cnc('mut')
    cmd.color('firebrick', 'mut and elem C')
    cmd.set('stick_radius', 0.24, 'mut')
    # 半透明表面
    cmd.show('surface', 'polymer')
    cmd.set('surface_color', 'white', 'polymer')
    cmd.set('transparency', 0.82, 'polymer')
    cmd.set('surface_quality', 1)
    _label_mutations()
    cmd.zoom('resn UNL', 7)
    cmd.orient('resn UNL')
    cmd.ray(2400, 2400)
    out = os.path.join(OUT, f'S09290_binding_{gly}.png')
    cmd.png(out, dpi=300)
    print(f'{gly} 结合图完成:', out)


render_structure()
for g in GLYCANS:
    render_binding(g)
cmd.quit()
print('全部完成')
