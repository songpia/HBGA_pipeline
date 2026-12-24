# -*- coding: utf-8 -*-
"""render_vp8.py —— PyMOL 渲染 VP8* 结构图与结合图（P[9] 23511021 为重点）。

模型 resnum 为局部编号，全长 VP4 = 局部 + 25（VP8* 起点 aa26）。
核心糖结合残基（6K2O 实测，全长→局部）：
  R154→129, R155→130, R172→147, W174→149, T184→159, T185→160,
  R209→184, E212→187, N216→191
P[9] 核心口袋突变（全长→局部）：
  A174S→149, S185T→160, I209M→184
"""
import os
import pymol
from pymol import cmd

pymol.finish_launching(['pymol', '-cq'])

BASE = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output'
OUT = os.path.join(BASE, '23511021', '05_figure')
os.makedirs(OUT, exist_ok=True)

CORE = 'resi 129+130+147+149+159+160+184+187+191'      # 全部核心糖结合残基
MUT = 'resi 149+160+184'                                 # P[9] 突变的核心残基


def _style():
    cmd.bg_color('white')
    cmd.set('ray_opaque_background', 1)
    cmd.set('ray_shadows', 1)
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('stick_ball', 0)
    cmd.set('stick_radius', 0.16)


def render_structure():
    cmd.reinitialize()
    _style()
    cmd.load(os.path.join(BASE, '23511021', '02_model', 'modeller_model.pdb'), 's')
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer')
    cmd.color('gray85', 'polymer')
    cmd.select('mut', f'{MUT} and polymer')
    cmd.show('sticks', 'mut')
    cmd.util.cnc('mut')
    cmd.color('firebrick', 'mut and elem C')
    cmd.set('stick_radius', 0.24, 'mut')
    for resi, txt in [(149, 'A174S'), (160, 'S185T'), (184, 'I209M')]:
        sel = f'resi {resi} and name CA'
        cmd.label(sel, f'"{txt}"')
        cmd.set('label_color', 'firebrick', sel)
        cmd.set('label_size', 26, sel)
    cmd.zoom('mut', 5)
    cmd.ray(2000, 2000)
    cmd.png(os.path.join(OUT, 'VP8_P9_structure.png'), dpi=300)
    print('结构图:', os.path.join(OUT, 'VP8_P9_structure.png'))


def render_binding():
    cmd.reinitialize()
    _style()
    pose = os.path.join(BASE, '23511021', '04_glycan_dock', 'A-HBGA', 'vina_pose.pdb')
    cmd.load(pose, 'c')
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer')
    cmd.color('lightblue', 'polymer')
    cmd.show('sticks', 'resn UNL')
    cmd.util.cnc('resn UNL')
    cmd.color('cyan', 'resn UNL and elem C')
    cmd.color('red', 'resn UNL and elem O')
    cmd.color('blue', 'resn UNL and elem N')
    cmd.set('stick_radius', 0.24, 'resn UNL')
    cmd.select('core', f'{CORE} and polymer')
    cmd.show('sticks', 'core')
    cmd.util.cnc('core')
    cmd.color('yellow', 'core and elem C')
    cmd.select('mut', f'{MUT} and polymer')
    cmd.show('sticks', 'mut')
    cmd.util.cnc('mut')
    cmd.color('firebrick', 'mut and elem C')
    cmd.set('stick_radius', 0.26, 'mut')
    cmd.show('surface', 'polymer')
    cmd.set('surface_color', 'white', 'polymer')
    cmd.set('transparency', 0.82, 'polymer')
    cmd.set('surface_quality', 1)
    for resi, txt in [(149, 'A174S'), (160, 'S185T'), (184, 'I209M')]:
        sel = f'resi {resi} and name CA'
        cmd.label(sel, f'"{txt}"')
        cmd.set('label_color', 'firebrick', sel)
        cmd.set('label_size', 24, sel)
    cmd.zoom('resn UNL', 7)
    cmd.orient('resn UNL')
    cmd.ray(2400, 2400)
    cmd.png(os.path.join(OUT, 'VP8_P9_binding_A.png'), dpi=300)
    print('结合图:', os.path.join(OUT, 'VP8_P9_binding_A.png'))


render_structure()
render_binding()
cmd.quit()
print('全部完成')
