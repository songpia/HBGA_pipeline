# -*- coding: utf-8 -*-
"""render_vp8_all.py —— PyMOL 发表级渲染：3 株 VP8* ×（结构图 + A/B/H/LeY 口袋结合图）。

核心糖结合残基（6K2O 实测，局部编号 = 全长 - 25）：
  R154→129, R155→130, R172→147, W174→149, T184→159, T185→160,
  R209→184, E212→187, N216→191
P[9] 核心口袋突变（全长→局部）：A174S→149, S185T→160, I209M→184
"""
import os
import pymol
from pymol import cmd

pymol.finish_launching(['pymol', '-cq'])

BASE = r'C:\Users\ljs\Documents\Trae-CN\default\HBGA_pipeline\output'
CORE = 'resi 129+130+147+149+159+160+184+187+191'
GLYCANS = ['A', 'B', 'H', 'LeY']

STRAINS = [
    dict(sid='208162', label='P[8]', muts=[]),
    dict(sid='23511021', label='P[9]', muts=[(149, 'A174S'), (160, 'S185T'), (184, 'I209M')]),
    dict(sid='32325041800134P249VP4F', label='P[14]', muts=[]),
]


def _style():
    cmd.bg_color('white')
    cmd.set('ray_opaque_background', 1)
    cmd.set('ray_shadows', 1)
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('stick_ball', 0)
    cmd.set('stick_radius', 0.16)


def _show_mut(muts):
    if not muts:
        return
    sel = 'resi ' + '+'.join(str(r) for r, _ in muts)
    cmd.select('mut', sel + ' and polymer')
    cmd.show('sticks', 'mut')
    cmd.util.cnc('mut')
    cmd.color('firebrick', 'mut and elem C')
    cmd.set('stick_radius', 0.22, 'mut')
    for resi, txt in muts:
        s = 'resi %d and name CA' % resi
        cmd.label(s, '"%s"' % txt)
        cmd.set('label_color', 'firebrick', s)
        cmd.set('label_size', 26, s)


def render_structure(st):
    cmd.reinitialize()
    _style()
    cmd.load(os.path.join(BASE, st['sid'], '02_model', 'modeller_model.pdb'), 's')
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer')
    cmd.color('gray85', 'polymer')
    # 核心口袋残基（黄）
    cmd.select('core', CORE + ' and polymer')
    cmd.show('sticks', 'core')
    cmd.util.cnc('core')
    cmd.color('yellow', 'core and elem C')
    cmd.set('stick_radius', 0.18, 'core')
    _show_mut(st['muts'])
    cmd.zoom('mut' if st['muts'] else 'core', 5)
    cmd.ray(2000, 2000)
    out = os.path.join(BASE, st['sid'], '05_figure', st['sid'] + '_structure.png')
    cmd.png(out, dpi=300)
    print('结构图:', out)


def render_binding(st, gly):
    cmd.reinitialize()
    _style()
    pose = os.path.join(BASE, st['sid'], '04_glycan_dock', gly + '-HBGA', 'vina_pose.pdb')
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
    # 核心结合残基（黄）
    cmd.select('core', CORE + ' and polymer')
    cmd.show('sticks', 'core')
    cmd.util.cnc('core')
    cmd.color('yellow', 'core and elem C')
    cmd.set('stick_radius', 0.18, 'core')
    # 突变残基（红，仅 P[9]）
    _show_mut(st['muts'])
    # 半透明表面（口袋）
    cmd.show('surface', 'polymer')
    cmd.set('surface_color', 'white', 'polymer')
    cmd.set('transparency', 0.82, 'polymer')
    cmd.set('surface_quality', 1)
    cmd.zoom('resn UNL', 7)
    cmd.orient('resn UNL')
    cmd.ray(2400, 2400)
    out = os.path.join(BASE, st['sid'], '05_figure', st['sid'] + '_binding_' + gly + '.png')
    cmd.png(out, dpi=300)
    print(gly + ' 结合图:', out)


for st in STRAINS:
    render_structure(st)
    for g in GLYCANS:
        render_binding(st, g)

cmd.quit()
print('全部完成（15 张）')
