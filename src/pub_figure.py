# -*- coding: utf-8 -*-
"""pub_figure.py —— 可发表级「结构 + 四糖口袋结合」组合图 + 解读（自动生成）。

对每个通过糖结合分析的样本（VP8*/VP1/VP4），在 PyMOL 可用时渲染：
  - 结构图（灰色 cartoon + 核心口袋残基黄 + 核心突变残基红标注）
  - 每糖型口袋结合图（半透明表面 + 糖配体元素棍棒 + 核心黄 + 突变红）
  - a–f 组合图（a 结构；b–e A/B/H/LeY 结合；f 结合能柱状图）
并生成数据驱动的可发表级解读文本。

PyMOL 不可用时自动回退到管线默认 cartoon/binding_detail（不阻断主干）。
"""
import os
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib import rcParams

rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'Arial']
rcParams['axes.unicode_minus'] = False

GLYCAN_COLORS = {'A': '#2E5C8A', 'B': '#ED7D31', 'H': '#70AD47', 'LeY': '#8B5FBF'}
GLYCAN_ORDER = ['A', 'B', 'H', 'LeY']


def _local_pos(pos, active_offset):
    return pos - (active_offset or 1) + 1


def _core_numbers(core_res_local):
    """核心残基标签（如 'R129'）→ 局部编号列表。"""
    nums = []
    for c in (core_res_local or []):
        m = re.search(r'(\d+)', str(c))
        if m:
            nums.append(int(m.group(1)))
    return sorted(set(nums))


def _core_mutations(mutations, active_offset):
    """仅核心口袋突变 → [(local_pos, label), ...]。"""
    out = []
    for m in (mutations or []):
        if m.get('in_core'):
            out.append((_local_pos(m.get('pos', 0), active_offset), m.get('label', '')))
    return out


# ----------------------------------------------------------------------
# PyMOL 渲染（可用时）
# ----------------------------------------------------------------------
def _render_pymol(sample_id, outdir, model_pdb, pose_pdbs, core_nums, muts, glycans):
    import pymol
    from pymol import cmd
    pymol.finish_launching(['pymol', '-cq'])

    core_sel = 'resi ' + '+'.join(map(str, core_nums))
    mut_sel = 'resi ' + '+'.join(str(p) for p, _ in muts) if muts else None

    def _style():
        cmd.bg_color('white')
        cmd.set('ray_opaque_background', 1)
        cmd.set('ray_shadows', 1)
        cmd.set('cartoon_fancy_helices', 1)
        cmd.set('stick_ball', 0)
        cmd.set('stick_radius', 0.16)

    def _show_core():
        cmd.select('core', core_sel + ' and polymer')
        cmd.show('sticks', 'core')
        cmd.util.cnc('core')
        cmd.color('yellow', 'core and elem C')
        cmd.set('stick_radius', 0.18, 'core')

    def _show_mut():
        if not muts:
            return
        cmd.select('mut', mut_sel + ' and polymer')
        cmd.show('sticks', 'mut')
        cmd.util.cnc('mut')
        cmd.color('firebrick', 'mut and elem C')
        cmd.set('stick_radius', 0.22, 'mut')
        for p, lbl in muts:
            s = 'resi %d and name CA' % p
            cmd.label(s, '"%s"' % lbl)
            cmd.set('label_color', 'firebrick', s)
            cmd.set('label_size', 26, s)

    # 结构图
    cmd.reinitialize(); _style()
    cmd.load(model_pdb, 's')
    cmd.hide('everything'); cmd.show('cartoon', 'polymer'); cmd.color('gray85', 'polymer')
    _show_core(); _show_mut()
    cmd.zoom('mut' if muts else 'core', 5)
    cmd.ray(2000, 2000)
    cmd.png(os.path.join(outdir, sample_id + '_structure.png'), dpi=300)

    # 每糖口袋结合图
    for g in glycans:
        pose = pose_pdbs.get(g)
        if not pose or not os.path.exists(pose):
            continue
        cmd.reinitialize(); _style()
        cmd.load(pose, 'c')
        cmd.hide('everything'); cmd.show('cartoon', 'polymer'); cmd.color('lightblue', 'polymer')
        cmd.show('sticks', 'resn UNL')
        cmd.util.cnc('resn UNL')
        cmd.color('cyan', 'resn UNL and elem C')
        cmd.color('red', 'resn UNL and elem O')
        cmd.color('blue', 'resn UNL and elem N')
        cmd.set('stick_radius', 0.24, 'resn UNL')
        _show_core(); _show_mut()
        cmd.show('surface', 'polymer')
        cmd.set('surface_color', 'white', 'polymer')
        cmd.set('transparency', 0.82, 'polymer')
        cmd.set('surface_quality', 1)
        cmd.zoom('resn UNL', 7)
        cmd.orient('resn UNL')
        cmd.ray(2400, 2400)
        cmd.png(os.path.join(outdir, sample_id + '_binding_' + g + '.png'), dpi=300)

    cmd.quit()


# ----------------------------------------------------------------------
# a–f 组合图
# ----------------------------------------------------------------------
def _compose(sample_id, outdir, glycans, scores):
    present = [g for g in glycans if os.path.exists(
        os.path.join(outdir, sample_id + '_binding_' + g + '.png'))]
    if not present:
        return None
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    panels = [(axes[0, 0], 'a', '结构图\n(突变位点)', sample_id + '_structure.png')]
    pos = [(axes[0, 1], 'b'), (axes[0, 2], 'c'), (axes[1, 0], 'd'), (axes[1, 1], 'e')]
    for (ax, letter), g in zip(pos, present):
        panels.append((ax, letter, '结合图 · %s 型' % g, sample_id + '_binding_' + g + '.png'))
    for ax, letter, title, fname in panels:
        p = os.path.join(outdir, fname)
        if not os.path.exists(p):
            continue
        ax.imshow(mpimg.imread(p))
        ax.set_axis_off()
        ax.text(0.012, 0.985, letter, transform=ax.transAxes, fontsize=22,
                fontweight='bold', va='top', ha='left', color='black')
        ax.set_title(title, fontsize=13, pad=6)

    # f 柱状图
    ax = axes[1, 2]
    gs = [g for g in GLYCAN_ORDER if g in scores and scores[g] is not None]
    vals = [scores[g] for g in gs]
    bars = ax.bar(gs, vals, color=[GLYCAN_COLORS[g] for g in gs], edgecolor='black', linewidth=0.7)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v - 0.05, f'{v:.1f}',
                ha='center', va='top', fontsize=9, fontweight='bold')
    ax.axhline(0, color='gray', linewidth=0.8)
    ax.set_ylim(min(vals + [0]) - 1.5, 0.2)
    ax.set_ylabel('结合能 (kcal/mol)', fontsize=11)
    ax.set_title('糖型结合能', fontsize=13, pad=6)
    ax.text(0.02, 0.985, 'f', transform=ax.transAxes, fontsize=22,
            fontweight='bold', va='top', ha='left', color='black')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    fig.suptitle('%s 结构-糖结合分析' % sample_id, fontsize=16, fontweight='bold', y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(outdir, '%s_figure_combined.png' % sample_id)
    fig.savefig(out, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return out


# ----------------------------------------------------------------------
# 数据驱动解读
# ----------------------------------------------------------------------
def interpret(sample, dock_records, core_muts):
    """生成可发表级解读 markdown。dock_records: {glycan: (dock_result, interactions)}。"""
    sid = sample['sample_id']
    scores, conf = {}, {}
    for g, (d, _) in (dock_records or {}).items():
        try:
            scores[g] = float(d.get('binding_score'))
        except (TypeError, ValueError):
            scores[g] = None
        conf[g] = d.get('pose_confidence', '')
    valid = {g: v for g, v in scores.items() if v is not None}

    L = ['### %s 结果解读' % sid, '']
    if valid:
        order = sorted(valid.items(), key=lambda kv: kv[1])
        desc = '、'.join('%s（%.1f）' % (g, v) for g, v in order)
        strongest, weakest = order[0], order[-1]
        L.append('- 结合谱系：%s kcal/mol；同条件下相对最强为 %s，相对最弱为 %s。' % (desc, strongest[0], weakest[0]))
        L.append('- 定量说明：Vina-Carb/Vina 打分仅用于同条件 pose 排序，'
                 '不换算 ΔΔG 或亲和力倍数，也不得跨毒株定量比较。')
    lowc = [g for g, c in conf.items() if c == 'LOW_CONFIDENCE_POSE']
    if lowc:
        L.append('- 注意：%s 为低置信 pose，结论以高置信 pose 为准。' % '、'.join(lowc))
    spfail = [g for g, c in conf.items() if c == 'CONTROL_SPECIFICITY_FAIL']
    if spfail:
        L.append('- 特异性阴性对照：%s 属该基因型已知不结合糖型，未执行对接（仅作对照）。' % '、'.join(spfail))
    if core_muts:
        names = '、'.join(lbl for _, lbl in core_muts)
        L.append('- 结构机制：核心口袋 %d 处突变（%s）落在糖接触核心，'
                 '可能改变受体识别/结合亲和力，建议纳入体外 HBGA 结合与中和实验验证。'
                 % (len(core_muts), names))
    else:
        L.append('- 结构机制：核心口袋无突变，结合谱系反映该型别的典型糖特异性。')
    L.append('- 局限：以上为 in-silico 建模对接预测，需体外实验验证。')
    return '\n'.join(L)


# ----------------------------------------------------------------------
# 主入口
# ----------------------------------------------------------------------
def render_publication(sample, cfg, dock_records, core_res_local, model_pdb, mutations, active_offset):
    """渲染组合图并生成解读。返回 dict(combined, interpretation) 或 None。"""
    outdir = os.path.join(cfg['output_root'], sample['sample_id'], '05_figure')
    os.makedirs(outdir, exist_ok=True)
    core_nums = _core_numbers(core_res_local)
    muts = _core_mutations(mutations, active_offset)
    glycans = [g for g in GLYCAN_ORDER if g in dock_records]
    pose_pdbs = {g: dock_records[g][0].get('pose_pdb') for g in glycans}

    if not core_nums or not model_pdb or not os.path.exists(model_pdb):
        return None
    if not any(p and os.path.exists(p) for p in pose_pdbs.values()):
        return None

    try:
        _render_pymol(sample['sample_id'], outdir, model_pdb, pose_pdbs, core_nums, muts, glycans)
    except Exception as e:
        print(f'[发表级渲染] PyMOL 失败，跳过（回退默认图）: {e}')
        return None

    scores = {}
    for g in glycans:
        try:
            scores[g] = float(dock_records[g][0].get('binding_score'))
        except (TypeError, ValueError):
            scores[g] = None
    combined = _compose(sample['sample_id'], outdir, glycans, scores)
    if not combined:
        return None
    text = interpret(sample, dock_records, muts)
    return {'combined': combined, 'interpretation': text}
