# -*- coding: utf-8 -*-
"""图 H-4 熵分析总览（三面板）：轮状节段层 / 诺如蛋白层与扩增子年度 / 表位-非表位对比"""
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

for f in ["Microsoft YaHei", "SimHei", "DengXian"]:
    if any(f in x.name for x in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = f
        break
plt.rcParams["axes.unicode_minus"] = False

REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "refs")


def rd(name):
    with open(os.path.join(REF, name), encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


seg = rd("entropy_summary_rva_segments.csv")
p1 = rd("entropy_summary_p1.csv")
p2 = rd("entropy_summary_p2_noro.csv")
p0 = rd("entropy_summary.csv")

fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.6), gridspec_kw=dict(width_ratios=[1.15, 1, 1.25]))

# A 轮状 11 节段（实际 10 个节段有数）
ax = axes[0]
seg.sort(key=lambda r: int(r["节段"].replace("seg", "")))
labels = [f'{r["节段"]}\n{r["基因"]}' for r in seg]
vals = [float(r["均熵"]) for r in seg]
bar = ax.bar(range(len(seg)), vals, color="#4C78A8", width=0.62)
for i, r in enumerate(seg):
    ax.text(i, vals[i] + 0.003, f'N={r["N"]}\n覆盖{float(r["覆盖比例"]):.2f}',
            ha="center", va="bottom", fontsize=7.5, color="#333333")
ax.set_xticks(range(len(seg)))
ax.set_xticklabels(labels, fontsize=8.5)
ax.set_ylabel("均熵（受信列平均）", fontsize=10)
ax.set_title("A  轮状病毒逐节段氨基酸熵（同队列 330 条，N=7–23）", fontsize=10.5, loc="left")
ax.set_ylim(0, max(vals) * 1.45)
ax.grid(axis="y", ls=":", lw=0.6, alpha=0.7)
ax.text(0.02, 0.94, "探索性：各段 N<30，不判显著\nseg4/VP4 见 P1 层（P[8] 399 条）", transform=ax.transAxes,
        fontsize=7.6, color="#B22222", va="top")

# B 诺如：ORF1 vs VP1 + 扩增子年度
ax = axes[1]
vp1 = float([r for r in p2 if r["层"].endswith("VP1")][0]["均熵"])
orf1 = float([r for r in p2 if r["层"].endswith("ORF1")][0]["均熵"])
ax.bar([0, 1], [vp1, orf1], color=["#59A14F", "#E15759"], width=0.55)
ax.text(0, vp1 + 0.0012, f"VP1  GII.4\nN=118  540列", ha="center", fontsize=8)
ax.text(1, orf1 + 0.0012, f"ORF1  GII.4\nN=109  1566列", ha="center", fontsize=8)
ax.set_xticks([])
ax.set_ylabel("均熵", fontsize=10)
ax.set_ylim(0, max(orf1, vp1) * 1.6)
ax.set_title("B  诺如 GII.4 全基因组蛋白层：ORF1 > VP1（p=0.040）", fontsize=10.5, loc="left")
ax.grid(axis="y", ls=":", lw=0.6, alpha=0.7)
amp = [r for r in p1 if r["层标签"].startswith("GII-")]
ax.text(0.03, 0.80,
        "诊断扩增子层（热点定位用）：\nGII 合并 0.315（2507 条, 80 列）\nGI 合并 0.256（283 条）\n年度 GII：2021 0.004 → 2022 0.377\n→2023 0.291→2024 0.259→2025 0.275",
        transform=ax.transAxes, fontsize=7.6, va="top",
        bbox=dict(fc="#F7F7F7", ec="#CCCCCC", lw=0.6))

# C 表位 vs 非表位 对比
ax = axes[2]
pairs = [
    ("VP7 G9\n(162)", 0.073, 0.021, 0.004),
    ("VP7 G8\n(109)", 0.016, 0.019, 0.928),
    ("诺如 GII.4\n文献抗原位点 (130)", 0.153, 0.043, 0.0001),
    ("诺如 GII.4\nHBGA site_1/2 (130)", 0.046, 0.043, 0.851),
    ("VP4 P[8]\nsite_1 (399)", 0.148, 0.051, 0.052),
]
x = range(len(pairs))
w = 0.36
b1 = ax.bar([i - w / 2 for i in x], [p[1] for p in pairs], w, label="表位/位点集", color="#E15759")
b2 = ax.bar([i + w / 2 for i in x], [p[2] for p in pairs], w, label="其余残基", color="#A0A0A0")
for i, p in enumerate(pairs):
    pv = p[3]
    txt = "p<1e-3" if pv <= 0.001 else f"p={pv:.3f}"
    top = max(p[1], p[2])
    ax.text(i, top + 0.004, txt, ha="center", fontsize=8,
            color="#B22222" if pv < 0.05 else "#555555")
ax.set_xticks(list(x))
ax.set_xticklabels([p[0] for p in pairs], fontsize=8.2, rotation=14, ha="right")
ax.set_ylabel("均熵", fontsize=10)
ax.set_title("C  表位/糖结合位点 vs 其余残基（置换检验）", fontsize=10.5, loc="left")
ax.legend(fontsize=8.5, frameon=False, loc="upper right")
ax.set_ylim(0, 0.19)
ax.grid(axis="y", ls=":", lw=0.6, alpha=0.7)

fig.suptitle("图 H-4  表位熵分析总览（P0–P2）", fontsize=13, x=0.015, ha="left", y=0.985)
fig.text(0.015, 0.015,
         "注：熵按各层受信列（列 N≥min(40,层N)、列覆盖≥60%）平均；p 为标签置换检验；"
         "A 面板各节段坐标系独立、可信列宽度不同，节段间仅作描述性比较。",
         fontsize=7.5, color="#555555")
fig.tight_layout(rect=[0, 0.03, 1, 0.95])
out = os.path.join(REF, "figH4_entropy_overview.png")
fig.savefig(out, dpi=170)
print("saved", out, os.path.getsize(out))
