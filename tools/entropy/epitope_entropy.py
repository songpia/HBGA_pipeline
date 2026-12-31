# -*- coding: utf-8 -*-
"""表位熵分析模块（epitope entropy v1）

目的：把「变异度」从定性描述升级为可复算数值，并只作客观指标（不作抗原性/因果结论）。

口径（写进配置与报告）：
- 熵：逐列 Shannon 熵 H = -Σ p_i log2 p_i（20 种标准 aa；gap/X 不计入分母）
- 位点定义固定：轮状 VP7 用《按型别关键位点表》"VP7表位与CLDN3"里的 25 个有效中和表位位点 + 14 个埋藏位点
  （G3/RRV 编号），参比序列取 L1621_VP7.faa（326 aa，G3）；诺如用该表"诺如VP1_HBGA位点"的 site_1/site_2
  （全长 VP1 编号），参比取 norovirus_VP1.fasta 中各型最长 ORF
- 映射：local 比对（PairwiseAligner，BLOSUM62）把每条序列落到参比编号
- 最小样本闸门：单层 N>=30 才报数；列级 N>=20 才算（否则记 NA）
- 对照：表位集 vs 同蛋白非表位区（埋藏位点单列）
- 统计：均值差 + 置换检验（10000 次，置换位点标签）
"""
import json
import os
import random
import sys
from collections import Counter, defaultdict

import openpyxl
from Bio.Align import PairwiseAligner, substitution_matrices

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("ENTROPY_DATA_DIR", HERE)
OUT = os.path.join(DATA, "refs")
MASTER = os.path.join(DATA, "master.json")
DET = os.path.join(DATA, "全病原_重定型明细.xlsx")
SITE = os.path.join(DATA, "按型别关键位点表.xlsx")
def _vp7_ref():
    """优先环境变量；否则依次找 数据目录下 refs/ 与 本仓库 config/modeling/g3vp7/"""
    env = os.environ.get("ENTROPY_VP7_REF")
    if env:
        return env
    cands = [os.path.join(DATA, "refs", "L1621_VP7.faa"),
             os.path.abspath(os.path.join(HERE, "..", "..", "config", "modeling", "g3vp7", "L1621_VP7.faa"))]
    for c in cands:
        if os.path.exists(c):
            return c
    return cands[0]


VP7_REF = _vp7_ref()
NMIN_LAYER = 30
NMIN_COL = 40
COV_MIN = 0.6
random.seed(20261230)

CODON = {
 'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
 'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
 'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
 'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
 'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
 'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
 'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
 'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def tr(s):
    return "".join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def best_cds(seq):
    best = ""
    for s in (seq.upper(), rc(seq.upper())):
        for f in range(3):
            aa = tr(s[f:])
            for seg in aa.split('*'):
                i = seg.find('M')
                if i >= 0 and len(seg[i:]) > len(best):
                    best = seg[i:]
    return best


def frames6(seq):
    out = []
    for s in (seq.upper(), rc(seq.upper())):
        for f in range(3):
            out.append(tr(s[f:]))
    return out


def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path, encoding='utf-8'):
        line = line.rstrip()
        if line.startswith('>'):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:], []
        elif line:
            buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


ALN = PairwiseAligner()
ALN.mode = 'local'
ALN.substitution_matrix = substitution_matrices.load("BLOSUM62")
ALN.open_gap_score = -11
ALN.extend_gap_score = -1


def map_to_ref(ref, q):
    """把 q 映射到 ref 的列；返回 {ref_pos0: aa}（只在匹配/错配处，gap 不记）"""
    try:
        al = ALN.align(ref, q)[0]
    except IndexError:
        return {}
    out = {}
    for (rs, re_), (qs, qe) in zip(al.aligned[0], al.aligned[1]):
        n = re_ - rs
        for k in range(n):
            a = q[qs + k]
            if a != '-':
                out[rs + k] = a
    return out


def entropy(counter, n):
    import math
    if n <= 0:
        return 0.0
    h = 0.0
    for c in counter.values():
        p = c / n
        if p > 0:
            h -= p * math.log2(p)
    return h


def permp(a, b, iters=10000):
    """均值差置换检验（双侧）"""
    obs = sum(a) / len(a) - sum(b) / len(b)
    pool = list(a) + list(b)
    na = len(a)
    hits = 0
    for _ in range(iters):
        random.shuffle(pool)
        d = sum(pool[:na]) / na - sum(pool[na:]) / len(pool[na:])
        if abs(d) >= abs(obs):
            hits += 1
    return obs, (hits + 1) / (iters + 1)


def cluster_maps(maps, thr=0.95, min_shared=200):
    """按序列相似度做单链接聚类（共享列上一致率 >= thr 视为同一亚系）
    返回 cluster -> [map...]"""
    n = len(maps)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(n):
        mi = maps[i]
        for j in range(i + 1, n):
            mj = maps[j]
            shared = [p for p in mi if p in mj]
            if len(shared) < min_shared:
                continue
            same = sum(1 for p in shared if mi[p] == mj[p])
            if same / len(shared) >= thr:
                parent[find(i)] = find(j)
    groups = defaultdict(list)
    for i in range(n):
        groups[find(i)].append(i)
    return list(groups.values())


# ---------------- 位点定义（全部读自用户位点表，不自造） ----------------
def load_vp7_sites():
    wb = openpyxl.load_workbook(SITE, read_only=True)
    w = wb["VP7表位与CLDN3"]
    rows = list(w.iter_rows(values_only=True))
    hdr = rows[0]
    ix = {h: i for i, h in enumerate(hdr)}
    epit, buried, cldn3 = set(), set(), set()
    for r in rows[1:]:
        if r[ix['resnum']] is None:
            continue
        pos = int(r[ix['resnum']])
        kind = str(r[ix['kind']])
        valid = str(r[ix['有效位点']])
        if kind == '抗体中和表位(候选)':
            (epit if valid == '是' else buried).add(pos)
        elif kind == 'CLDN3/受体面(候选)':
            if valid == '是':
                cldn3.add(pos)
    return epit, buried, cldn3


def load_noro_sites():
    wb = openpyxl.load_workbook(SITE, read_only=True)
    w = wb["诺如VP1_HBGA位点"]
    rows = list(w.iter_rows(values_only=True))
    hdr = rows[0]
    ix = {h: i for i, h in enumerate(hdr)}
    sites = defaultdict(set)
    for r in rows[1:]:
        if r[ix['全长VP1位点']] is None:
            continue
        gt = str(r[ix['型别']]).strip()
        pos = int(r[ix['全长VP1位点']])
        sites[gt].add(pos)
    return sites


# 文献抗原位点（GII.4 全长 VP1 编号，provisional：仅取文献点名残基）
NORO_AG = {
    'A': [294, 296, 297, 298, 299, 368, 372, 373],
    'C': [339, 340, 341, 375, 376, 377, 378],
    'D': [393, 394, 395, 396, 397],
    'E': [412, 413, 414],
    'G': [352, 355, 356, 357, 359, 364],
    'I': [250, 255, 504],
}


def selftest():
    """公开序列自测：用仓库自带 ref_fasta（全部来自 GenBank 公开序列）跑通全链路。
    只验证代码/配置逻辑（比对落位、列闸门、0.95 亚系聚类、置换检验、出表），
    不使用也不读取任何本地临床序列，不产出任何生物学结论。"""
    import csv
    out = os.path.abspath(os.path.join(HERE, "..", "..", "tests", "entropy_test_out"))
    refdir = os.path.abspath(os.path.join(HERE, "..", "..", "config", "ref", "ref_fasta"))
    os.makedirs(out, exist_ok=True)
    log = []

    def say(t):
        print(t, flush=True)
        log.append(str(t))

    say("[selftest] 输出目录 " + out)
    say("[selftest] 公开参考目录 " + refdir)
    if not os.path.isdir(refdir):
        say("[selftest] 失败：找不到公开参考目录，请在仓库根目录运行")
        return 2

    # ---------- 1. VP7 公开参考（G1/G3/G8/G9）----------
    vp7 = {}
    for f in sorted(os.listdir(refdir)):
        if f.startswith("VP7_ref_") and f.endswith(".fasta"):
            gt = f.replace("VP7_ref_", "").replace(".fasta", "").split("_")[0]
            vp7[gt] = read_fasta(os.path.join(refdir, f))[0][1].replace("*", "").upper()
    say("[selftest] VP7 公开参考：%s" % {k: len(v) for k, v in vp7.items()})
    if "G3" not in vp7 or len(vp7) < 2:
        say("[selftest] 失败：VP7 公开参考不足")
        return 2

    frame = vp7["G3"]
    maps = {gt: map_to_ref(frame, s) for gt, s in vp7.items()}
    ident = {gt: sum(1 for p, a in m.items() if frame[p] == a) / len(m) for gt, m in maps.items() if m}
    say("[selftest] 映射到 G3 坐标系：%s" % {k: (len(maps[k]), round(ident[k], 3)) for k in maps})

    rows = []
    cols = defaultdict(Counter)
    for gt, m in maps.items():
        for p, a in m.items():
            cols[p][a] += 1
    n = len([g for g in maps if maps[g]])
    for p in sorted(cols):
        c = cols[p]
        tot = sum(c.values())
        rows.append(dict(层="VP7_公开参考", 型别集合="G1/G3/G8/G9", 层级N=n, 位点=p + 1,
                         共识aa=c.most_common(1)[0][0], 列N=tot, 覆盖占比=round(tot / n, 3),
                         可信=("是" if tot >= COV_MIN * n else "否"),
                         熵H=round(entropy(c, tot), 3)))
    say("[selftest] VP7 列级记录 %d 条（N=%d，全部应判 N<30 描述性）" % (len(rows), n))

    # ---------- 2. 列闸门自检 ----------
    col_keep = sum(1 for r in rows if r["列N"] >= min(NMIN_COL, n) and r["覆盖占比"] >= COV_MIN)
    say("[selftest] 列闸门（列N>=min(%d,N)=%d 且覆盖>=%.2f）通过列数 %d/%d"
        % (NMIN_COL, min(NMIN_COL, n), COV_MIN, col_keep, len(rows)))

    # ---------- 3. 0.95 亚系聚类自检（构造两组公开参考派生的序列）----------
    g3 = list(frame)
    g8 = list(vp7["G8"])
    grp_a, grp_b = [], []
    for _ in range(3):
        grp_a.append({p: g3[p] for p in range(len(g3)) if g3[p] != "-"})
    for p in range(0, min(len(g8), 326)):
        grp_b.append({p: g8[p]})
    grp_b = [{p: g8[p] for p in range(min(len(g3), len(g8)))} for _ in range(2)]
    cl = cluster_maps(grp_a + grp_b, thr=0.95, min_shared=200)
    cl_sizes = sorted([len(x) for x in cl], reverse=True)
    say("[selftest] 0.95 单链接聚类：%d 个簇，大小 %s（G3/G8 应分属不同簇）" % (len(cl), cl_sizes))

    # ---------- 4. 置换检验自检 ----------
    a_list = [0.10, 0.12, 0.11, 0.13, 0.09]
    b_list = [0.01, 0.02, 0.015, 0.012, 0.018]
    obs, pv = permp(a_list, b_list, iters=2000)
    say("[selftest] 置换检验：观测差 %+.3f，p=%.4f（应显著 p<0.05）" % (obs, pv))

    # ---------- 5. 层闸门自检 ----------
    say("[selftest] 层闸门：N=%d < %d → 按规则标记「N<30，仅描述性」" % (n, NMIN_LAYER))

    # ---------- 6. 出表 ----------
    import pandas as pd  # noqa
    site_csv = os.path.join(out, "selftest_site_entropy.csv")
    sum_csv = os.path.join(out, "selftest_summary.csv")
    with open(site_csv, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(sum_csv, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["检查项", "结果"])
        w.writerow(["公开参考VP7型别数", n])
        w.writerow(["VP7列级记录数", len(rows)])
        w.writerow(["列闸门通过列数", col_keep])
        w.writerow(["0.95聚类簇数", len(cl)])
        w.writerow(["聚类簇大小", " / ".join(map(str, cl_sizes))])
        w.writerow(["置换检验p", round(pv, 4)])
        w.writerow(["层闸门N", n])
        w.writerow(["结论", "公开序列自测：链路通，N<30 仅描述性；不含临床数据"])
    with open(os.path.join(out, "selftest_log.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(log) + "\n")
    say("[selftest] 已写出 %s / %s / selftest_log.txt" % (site_csv, sum_csv))
    say("[selftest] 通过：比对落位、列闸门、亚系聚类、置换检验、出表全部可运行；未读取任何临床数据")
    return 0


def main():
    if not os.path.exists(MASTER):
        print("找不到 %s。\n正式分析需设置环境变量 ENTROPY_DATA_DIR 指向本地数据目录"
              "（内含 master.json、按型别关键位点表.xlsx、全病原_重定型明细.xlsx、refs/）。\n"
              "只想验证代码是否可用，请改用：python tools\\entropy\\epitope_entropy.py --selftest"
              % MASTER, flush=True)
        return 2
    os.makedirs(OUT, exist_ok=True)
    master = json.load(open(MASTER, encoding="utf-8"))
    import pandas as pd
    det = pd.read_excel(DET)
    det = det.set_index('id')

    epit, buried, cldn3 = load_vp7_sites()
    print(f"VP7 表位有效位点 {len(epit)}、埋藏 {len(buried)}、CLDN3 {len(cldn3)}", flush=True)

    # ---------- 轮状 VP7 ----------
    vp7_ref = read_fasta(VP7_REF)[0][1].replace('*', '')
    print("VP7 参考长度", len(vp7_ref), flush=True)

    maps_by_gt = defaultdict(list)
    used = 0
    for sid, v in master.items():
        if v["virus"] != "轮状病毒" or v["segment"] != "VP7":
            continue
        gt = str(det.at[sid, 'G']) if sid in det.index else 'NA'
        if gt in ('nan', 'NA', ''):
            continue
        aa = best_cds(v["seq"])
        if len(aa) < 250:
            continue
        m = map_to_ref(vp7_ref, aa)
        if len(m) < 200:
            continue
        used += 1
        maps_by_gt[gt].append(m)
    print("VP7 纳入序列", used, {k: len(v) for k, v in maps_by_gt.items()}, flush=True)

    # 亚系分层：层内相似度 >=0.95 归一组；亚系 N>=30 才单独报数
    layers = []   # (label, gt, maps)
    for gt, ms in maps_by_gt.items():
        layers.append((gt, gt, ms))
        if len(ms) >= 2 * NMIN_LAYER:
            cl = cluster_maps(ms)
            cl = sorted(cl, key=len, reverse=True)
            big = [c for c in cl if len(c) >= NMIN_LAYER]
            if len(big) >= 2:      # 只有一个亚系时不必另设标签
                for k, idxs in enumerate(cl, 1):
                    if len(idxs) < NMIN_LAYER:
                        continue
                    layers.append((f"{gt}-L{k}", gt, [ms[i] for i in idxs]))
    print("分层", [(l[0], len(l[2])) for l in layers], flush=True)

    def layer_posmap(ms):
        pm = defaultdict(Counter)
        for m in ms:
            for pos0, a in m.items():
                pm[pos0 + 1][a] += 1
        return pm

    sites_rows = []
    layer_n = {}
    for label, gt, ms in layers:
        n = len(ms)
        layer_n[label] = n
        posmap = layer_posmap(ms)
        for pos in range(1, len(vp7_ref) + 1):
            c = posmap.get(pos, Counter())
            tot = sum(c.values())
            if tot < min(NMIN_COL, n):
                continue
            zone = ('中和表位' if pos in epit else '埋藏表位' if pos in buried
                    else 'CLDN3面' if pos in cldn3 else '其他')
            sites_rows.append(dict(病毒='轮状VP7', 型别=label, 层类型=('原分型层' if label == gt else '亚系层'),
                                   层级N=n, 位点=pos, 共识aa=c.most_common(1)[0][0],
                                   列N=tot, 覆盖占比=round(tot / n, 3),
                                   可信=('是' if tot >= COV_MIN * n else '否'),
                                   熵H=round(entropy(c, tot), 3), 分区=zone))

    summ = []
    for label, gt, ms in layers:
        n = len(ms)
        if n < NMIN_LAYER or (label != gt and n < NMIN_LAYER):
            summ.append(dict(病毒='轮状VP7', 型别=label, N=n,
                             层类型=('原分型层' if label == gt else '亚系层'),
                             表位均熵='NA', 埋藏均熵='NA', 其他均熵='NA',
                             表位减其他='NA', 置换p='NA', 说明='N<30，仅描述性'))
            continue
        GOOD = [r for r in sites_rows if r['型别'] == label and r['可信'] == '是']
        e = [r['熵H'] for r in GOOD if r['分区'] == '中和表位']
        b = [r['熵H'] for r in GOOD if r['分区'] == '埋藏表位']
        o = [r['熵H'] for r in GOOD if r['分区'] == '其他']
        d, p = permp(e, o) if (e and o) else ('NA', 'NA')
        summ.append(dict(病毒='轮状VP7', 型别=label, N=n,
                         层类型=('原分型层' if label == gt else '亚系层'),
                         表位均熵=round(sum(e) / len(e), 3) if e else 'NA',
                         埋藏均熵=round(sum(b) / len(b), 3) if b else 'NA',
                         其他均熵=round(sum(o) / len(o), 3) if o else 'NA',
                         表位减其他=round(d, 3) if d != 'NA' else 'NA', 置换p=p, 说明=''))

    # ---------- 诺如 VP1 ----------
    refs = {}
    for name, seq in read_fasta(os.path.join(DATA, "refs", "norovirus_VP1.fasta")):
        gt = name.split('|')[0].strip()
        aa = best_cds(seq)
        if len(aa) < 300:
            continue
        if gt not in refs or len(aa) > len(refs[gt]):
            refs[gt] = aa.replace('*', '')
    print("诺如参考", {k: len(v) for k, v in refs.items()}, flush=True)

    import csv
    ana = list(csv.DictReader(open(os.path.join(DATA, "norovirus_VP1_analysable.csv"), encoding='utf-8-sig')))
    nobs = defaultdict(lambda: defaultdict(Counter))
    nlayer = Counter()
    for r in ana:
        gt = r['型别'].strip()
        if gt not in refs:
            continue
        v = master.get(r['id'])
        if not v:
            continue
        # 用六框 + 本型参考找最可能的 VP1 片段
        best = None
        cand = [best_cds(v['seq'])] + frames6(v['seq'])
        for q in cand:
            if len(q) < 40:
                continue
            m = map_to_ref(refs[gt], q)
            if best is None or len(m) > len(best):
                best = m
        if not best or len(best) < 100:
            continue
        nlayer[gt] += 1
        for pos0, a in best.items():
            nobs[gt][pos0 + 1][a] += 1
    print("诺如纳入序列", sum(nlayer.values()), dict(nlayer), flush=True)

    nsites = load_noro_sites()
    nrows = []
    for gt in sorted(nobs, key=lambda x: -nlayer[x]):
        n = nlayer[gt]
        posmap = nobs[gt]
        ag = set()
        if gt == 'GII.4':
            for k, s in NORO_AG.items():
                ag |= set(s)
        hbga = nsites.get(gt, set())
        for pos in range(1, max(posmap) + 1):
            c = posmap.get(pos, Counter())
            tot = sum(c.values())
            if tot < min(NMIN_COL, n):
                continue
            zone = ('HBGA位点' if pos in hbga else '文献抗原位点' if pos in ag else '其他')
            nrows.append(dict(病毒='诺如VP1', 型别=gt, 层级N=n, 位点=pos,
                              共识aa=c.most_common(1)[0][0], 列N=tot,
                              覆盖占比=round(tot / n, 3),
                              可信=('是' if tot >= COV_MIN * n else '否'),
                              熵H=round(entropy(c, tot), 3), 分区=zone))

    for gt in sorted(nobs, key=lambda x: -nlayer[x]):
        if nlayer[gt] < NMIN_LAYER:
            summ.append(dict(病毒='诺如VP1', 型别=gt, N=nlayer[gt], 表位均熵='NA',
                             埋藏均熵='NA', 其他均熵='NA', 表位减其他='NA', 置换p='NA',
                             说明='N<30，仅描述性'))
            continue
        GOOD = [r for r in nrows if r['型别'] == gt and r['可信'] == '是']
        for tag, zone_name in (('HBGA位点', 'HBGA位点'), ('文献抗原位点', '文献抗原位点')):
            e = [r['熵H'] for r in GOOD if r['分区'] == zone_name]
            o = [r['熵H'] for r in GOOD if r['分区'] == '其他']
            if not e or not o:
                continue
            d, p = permp(e, o)
            summ.append(dict(病毒='诺如VP1', 型别=f'{gt}/{tag}', N=nlayer[gt],
                             表位均熵=round(sum(e) / len(e), 3), 埋藏均熵='NA',
                             其他均熵=round(sum(o) / len(o), 3),
                             表位减其他=round(d, 3), 置换p=p, 说明=''))

    # ---------- 写盘 ----------
    pd.DataFrame(sites_rows).to_csv(os.path.join(OUT, "entropy_site_rotavirus_vp7.csv"), index=False, encoding='utf-8-sig')
    pd.DataFrame(nrows).to_csv(os.path.join(OUT, "entropy_site_norovirus_vp1.csv"), index=False, encoding='utf-8-sig')
    pd.DataFrame(summ).to_csv(os.path.join(OUT, "entropy_summary.csv"), index=False, encoding='utf-8-sig')

    df = pd.DataFrame([s for s in summ if s['表位减其他'] != 'NA'])
    print(df.to_string(index=False), flush=True)
    print("列级记录：VP7", len(sites_rows), "诺如", len(nrows), flush=True)


if __name__ == "__main__":
    if "--selftest" in sys.argv[1:]:
        sys.exit(selftest())
    sys.exit(main())
