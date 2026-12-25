# -*- coding: utf-8 -*-
"""
跨基因型位点归属：把 21 个 VP8*-糖复合物的实测接触残基统一映射到 VP4 公共编号

做法：
1. 读 analysis/hbga_complex_survey.json 与 .cache/rcsb/<PDB>.pdb；
2. 每条蛋白链的序列取 CA 序列，分别与 5CB7（P[9]，自身即 VP4 编号）和 6K2O（P[8]，+63=VP4）
   做全局比对，按同源率选更可信的锚；
3. 接触残基按所选锚换算到 VP4 编号；
4. 用两个锚点集判定位点归属：site1 = {101,144,146,155,187,188,189,190,191}（P[9]/P[14] 型），
   site2 = {81,167,169,170,171,172,174,184,185,209,212,216}（P[8]/P[4]/P[6]/P[19] 型）。

输出：analysis/hbga_site_frame.json
"""
from __future__ import annotations
import argparse, json, os, re

THREE = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
         'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
         'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
BLOSUM_ORDER = "ARNDCQEGHILKMFPSTWYV"
_B = """A  4 -1 -2 -2  0 -2 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4"""
MAT = {}
for line in _B.strip().split("\n"):
    p = line.split()
    for j, ch in enumerate(BLOSUM_ORDER):
        MAT[(p[0], ch)] = int(p[j + 1])


def nw(a, b, gap=-8):
    n, m = len(a), len(b)
    dp = [[0]*(m+1) for _ in range(n+1)]
    tb = [[0]*(m+1) for _ in range(n+1)]
    for i in range(1, n+1):
        dp[i][0] = gap*i; tb[i][0] = 1
    for j in range(1, m+1):
        dp[0][j] = gap*j; tb[0][j] = 2
    for i in range(1, n+1):
        ai = a[i-1]
        for j in range(1, m+1):
            d = dp[i-1][j-1] + MAT.get((ai, b[j-1]), -1)
            u = dp[i-1][j] + gap
            l = dp[i][j-1] + gap
            best, t = d, 0
            if u > best: best, t = u, 1
            if l > best: best, t = l, 2
            dp[i][j] = best; tb[i][j] = t
    i, j, cols = n, m, []
    while i > 0 or j > 0:
        t = tb[i][j]
        if i > 0 and j > 0 and t == 0:
            cols.append((i, j)); i -= 1; j -= 1
        elif i > 0 and (j == 0 or t == 1):
            cols.append((i, 0)); i -= 1
        else:
            cols.append((0, j)); j -= 1
    cols.reverse()
    return cols


def chain_res(path):
    out = {}
    for line in open(path, encoding="utf-8", errors="ignore"):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                out.setdefault(line[21], {})[int(line[22:26])] = THREE.get(line[17:20].strip(), "X")
            except ValueError:
                pass
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", default="analysis/hbga_complex_survey.json")
    ap.add_argument("--cache", default=".cache/rcsb")
    ap.add_argument("--p9-pdb", default="config/ref/ref_pdb/VP8_ref_5CB7.pdb")
    ap.add_argument("--p8-pdb", default="config/ref/ref_pdb/VP8_ref_6K2O.pdb")
    ap.add_argument("--p8-to-vp4", type=int, default=63)
    ap.add_argument("--site1", default="101,144,146,155,187,188,189,190,191")
    ap.add_argument("--site2", default="81,167,169,170,171,172,174,184,185,209,212,216")
    ap.add_argument("--min_overlap", type=int, default=4)
    ap.add_argument("--out", default="analysis/hbga_site_frame.json")
    a = ap.parse_args()

    s1 = {int(x) for x in a.site1.split(",") if x.strip()}
    s2 = {int(x) for x in a.site2.split(",") if x.strip()}
    ref9 = chain_res(a.p9_pdb); ref8 = chain_res(a.p8_pdb)
    ch9 = sorted(ref9)[0]; ch8 = sorted(ref8)[0]
    k9 = sorted(ref9[ch9]); k8 = sorted(ref8[ch8])
    seq9 = "".join(ref9[ch9][n] for n in k9)
    seq8 = "".join(ref8[ch8][n] for n in k8)

    survey = json.load(open(a.survey, encoding="utf-8"))
    GENO_MAP = {"5CB7": "P[9]", "4DRV": "P[14]", "4DS0": "P[14]", "3SIT": "P[7]",
                "6K2O": "P[8]", "6K2N": "P[8]", "7JHZ": "P[8]", "7KHU": "P[4]",
                "5VX5": "P[4]", "5VX9": "P[6]", "6OAI": "P[6]", "7KI5": "P[6]",
                "5VKS": "P[19]", "5VKI": "P[19]", "5YMS": "P[19]", "5YMT": "P[19]",
                "9JAK": "P[28]", "25HV": "GpC", "5ZHO": "GpC", "4YG6": "新生儿型",
                "4YG0": "新生儿型"}
    out = []
    for e in survey["entries"]:
        pid = e["pdb"]
        pdbp = os.path.join(a.cache, f"{pid}.pdb")
        if not os.path.exists(pdbp):
            continue
        res_all = chain_res(pdbp)
        geno = GENO_MAP.get(pid, "")
        if not geno:
            m = re.findall(r"P\[(\d+)\]", e["title"])
            if m:
                geno = "P[" + ",".join(sorted(set(m), key=int)) + "]"
            elif "group C" in e["title"]:
                geno = "GpC"
            elif "CRW-8" in e["title"]:
                geno = "porcine"
        for c in e["chains"]:
            ch = c["chain"]
            if ch not in res_all:
                continue
            nums = sorted(res_all[ch])
            seq = "".join(res_all[ch][n] for n in nums)
            best = None
            for tag, refseq, refnums, toff in (("P9", seq9, k9, 0), ("P8", seq8, k8, a.p8_to_vp4)):
                cols = nw(seq, refseq)
                idn = n_tot = 0
                m_ = {}
                for ia, ib in zip([x[0] for x in cols], [x[1] for x in cols]):
                    if ia and ib:
                        n_tot += 1; idn += int(seq[ia-1] == refseq[ib-1])
                    if ia and ib:
                        m_[nums[ia-1]] = refnums[ib-1] + toff
                ident = 100.0*idn/max(1, n_tot)
                if best is None or ident > best[1]:
                    best = (tag, round(ident, 1), m_)
            tag, ident, mp = best
            mapped = sorted({mp[h["resnum"]] for h in c["contact_residues"] if h["resnum"] in mp}) \
                if isinstance(c["contact_residues"][0], dict) else []
            # survey 里 contact_residues 是 "Y188" 形式的字符串，直接解析
            mapped = []
            for s in c["contact_residues"]:
                n = int(re.sub(r"[^0-9]", "", s))
                if n in mp:
                    mapped.append(mp[n])
            mapped = sorted(set(mapped))
            ov1 = len(set(mapped) & s1); ov2 = len(set(mapped) & s2)
            site = "site1" if ov1 >= a.min_overlap else ("site2" if ov2 >= a.min_overlap else "other")
            out.append({"pdb": pid, "title": e["title"], "genotype": geno, "chain": ch,
                        "anchor": tag, "identity_to_anchor_pct": ident,
                        "contacts_vp4": mapped, "n_contacts": len(mapped),
                        "overlap_site1": ov1, "overlap_site2": ov2, "site": site})

    json.dump({"schema": "hbga_site_frame/v1",
               "site1_set": sorted(s1), "site2_set": sorted(s2),
               "records": out}, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=2)

    print(f"{'PDB':<6}{'基因型':<10}{'链':<3}{'锚':<4}{'同源%':>7}{'位点':>8}  接触(VP4编号)")
    for r in out:
        print(f"{r['pdb']:<6}{r['genotype']:<10}{r['chain']:<3}{r['anchor']:<4}"
              f"{r['identity_to_anchor_pct']:>7}{r['site']:>8}  "
              + ",".join(str(x) for x in r["contacts_vp4"]))
    from collections import Counter
    print("\n位点分布:", dict(Counter(r["site"] for r in out)))
    print(f"写出 {a.out}")


if __name__ == "__main__":
    main()
