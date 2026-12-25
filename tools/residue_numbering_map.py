# -*- coding: utf-8 -*-
"""
P09 收口：VP8* 跨型别残基编号对照（以晶体 PDB 自身编号为锚）

原则：
- 序列直接取自晶体 ATOM 记录（5CB7 = P[9]/K8，6K2O = P[8]），编号即该结构自身 PDB 编号；
- 6K2O 自身编号 + 63 = VP4 通用编号（ref fasta header offset=63 已登记）；5CB7 自身编号即 VP4 编号；
- 比对在"自身编号"层面做，再换算到 VP4 编号，避免任何猜测性平移；
- 场毒 23511021 取 output/hbga_vp8.fasta 的 VP8* 序列（编号 1..N 同其建模结构），对齐到 5CB7 后换算。

输出：analysis/residue_numbering_map.json
"""
from __future__ import annotations
import argparse, json, os
from dataclasses import dataclass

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

THREE = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
         'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
         'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}


def score(a, b):
    return MAT.get((a, b), -1)


def needleman_wunsch(a, b, gap=-8):
    n, m = len(a), len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    tb = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = gap * i; tb[i][0] = 1
    for j in range(1, m + 1):
        dp[0][j] = gap * j; tb[0][j] = 2
    for i in range(1, n + 1):
        ai = a[i - 1]
        for j in range(1, m + 1):
            d = dp[i-1][j-1] + score(ai, b[j-1])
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


def seq_from_pdb(path, chain):
    out = {}
    for line in open(path, encoding="utf-8", errors="ignore"):
        if not line.startswith("ATOM"):
            continue
        if line[12:16].strip() != "CA" or line[21] != chain:
            continue
        try:
            n = int(line[22:26])
        except ValueError:
            continue
        out[n] = THREE.get(line[17:20].strip(), "X")
    return out  # {resnum: aa}


def read_fasta(path):
    recs, name, buf = {}, None, []
    for line in open(path, encoding="utf-8"):
        line = line.rstrip()
        if line.startswith(">"):
            if name: recs[name] = "".join(buf)
            name, buf = line[1:], []
        elif line:
            buf.append(line.strip())
    if name: recs[name] = "".join(buf)
    return recs


def ca_xyz(path, chain=None):
    out = {}
    for line in open(path, encoding="utf-8", errors="ignore"):
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        ch = line[21]
        if chain and ch != chain:
            continue
        try:
            out[(ch, int(line[22:26]))] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            pass
    return out


def d3(p, q):
    return sum((p[i]-q[i])**2 for i in range(3)) ** 0.5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p9-pdb", default="config/ref/ref_pdb/VP8_ref_5CB7.pdb")
    ap.add_argument("--p9-chain", default="A")
    ap.add_argument("--p8-pdb", default="config/ref/ref_pdb/VP8_ref_6K2O.pdb")
    ap.add_argument("--p8-chain", default="A")
    ap.add_argument("--p8-to-vp4", type=int, default=63)
    ap.add_argument("--p9-to-vp4", type=int, default=0)
    ap.add_argument("--field-fasta", default="output/hbga_vp8.fasta")
    ap.add_argument("--field-model", default="output/23511021/02_model/modeller_model.pdb")
    ap.add_argument("--field-tag", default="23511021")
    ap.add_argument("--p8-site2", default="154,155,172,174,184,185,209,212,216")
    ap.add_argument("--p9-site1", default="101,144,146,155,187,188,189,190,191")
    ap.add_argument("--field-mut", default="174,185,209")
    ap.add_argument("--out", default="analysis/residue_numbering_map.json")
    a = ap.parse_args()

    p9 = seq_from_pdb(a.p9_pdb, a.p9_chain)
    p8 = seq_from_pdb(a.p8_pdb, a.p8_chain)
    k9nums = sorted(p9); k8nums = sorted(p8)
    s9 = "".join(p9[n] for n in k9nums)
    s8 = "".join(p8[n] for n in k8nums)
    cols = needleman_wunsch(s9, s8)

    rows, ident, matched = [], 0, 0
    for ia, ib in zip([c[0] for c in cols], [c[1] for c in cols]):
        k9n = k9nums[ia-1] if ia else None
        k8n = k8nums[ib-1] if ib else None
        aa9 = p9[k9n] if k9n else "-"
        aa8 = p8[k8n] if k8n else "-"
        same = aa9 == aa8 if (k9n and k8n) else None
        if k9n and k8n:
            matched += 1; ident += int(bool(same))
        rows.append({
            "col": len(rows)+1,
            "k8_resnum": k9n, "k8_vp4": (k9n + a.p9_to_vp4) if k9n else None, "k8_aa": aa9,
            "p8_resnum": k8n, "p8_vp4": (k8n + a.p8_to_vp4) if k8n else None, "p8_aa": aa8,
            "identical": same,
            "kind": "match" if (k9n and k8n) else ("gap_in_p8" if k9n else "gap_in_p9"),
        })

    p8v4_to_k9 = {r["p8_vp4"]: r for r in rows if r["p8_vp4"]}
    k9v4_to_p8 = {r["k8_vp4"]: r for r in rows if r["k8_vp4"]}
    site1 = [int(x) for x in a.p9_site1.split(",") if x.strip()]
    site2 = [int(x) for x in a.p8_site2.split(",") if x.strip()]

    def p8v4_in_pdb(v):
        r = p8v4_to_k9.get(v)
        return r is not None

    site2_map = []
    for v in site2:
        r = p8v4_to_k9.get(v)
        site2_map.append({
            "p8_vp4": v,
            "p8_pdb_resnum": v - a.p8_to_vp4,
            "p8_aa": r["p8_aa"] if r else None,
            "in_p8_pdb": p8v4_in_pdb(v),
            "k8_vp4": r["k8_vp4"] if r else None,
            "k8_aa": r["k8_aa"] if r else None,
            "in_k8_site1": bool(r and r["k8_vp4"] in site1),
            "identity": bool(r and r["identical"]),
        })

    field = read_fasta(a.field_fasta)
    fk = next((k for k in field if k.startswith(a.field_tag)), None)
    fs = field.get(fk, "") if fk else ""
    fb = {"header": fk, "length": len(fs)}
    if fs:
        cols_f = needleman_wunsch(fs, s9)
        fpos2k9 = {}
        nf_id = nf = 0
        for ia, ib in zip([c[0] for c in cols_f], [c[1] for c in cols_f]):
            if ia and ib:
                nf += 1; nf_id += int(fs[ia-1] == s9[ib-1])
                fpos2k9[ia] = k9nums[ib-1] + a.p9_to_vp4
        fb["identity_to_p9_pct"] = round(100.0*nf_id/max(1, nf), 2)
        muts = [int(x) for x in a.field_mut.split(",") if x.strip()]
        mm = []
        for r in muts:
            k9v = fpos2k9.get(r)
            p8r = p8v4_to_k9.get(r)  # 场毒编号按 VP4 编号解释
            mm.append({
                "field_resnum": r,
                "field_aa": fs[r-1] if r <= len(fs) else None,
                "p8_vp4_ref_aa": p8r["p8_aa"] if p8r else None,
                "field_to_k8_vp4": k9v,
                "field_k8_aa": (p9.get(k9v, None) if k9v in k9nums else None),
                "in_k8_site1": bool(k9v in site1),
            })
        fb["mutations"] = mm

        if os.path.exists(a.field_model):
            xyz = ca_xyz(a.field_model)
            if xyz:
                ch0 = next(iter(xyz))[0]
                site1_model = sorted({fpos2k9[k] for k in fpos2k9 if fpos2k9[k] in site1})
                geo = []
                for r in muts:
                    if (ch0, r) not in xyz:
                        continue
                    dmin, arg = 1e9, None
                    for s in site1_model:
                        if (ch0, s) in xyz:
                            d = d3(xyz[(ch0, r)], xyz[(ch0, s)])
                            if d < dmin: dmin, arg = d, s
                    geo.append({"field_resnum": r, "nearest_k8_site1_resnum": arg,
                                "site1_residues_in_model": site1_model,
                                "ca_distance_A": round(dmin, 2)})
                fb["geometry_vs_site1"] = geo

    out = {
        "schema": "residue_numbering_map/v2",
        "anchors": {
            "p9": {"pdb": a.p9_pdb, "chain": a.p9_chain, "own_range": [k9nums[0], k9nums[-1]],
                    "own_to_vp4": a.p9_to_vp4, "n_ca": len(k9nums)},
            "p8": {"pdb": a.p8_pdb, "chain": a.p8_chain, "own_range": [k8nums[0], k8nums[-1]],
                    "own_to_vp4": a.p8_to_vp4, "n_ca": len(k8nums)},
        },
        "alignment": {"n_columns": len(rows), "n_matched": matched, "n_identical": ident,
                      "identity_pct": round(100.0*ident/max(1, matched), 2),
                      "n_indels": len(rows)-matched},
        "mapping_columns": rows,
        "p8_site2_to_k8": site2_map,
        "summary": {
            "k8_site1_vp4": site1,
            "k8_site1_as_p8_vp4": sorted({k9v4_to_p8[v]["p8_vp4"] for v in site1
                                          if v in k9v4_to_p8 and k9v4_to_p8[v]["p8_vp4"]}),
            "p8_site2_hitting_k8_site1": [x["p8_vp4"] for x in site2_map if x["in_k8_site1"]],
            "p8_site2_identity_shared": [x["p8_vp4"] for x in site2_map if x["identity"]],
            "p8_site2_missing_in_pdb": [x["p8_vp4"] for x in site2_map if not x["in_p8_pdb"]],
        },
        "field_strain": fb,
    }
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(out, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=2)

    print(f"[map] 比对列 {len(rows)}｜可配 {matched}｜同源率 {out['alignment']['identity_pct']}%｜indel {len(rows)-matched}")
    print(f"[map] P[8] site2 → K8(VP4): "
          + "; ".join(f"{x['p8_vp4']}{x['p8_aa'] or '?'}→{x['k8_vp4']}{x['k8_aa'] or '?'}" for x in site2_map))
    print(f"[map] P[8] site2 与 K8 site1 重叠: {out['summary']['p8_site2_hitting_k8_site1'] or '无'}")
    print(f"[map] K8 site1 对应 P[8] 编号: {out['summary']['k8_site1_as_p8_vp4']}")
    if fb.get("mutations"):
        print(f"[map] 场毒 {a.field_tag} 与 P[9] 同源率 {fb['identity_to_p9_pct']}%")
        for m in fb["mutations"]:
            print(f"[map] 场毒 {m['field_resnum']}{m['field_aa']}（P[8] 参考 {m['p8_vp4_ref_aa']}）→ K8 {m['field_to_k8_vp4']}{m['field_k8_aa'] or '-'}｜site1={m['in_k8_site1']}")
        for g in fb.get("geometry_vs_site1", []):
            print(f"[map] 模型内 场毒{g['field_resnum']} → 最近 K8-site1 残基 {g['nearest_k8_site1_resnum']} Cα {g['ca_distance_A']} Å")
    print(f"[map] 写出 {a.out}")


if __name__ == "__main__":
    main()
