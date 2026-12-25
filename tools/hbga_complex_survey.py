# -*- coding: utf-8 -*-
"""
HBGA/糖-复合物样本扩展：从 RCSB 批量抓取轮状病毒 VP8* 糖复合物，实测 ≤cutoff 接触集

流程：
1. RCSB search API 按全文检索拿候选条目；
2. 取条目 JSON 的 non_polymer_bound_components，只保留含糖类组分的条目；
3. 下载 PDB 坐标，找出 140–215 残基的蛋白链（VP8* 域），把糖类 HETATM 当配体，
   算 ≤cutoff 重原子接触残基；
4. 输出 analysis/hbga_complex_survey.json（含条目、标题、配体代码、接触残基）。

用法：python tools/hbga_complex_survey.py
"""
from __future__ import annotations
import argparse, json, os, time, urllib.request

SUGAR = {"GAL","NAG","FUC","NGA","SIA","BGC","MAN","NDG","XYP","GLC","GLA","GCS",
         "FUL","RHA","A2G","B2G","BMA","RAM","IBG","SUC","TRE","GTR","GCU","GXL"}

THREE = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
         'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
         'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}


def get(url, timeout=60, raw=False):
    req = urllib.request.Request(url, headers={"User-Agent": "hbga-survey/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
    return data if raw else data.decode("utf-8", "ignore")


def post_json(url, body):
    req = urllib.request.Request(url, data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json"}, method="POST")
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.loads(r.read().decode("utf-8", "ignore"))


def search_entries(rows=100):
    body = {"query": {"type": "terminal", "service": "full_text",
                      "parameters": {"value": "rotavirus VP8"}},
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": rows}}}
    d = post_json("https://search.rcsb.org/rcsbsearch/v2/query", body)
    return [r["identifier"] for r in d.get("result_set", [])]


def entry_meta(pid):
    try:
        d = json.loads(get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}"))
    except Exception:
        return {}
    info = d.get("rcsb_entry_info", {})
    return {
        "title": (d.get("struct", {}) or {}).get("title", ""),
        "components": info.get("non_polymer_bound_components", []),
        "method": (d.get("exptl", [{}])[0] or {}).get("method", ""),
        "resolution": info.get("resolution_combined", [None])[0],
        "polymer_count": info.get("polymer_entity_count", 0),
        "year": (d.get("rcsb_accession_info", {}) or {}).get("initial_release_date", "")[:4],
    }


def parse_pdb(text):
    chains, lig = {}, []
    for line in text.split("\n"):
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        el = (line[76:78] or "").strip().upper()
        if el == "H":
            continue
        ch = line[21]
        resn = line[17:20].strip()
        try:
            num = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        if rec == "HETATM":
            water = resn in ("HOH", "WAT", "DOD")
            if not water:
                lig.append((resn, ch, num, xyz))
        else:
            chains.setdefault(ch, {}).setdefault(num, [THREE.get(resn, "X"), []])[1].append(xyz)
    return chains, lig


def contacts(chains, lig, cutoff):
    out = []
    for ch, res in chains.items():
        if not (140 <= len(res) <= 215):
            continue
        hits = []
        for num, (aa, atoms) in res.items():
            dmin = 1e9
            for a in atoms:
                for (_, lch, lnum, b) in lig:
                    d = ((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2) ** 0.5
                    if d < dmin:
                        dmin = d
            if dmin <= cutoff:
                hits.append({"resnum": num, "aa": aa, "min_dist": round(dmin, 2)})
        if hits:
            out.append({"chain": ch, "n_res": len(res),
                        "contact_residues": [f"{h['aa']}{h['resnum']}" for h in hits],
                        "n_contact": len(hits)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", type=int, default=100)
    ap.add_argument("--cutoff", type=float, default=4.0)
    ap.add_argument("--cache", default=".cache/rcsb")
    ap.add_argument("--out", default="analysis/hbga_complex_survey.json")
    a = ap.parse_args()
    os.makedirs(a.cache, exist_ok=True)

    ids = search_entries(a.rows)
    print(f"[survey] 候选 {len(ids)} 条")
    recs = []
    for pid in ids:
        meta = entry_meta(pid)
        # 糖配体是否存在，一律以坐标层的 HETATM 判定（元数据字段在不同服务上不稳定）
        pf = os.path.join(a.cache, f"{pid}.pdb")
        if os.path.exists(pf):
            text = open(pf, encoding="utf-8", errors="ignore").read()
        else:
            try:
                text = get(f"https://files.rcsb.org/download/{pid}.pdb", 90)
                open(pf, "w", encoding="utf-8").write(text)
                time.sleep(0.4)
            except Exception as e:
                print(f"[survey] {pid} 下载失败 {e}")
                continue
        chains, lig = parse_pdb(text)
        sugar_atoms = [l for l in lig if l[0] in SUGAR]
        if not sugar_atoms:
            continue
        cs = contacts(chains, sugar_atoms, a.cutoff)
        if not cs:
            continue
        recs.append({"pdb": pid, "title": meta.get("title", ""),
                     "method": meta.get("method", ""),
                     "resolution": meta.get("resolution"),
                     "sugar_codes": sorted(set(c[0] for c in sugar_atoms)),
                     "sugar_residues": len(sugar_atoms),
                     "chains": cs})
        print(f"[survey] {pid} | {','.join(sorted(set(c[0] for c in sugar_atoms)))} | "
              f"{[(c['chain'], c['n_contact']) for c in cs]} | {meta.get('title','')[:60]}")

    json.dump({"schema": "hbga_complex_survey/v1", "cutoff_A": a.cutoff,
               "n_entries": len(recs), "entries": recs},
              open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    print(f"[survey] 有效复合物 {len(recs)} 条 → {a.out}")


if __name__ == "__main__":
    main()
