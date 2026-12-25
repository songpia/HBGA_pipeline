# -*- coding: utf-8 -*-
"""为 VP8* 场毒生成 AlphaFold3 / ColabFold 替代建模输入（本机无 GPU、ESMFold 区域受限时的外部算力接口）

- 起点对齐：以高度保守基序 PILDGPYQP 为锚，截去 N 端非 VP8* 片段（P14 待回核苷酸层重抽后替换）
- 输出：config/modeling/af3/<strain>.json（AF3 server JSON）、config/modeling/colabfold/<strain>.fasta
"""
import json, os, re

ANCHORS = ["ILDGPYQP", "VLDGPYQP", "LDGPYQP", "GPYQP"]  # P[8] 为 PILDGPYQP、P[9] 为 VLDGPYQP
STRAINS = {
    "208162": "P[8]",
    "23511021": "P[9]",
    "32325041800134P249VP4F": "P[14]",
}


def read_fasta(p):
    recs, name, buf = {}, None, []
    for line in open(p, encoding="utf-8"):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                recs[name] = "".join(buf)
            name, buf = line[1:], []
        elif line:
            buf.append(line.strip())
    if name:
        recs[name] = "".join(buf)
    return recs


def main():
    recs = read_fasta("output/hbga_vp8.fasta")
    outdir_af3 = "config/modeling/af3"
    outdir_cf = "config/modeling/colabfold"
    os.makedirs(outdir_af3, exist_ok=True)
    os.makedirs(outdir_cf, exist_ok=True)
    summary = {}
    for name, seq in recs.items():
        tag = name.split("|")[0]
        if tag not in STRAINS:
            continue
        i = next((seq.find(x) for x in ANCHORS if seq.find(x) >= 0), -1)
        trimmed = seq[i:i + 180] if i >= 0 else seq
        summary[tag] = {"genotype": STRAINS[tag], "raw_len": len(seq),
                        "anchor_index_0based": i, "trimmed_len": len(trimmed)}
        job = {
            "name": f"{tag}_VP8star_{STRAINS[tag]}",
            "modelSeeds": [1, 2, 3],
            "sequences": [{"protein": {"id": ["A"], "sequence": trimmed}}],
            "dialect": "alphafold3",
            "version": 2,
        }
        json.dump(job, open(os.path.join(outdir_af3, f"{tag}.json"), "w", encoding="utf-8"),
                  ensure_ascii=False, indent=2)
        with open(os.path.join(outdir_cf, f"{tag}.fasta"), "w", encoding="utf-8") as fh:
            fh.write(f">{tag}_VP8star_{STRAINS[tag]} trimmed_from_conserved_motif\n")
            for k in range(0, len(trimmed), 60):
                fh.write(trimmed[k:k + 60] + "\n")
    json.dump(summary, open("config/modeling/trim_summary.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)
    for k, v in summary.items():
        print(f"[model-input] {k} {v['genotype']} raw {v['raw_len']} → anchor@{v['anchor_index_0based']} → trim {v['trimmed_len']}")


if __name__ == "__main__":
    main()
