"""Build an a3m MSA for a rotavirus VP8* query from UniProt VP4 homologs.

No ColabFold MSA server is involved: UniProt REST gives VP4 proteins, we trim to
VP8* by the conserved LDGPYQP motif (same rule used for the query fasta), then
align with MAFFT (pyfamsa) and emit a ColabFold-compatible a3m.
"""
from __future__ import annotations

import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

MOTIF = "LDGPYQP"
LEN = 180  # query length, residues from motif start


def read_fasta(path: Path) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    name, buf = None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name:
                recs.append((name, "".join(buf)))
            name, buf = line[1:], []
        elif line:
            buf.append(line)
    if name:
        recs.append((name, "".join(buf)))
    return recs


def fetch_uniprot(query: str, size: int = 500) -> list[tuple[str, str]]:
    url = (
        "https://rest.uniprot.org/uniprotkb/search?"
        + urllib.parse.urlencode(
            {"query": query, "fields": "accession,sequence", "format": "tsv", "size": size}
        )
    )
    with urllib.request.urlopen(url, timeout=120) as fh:
        text = fh.read().decode("utf-8")
    rows: list[tuple[str, str]] = []
    for line in text.splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) >= 2 and parts[1].strip():
            rows.append((parts[0].strip(), parts[1].strip().rstrip("*")))
    return rows


def trim_vp8(seq: str) -> str | None:
    idx = seq.find(MOTIF)
    if idx < 0:
        idx = seq.find("DGPYQP")
        idx = idx - 1 if idx > 0 else -1
    if idx < 0:
        return None
    frag = seq[idx: idx + LEN]
    if len(frag) < LEN * 0.9:
        return None
    return frag


def main() -> int:
    query_fa = Path(sys.argv[1])
    out_a3m = Path(sys.argv[2])
    report = Path(sys.argv[3])

    qname, qseq = read_fasta(query_fa)[0]
    qseq = qseq.rstrip("*")
    print(f"query {qname} len={len(qseq)} start_motif={qseq[:8]}")

    raw = fetch_uniprot('protein_name:"Outer capsid protein VP4" AND length:[755 TO 795]', 500)
    print(f"uniprot rows={len(raw)}")

    frags: dict[str, str] = {}
    for acc, seq in raw:
        frag = trim_vp8(seq)
        if frag:
            frags.setdefault(frag, acc)
    print(f"trimmed unique homologs={len(frags)}")

    seqs = [(f"query_{qname}", qseq)] + [(f"uniprot_{acc}", frag) for frag, acc in frags.items()]

    import pyfamsa

    aligner_cls = getattr(pyfamsa, "MafftAligner", None) or pyfamsa.Aligner
    aligner = aligner_cls(threads=8)
    aln = list(aligner.align([pyfamsa.Sequence(n.encode(), s.encode()) for n, s in seqs]))

    q_aln = aln[0].sequence.decode()
    keep = q_aln.replace("-", "") == qseq
    print(f"query columns consistent={keep}; aln_len={len(q_aln)}")

    q_row = qseq
    lines = [">" + qname, q_row]
    for rec in aln[1:]:
        name = rec.id.decode()
        # 该构建的 parse_a3m 把「小写」解释为相对 query 的插入片段，
        # 因此同源行必须是「大写 + '-' 缺失列」的常规比对写法，否则删除矩阵退化。
        row = rec.sequence.decode().upper()
        # drop gap columns that correspond to query gaps (a3m convention)
        row_clean = "".join(c for c, q in zip(row, q_aln) if q != "-")
        if row_clean.replace("-", "") == qseq:
            continue
        lines += [">" + name, row_clean]
    out_a3m.write_text("\n".join(lines) + "\n", encoding="utf-8")

    n = (len(lines) // 2) - 1
    coverage = sum(1 for c in q_aln if c != "-") / len(q_aln)
    stats = {
        "query": qname,
        "query_len": len(qseq),
        "uniprot_rows": len(raw),
        "homologs_trimmed": len(frags),
        "homologs_in_a3m": n,
        "aln_len": len(q_aln),
        "query_gap_fraction": round(1 - coverage, 4),
    }

    # 自检：用本项目捆绑的 parse_a3m 回读，确认删除矩阵各行等长。
    # 不同 colabfold 版本对小写/大写的解释不同，行宽不一致会在 make_msa_features 崩掉。
    try:
        from alphafold.data import parsers as _p

        msa = _p.parse_a3m(out_a3m.read_text(encoding="utf-8"))
        widths = {len(row) for row in msa.deletion_matrix}
        stats["parse_check"] = {
            "n_sequences": len(msa.sequences),
            "deletion_matrix_widths": sorted(widths),
            "uniform": len(widths) == 1,
        }
        if len(widths) != 1:
            print(f"[WARN] a3m 回读行宽不一致：{sorted(widths)}")
    except Exception as exc:  # noqa: BLE001 - 自检失败不应阻断产出
        stats["parse_check"] = {"error": str(exc)}

    report.write_text(json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(stats, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
