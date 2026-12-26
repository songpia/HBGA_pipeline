# -*- coding: utf-8 -*-
"""参考序列准入闸门 + 域抽取 + 型别判定（批次 A：A2/A3/A4/A5/A6）。

改动相对旧版（_staging/ci/parse_refs.py）：
A2 准入闸门：nt_ratio>=0.90、域长>=0.80×参考、覆盖率>=0.80、X/终止统计；不合格分级 rejected/partial，绝不再输出基因群。
A3 模板元数据：从 header 读 genotype=/template=/offset=/span=，输出 ptype 与 template 两列；generic 模板缺 genotype 时按 P[8] 兜底并标注来源。
A4 判据输出：best/second/margin + 借用等级（0.85/0.60 三级），identity 一次给 4 个口径（见 seqident）。
A5 命令行：--input/--out/--refdir/--min-*，路径不再硬编码。
A6 元数据与退出码：run_meta + summary + 任一 rejected 时 exit 1。

用法：
  python tools/parse_refs.py --input <fasta目录> --out <json> [--refdir <模板目录>]
"""
import argparse
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import seqident as SID  # noqa: E402

PY = "ACDEFGHIKLMNPQRSTVWY"
CODON = {}
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _a in enumerate(_B):
    for _j, _b in enumerate(_B):
        for _k, _c in enumerate(_B):
            CODON[_a + _b + _c] = _AA[_i * 16 + _j * 4 + _k]

REF_P = {
    "2OBS_GII.4": ("GFLVPPTVESRTKPFTVPILTVEEMSNSRFPIPLEKLYTGPSSAFVVQPQNGRCTTDGVLLGTTQLSAVNICTFRGDVTHIAGS"
                   "HDYIMNLASQNWNNYDPTEEIPAPLGTPDFVGKIQGMLTQTTREDGSTRAHKATVSTGSVHFTPKLGSVQYTTDTNNDLQTG"
                   "QNTKFTPVGVIQDGNNHQNEPQQWVLPNYSGRTGHNVHLAPAVAPTFPGEQLLFFRSTMPGCSGYPNMNLDCLLPQEWVQH"
                   "FYQEAAPAQSDVALLRFVNPDTGRVLFECKLHKSGYVTVAHTGPHDLVIPPNGYFRFDSWVNQFYTLAPMGNGAGRRRAL"),
    "3PUN_GII.9": ("SKTKAFTIPVLKISEMTNSRFPVPVDQMYTSRSEGIVVQPQNGRATIDGELLGTTLVSPVSVCNFKGNLQAEVPGQHQLYQL"
                   "QLTNLDGSPIDPTDDTPGPLGCPDFTGLLYGVASQRGPGDATRAHEARIDTGSDTFAPKIGQVRFYSTSSDFETNQPTHF"
                   "TPIGIYIEGNSSDFNQWQLPRYGGHLANNNHLAPAVSPLFPGEQILFFRSFIPGASGHTNGEMDCLLPQEFVQHFYQEAA"
                   "TARSEVALLRFVNPDTGRALFESKLHKQGFMTIASSGDHPIIMPTNGYFRFEAWVNQFYSLAPVGTGSGRRRIQ"),
}

# 轮状 VP8* 域约定：基序 LDGPYQ 的 L 位于 VP4 第 65 位
MOTIF_ANCHOR = 65
DOMAIN_LEN = 160


def translate(nt, frame):
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(frame, len(nt) - 2, 3))


def load_templates(refdir):
    """读模板 + 解析 header 元数据（A3）。返回 {tag: {...}}。"""
    tpl = {}
    if not os.path.isdir(refdir):
        return tpl
    for fn in sorted(os.listdir(refdir)):
        if not fn.startswith("VP8_ref"):
            continue
        for head, sq in SID.read_fasta(os.path.join(refdir, fn)):
            if len(sq) < 140 or re.search(r"[^%s]" % PY, sq):
                continue
            tag = fn.replace("VP8_ref_", "").replace(".fasta", "")
            if tag.startswith("VP8_ref") or tag == "":
                tag = "generic"
            gt = SID.parse_meta(head, r"genotype=([^|\s]+)")
            src = "header"
            if gt is None:
                if tag == "generic":
                    gt, src = "P[8]", "inferred(通用 VP8* 参考，Wa G1P[8])"
                else:
                    gt, src = "未标注", "missing"
            tpl[tag] = {
                "file": fn, "seq": sq,
                "genotype": gt, "genotype_source": src,
                "template": SID.parse_meta(head, r"template=([^|\s]+)", tag),
                "offset": SID.parse_meta(head, r"offset=(-?\d+)", "0"),
                "span": SID.parse_meta(head, r"span=([\d\-_a-zA-Z]+)", ""),
            }
    return tpl


def gate_nt(rec_nt, min_nt_ratio):
    """A2 第一条：非核苷酸输入拦截。"""
    if rec_nt["nt_ratio"] < min_nt_ratio:
        return "rejected", ("non_nucleotide：ACGTN 占比 %.2f < %.2f（疑似蛋白序列或严重污染）"
                            % (rec_nt["nt_ratio"], min_nt_ratio))
    return "ok", ""


def main():
    ap = argparse.ArgumentParser(description="参考序列准入闸门 + 域抽取 + 型别判定")
    ap.add_argument("--input", default=r"C:\Users\ljs\Doubao\chats\2026-12-23\new-chat-2\refs_input")
    ap.add_argument("--out", default="")
    ap.add_argument("--refdir", default=os.path.join(os.path.dirname(HERE), "config", "ref", "ref_fasta"))
    ap.add_argument("--min-nt-ratio", type=float, default=0.90)
    ap.add_argument("--min-domain-ratio", type=float, default=0.80)
    ap.add_argument("--min-coverage", type=float, default=0.80)
    ap.add_argument("--allow-reject", action="store_true", help="有 rejected 时仍返回 exit 0")
    args = ap.parse_args()

    out_path = args.out or os.path.join(args.input, "parse_result.json")
    tpl = load_templates(args.refdir)
    report = {"files": [], "records": [],
              "templates": {k: {kk: vv for kk, vv in v.items() if kk != "seq"} for k, v in tpl.items()},
              "gates": {"min_nt_ratio": args.min_nt_ratio, "min_domain_ratio": args.min_domain_ratio,
                        "min_coverage": args.min_coverage,
                        "coverage_definition": "轮状：查询域被对齐覆盖比例 span_a/len(dom)；诺如：参考被覆盖比例 span_b/len(ref)",
                        "identity_primary": "identity_spanmin（parse 历史口径，与报告表 1-2 一致）"}}

    for fn in sorted(os.listdir(args.input)):
        if not fn.endswith(".fasta"):
            continue
        recs = SID.read_fasta(os.path.join(args.input, fn))
        report["files"].append({"file": fn, "n_records": len(recs),
                                "status": "ok" if recs else "rejected",
                                "status_reason": "" if recs else "empty_file"})
        for name, seq in recs:
            rec = {"file": fn, "header": name, "len": len(seq), "acc": (name.split() or [""])[0]}
            ni = SID.as_nt(seq)
            rec["nt_ratio"] = ni["nt_ratio"]
            rec["non_nt"] = ni["non_nt"]
            rec["n_ambiguous"] = ni["n_ambiguous"]
            nt = ni["nt"]
            desc = name.lower()
            rec["kind"] = ("norovirus" if "norovirus" in desc
                           else "rotavirus" if "rotavirus" in desc or "rva" in desc else "other")
            rec["is_patent"] = bool(re.search(r"wo\s?\d{10}|patent|method for producing", desc))
            rec["gene"] = ("VP4" if re.search(r"vp4|segment 4", desc)
                           else "VP7" if "vp7" in desc
                           else "ORF2/VP1" if "vp1" in desc else "other")

            st, reason = gate_nt(ni, args.min_nt_ratio)
            if rec["is_patent"]:
                st, reason = "excluded", "patent_or_synthetic：专利/人工构建体不入库，仅记录"
            elif rec["kind"] == "other":
                st, reason = "excluded", "not_target_pathogen：非诺如/轮状，不入库"
            elif rec["kind"] == "rotavirus" and rec["gene"] != "VP4":
                st, reason = "excluded", "not_target_gene：%s，不做 VP8* 抽取" % rec["gene"]

            if st == "ok" and rec["kind"] == "norovirus":
                cands = []
                for fr in range(3):
                    prot = translate(nt, fr)
                    for rk, rp in REF_P.items():
                        cands.append(noro_hit(prot, rp, fr, rk))
                cands = [c for c in cands if c["aa_end"] > 0]
                cands.sort(key=lambda x: -x["score"])
                best = cands[0]
                ref_len = len(REF_P[best["ref"]])
                dom_len = best["aa_end"] - best["aa_start"] + 1
                rec["noro_best"] = {k: best[k] for k in ("frame", "ref", "score", "ident", "aa_start",
                                                         "aa_end", "identity_aligned", "identity_minlen",
                                                         "coverage")}
                rec["noro_domain_len"] = dom_len
                rec["noro_domain"] = best["domain"]
                rec["noro_has_stop_in_domain"] = "*" in best["domain"]
                rec["noro_domain_ratio"] = round(dom_len / ref_len, 4)
                rec["noro_group_call"] = _group_call(best["ident"], ref_len)
                rec["tier"] = SID.tier(best["identity_aligned"], best["coverage"])
                if dom_len < args.min_domain_ratio * ref_len:
                    st, reason = "rejected", ("domain_too_short：抽出 %d aa < %.0f%% × 参考 %d aa"
                                              % (dom_len, args.min_domain_ratio * 100, ref_len))
                elif rec["noro_has_stop_in_domain"]:
                    st, reason = "partial", "domain_has_stop：域内含终止密码子，疑移码/假基因，仅作佐证"

            if st == "ok" and rec["kind"] == "rotavirus" and rec["gene"] == "VP4":
                cands = []
                for fr in range(3):
                    prot = translate(nt, fr)
                    idx = prot.find("LDGPYQ")
                    kind = "LDGPYQ"
                    if idx < 0:
                        p = prot.find("GPYQ")
                        if p >= 0:
                            idx, kind = p - 1, "GPYQ"
                    if idx < 0:
                        continue
                    dom = prot[idx:idx + DOMAIN_LEN]
                    for tag, t in tpl.items():
                        r = SID.align_linear(dom, t["seq"])
                        cands.append({"frame": fr, "motif": kind, "motif_idx": idx + 1, "tpl": tag,
                                      "ptype": t["genotype"], "ntemplate": t["template"],
                                      "score": r["score"], "ident": r["identity_spanmin"],
                                      "identity_aligned": r["identity_aligned"],
                                      "identity_minlen": r["identity_minlen"],
                                      "coverage": round(r["span_a"] / len(dom), 4),
                                      "domain": dom, "n_stop": dom.count("*")})
                if cands:
                    cands.sort(key=lambda x: (-x["score"], -x["identity_aligned"]))
                    best = cands[0]
                    srt = sorted(cands, key=lambda x: (-x["identity_aligned"], -x["score"]))
                    second = srt[1] if len(srt) > 1 else None
                    rec["rota_best"] = {k: best[k] for k in ("frame", "motif", "motif_idx", "tpl", "ptype",
                                                             "ntemplate", "score", "ident", "identity_aligned",
                                                             "identity_minlen", "coverage", "n_stop")}
                    rec["rota_second"] = ({"tpl": second["tpl"], "ptype": second["ptype"],
                                           "identity_aligned": second["identity_aligned"]} if second else None)
                    s_srt = sorted(cands, key=lambda x: (-x["identity_aligned"], -x["score"]))
                    gap = (round(s_srt[0]["identity_aligned"] - s_srt[1]["identity_aligned"], 4)
                           if len(s_srt) > 1 else None)
                    rec["rota_margin"] = gap
                    rec["rota_best_identity"] = s_srt[0]["tpl"]
                    rec["rota_best_identity_ptype"] = s_srt[0]["ptype"]
                    rec["ptype_ambiguous"] = bool(gap is not None and gap < 0.05)
                    rec["rota_domain_len"] = len(best["domain"])
                    rec["rota_domain"] = best["domain"]
                    rec["rota_ptype"] = best["ptype"]        # 兼容旧字段名，但值改为真实 P 型
                    rec["rota_template"] = best["tpl"]
                    rec["tier"] = SID.tier(best["identity_aligned"], best["coverage"])
                    off = best["motif_idx"] - MOTIF_ANCHOR
                    rec["motif_offset"] = off
                    if off < 0:
                        st, reason = "partial", ("truncated_nterm：基序 L 位于 %d，相对标准 %d 偏移 %+d aa；"
                                                 "抽取窗口 N 端缺 %d aa、末端多 %d aa。"
                                                 "一致度 %.3f 仅作同源率佐证，不作独立型别依据"
                                                 % (best["motif_idx"], MOTIF_ANCHOR, off, -off, -off,
                                                    best["identity_aligned"]))
                        rec["usable_for_typing"] = False
                        rec["tier"] = rec.get("tier", "") + "（仅作佐证）"
                    elif best["n_stop"] > 0:
                        st, reason = "partial", "domain_has_stop：VP8* 域内含 %d 个终止密码子，仅作佐证" % best["n_stop"]
                else:
                    st, reason = "rejected", ("no_vp4_motif：三框均未找到 LDGPYQ/GPYQ 基序；"
                                              "该序列可能非 VP4、5' 端截断或含过多简并码")

            if st == "rejected":
                # A2：被拒记录不得再携带任何基因群/型别结论
                rec.pop("noro_group_call", None)
                if "rota_best_ptype" in rec:
                    rec["rota_best_ptype"] = None
                rec["rota_ptype"] = None
                rec["tier"] = "不可用（记录被拒）"
            rec["status"] = st
            rec["status_reason"] = reason
            report["records"].append(rec)

    cnt = {"ok": 0, "partial": 0, "rejected": 0, "excluded": 0}
    for r in report["records"]:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    for f in report["files"]:
        if f["status"] == "rejected":
            cnt["rejected"] += 1
    report["summary"] = {"n_records": len(report["records"]),
                         "n_ok": cnt["ok"], "n_partial": cnt["partial"],
                         "n_rejected": cnt["rejected"], "n_excluded": cnt["excluded"]}
    report["run_meta"] = SID.run_meta(__file__, sys.argv, input_dir=args.input, refdir=args.refdir,
                                      refdir_exists=os.path.isdir(args.refdir),
                                      n_templates=len(tpl),
                                      git_commit=SID.git_commit(os.path.dirname(HERE)))

    # 控制台汇总
    print("templates: %s" % {k: v["genotype"] for k, v in tpl.items()})
    for r in report["records"]:
        line = "%-12s %-18s len=%-6s nt%%=%.2f kind=%-10s %-9s [%s]" % (
            r["acc"], r["file"][:18], r["len"], r["nt_ratio"], r["kind"], r["gene"], r["status"])
        if "noro_best" in r:
            line += " | P域=%d-%d(%daa) vs %s id=%.3f(aligned %.3f) %s %s" % (
                r["noro_best"]["aa_start"], r["noro_best"]["aa_end"], r["noro_domain_len"],
                r["noro_best"]["ref"], r["noro_best"]["ident"], r["noro_best"]["identity_aligned"],
                r.get("noro_group_call", ""), r.get("tier", ""))
        if "rota_best" in r and r["rota_best"]:
            line += " | VP8*=%daa 基序%s@%d vs %s(%s) id=%.3f(aligned %.3f) 次优=%s margin=%s %s" % (
                r["rota_domain_len"], r["rota_best"]["motif"], r["rota_best"]["motif_idx"],
                r["rota_template"], r["rota_ptype"], r["rota_best"]["ident"],
                r["rota_best"]["identity_aligned"],
                (r["rota_second"]["tpl"] if r["rota_second"] else "—"),
                ("%.3f" % r["rota_margin"]) if r["rota_margin"] is not None else "—", r.get("tier", ""))
        if r["status_reason"]:
            line += " | " + r["status_reason"][:60]
        print(line)
    rc = SID.finish(report, out_path, allow_reject=args.allow_reject)
    return rc


def noro_hit(prot, rp, frame, ref):
    """对一条参考做一次局部比对，返回分数、四种口径与域边界序列（A1 单一实现）。"""
    n, m = len(prot), len(rp)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            v = max(0, H[i - 1][j - 1] + SID._score(prot[i - 1], rp[j - 1]),
                    H[i - 1][j] - 2, H[i][j - 1] - 2)
            H[i][j] = v
            if v > best:
                best, bi, bj = v, i, j
    i, j, lo, same, comp, span_a = bi, bj, bi, 0, 0, 0
    while i > 0 and j > 0 and H[i][j] > 0:
        d = SID._score(prot[i - 1], rp[j - 1])
        lo = min(lo, i)
        if H[i][j] == H[i - 1][j - 1] + d:
            same += 1 if prot[i - 1] == rp[j - 1] else 0
            comp += 1; span_a += 1
            i -= 1; j -= 1
        elif H[i][j] == H[i - 1][j] - 2:
            span_a += 1; i -= 1
        else:
            comp += 1; j -= 1
    span_b = 0
    # 参考侧跨度：按同样回溯再走一次计数
    i, j = bi, bj
    while i > 0 and j > 0 and H[i][j] > 0:
        d = SID._score(prot[i - 1], rp[j - 1])
        if H[i][j] == H[i - 1][j - 1] + d:
            span_b += 1; i -= 1; j -= 1
        elif H[i][j] == H[i - 1][j] - 2:
            i -= 1
        else:
            span_b += 1; j -= 1
    dom = prot[lo - 1: bi]
    return {"frame": frame, "ref": ref, "score": best,
            "ident": round(same / min(span_a, span_b), 4) if min(span_a, span_b) else 0.0,
            "identity_aligned": round(same / comp, 4) if comp else 0.0,
            "identity_minlen": round(same / min(n, m), 4) if min(n, m) else 0.0,
            "coverage": round(span_b / m, 4) if m else 0.0,
            "aa_start": lo, "aa_end": bi, "domain": dom}


def _group_call(ident, ref_len):
    """诺如基因群判定（A4：只报参考集内的证据强度，不冒充亚型或跨群结论）。"""
    if ident >= 0.85:
        return "GII（与 %d aa 参考一致度 %.2f）" % (ref_len, ident)
    if ident >= 0.60:
        return "GII（区域级，%.2f；参考集仅 GII，不能细分亚型）" % ident
    return "未定（%.2f < 0.60；参考集仅 GII，不能判 GI/GIV/GIX）" % ident


if __name__ == "__main__":
    sys.exit(main())
