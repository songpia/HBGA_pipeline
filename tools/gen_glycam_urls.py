# -*- coding: utf-8 -*-
"""gen_glycam_urls.py —— 生成 GLYCAM06j HBGA 糖配体一键 URL 清单。

读取 config/glycan_lib/glycam_sequences.json（GLYCAM condensed notation 序列库），
为每种糖的 -OH（游离糖）与 -OME（甲基糖苷，模拟细胞表面糖阵列）两套还原端
各拼一条 GLYCAM-Web Text Builder 直链 URL，输出 CSV 清单。

下载后可得到：.pdb（HADDOCK/AutoDock 对接）、.pdbqt（AutoDock）、
prmtop/inpcrd（AMBER MD）、多构象 ensemble。

用途：轮状病毒 G9P[8]/G8P[8] VP8*、诺如病毒 VP1/P 域糖结合对接与 MD。
"""
import os, csv, json, urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
SEQ_JSON = os.path.abspath(os.path.join(HERE, "..", "config", "glycan_lib", "glycam_sequences.json"))
OUT_CSV = os.path.abspath(os.path.join(HERE, "..", "config", "glycan_lib", "glycam06j_hbga_list.csv"))

BASE_URL = "https://glycam.org/url?ff=GLYCAM06j&seq={seq}"

# 课题约束（G9P[8]/G8P[8] 专用）：
#   P[8] VP8* 优先结合 H2/A2/B2；LeY 亲和力弱
#   -OME 糖：糖芯片、细胞表面模拟（推荐用于对接实验）
#   -OH  ：游离糖 SPR/ITC 对照
#   力场固定 GLYCAM06j，不使用 06h（fucose 二面角参数缺陷）


def build_glycam_url(seq):
    # GLYCAM condensed notation 含 [ ] 等字符，需 URL 编码后方可安全用于 GET/HTTP 请求
    return BASE_URL.format(seq=urllib.parse.quote(seq, safe=""))


def main():
    with open(SEQ_JSON, "r", encoding="utf-8") as f:
        data = json.load(f)
    glycans = data["glycans"]
    rows = []
    for name, spec in glycans.items():
        for end in ("OH", "OME"):
            seq = spec[end]
            rows.append([name, spec.get("pipeline_key", ""), end, seq,
                         build_glycam_url(seq), spec.get("description", "")])
    with open(OUT_CSV, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["glycan_name", "pipeline_key", "reducing_end", "glycam_seq",
                    "direct_url", "description"])
        w.writerows(rows)
    print("已输出:", OUT_CSV)
    for r in rows:
        print("  %-10s %-3s -> %s" % (r[0], r[2], r[4]))


if __name__ == "__main__":
    main()
