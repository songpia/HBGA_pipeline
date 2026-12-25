# -*- coding: utf-8 -*-
"""协议升到 v1.3.3：P09 收口、P10 补证、新增 P13/P14、盒中心口径写死"""
import yaml, json, sys

P = "config/analysis/protocol_v1.yaml"
p = yaml.safe_load(open(P, encoding="utf-8"))
p["protocol"]["version"] = "1.3.3"

for x in p["planned_analyses"]:
    if x["id"] == "P09":
        x["status"] = "verified"
        x["evidence"] = (
            "tools/residue_numbering_map.py（analysis/residue_numbering_map.json）："
            "以晶体自身编号为锚（5CB7 编号=VP4 编号；6K2O 编号+63=VP4），对 P[9] 与 P[8] 的 VP8* 序列做全局比对，"
            "164 列 / 159 可配 / 同源率 40.9% / indel 5；章节 9 残基集在 P[9] 同源位置映射为 "
            "155Y/156S/173R/175Y/185S/186E/210Q/213T/217T，仅 154↔Y155 落在 K8 site 1 接触集（1/9）；"
            "K8 site 1 九残基对应 P[8] 编号 101/143/145/154/186/187/188/189/190。"
            "场毒侧另发现编号偏移：hbga_vp8.fasta 三株 VP8* 序列 N 端带非 VP8* 片段，保守基序 PILDGPYQP 分别位于第 13/25/12 位"
            "（参考序列第 42 位），故场毒内部编号相对 VP4 公共编号整体偏移约 17–30 位，A174S/S185T/I209M 不可直接按 VP4 编号读。"
        )
        x["precondition"] = "编号对照表已固化在 analysis/residue_numbering_map.json，单点取数；场毒序列需回核苷酸层重抽（转 P14）。"
    if x["id"] == "P10":
        x["status"] = "verified"
        x["evidence"] += (
            "\nP09 完成后追加：编号层面亦证实 154/155/172/174/184/185/209/212/216 与 P[9] site 1 仅 1 个残基相交，"
            "位点错置由几何（0/9 接触）与序列（1/9 同源位置）两条独立证据共同支持。"
        )
    if x["id"] == "P04":
        x["status"] = "verified_partial"
        x["evidence"] = (
            "tools/hbga_complex_survey.py + tools/hbga_site_frame.py（analysis/hbga_complex_survey.json, analysis/hbga_site_frame.json）："
            "21 个 VP8*–糖晶体复合物 / 43 条链，以 ≤4 Å 接触 + 序列比对（对 5CB7 与 6K2O 双锚，取同源率更高者）换算到 VP4 编号后判位点："
            "site 1 支系 6 条链（5CB7×2、4DRV、4DS0、3SIT×2），site 2 支系 22 条链（6K2O、6K2N×2、5VX5、5VX9、6OAI、7KI5、5VKS×2、5VKI×2、5YMS×8、5YMT×4、5VX5…），"
            "其余 15 条链因同源率<70% 或几何异常未归位（GpC、新生儿型、P[28]）。"
            "结论：P[8]/P[4]/P[6]/P[19]/P[28] 共用 site 2，P[9]/P[14]/P[7] 共用 site 1，位点支系与系统发生分组一致。"
        )
        x["precondition"] = "模板绑定表可据此按 P 基因型支系取用位点集；GpC/新生儿型/P[28] 的位点归属仍未定，暂不参与判定。"

new_items = [
    {"id": "P13", "item": "跨型别位点归属矩阵（21 个晶体复合物的界面接触指纹）",
     "status": "done",
     "evidence": "tools/hbga_complex_survey.py（RCSB 抓取 + ≤4 Å 接触）、tools/hbga_site_frame.py（双锚序列比对换算 VP4 编号）、"
                 "tools/plot_site_matrix.py（analysis/figures/hbga_site_matrix.png）；"
                 "site1 支系 = P[9]/P[14]/P[7]，site2 支系 = P[8]/P[4]/P[6]/P[19]/P[28]。"},
    {"id": "P14", "item": "场毒 VP8* 序列回核苷酸层重抽并确认读框（消除编号偏移）",
     "status": "pending",
     "precondition": "output/hbga_vp8.fasta 三株序列 N 端含非 VP8* 片段（PILDGPYQP 基序位于第 12–25 位而非参考的第 42 位），"
                     "相对 VP4 公共编号偏移约 17–30 位；须回到原始 nt 序列按 VP4 起始密码子重抽并复核读框，"
                     "重抽前禁止在场毒内部做残基级结论。"},
    {"id": "P15", "item": "糖对接盒中心口径改为「型别自有晶体接触残基 Cα 质心」",
     "status": "pending",
     "precondition": "src/glycan_dock.py 现以参考型别核心 9 残基质心定盒，当该残基集非真实口袋时配体落点漂移"
                     "（analysis/field_pocket_contacts.json 实测三株场毒 A 型 pose 与标签位点距离 9.97–23.99 Å）；"
                     "须先重抽序列（P14）与对齐编号（P09 已成），再按自有晶体接触集重设盒中心并重跑方法 C。"},
]
p["planned_analyses"].extend(new_items)

# 写死一条闸门规则：盒中心来源
mC = p["methods"]["C_sequence_structure_glycan"]
mC.setdefault("gates", [])
gate = ("盒中心必须由「型别自有晶体复合物的 ≤4 Å 接触残基 Cα 质心」定义；"
        "自有结构缺失时由自有模板对齐后的接触集定义；不得由参考型别的核心残基集直接给出（v1.3.3 起强制）")
if gate not in mC["gates"]:
    mC["gates"].append(gate)

yaml.safe_dump(p, open(P, "w", encoding="utf-8"), allow_unicode=True, sort_keys=False)
print("protocol ->", p["protocol"]["version"], "planned:", len(p["planned_analyses"]))
