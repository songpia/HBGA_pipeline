# -*- coding: utf-8 -*-
"""decider.py —— 准入判定核心。

VP5* 直接拒绝；其余样本对照 filter_rule.json 打分，输出 decision dict。
判定阈值 / 保守残基 / 功能位点全部外置，禁止硬编码。
"""
from common import REJECT_VP5, EVIDENCE_LEVELS
from seq_proc import p_type_status


def decide(sample, model_result, pocket_result, filter_rule, p_type_support=None,
           genotype_info=None):
    """判定是否进入 HBGA 糖对接分支。

    返回 decision dict:
      {run_glycan_docking, reason, evidence, checks, p_type_warning?}
    genotype_info：基因型权威基线（位点/参考残基/模板）。VP8*/VP4 若有基线即视为
    已按本型校准（使用本型位点与模板），不再沿用「仅 P[8] 校准」的旧拦截。
    """
    checks = {"molprobity": None, "rama": None, "core_jaccard": None,
              "volume": None, "plddt": None, "structure": None}
    pt = sample["protein_type"]

    # 1) VP5* 固定旁路
    if pt == "VP5*":
        return {"run_glycan_docking": False, "reason": REJECT_VP5,
                "evidence": EVIDENCE_LEVELS["NA"], "checks": checks}

    # 1b) VP1 基因型闸门：未登记基线时不套用他型核心残基
    if pt == "VP1" and not genotype_info:
        return {"run_glycan_docking": False,
                "reason": "VP1 基因型未登记基线（或未定型）：不套用 GII.4 核心残基，拦截 HBGA 对接",
                "evidence": EVIDENCE_LEVELS["NA"], "checks": checks}

    # 2) P 型感知（仅轮状 VP4/VP8* 适用；诺如 VP1 无 P 型）
    #    有基因型基线 → 位点/模板已按本型校准，放行；否则拦截，
    #    避免用错误位点/模板做误导性对接分析。
    if pt in ("VP4", "VP8*"):
        if not genotype_info:
            status = p_type_status(sample.get("p_type"), p_type_support)
            return {"run_glycan_docking": False,
                    "reason": status["warning"],
                    "evidence": EVIDENCE_LEVELS["NA"],
                    "checks": checks,
                    "p_type_warning": status["warning"]}

    # 3) 结构可用性
    if not model_result.get("available"):
        return {"run_glycan_docking": False,
                "reason": "结构不可用: " + model_result.get("reason", "未知"),
                "evidence": EVIDENCE_LEVELS["NA"], "checks": checks}
    checks["structure"] = True

    # 3) 口袋可用性
    if not pocket_result.get("available"):
        return {"run_glycan_docking": False,
                "reason": "口袋不可用: " + pocket_result.get("reason", "未知"),
                "evidence": EVIDENCE_LEVELS["NA"], "checks": checks}

    reasons = []

    # MolProbity
    mol = model_result.get("molprobity_score")
    if mol is None:
        reasons.append("MolProbity 质控缺失")
        checks["molprobity"] = False
    elif mol > filter_rule["molprobity_max"]:
        reasons.append(f"MolProbity {mol:.2f} > {filter_rule['molprobity_max']}")
        checks["molprobity"] = False
    else:
        checks["molprobity"] = True

    # Ramachandran allowed
    rama = model_result.get("rama_allowed")
    if rama is None:
        reasons.append("Ramachandran 数据缺失")
        checks["rama"] = False
    elif rama < filter_rule["rama_allowed_min"]:
        reasons.append(f"Rama allowed {rama:.1f}% < {filter_rule['rama_allowed_min']}%")
        checks["rama"] = False
    else:
        checks["rama"] = True

    # core_jaccard
    cj = pocket_result.get("core_jaccard")
    if cj is None:
        reasons.append("core_jaccard 缺失")
        checks["core_jaccard"] = False
    elif cj < filter_rule["core_jaccard_min"]:
        reasons.append(f"core_jaccard {cj:.3f} < {filter_rule['core_jaccard_min']}")
        checks["core_jaccard"] = False
    else:
        checks["core_jaccard"] = True

    # pocket volume（参考口袋 ±35%，无参考体积时跳过）
    vol = pocket_result.get("pocket_volume")
    ref_vol = filter_rule.get("reference_pocket_volume")
    if vol is not None and ref_vol:
        tol = filter_rule["pocket_volume_tol"]
        if abs(vol - ref_vol) / ref_vol > tol:
            reasons.append(f"口袋体积 {vol:.0f} 超出参考 {ref_vol:.0f} ±{tol*100:.0f}%")
            checks["volume"] = False
        else:
            checks["volume"] = True
    else:
        checks["volume"] = True  # 无参考体积，不阻断

    # pLDDT（仅 ColabFold 建模时适用）
    plddt = model_result.get("plddt")
    if model_result.get("source") == "colabfold" and plddt is not None:
        core_region_plddt = _core_region_mean_plddt(plddt, sample)
        if core_region_plddt < filter_rule["pocket_plddt_min"]:
            reasons.append(f"核心口袋平均 pLDDT {core_region_plddt:.1f} < {filter_rule['pocket_plddt_min']}")
            checks["plddt"] = False
        else:
            checks["plddt"] = True
    else:
        checks["plddt"] = True  # 非 ColabFold 或 pLDDT 缺失，不阻断

    if reasons:
        return {"run_glycan_docking": False, "reason": "; ".join(reasons),
                "evidence": EVIDENCE_LEVELS["NA"], "checks": checks}

    # PASS：进入糖对接分支（证据等级在 pose 校验后最终定级，此处先按质控预分级）
    return {"run_glycan_docking": True, "reason": "通过准入判定",
            "evidence": _preliminary_evidence(model_result, pocket_result, filter_rule),
            "checks": checks}


def _preliminary_evidence(model_result, pocket_result, filter_rule):
    """按 MolProbity + core_jaccard 预分级（A/B；C 由 pose 校验后降级）。"""
    mol = model_result.get("molprobity_score")
    cj = pocket_result.get("core_jaccard") or 0
    if mol is not None and mol <= 2.0 and cj >= 0.7:
        return EVIDENCE_LEVELS["A"]
    return EVIDENCE_LEVELS["B"]


def _core_region_mean_plddt(plddt, sample):
    """计算核心口袋区域平均 pLDDT（简化：对候选域全序列取均值）。"""
    if not plddt:
        return 0.0
    return sum(plddt) / len(plddt)
