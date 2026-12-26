# -*- coding: utf-8 -*-
"""main.py —— HBGA 糖结合监测分析管线 · 唯一主控入口。

只负责：参数读取、工具前置校验、循环调度、顶层异常捕获、断点续跑。
所有分析逻辑位于 src/ 各模块，阈值/工具路径/绘图参数均来自 config。
"""
import os, sys, re, argparse, shutil, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

import yaml
from src import (seq_proc, modeling, pocket, decider, glycan_dock,
                 interaction, viz, reporter, summary, pub_figure, genotyping)
from src.common import (CONFIG_DIR, load_json, ensure_dir, WARN_TOOL_MISSING,
                        WARN_GLYCAN_MD5)

TOOL_KEYS = ["mafft", "molprobity", "castp", "vina_carb", "vina", "haddock", "plip",
             "chimerax", "colabfold", "modeller", "ambertools"]


def load_config(config_path):
    """读取 config.yaml。"""
    with open(config_path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def precheck_tools(tools):
    """前置校验外部工具是否可调用，返回 (可用工具列表, 告警列表)。"""
    warnings = []
    for k in TOOL_KEYS:
        p = (tools.get(k) or "").strip()
        if not p:
            continue  # 未配置 → 启动时不强制，用时回退/跳过
        if not (os.path.exists(p) or shutil.which(p)):
            warnings.append(WARN_TOOL_MISSING.format(tool=k, path=p))
    return warnings


def resolve_paths(cfg, base_dir):
    """把配置中的相对路径解析为绝对路径，并补齐派生路径。"""
    out_root = cfg.get("output", {}).get("root", "output")
    if not os.path.isabs(out_root):
        out_root = os.path.join(base_dir, out_root)
    cfg["output_root"] = out_root
    cfg["glycan_lib_dir"] = os.path.join(base_dir, "config", "glycan_lib")
    _glycan = cfg.get("glycan", {}) or {}
    cfg["glycam06j_dir"] = os.path.join(base_dir, (_glycan.get("glycam06j_dir") or "").strip("\\/")) if _glycan.get("glycam06j_dir") else ""
    cfg["glycan_reducing_end"] = (_glycan.get("reducing_end") or "OME").upper()
    cfg["template_dir"] = os.path.join(base_dir, "config", "cxc_template")
    cfg["ref_fasta_dir"] = os.path.join(base_dir, "config", "ref", "ref_fasta")
    cfg["ref_pdb_dir"] = os.path.join(base_dir, "config", "ref", "ref_pdb")
    cfg["mode"] = cfg.get("run_mode", "screen")
    cfg["tools"] = cfg.get("tools", {})
    cfg["plugins"] = cfg.get("plugins", {})
    cfg["render"] = cfg.get("render", {})
    cfg["domains"] = cfg.get("domains", {})
    cfg["glycan_list"] = cfg.get("glycan_list", ["H"])
    return cfg


def _log_line(fp, level, msg):
    """写运行日志文件。"""
    line = f"[{datetime.datetime.now():%Y-%m-%d %H:%M:%S}] [{level}] {msg}\n"
    with open(fp, "a", encoding="utf-8") as f:
        f.write(line)


def _make_summary_row(sample, glycan_type, decision, model_result, pocket_result,
                      dock_result, interactions, fig_paths, report_path):
    """组装 summary.csv 一行。"""
    key_res = ",".join(f"{r['残基编号']}:{r['作用类型']}" for r in (interactions or []))
    return {
        "sample_id": sample["sample_id"],
        "protein_type": sample["protein_type"],
        "genotype": sample["genotype"],
        "p_type": sample.get("p_type", ""),
        "p_type_warning": decision.get("p_type_warning", ""),
        "glycan_type": glycan_type,
        "n_mut": sample.get("n_mut", 0),
        "mut_in_core_pocket": sample.get("mut_in_core", 0),
        "mut_is_reported_functional": sample.get("mut_is_reported", 0),
        "molprobity_score": model_result.get("molprobity_score"),
        "core_jaccard": pocket_result.get("core_jaccard"),
        "pass_glycan_analysis": 1 if decision.get("run_glycan_docking") else 0,
        "binding_score": dock_result.get("binding_score") if dock_result else "",
        "binding_score_type": dock_result.get("binding_score_type") if dock_result else "",
        "delta_score": dock_result.get("delta_score") if dock_result else "",
        "key_interaction_res": key_res,
        "evidence_level": (reporter.final_evidence(decision, model_result, pocket_result, dock_result)
                           if dock_result else decision.get("evidence", "NA")),
        "pose_confidence": dock_result.get("pose_confidence") if dock_result else "",
        "fig_path": (fig_paths or {}).get("png", ""),
        "report_path": report_path,
    }


def _core_key(protein_type):
    """蛋白类型 → core_binding_res.json / functional_sites.json 的键。

    VP4 切割后参与糖分析的是 VP8* 结构域，故复用 VP8* 的保守残基/功能位点。
    """
    return "VP8*" if protein_type == "VP4" else protein_type


def _core_domain_local(core_res, active_offset):
    """把核心残基标签从全长编号换算为结构域局部编号（ESMFold 模型为 1..N）。

    core_binding_res.json 用全长蛋白编号（与文献一致），而对接/口袋/岩藻糖校验
    直接对模型 resnum 选残基，二者相差 active_offset-1，需在此统一换算。
    """
    import re
    out = []
    for c in core_res:
        m = re.search(r"(\d+)", c)
        if not m:
            out.append(c)
            continue
        n = int(m.group(1))
        n_local = n - (active_offset or 1) + 1
        if n_local < 1:
            continue
        out.append(c[:m.start(1)] + str(n_local) + c[m.end(1):])
    return out


def _extract_positions(labels):
    """从残基标签（如 'R154'）提取编号列表。"""
    out = []
    for lab in labels:
        m = re.search(r"(\d+)", str(lab))
        if m:
            out.append(int(m.group(1)))
    return out


def _normalize_vp1_genotype(genotype):
    """把 VP1 基因型字符串归一化为基线键（如 'GII.4'）。"""
    g = (genotype or "").strip().upper()
    m = re.search(r"GII[\s.\-]?4", g)
    return "GII.4" if m else g


def _site_labels(site_full, reference_residues):
    """位点残基（全长编号）→ 带参考氨基酸前缀的标签列表（如 'R101'）。"""
    labels = []
    for pos in (site_full or []):
        aa = reference_residues.get(str(pos)) or "X"
        labels.append(f"{aa}{pos}")
    return labels


def _resolve_genotype_info(sample, baseline):
    """按基因型解析权威基线（位点/参考残基/模板/禁糖/domain_start）。

    返回 dict；未登记基因型返回 None。
    """
    baseline = baseline or {}
    pt = sample["protein_type"]
    key = _core_key(pt)  # VP4 -> VP8*；VP1 -> VP1
    block = baseline.get(key) or {}
    genotypes = block.get("genotypes") or {}
    if not genotypes:
        return None
    if key == "VP8*":
        geno = seq_proc.extract_p_type(sample.get("genotype", ""))
    else:
        geno = _normalize_vp1_genotype(sample.get("genotype", ""))
    if not geno:
        return None
    entry = genotypes.get(geno)
    if not entry:
        return None
    site = (block.get("sites") or {}).get(entry.get("site")) or {}
    tpl_objs = entry.get("templates", [])
    # 模板条目兼容旧字符串 / 新对象两种写法
    norm = []
    for t in tpl_objs:
        if isinstance(t, str):
            norm.append({"pdb": t, "state": "holo"})
        else:
            norm.append(t)
    holo = [t for t in norm if t.get("state") != "apo"]
    primary = holo[0] if holo else (norm[0] if norm else {})
    return {
        "genotype_key": geno,
        "genogroup": entry.get("genogroup", ""),
        "site_name": entry.get("site"),
        "site_full": list(site.get("residues", [])),
        "reference_residues": {str(k): v for k, v in (entry.get("reference_residues") or {}).items()},
        "expected_hbga": entry.get("expected_hbga", []),
        "forbidden_hbga": entry.get("forbidden_hbga", []),
        "templates": [t["pdb"] for t in norm],
        "template_objects": norm,
        "primary_template": primary.get("pdb", ""),
        "contacting_chain": primary.get("contacting_chain", primary.get("chain", "A")),
        "ligand_complete": primary.get("ligand_complete"),
        "stereo_checked": primary.get("stereo_checked"),
        "contact_residues": primary.get("contact_residues", []),
        "contact_offset": primary.get("contact_offset"),
        "contact_source": primary.get("contact_source", ""),
        "contact_geometry_verified": primary.get("contact_geometry_verified"),
        "n_complex_structures": entry.get("n_complex_structures", 0),
        "numbering_offset": entry.get("numbering_offset"),
        "neonate_marker": entry.get("neonate_marker"),
        "domain_start": entry.get("domain_start", 26 if key == "VP8*" else 225),
        "conformational_flexibility": entry.get("conformational_flexibility", "rigid"),
    }


def _is_forbidden(glycan_short, forbidden_hbga):
    """判断糖型（短码 A/B/H/LeY）是否属于该基因型已知不结合糖（特异性阴性对照）。"""
    lead = (glycan_short or "").strip().upper()[:1]
    if not lead:
        return False
    for f in (forbidden_hbga or []):
        if str(f).strip().upper().startswith(lead):
            return True
    return False


def run(config_path, input_csv=None, input_fasta=None, glycan_list=None, dry_run=None,
        publication_figure=None):
    """主流程。config_path 为 config.yaml 路径；可选覆盖输入文件/糖型/预检。"""
    base_dir = str(ROOT)  # 项目根（config/、src/、output/ 均相对项目根）
    cfg = load_config(config_path)
    cfg = resolve_paths(cfg, base_dir)

    # 覆盖项（GUI 可手动筛选）
    if glycan_list:
        cfg["glycan_list"] = glycan_list
    if dry_run is not None:
        cfg["dry_run"] = bool(dry_run)
    if publication_figure is not None:
        cfg.setdefault("render", {})["publication_figure"] = bool(publication_figure)

    # 输入覆盖
    if input_csv:
        cfg["input"]["csv"] = input_csv
    if input_fasta:
        cfg["input"]["fasta"] = input_fasta

    run_log_dir = ensure_dir(os.path.join(cfg["output_root"], "run_log"))
    info_log = os.path.join(run_log_dir, "info.log")
    error_log = os.path.join(run_log_dir, "error.log")
    warn_log = os.path.join(run_log_dir, "warn.log")

    # 工具前置校验
    for w in precheck_tools(cfg["tools"]):
        print(w)
        _log_line(warn_log, "WARN", w)
    for w in glycan_dock.validate_glycan_lib(cfg["glycan_list"], cfg["glycan_lib_dir"]):
        print(w)
        _log_line(warn_log, "WARN", w)

    # 读取阈值 / 保守残基 / 功能位点 / P 型支持表
    filter_rule = load_json(os.path.join(base_dir, "config", "filter_rule.json"), {})
    core_res_all = load_json(os.path.join(base_dir, "config", "ref", "core_binding_res.json"), {})
    func_sites = load_json(os.path.join(base_dir, "config", "ref", "functional_sites.json"), {})
    p_type_support = load_json(os.path.join(base_dir, "config", "ref", "p_type_support.json"), {})
    baseline = load_json(os.path.join(base_dir, "config", "ref", "genotype_baseline.json"), {})
    genotyping_cfg = baseline.get("genotyping", {})

    # 参考序列选择模式：auto（自动匹配 ref_fasta）/ manual（手动指定 custom_ref_fasta）
    ref_cfg = cfg.get("reference", {})
    custom_ref_fasta = ref_cfg.get("custom_ref_fasta", "") if ref_cfg.get("mode") == "manual" else ""

    samples = seq_proc.read_input(cfg["input"].get("csv"), cfg["input"].get("fasta"))
    print(f"[主控] 读取 {len(samples)} 条序列；run_mode={cfg['mode']}；dry_run={cfg.get('dry_run')}；"
          f"glycan_list={cfg['glycan_list']}")

    if cfg.get("dry_run"):
        _dry_run(samples, cfg, p_type_support, baseline)
        return None

    completed = summary.load_completed(cfg["output_root"])
    summary_rows = []

    for sample in samples:
        sid = sample["sample_id"]
        print(f"\n===== 处理样本 {sid} ({sample['protein_type']}) =====")

        # ① 型别标签闸门：标签必须由自有序列证据支撑（先于模板/位点/建模，不过则级联阻断）
        gt_findings = genotyping.check_genotyping(sample, baseline, cfg["ref_fasta_dir"], genotyping_cfg)
        gt_blocked = any(f["level"] == "BLOCK" for f in gt_findings)
        for f in gt_findings:
            print(f"[型别闸门] {sid} {f['code']}({f['level']}): {f['message']}")
            _log_line(error_log if f["level"] == "BLOCK" else warn_log,
                      "BLOCK" if f["level"] == "BLOCK" else "WARN",
                      f"{sid}||{f['code']}||{f['message']}||{f['required']}")
        if gt_blocked:
            sample["genotype_blocked"] = True
            sample["genotype_findings"] = gt_findings
            continue  # 型别不过，下游建模/对接/结论一律不产出

        # ①-B 盲测定型回填：闸门给出 assign（仅当无标签且证据达标）时采用该型别
        _assign = next((f.get("assign") for f in gt_findings if f.get("assign")), None)
        if _assign and _assign != sample.get("genotype"):
            print(f"[型别闸门] {sid} 自动定型: {sample.get('genotype')!r} -> {_assign}")
            _log_line(info_log, "INFO", f"{sid}||GENOTYPE_AUTO_ASSIGNED||{_assign}")
            sample["genotype"] = _assign
            sample["genotype_autofilled"] = True

        # 基因型 → 权威基线解析（位点/参考残基/模板/禁糖/domain_start）
        core_key = _core_key(sample["protein_type"])
        gbinfo = _resolve_genotype_info(sample, baseline)
        if gbinfo:
            site_full = gbinfo["site_full"]
            reference_residues = gbinfo["reference_residues"]
            domain_start = gbinfo["domain_start"]
            forbidden_hbga = gbinfo["forbidden_hbga"]
            expected_template = (gbinfo["templates"] or [""])[0]
            core_labels_full = _site_labels(site_full, reference_residues)
        else:
            core_entry = core_res_all.get(core_key, {})
            core_labels_full = core_entry.get("core", [])
            site_full = _extract_positions(core_labels_full)
            reference_residues = {}
            domain_start = core_entry.get("domain_start", 1)
            forbidden_hbga = []
            expected_template = ""

        # ② 模板资格闸门：配体完整性/立体化学决定模板能否作重对接靶标（仅骨架用途则降为须改写）
        if gbinfo and gbinfo.get("primary_template"):
            if gbinfo.get("ligand_complete") is False:
                print(f"[模板资格] {sid} REWRITE: 模板 {gbinfo['primary_template']} 配体不完整（端基缺失），"
                      f"仅可作骨架/口袋位置参考，不可作重对接靶标或据其定义口袋残基范围")
                _log_line(warn_log, "WARN",
                          f"{sid}||TEMPLATE_LIGAND_INCOMPLETE||{gbinfo['primary_template']} 配体不完整")
            if gbinfo.get("stereo_checked") is False:
                print(f"[模板资格] {sid} REWRITE: 模板 {gbinfo['primary_template']} 糖配体立体化学未核")
                _log_line(warn_log, "WARN",
                          f"{sid}||LIGAND_STEREO_UNCHECKED||{gbinfo['primary_template']} 立体化学未核")

        # 参考序列：VP8*/VP4 优先用基因型模板自身序列（与建模模板一致），否则用 manual/auto 配置
        sample_ref_fasta = custom_ref_fasta
        if gbinfo and core_key == "VP8*" and expected_template:
            _ref = os.path.join(cfg["ref_fasta_dir"], f"VP8_ref_{expected_template}.fasta")
            if os.path.exists(_ref):
                sample_ref_fasta = _ref

        try:
            sample = seq_proc.process_sample(
                sample, cfg["domains"], cfg["ref_fasta_dir"],
                func_sites.get(core_key, {}).get("reported_functional", []),
                core_labels_full,
                mafft_bin=cfg["tools"].get("mafft"), custom_ref_fasta=sample_ref_fasta,
                muscle_bin=cfg["tools"].get("muscle"),
                reference_residues=reference_residues, site_full=site_full)
        except Exception as e:
            print(f"[跳过] {sid} 序列处理失败: {e}")
            _log_line(error_log, "ERROR", f"{sid}||SEQ 序列处理失败: {e}")
            continue

        sample["genotype_info"] = gbinfo
        sample["expected_template"] = expected_template
        sample["forbidden_hbga"] = forbidden_hbga

        # 结构建模 + 口袋 + 准入判定
        model_result = modeling.run_modeling(sample, cfg)
        core_res_local = _core_domain_local(core_labels_full, domain_start)
        if domain_start != sample.get("active_offset", 1):
            _log_line(warn_log, "WARN",
                      f"{sid} 编号偏移校验不一致：域配置 active_offset={sample.get('active_offset')} "
                      f"vs 基线 domain_start={domain_start}，已采用 domain_start")
        site_tag = f" {gbinfo['site_name']}" if gbinfo else ""
        if core_res_local:
            print(f"[编号] {sid} {core_key}{site_tag} 本地核心残基: {core_res_local}")
        if expected_template:
            print(f"[PROVENANCE] {sid} 结构来源={model_result.get('source')}，"
                  f"基因型预期模板={expected_template}（重建模/模板下载与重对接验证待办）")
        pocket_result = pocket.predict_pocket(model_result, sample, cfg, core_res_local)
        decision = decider.decide(sample, model_result, pocket_result, filter_rule, p_type_support,
                                  genotype_info=gbinfo)

        all_docks = {}
        fig_paths = {}
        report_path = ""

        if decision.get("run_glycan_docking"):
            site_name = gbinfo["site_name"] if gbinfo else None
            for g in cfg["glycan_list"]:
                key = f"{sid}||{g}"
                if cfg.get("resume") and summary.is_completed(completed, sid, g):
                    print(f"[跳过] {key} 已完成（断点续跑）")
                    continue
                # 特异性阴性对照：该基因型已知不结合此糖型 → 不执行对接，仅作对照
                if forbidden_hbga and _is_forbidden(g, forbidden_hbga):
                    dock = {"glycan_type": g, "status": "control_specificity_fail",
                            "pose_pdb": None, "binding_score": None,
                            "binding_score_type": None, "delta_score": None,
                            "pose_confidence": "CONTROL_SPECIFICITY_FAIL",
                            "fucose_contact": None,
                            "redock_rmsd": None, "redock_hbond_recovery": None,
                            "reason": f"{g} 型属 {site_name or '该位点'} 已知不结合糖型（特异性阴性对照），跳过对接"}
                    inter = []
                    all_docks[g] = (dock, inter)
                    fig_paths[g] = {"cartoon": viz.render_cartoon(sample, cfg)}
                    report_path = reporter.write_report(sample, decision, model_result,
                                                        pocket_result, {g: (dock, inter)}, fig_paths, cfg)
                    summary_rows.append(_make_summary_row(
                        sample, g, decision, model_result, pocket_result, dock, inter,
                        {}, report_path))
                    summary.mark_completed(cfg["output_root"], sid, g)
                    print(f"[对照] {key} 特异性阴性对照（跳过对接）")
                    continue
                try:
                    dock = glycan_dock.run_docking(
                        sample, model_result, pocket_result, g, cfg, core_res_local,
                        fucose_cutoff=filter_rule.get("fucose_contact_cutoff_A", 4.0))
                    inter = interaction.analyze(dock.get("pose_pdb") or model_result.get("pdb_path"),
                                                sample, cfg, core_res_local) if dock.get("status") == "ok" else []
                    all_docks[g] = (dock, inter)
                    fig_paths[g] = {
                        "cartoon": viz.render_cartoon(sample, cfg),
                        "binding_detail": viz.render_binding_detail(sample, g, inter, cfg),
                    }
                    report_path = reporter.write_report(sample, decision, model_result,
                                                        pocket_result, {g: (dock, inter)}, fig_paths, cfg)
                    summary_rows.append(_make_summary_row(
                        sample, g, decision, model_result, pocket_result, dock, inter,
                        fig_paths[g].get("binding_detail", {}), report_path))
                    summary.mark_completed(cfg["output_root"], sid, g)
                    print(f"[完成] {key} pose={dock.get('pose_confidence')} "
                          f"证据={reporter.final_evidence(decision, model_result, pocket_result, dock)}")
                except Exception as e:
                    print(f"[隔离] {key} 失败: {e}")
                    _log_line(error_log, "ERROR", f"{key} 失败: {e}")

            # —— 可发表级组合图 + 解读（程序固定：每个糖结合样本自动生成）——
            if all_docks and cfg.get("render", {}).get("publication_figure", True):
                model_pdb = model_result.get("pdb_path") or os.path.join(
                    cfg["output_root"], sid, "02_model", "modeller_model.pdb")
                try:
                    pub = pub_figure.render_publication(
                        sample, cfg, all_docks, core_res_local, model_pdb,
                        sample.get("mutations", []), sample.get("active_offset", 1))
                    if pub:
                        report_path = reporter.append_publication(report_path, sample, pub, cfg)
                        print(f"[发表级] {sid} 组合图+解读已生成: {pub['combined']}")
                except Exception as e:
                    print(f"[发表级] {sid} 失败: {e}")
                    _log_line(error_log, "ERROR", f"{sid} 发表级图失败: {e}")
        else:
            # 拒绝 / VP5* 旁路：仅出结构基础分析图 + 报告
            fig_paths["cartoon"] = viz.render_cartoon(sample, cfg)
            report_path = reporter.write_report(sample, decision, model_result,
                                                pocket_result, {}, fig_paths, cfg)
            summary_rows.append(_make_summary_row(
                sample, "NA", decision, model_result, pocket_result, None, [],
                fig_paths.get("cartoon", {}), report_path))
            print(f"[旁路/拒绝] {sid}: {decision['reason']}")

    if summary_rows:
        p = summary.write_summary(summary_rows, cfg["output_root"])
        print(f"\n[主控] 汇总表已生成: {p}")
    print("[主控] 完成")
    return summary_rows


def _dry_run(samples, cfg, p_type_support=None, baseline=None):
    """预检模式：只生成任务清单，不跑建模/对接/渲染。"""
    print("\n===== DRY RUN 任务清单 =====")
    for s in samples:
        pt = s["protein_type"]
        if pt == "VP5*":
            print(f"{s['sample_id']} [{pt}] -> VP5* 旁路（无糖对接）")
        elif pt in ("VP4", "VP8*", "VP1"):
            extra = (f"糖对接 {cfg['glycan_list']}" if pt in ("VP8*", "VP1")
                     else "VP4 切割后取 VP8*")
            line = f"{s['sample_id']} [{pt}] -> 结构建模+口袋+准入判定（{extra}）"
            if pt in ("VP4", "VP8*"):
                gb = _resolve_genotype_info(s, baseline)
                if gb:
                    line += f" | 位点={gb['site_name']} 模板={','.join(gb['templates'])}"
                else:
                    st = seq_proc.p_type_status(seq_proc.extract_p_type(s.get("genotype", "")),
                                                p_type_support)
                    line += f" | [P型拦截] {st['warning']}"
            print(line)
    print("===== 清单结束 =====")


def main():
    ap = argparse.ArgumentParser(description="HBGA 糖结合监测分析管线")
    ap.add_argument("--config", default=str(CONFIG_DIR / "config.yaml"))
    ap.add_argument("--csv", default="")
    ap.add_argument("--fasta", default="")
    args = ap.parse_args()
    run(args.config, input_csv=args.csv or None, input_fasta=args.fasta or None)


if __name__ == "__main__":
    main()
