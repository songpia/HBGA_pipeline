# -*- coding: utf-8 -*-
"""summary.py —— 断点记录（completed.json）与全样本汇总表 summary.csv。"""
import os, json, csv
from pathlib import Path

SUMMARY_FIELDS = ["sample_id", "protein_type", "genotype", "p_type", "p_type_warning",
                  "glycan_type", "n_mut",
                  "mut_in_core_pocket", "mut_is_reported_functional", "molprobity_score",
                  "core_jaccard", "pass_glycan_analysis", "binding_score",
                  "binding_score_type", "delta_score", "key_interaction_res",
                  "evidence_level", "pose_confidence", "fig_path", "report_path"]


def completed_path(output_root):
    return os.path.join(output_root, "run_log", "completed.json")


def load_completed(output_root):
    """读取断点记录，返回 set（复合键 sample_id||glycan_type）。"""
    p = completed_path(output_root)
    if not os.path.exists(p):
        return set()
    try:
        with open(p, "r", encoding="utf-8") as f:
            return set(json.load(f))
    except Exception:
        return set()


def is_completed(completed, sample_id, glycan_type):
    """判断组合是否已完成（跳过）。"""
    return f"{sample_id}||{glycan_type}" in completed


def mark_completed(output_root, sample_id, glycan_type):
    """标记组合完成（断点续跑）。"""
    p = completed_path(output_root)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    done = load_completed(output_root)
    done.add(f"{sample_id}||{glycan_type}")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(sorted(done), f, ensure_ascii=False, indent=2)


def write_summary(rows, output_root):
    """写 summary.csv（一行对应一个 sample_id + glycan_type 组合）。"""
    p = os.path.join(output_root, "summary.csv")
    os.makedirs(output_root, exist_ok=True)
    with open(p, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=SUMMARY_FIELDS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in SUMMARY_FIELDS})
    return p
