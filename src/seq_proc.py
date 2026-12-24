# -*- coding: utf-8 -*-
"""seq_proc.py —— 序列读取、清洗、结构域切割、变异位点注释。

职责单一：只处理序列文本，不涉及建模 / 对接 / 绘图。
输入：监测 CSV（优先）或手动 FASTA；输出标准化样本 dict。
"""
import os, re, subprocess
from pathlib import Path
from common import (STD_AA, STOP_CODONS_AA, GLYCAN_ELIGIBLE, BYPASS_TYPE,
                    PROTEIN_TYPES, load_json)

# ---------------- 输入读取 ----------------


def read_input(csv_path="", fasta_path=""):
    """读取输入（CSV 优先，否则 FASTA），返回样本 dict 列表。

    每个样本 dict: {sample_id, protein_type, genotype, seq, source}
    """
    csv_path = str(csv_path or "").strip()
    fasta_path = str(fasta_path or "").strip()
    if csv_path and os.path.exists(csv_path):
        return _read_csv(csv_path)
    if fasta_path and os.path.exists(fasta_path):
        return _read_fasta(fasta_path)
    raise FileNotFoundError(f"未找到输入文件：CSV={csv_path!r} 或 FASTA={fasta_path!r}")


def _read_csv(path):
    """读取监测 CSV：表头 sample_id,protein_type,genotype,seq。"""
    import pandas as pd
    df = pd.read_csv(path, keep_default_na=False, dtype=str)
    need = {"sample_id", "protein_type", "genotype", "seq"}
    missing = need - set(df.columns)
    if missing:
        raise ValueError(f"CSV 缺少必需列：{sorted(missing)}")
    samples = []
    for _, r in df.iterrows():
        samples.append({
            "sample_id": str(r["sample_id"]).strip(),
            "protein_type": str(r["protein_type"]).strip(),
            "genotype": str(r["genotype"]).strip(),
            "seq": str(r["seq"]).strip(),
            "source": os.path.abspath(path),
        })
    return samples


def _read_fasta(path):
    """读取手动 FASTA：header 格式 >sample_id|protein_type|genotype。"""
    from Bio import SeqIO
    samples = []
    for rec in SeqIO.parse(path, "fasta"):
        parts = rec.id.split("|")
        if len(parts) < 3:
            raise ValueError(f"FASTA header 格式错误（应为 >sample_id|protein_type|genotype）：{rec.id}")
        samples.append({
            "sample_id": parts[0].strip(),
            "protein_type": parts[1].strip(),
            "genotype": parts[2].strip(),
            "seq": str(rec.seq).strip(),
            "source": os.path.abspath(path),
        })
    return samples


# ---------------- P 型解析与糖结合谱系 ----------------


def extract_p_type(genotype):
    """从基因型字符串提取轮状病毒 P 型，如 "G9P[6]" -> "P[6]"；无则返回 None。

    兼容 "G9P[6]"（连写）、"G9-P[6]"、单独 "P[6]" 等形式。
    """
    m = re.search(r"P\s*\[(\d+)\]", str(genotype or ""))
    return f"P[{m.group(1)}]" if m else None


def p_type_status(p_type, support):
    """返回 P 型糖结合谱系状态：{calibrated, hbga_binding, sugar_class, warning}。

    仅 P[8] 已校准（有 6K2O 实测核心残基）；其余 P 型一律拦截 HBGA 对接，
    避免用 P[8] 核心残基对非 P[8] 序列做误导性对接分析。
    """
    support = support or {}
    if not p_type:
        return {"calibrated": False, "hbga_binding": None, "sugar_class": "未知",
                "warning": "基因型缺少 P 型信息，无法判断糖结合谱系，默认拦截 HBGA 对接"}
    entry = support.get(p_type)
    if entry is None:
        return {"calibrated": False, "hbga_binding": None, "sugar_class": "未知",
                "warning": f"{p_type} 未在 P 型支持表登记，默认拦截 HBGA 对接（避免用 P[8] 核心残基误导分析）"}
    if entry.get("calibrated"):
        return {"calibrated": True, "hbga_binding": True,
                "sugar_class": entry.get("sugar_class", ""), "warning": None}
    if entry.get("hbga_binding"):
        return {"calibrated": False, "hbga_binding": True,
                "sugar_class": entry.get("sugar_class", ""),
                "warning": f"{p_type} 结合 {entry.get('sugar_class', 'HBGA')}，但核心残基未针对本型校准，跳过 HBGA 对接"}
    return {"calibrated": False, "hbga_binding": False,
            "sugar_class": entry.get("sugar_class", ""),
            "warning": f"{p_type} 结合 {entry.get('sugar_class', '糖')}（非 HBGA），HBGA 糖库不适用，跳过对接"}


# ---------------- 序列清洗 ----------------


def clean_seq(seq):
    """清洗氨基酸序列：过滤非标准氨基酸、内部终止密码子。

    返回 (clean_seq, errors)。errors 非空表示清洗失败，应写入 error.log 并跳过。
    """
    seq = (seq or "").upper().replace(" ", "").replace("\n", "").replace("\r", "")
    errors = []
    if not seq:
        return "", ["空序列"]
    if not re.fullmatch(r"[A-Z]+", seq):
        # 记录非字母字符
        errors.append(f"含非字母字符: {set(re.findall(r'[^A-Z]', seq))}")
        seq = re.sub(r"[^A-Z]", "", seq)
    if not seq:
        return "", errors
    if set(seq) & STOP_CODONS_AA:
        errors.append(f"含内部终止/异常残基: {set(seq) & STOP_CODONS_AA}")
    if set(seq) - STD_AA:
        errors.append(f"含非标准氨基酸: {set(seq) - STD_AA}")
    return seq, errors


# ---------------- 结构域切割 ----------------


def _slice(seq, start1, end1):
    """1-based 含端点坐标 -> Python 切片；end1<0 表示到末尾。"""
    s = int(start1) - 1
    e = len(seq) if int(end1) < 0 else int(end1)
    return seq[s:e]


def cut_domain(protein_type, seq, domains_cfg):
    """按配置切割结构域。

    返回 dict: {segments: {名称: 序列}, offsets: {名称: 原始起始残基号(1-based)}}
    - VP4 -> VP8_star(aa26-231) + VP5_star(aa232-end)
    - VP1 -> S_domain(aa1-219) + P_domain(aa220-530)
    - VP8*/VP5* 直接透传，不切割
    """
    domains_cfg = domains_cfg or {}
    if protein_type == "VP4":
        cfg = domains_cfg.get("VP4", {})
        vs = cfg.get("VP8_star", [26, 231])
        v5 = cfg.get("VP5_star", [232, -1])
        seg = {
            "VP8_star": _slice(seq, vs[0], vs[1]),
            "VP5_star": _slice(seq, v5[0], v5[1]),
        }
        off = {"VP8_star": vs[0], "VP5_star": v5[0]}
        return {"segments": seg, "offsets": off}
    if protein_type == "VP1":
        cfg = domains_cfg.get("VP1", {})
        sd = cfg.get("S_domain", [1, 219])
        pd = cfg.get("P_domain", [220, 530])
        seg = {
            "S_domain": _slice(seq, sd[0], sd[1]),
            "P_domain": _slice(seq, pd[0], pd[1]),
        }
        off = {"S_domain": sd[0], "P_domain": pd[0]}
        return {"segments": seg, "offsets": off}
    # 已是单个结构域，直接透传；但保留全长蛋白起始残基号，
    # 使核心残基/变异位点按全长编号（VP8*=VP4 aa26，VP5*=VP4 aa232）。
    if protein_type == "VP8*":
        vs = (domains_cfg or {}).get("VP4", {}).get("VP8_star", [26, 231])
        return {"segments": {protein_type: seq}, "offsets": {protein_type: vs[0]}}
    if protein_type == "VP5*":
        v5 = (domains_cfg or {}).get("VP4", {}).get("VP5_star", [232, -1])
        return {"segments": {protein_type: seq}, "offsets": {protein_type: v5[0]}}
    return {"segments": {protein_type: seq}, "offsets": {protein_type: 1}}


def active_domain(protein_type, segments):
    """返回参与糖分析的候选结构域序列名。

    - VP8*/VP5*：使用透传段；VP4：用 VP8_star；VP1：用 P_domain。
    """
    if protein_type == "VP4":
        return "VP8_star"
    if protein_type == "VP1":
        return "P_domain"
    return protein_type


# ---------------- 变异注释 ----------------


def load_reference(ref_fasta_dir, protein_type, custom_ref_fasta=""):
    """加载参考序列。返回 str 或 None。

    - manual 模式（custom_ref_fasta 非空）：直接读该文件第一条序列；
    - auto 模式：从 ref_fasta 目录按蛋白类型关键字匹配文件。
    """
    from Bio import SeqIO
    if custom_ref_fasta and os.path.exists(custom_ref_fasta):
        rec = next(SeqIO.parse(custom_ref_fasta, "fasta"), None)
        return str(rec.seq) if rec else None
    ref_fasta_dir = Path(ref_fasta_dir)
    if not ref_fasta_dir.exists():
        return None
    # 文件名含蛋白类型关键字
    key = {"VP4": "VP4", "VP8*": "VP8", "VP5*": "VP5", "VP1": "VP1"}.get(protein_type, protein_type)
    from Bio import SeqIO
    import itertools
    for f in itertools.chain(ref_fasta_dir.glob("*.fasta"), ref_fasta_dir.glob("*.fa")):
        if key.upper() in f.name.upper():
            rec = next(SeqIO.parse(str(f), "fasta"), None)
            if rec:
                return str(rec.seq)
    return None


def _align_pair(q, r, mafft_bin="", muscle_bin=""):
    """双序列比对：MAFFT → MUSCLE → Biopython PairwiseAligner → 位置对齐。

    返回 (q_aln, r_aln)（含 gap 的等长字符串）。
    """
    import shutil
    from tempfile import NamedTemporaryFile

    # 1) MAFFT
    mafft_bin = mafft_bin and (mafft_bin if os.path.exists(mafft_bin) else shutil.which(mafft_bin))
    if mafft_bin:
        try:
            with NamedTemporaryFile("w", suffix=".fa", delete=False) as fq, \
                 NamedTemporaryFile("w", suffix=".fa", delete=False) as fr:
                fq.write(f">q\n{q}\n"); fq.flush()
                fr.write(f">r\n{r}\n"); fr.flush()
            p = subprocess.run([mafft_bin, "--quiet", fq.name, fr.name],
                               capture_output=True, text=True, errors="ignore")
            if p.returncode == 0:
                from Bio import SeqIO
                from io import StringIO
                aln = list(SeqIO.parse(StringIO(p.stdout), "fasta"))
                if len(aln) == 2:
                    return str(aln[0].seq), str(aln[1].seq)
        except Exception:
            pass

    # 2) MUSCLE（项目内 muscle.exe 或 PATH，作 MAFFT 的开源替代）
    muscle_bin = muscle_bin and (muscle_bin if os.path.exists(muscle_bin) else shutil.which(muscle_bin))
    if muscle_bin:
        try:
            with NamedTemporaryFile("w", suffix=".fa", delete=False) as fin:
                fin.write(f">q\n{q}\n>r\n{r}\n"); fin.flush()
                inpath = fin.name
            outpath = inpath + ".aln"
            p = subprocess.run([muscle_bin, "-align", inpath, "-output", outpath],
                               capture_output=True, text=True, errors="ignore")
            if p.returncode != 0:  # 兼容旧版 muscle -in/-out 语法
                p = subprocess.run([muscle_bin, "-in", inpath, "-out", outpath],
                                   capture_output=True, text=True, errors="ignore")
            if p.returncode == 0 and os.path.exists(outpath):
                from Bio import SeqIO
                aln = list(SeqIO.parse(outpath, "fasta"))
                if len(aln) == 2:
                    return str(aln[0].seq), str(aln[1].seq)
        except Exception:
            pass

    # 3) Biopython 全局比对（纯 Python，无外部依赖）
    try:
        from Bio import Align
        aligner = Align.PairwiseAligner()
        aligner.mode = "global"
        alns = aligner.align(q, r)
        if alns:
            a = alns[0]
            return str(a[0]), str(a[1])
    except Exception:
        pass

    # 4) 位置对齐回退
    n = max(len(q), len(r))
    return q.ljust(n, "-"), r.ljust(n, "-")


def annotate_mutations(seq, ref_seq, protein_type, ref_offset=1,
                       core_res=None, functional_sites=None, mafft_bin="", muscle_bin="",
                       reference_residues=None, site_full=None):
    """比对参考序列，输出突变位点列表并标记功能/口袋归属。

    返回 list[dict]：{pos(原始1-based), ref_aa, alt_aa, in_core, label_inconsistent,
                    is_reported_functional}
    - in_core：位置落在基因型位点残基集合内，且参考残基与结构模板一致；
    - label_inconsistent：位置命中位点但参考残基与结构模板 reference_residues 不一致
      （突变注释参考株 与 结构模板不同源），此时不当作核心突变。
    """
    core_res = set(core_res or [])
    functional_sites = set(functional_sites or [])
    reference_residues = reference_residues or {}
    site_full_set = {int(s) for s in (site_full or [])}
    if not ref_seq:
        return []
    q_aln, r_aln = _align_pair(seq, ref_seq, mafft_bin, muscle_bin)
    muts = []
    qpos = ref_offset
    for qa, ra in zip(q_aln, r_aln):
        if ra == "-":
            # 参考缺口，不推进参考坐标但推进 query 原始坐标
            if qa != "-":
                qpos += 1
            continue
        if qa != "-" and qa != ra:
            label = f"{ra}{qpos}{qa}"
            in_site = qpos in site_full_set
            # 参考残基一致性校验：结构模板 reference_residues vs 突变注释参考株 ref_aa
            expected = reference_residues.get(str(qpos))
            label_inconsistent = bool(in_site and expected is not None and expected != ra)
            if site_full_set:
                in_core = in_site and not label_inconsistent
            else:
                in_core = (label in core_res or _pos_in(qpos, core_res)) and not label_inconsistent
            muts.append({
                "pos": qpos,
                "ref_aa": ra,
                "alt_aa": qa,
                "label": label,
                "in_core": in_core,
                "label_inconsistent": label_inconsistent,
                "is_reported_functional": label in functional_sites or _pos_in(qpos, functional_sites),
            })
        if qa != "-":
            qpos += 1
    return muts


def _pos_in(pos, labels):
    """判断位置是否命中 label 集合（label 形如 R108 / W375）。"""
    for lab in labels:
        m = re.match(r"[A-Z](\d+)", lab)
        if m and int(m.group(1)) == pos:
            return True
    return False


# ---------------- 样本标准化（供 main 使用） ----------------


def process_sample(sample, domains_cfg, ref_fasta_dir, functional_sites,
                   core_res, mafft_bin="", custom_ref_fasta="", muscle_bin="",
                   reference_residues=None, site_full=None):
    """对单样本执行：清洗 -> 域切割 -> 变异注释。

    返回标准化样本 dict；清洗失败抛 ValueError（由 main 捕获写 error.log）。
    reference_residues / site_full 为基因型权威基线（用于突变标签一致性校验），
    未提供时退化为仅按 core_res 标签判定 in_core。
    """
    seq, errors = clean_seq(sample["seq"])
    if errors:
        raise ValueError(f"序列清洗失败: {'; '.join(errors)}")
    pt = sample["protein_type"]
    if pt not in PROTEIN_TYPES:
        raise ValueError(f"未知 protein_type: {pt!r}")

    cut = cut_domain(pt, seq, domains_cfg)
    act = active_domain(pt, cut["segments"])
    act_seq = cut["segments"].get(act, "")
    off = cut["offsets"].get(act, 1)

    ref_seq = load_reference(ref_fasta_dir, pt, custom_ref_fasta)
    muts = annotate_mutations(act_seq, ref_seq, pt, ref_offset=off,
                              core_res=core_res, functional_sites=functional_sites,
                              mafft_bin=mafft_bin, muscle_bin=muscle_bin,
                              reference_residues=reference_residues, site_full=site_full)

    sample["seq_clean"] = seq
    sample["segments"] = cut["segments"]
    sample["active_domain"] = act
    sample["active_seq"] = act_seq
    sample["active_offset"] = off
    sample["mutations"] = muts
    sample["is_bypass"] = (pt == BYPASS_TYPE)
    sample["is_glycan_eligible"] = (act in GLYCAN_ELIGIBLE) or (pt in GLYCAN_ELIGIBLE)
    sample["n_mut"] = len(muts)
    sample["mut_in_core"] = sum(1 for m in muts if m["in_core"])
    sample["mut_is_reported"] = sum(1 for m in muts if m["is_reported_functional"])
    sample["p_type"] = extract_p_type(sample.get("genotype", ""))
    return sample
