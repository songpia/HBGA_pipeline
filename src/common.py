# -*- coding: utf-8 -*-
"""共享常量与工具：局限性声明、证据等级标签、警告句式、配色等。

按开发约束要求，输出文本 / 报告警告句式统一封装为常量，禁止散落字面量。
"""
import os, json, shutil, importlib.util
from pathlib import Path

# ---------------- 强制局限性声明（报告固定段落，禁止删除） ----------------
LIMITATION_TEXT = (
    "> 本HBGA结合分析为计算机分子模拟预测结果，仅提供结构机制假说；"
    "Vina-Carb打分仅用于同条件pose初筛，不适合直接定量比较不同毒株、不同HBGA亲和力高低；"
    "不能单独作为流行病学因果证据，尚需体外HBGA结合实验、肠道类器官中和实验验证。"
)

# ---------------- 证据等级标签 ----------------
EVIDENCE_LEVELS = {
    "A": "IN-SILICO_A",
    "B": "IN-SILICO_B",
    "C": "IN-SILICO_C",
    "NA": "IN-SILICO_NA",
}
EVIDENCE_DESC = {
    "A": "MolProbity≤2.0 且 core_jaccard≥0.7 且 pose 命中保守岩藻糖有效接触",
    "B": "MolProbity 2.0~2.5 且 core_jaccard≥0.6 且 pose 命中保守岩藻糖有效接触",
    "C": "刚好达到准入阈值，或 pose LOW_CONFIDENCE_POSE",
    "NA": "未进入糖分析分支",
}

# ---------------- 警告 / 提示句式 ----------------
WARN_GLYCAN_MD5 = "[警告] HBGA 糖文件 MD5 校验失败: {glycan}"
WARN_TOOL_MISSING = "[警告] 未找到外部工具: {tool}（路径 {path}），对应功能将回退或跳过"
WARN_LOW_CONFIDENCE_POSE = "[警告] {sample}||{glycan} pose 未满足岩藻糖-核心残基 ≤4.0Å 有效接触，标记 LOW_CONFIDENCE_POSE"
REJECT_VP5 = "VP5*为膜穿透结构域，无HBGA结合活性，跳过糖对接"

# ---------------- 蛋白类型枚举 ----------------
PROTEIN_TYPES = ("VP4", "VP8*", "VP5*", "VP1")
# 进入糖分析候选池的类型
GLYCAN_ELIGIBLE = ("VP8*", "VP1")
# 固定旁路类型
BYPASS_TYPE = "VP5*"

# ---------------- 标准氨基酸 / 终止密码子 ----------------
STD_AA = set("ACDEFGHIKLMNPQRSTVWY")
STOP_CODONS_AA = {"*", "X", "Z", "B", "J", "O", "U"}

# ---------------- 配色 ----------------
PROTEIN_COLOR = "#7f9fbf"      # 蛋白卡通主色
GLYCAN_COLOR = "#e0a030"       # HBGA 糖 stick 色
CORE_COLOR = "#c00000"         # 保守核心残基色
MUT_COLOR = "#e84d0e"          # 突变位点着色
POCKET_COLOR = "#4e8fc0"       # 口袋区域色

# ---------------- 项目根与路径辅助 ----------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = PROJECT_ROOT / "config"


def bin_available(spec):
    """返回可调用的外部工具路径/名称；不存在则返回 None。

    spec 可为空串 / 绝对路径 / PATH 中的命令名。
    """
    if not spec:
        return None
    s = str(spec).strip()
    if os.path.exists(s) or shutil.which(s):
        return s
    return None


def module_available(name):
    """检测 Python 模块是否可导入（用于开源替代包的运行时探测）。"""
    try:
        return importlib.util.find_spec(name) is not None
    except Exception:
        return False


def load_json(path, default=None):
    """读取 JSON 文件，缺省返回 default。"""
    path = Path(path)
    if not path.exists():
        return default
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def ensure_dir(p):
    """确保目录存在。"""
    Path(p).mkdir(parents=True, exist_ok=True)
    return Path(p)


def rel(p):
    """转 Path。"""
    return Path(p)
