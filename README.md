# HBGA 糖结合监测分析管线

轮状病毒 VP8* / 诺如病毒 VP1（P 结构域）与 HBGA 糖结合特征的自动化分析管线。
Python 主控 + 插件式模块，全部调用开源外部工具；支持监测 CSV 与手动 FASTA 两种输入。

## 目录结构

```
HBGA_pipeline/
├── main.py                     # 唯一主控入口（只做循环调度/参数读取/顶层异常捕获）
├── config/
│   ├── config.yaml             # 运行模式、插件开关、工具路径、绘图参数、HBGA 列表、参考株
│   ├── filter_rule.json        # 糖分析准入判定阈值
│   ├── glycan_lib/             # 离线预处理 HBGA PDB（A/B/H/LeY，GLYCAM06j，需提前准备）
│   ├── ref/
│   │   ├── ref_fasta/          # 参考蛋白序列（auto 模式按蛋白类型匹配）
│   │   ├── ref_pdb/            # 参考晶体结构
│   │   ├── core_binding_res.json   # 保守核心残基 + 接触阈值
│   │   └── functional_sites.json   # 文献报道 HBGA 功能位点
│   └── cxc_template/           # ChimeraX 渲染模板（占位符由 viz.py 填充）
├── src/                        # 各功能模块（职责单一）
├── input/                      # 输入 CSV / FASTA
├── output/                     # 结果（{sample_id}/ + run_log/ + summary.csv）
└── environment.yml
```

## 环境部署

```bash
conda env create -f environment.yml
conda activate hbga-pipeline
```

### 手动安装的外部工具（不可 pip/conda 自动安装）
| 工具 | 用途 | 说明 |
|---|---|---|
| ColabFold | 结构预测（screen） | 需 WSL2/Linux，建议 GPU；Windows 原生不支持 |
| Modeller | 同源建模（highres） | 学术许可 |
| MolProbity | 结构质控 | phenix.molprobity |
| CASTp3 | 口袋预测 | 命令行版 |
| Vina-Carb | 糖对接（screen） | Linux-only；GitHub Actions 复现与 CHI 证据检查见 `CI_VINA_CARB.md` |
| HADDOCK 2.4 | 对接（highres） | 自动加载保守残基约束 |
| PLIP | 相互作用识别 | 氢键/疏水/CH-π |
| ChimeraX | headless 渲染 | 商业授权；缺失时回退 Matplotlib 示意图 |
| AmberTools | MM-GBSA 插件 | 默认关闭 |

所有工具路径在 `config/config.yaml` 的 `tools:` 段配置，**禁止硬编码**；留空则启动时自动探测 PATH，
不可用时对应功能回退或跳过（样本进失败清单，不中断批量）。

## 输入格式（二选一，程序自动识别）

**1. 监测 CSV（优先）**，表头固定：
```csv
sample_id,protein_type,genotype,seq
TEST_RV_VP4,VP4,G1P[8],MASLIYRQLLT...
TEST_RV_VP8,VP8*,G9P[8],TDQWVFLNGE...
TEST_NOV_VP1,VP1,GII.4,DPAMENFGSV...
TEST_RV_VP5,VP5*,G3P[8],MTDGDVLTA...
```

**2. 手动 FASTA**，header 格式：
```
>sample_id|protein_type|genotype
SEQ...
```

### protein_type 枚举与域切割规则
- `VP4`：自动按参考坐标切割 → `VP8*(aa26-231)`（进糖分析候选池）+ `VP5*(aa232-end)`（旁路）
- `VP8*`：直接进糖分析候选池
- `VP1`：自动截取 P 结构域（aa220-530，GII.4 编号）；S 域保留在 PDB、对接限定 P2 口袋
- `VP5*`：**固定旁路**，直接判定拒绝糖对接，走 VP5* 专属结构分析分支（模型质控、突变注释、pLDDT 分布、表面静电、与 VP5* 参考晶体叠合）

## 运行命令

```bash
# 批量（screen）模式，全量流程
python main.py --config config/config.yaml --csv input/sample_monitor.csv

# 手动 FASTA
python main.py --config config/config.yaml --fasta input/sample.fasta

# 预检模式（只生成任务清单，不跑建模/对接/渲染）
# 将 config.yaml 中 dry_run 设为 true
```

## 输出说明

```
output/
├── {sample_id}/
│   ├── 01_seq/                  # 清洗后序列
│   ├── 02_model/                # 结构（PDB）+ 质控
│   ├── 03_pocket/               # 口袋预测
│   ├── 04_glycan_dock/          # 对接（A/B/H/LeY-HBGA 子目录）
│   ├── 05_figure/               # 图（SVG+PNG）
│   └── report.md                # 单样本报告
├── run_log/                     # completed.json / info.log / warn.log / error.log
└── summary.csv                  # 批次汇总宽表
```

## 核心规则

1. **准入闸门（算力截断）**：只有模型质控 + 口袋评估全部达标（`decider.py` 判定通过）的
   VP8*/VP1 才启动 HBGA 糖对接；不达标直接终止糖分支并输出质控与原因。
2. **VP5* 固定旁路**：不调用任何糖、对接、PLIP 代码。
3. **pose 二次过滤（硬性）**：岩藻糖残基与核心保守残基重原子距离 ≤4.0Å 才算有效接触，
   否则标记 `LOW_CONFIDENCE_POSE`，证据等级强制降级 C。
4. **证据等级自动赋值**：A（MolProbity≤2.0 且 core_jaccard≥0.7 且命中有效接触）、
   B（2.0~2.5 且 ≥0.6 且命中）、C（临界达标或 LOW_CONFIDENCE_POSE）、NA（未进入糖分支）。
5. **断点续跑**：`completed.json` 的 key 为复合键 `sample_id||glycan_type`。
6. **异常隔离**：try-catch 下沉到【单样本-单 HBGA】子任务；单糖失败不影响同样本其余 HBGA。

## 参考蛋白序列选择模式

`config/config.yaml` 的 `reference.mode`：
- `auto`（默认，固定监测模式）：按蛋白类型自动匹配 `config/ref/ref_fasta/` 下的参考序列；
- `manual`（自定义比对模式）：手动指定 `reference.custom_ref_fasta` 指向的参考 FASTA，
  用于个案深度解析。

## 表位熵分析（tools/entropy）

把「变异度」升级为可复算数值的模块（逐列 Shannon 熵 + 位点集对照 + 置换检验），对应总册补章 H。
代码在 tools/entropy/，口径参数在 config/analysis/entropy_v1.yaml；输入数据不入库，
运行时用 ENTROPY_DATA_DIR 指向本地数据目录（详见 tools/entropy/README.md）。
