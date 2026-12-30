# 表位熵分析模块（tools/entropy）

对应《糖结合与受体轴研究整合总册》补章 H。把「变异度」从定性描述升级为可复算数值，
**只作客观指标**，不作抗原性/因果结论。

## 数据不进仓库

本目录只放代码。输入数据（`master.json`、`按型别关键位点表.xlsx`、`全病原_重定型明细.xlsx`、
`refs/*.fasta`、`norovirus_VP1_analysable.csv`、`norovirus_VP1_screen.csv`）均**不入库**，
运行时用环境变量指向本地数据目录：

```powershell
$env:ENTROPY_DATA_DIR = "D:\path\to\seq_analysis"   # 内含 master.json 与 refs/
$env:ENTROPY_VP7_REF  = "$env:ENTROPY_DATA_DIR\refs\L1621_VP7.faa"   # 可选，缺省同路径
python tools\entropy\epitope_entropy.py
```

未设 `ENTROPY_DATA_DIR` 时，脚本按自身目录解析（即把脚本和数据放同一目录的本地用法）。

## 公开序列自测（不碰临床数据）

仓库自带 `config/ref/ref_fasta/` 的公开参考（VP7 G1/G3/G8/G9、VP1 GI/GII 型、VP8* 晶体株），
可直接跑通全链路自检，**不需要也不读取任何本地临床序列**：

```powershell
cd HBGA_pipeline           # 必须在仓库根目录
python tools\entropy\epitope_entropy.py --selftest
```

自测做四件事，任一失败即返回非零：

1. 把 4 条公开 VP7 aa 参考映射到 G3 坐标系（检查比对落位，输出各型一致率 0.80–0.86）；
2. 逐列算熵并过列闸门（N=4 时闸门降为 min(40,N)=4、覆盖 ≥0.6，326 列全通过）；
3. 0.95 单链接聚类分层（G3 与 G8 派生序列必须落进不同簇，簇大小 3 / 2）；
4. 置换检验（观测差 +0.095、p≈0.01，验证检验本身可运行）。

产物写在 `tests/entropy_test_out/`（`selftest_site_entropy.csv`、`selftest_summary.csv`、
`selftest_log.txt`），已列入 `.gitignore`，不入库。自测**只证明代码链路可用，不产出任何生物学结论**。

CI 侧同名自测：`.github/workflows/entropy-selftest.yml`（只跑 `--selftest`、**不接任何私有数据 secret**），
在 push/PR 改动 `tools/entropy/**` 或 `config/ref/ref_fasta/**` 时触发，也可手动 dispatch。
它先过一道「数据保密闸门」（仓库内出现 `master.json`、位点表 xlsx、私有 CSV 即失败），
再用 `tools/entropy/selftest_assert.py` 断言四条闸门（型别数≥2、有列通过、聚类≥2 簇、置换 p<0.05），
最后上传 `entropy-selftest-out` 产物（保留 7 天）。

未设 `ENTROPY_DATA_DIR` 且无 `master.json` 时直接运行正式分析，会打印缺数据的提示并退出（exit 2），
不再抛 `FileNotFoundError`。

## 口径（详见 config/analysis/entropy_v1.yaml）

- 熵：逐列 Shannon `H = -Σ p_i log2 p_i`，20 种标准 aa，gap/X 不计入分母。
- 闸门：层 N ≥ 30；列 N ≥ min(40, 层N)；列覆盖 ≥ 60%；不满足标「仅描述性」。
- 亚系：0.95 单链接聚类，双簇即强制拆层（G3 由此拆为 G3-L1/G3-L2）。
- 对照：位点集 vs 同蛋白其余残基；均值差 + 标签置换检验（默认 5000 次）。

## 脚本分工

| 脚本 | 层 | 要点 |
|---|---|---|
| `epitope_entropy.py` | P0 轮状 VP7 / 诺如 VP1 | 翻译 + 局部比对落位；0.95 拆层；置换检验 |
| `entropy_layers.py` | P1 VP4 VP8* / 诺如诊断扩增子 | 四类标签合并；GII/GI 分层；年度分层 |
| `entropy_noro_genome.py` | P2 诺如全基因组 | ORF1 与 VP1 阅读框不同，两块分别选最优框 |
| `entropy_rva_segments.py` | P2 轮状 11 节段 | 查询覆盖 ≥0.9 + 一致率 ≥0.85；半长二分拼接体切分（深度 ≤2） |
| `entropy_vp8_overlay.py` | P1 补充 | HBGA 位点投影到 VP4（本地编号 = 全长 − 63） |
| `entropy_sapastro.py` | 札如 / 星状 | 参考株 ORF 坐标取自 GenBank 注释；札如 VP1 = ORF1 多聚蛋白 C 端切割产物 |
| `figs_entropy_overview.py` | 出图 | 图 H-4 三面板总览 |

## 已知边界（不要重犯）

- 诺如诊断扩增子层 0.31 量级是**型间混合**，只作热点定位，不作型内定量。
- 轮状逐节段可信列宽度不同（NSP2/NSP3 覆盖 0.51–0.53），节段间仅描述性比较。
- ORF1 > VP1（p≈0.04）只在本单年队列成立，不作「非结构更易变」结论。
- 札如/星状重点区域层在本队列**不可行**（记录只覆盖 VP1 N 端 / 衣壳 N 端，目标区零列）。
