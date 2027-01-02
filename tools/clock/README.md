# 分子钟与群体时钟模块（tools/clock）：M10-clock / M11-popclock

对应《2025—2026 年病毒性腹泻监测数据分析报告》第十章（六）与附录 C。
本模块把「分子钟算不算得出来」变成**可复算、可门控、可追溯**的流水线：
**先判能不能用，再谈数值**。任何一档判定都不允许绕过门控直接进报告。

## 为什么要有门控

本期实测：同一批对齐序列、同一棵邻接法树、同一套年度中点日期，
自建 root-to-tip 给 3.5—5.1×10⁻³、成对回归给 6.0×10⁻⁴、TreeTime 给 6.8×10⁻⁵，
彼此相差 5—75 倍。这不是「哪个工具更好」的问题，是输入信息量不足时
**任何单一实现都能给一个自洽但错误的数**。所以模块的核心产物不是速率，
而是 `tier`（四档落位）与阻断项清单。

## 四档判定（`clock_gate.decide`，顺序即优先级）

| 档 | 触发条件 | 允许写进报告的话 |
|---|---|---|
| `not_applicable` | n < 30 | 不进入分析 |
| `insufficient` | 前置条件有硬阻断 / 无正斜率解 / 自身漂移超限 / 严格—松弛相差超限 | 「本期不估计速率与 tMRCA」＋阻断项 |
| `magnitude_only` | 未装 TreeTime / 两实现相差 >3× / R² 过低 / 置换不显著 / tMRCA 区间过宽 | 只写 10⁻³ 量级与相对关系 |
| `reportable` | 两实现一致＋自身收敛＋前置条件全过 | 点估计＋区间 |

**自建 root-to-tip 结构上不可能单独支撑 `reportable`**：它的回归把同一年内的
群体多态当成时间深度，斜率系统性偏大，必须有外部实现在 3 倍内互证。

## 前置条件（`readiness`，四条硬条件按优先级）

1. `date_precision` 采样日期需逐日或逐月——仅年度（year+0.5）＝阻断
2. `year_coverage` 年轴不得缺年——缺年＝阻断
3. `ml_topology` 需 ML 树（IQ-TREE/FastTree/RAxML）——邻接法＝阻断
4. `jc_correction` p 距离需 JC 校正——未校正＝阻断

`taxon_linkage`（序列号能否回连个案库）只记告警，不阻断。

## 数据不进仓库

仓库 public，临床序列与分型明细一律不入库。用环境变量指向本地数据：

```powershell
$env:CLOCK_DATA_DIR      = "D:\path\to\typing_csv"      # 分型明细 CSV 所在目录
$env:CLOCK_TREETIME_LIB  = "D:\path\to\pylibs"          # 可选：--target 方式装的 treetime
# fasta 与 csv 分处两个目录时，用 --fasta-dir 单独指定 fasta 目录
python tools\clock\run_clock.py --data-dir $env:CLOCK_DATA_DIR --fasta-dir "D:\...\02_FASTA"
```

## 用法

```powershell
# 全量：跑 config 里 enabled 的片段
python tools\clock\run_clock.py

# 指定片段与产物目录
python tools\clock\run_clock.py --fragments VP4_P8,VP7_G8 --repeats 3 --out output\clock\r1

# 复核已有报告（只重跑判定，不重算）
python tools\clock\run_clock.py --recheck output\clock\r1\report.json

# 公开/合成数据自测（不碰临床数据）
python tools\clock\run_clock.py --selftest
python tools\clock\selftest_treetime.py
```

产物：`report.json`（每片段体检＋TreeTime＋readiness＋tier＋标准话术）、
`ledger.csv`（追加式台账，一片段一行，可做多期对比）、`treetime/<id>.{fasta,nwk}`。

退出码：0 正常；2 有片段判 `insufficient` 且带 `--fail-on-insufficient`；3 输入错误。

## 两个必须记住的 TreeTime 0.12 API 坑（都真踩过）

1. **松弛钟参数**是 `run(relaxed_clock={'slack':1.0,'coupling':0.5})`。
   旧写法 `run(relax=True, frac=0.5)` 会被 `**kwargs` 吞掉而**静默无效**——
   「松弛钟」那一列其实是严格钟又跑了一遍，看起来像「同输入漂移」。
   CLI 的 `--relax` 是 `nargs=2`（slack coupling），slack 越大约束越强，coupling=0 不相关。
2. `run()` 默认把内部异常打印后 **`sys.exit(2)`**。库调用必须传
   `raise_uncaught_exceptions=True`，否则一个片段失败会带走整个进程。

这两条已固化为 `selftest_treetime.py` 的断言（合成数据真值 4×10⁻³，要求恢复到 3 倍内、
tMRCA 落 1950—2020）。注意**不要在理想数据上断言「松弛≠严格」**：数据完全符合
严格钟时，松弛钟回落到严格钟是正确行为。

第三个坑（输入侧）：**氨基酸序列或已比对序列**（含大量 gap/N）会让 p 距离静默
变成常数。`clock_core.validate_nucleotide` 在入口拦截，ACGT 占比 <85% 直接报错。

## 脚本分工

| 脚本 | 职责 |
|---|---|
| `clock_core.py` | 对齐投影、p 距离、JC 校正、NJ、best-fitting root、置换、bootstrap、定根无关成对回归、newick 写出、核酸闸门 |
| `readiness.py` | 四条硬条件＋回连告警的 checklist |
| `treetime_runner.py` | M10：严格／松弛 × repeats，输出漂移比与严格—松弛比 |
| `clock_gate.py` | 四档判定与标准话术，避免各处手写不一致 |
| `popclock_gate.py` | M11：PyEvoMotion 触发门控（样本量、分箱、缺年），不跑模型 |
| `run_clock.py` | 统一入口、台账、`--recheck`、`--selftest` |
| `selftest_clock.py` | 已知速率恢复（成对回归 1.06× 真值）＋四档分支＋前置条件＋popclock |
| `selftest_treetime.py` | TreeTime 端到端＋两个 API 坑的回归测试 |

## 已知边界（不要重犯）

- 自建 root-to-tip 的 R² 在星状/噪声大的树上会掉到 0.05 量级且不可信——只作体检。
- 成对回归 R² 低（如 0.003）说明**同年内多态主导**，此时任何时钟模型都不可辨识，
  不是算法问题。
- TreeTime 在 5 年窗口上把根推到近千年前（tMRCA≈916）是**退化解**的典型形态，
  不是「祖先很古老」的生物学结论；判 `insufficient` 时这句话必须写清楚。
- `popclock` 默认关闭；单分组有效序列 <1000 或时间分箱每箱 <50 时不启用，
  它回答的是「群体速率是否偏离布朗运动」，不替代型别起源推断。

## 台账两处已修的口径（2026-01 v9 实跑暴露）

1. **命中即停不能丢台账列。** `decide()` 是「命中即停」，早前 readiness 阻断、
   样本量不足等分支直接 return，`numbers` 里只有 `n`——结果 `ledger.csv` 的
   `tt_drift`、`impl_ratio` 两列长期为空，跨期对比时最关键的两列没有值。
   现改为先算 `metrics(rec, cfg)`（与判定无关的数值指标），所有分支都用它拼
   `numbers`，判定逻辑不变。`selftest_clock.py` 已加断言：readiness 阻断分支的
   `numbers` 必须仍带 `drift/impl_ratio/self_impl_ratio/tmrca_width`。
2. **符号冲突不得给出比值。** 自建定根法给正斜率、定根无关成对回归给负斜率时，
   `max/min` 会算出负数（实测 −9.99），既无意义又会污染判据。现改为：同号取
   `|a|/|b|`，异号则 `self_impl_ratio=None` 并记 reason `sign_conflict`
   （「两者不可能同时成立，只作体检，不出点估计」）。

实跑验证记录（2027-01-02）：`--recheck` 对 `output/clock/live_v9/report.json`
复核 tier 变更 0 条、退出码 0；`VP7_G9` 单片段带 `--fail-on-insufficient` 退出码 2；
台账新增行 `drift=2.37 / impl_ratio=10.2` 已回填。

台账里 2027-01-02 09:53 之前的 10 行（09:20—09:35，四个片段）这两列仍为空：
那是修复前的产出，**故意保留原样**，以免读到「已计算且值为空」的假象。
要补旧片段的值只能按当前代码重跑该片段（会新增行），不得按新口径手工回填历史行。
