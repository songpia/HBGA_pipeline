# 糖-受体结合分析 SOP v1.1（长期固定口径）

本 SOP 是 `config/analysis/protocol_v1.yaml` 的人读版本。**协议文件是唯一权威**；改阈值先改协议、升版本号，再跑 `tools/protocol_audit.py`，不允许只改代码或只改 YAML。

## 1. 两种方法，各自不可替代

| | 方法 A：几何-接触双闸门 | 方法 B：打分-能量一致性 |
| --- | --- | --- |
| 回答的问题 | 该 pose 是否**复现晶体结合模式**（绝对位置 + 位点归属） | **打分函数是否认可**该 pose（相对能量） |
| 判据 | 糖环核心原位 RMSD ≤ 2.0 Å **且** 接触回收 ≥ 0.8 | ΔE（选中 pose − 打分最优）≤ 1.5 kcal/mol |
| 系统性盲区 | 不看能量，无法区分"摆对位置但接触不良"与"能量上不成立" | 不看绝对位置；打分靠前的 pose 可能整体错位数 Å |
| 输出 | `rmsd_core_best5_A`、`contact_recovery`、`rmsd_pass`、`contact_pass` | `top1_score`、`selected_rank`、`ΔE`、`ρ(score, core RMSD)` |

**为什么必须两条都用**：实测 4DRV 打分第一的 pose 核心 RMSD 为 6.20 Å，而几何最优为 1.68 Å——打分最优 ≠ 晶体构象；同时 5CB7 的 ΔE 仅 0.1 kcal/mol、ρ=0.02，说明打分在该位点几乎无判别力。任一方法单独使用都会给出错误结论。

## 2. 固定参数（不得随意改动）

- pose 池：**全部**输出 pose（`best_of: all`），禁止 top-N 截断（曾因 `best_of: 5` 把一条 1.68 Å 的 pose 截掉）。
- 挑选口径：按**糖环核心 RMSD**（`C1–C5 + O5`，按残基名+原子名刚性配对），并在同一 pose 上计接触回收。
- 受体：固定刚性，不做受体叠合，RMSD 为原位 RMSD。
- 配体自身叠合：**禁止**作判据（会把 5 Å 错位压到 0.1 Å）。
- 接触：重原子 ≤ 4.0 Å；回收阈值 ≥ 0.8。
- 盒：`box_padding` 默认 8.0 Å、最小边长 16.0 Å；**4.0 Å 作为可枚举维度参与集成**（见 §4）。
- 对接：`exhaustiveness=32`、`n_poses=20`、`seed=20261224`、`chi_coeff=1.0`、`chi_cutoff=0.0`。
  - seed 已实测为**非有效杠杆**（三次不同 seed 数值完全一致），固定单值即可，不必重复跑。

## 3. 象限判定（每实例必须归类）

| 象限 | 条件 | 允许的表述 |
| --- | --- | --- |
| Q1 一致 | A 通过 且 ΔE ≤ 1.5 | "该糖在该位点的结合模式成立" |
| Q2 仅几何 | A 通过 且 ΔE > 1.5 | "位置复现成立，但打分偏好其他构象，须注明异议" |
| Q3 打分无判别力 | A 未过 且 ΔE ≤ 1.5 | "打分对该位点无区分力，几何为唯一有效判据；不成立" |
| Q4 双重否证 | A 未过 且 ΔE > 1.5 | "位置不符且打分另有所好；无对接证据" |

Q3 必须同时报告 ρ；|ρ| < 0.3 即认定打分排序与几何无关。

## 4. 盒 padding 的用法

padding 是实测有效的搜索空间杠杆，但方向按实例不同（6K2N-G 收紧到 4 Å 后 5.95→1.02 Å 达标；4DRV 收紧后接触 0.857→0.714 掉阈值）。因此：

```bash
python tools/ensemble_redock_runs.py --run "pad8=<dir8>" --run "pad4=<dir4>" --output output/ensemble
```

择优字典序：双闸门通过 > 仅几何通过 > 核心 RMSD 更小 > 接触回收更高；选中目录写入 `ensemble_source` 保证可追溯。

## 5. 每月/每批例行流程

1. `python tools/protocol_audit.py`（必须 0 漂移，否则先修一致性）
2. 按实例跑 pad 8 与 pad 4（CI：`-Action run -BoxPadding 8|4`）
3. `python tools/ensemble_redock_runs.py ...`
4. `python tools/cross_method_analysis.py --input output/ensemble --output analysis`
5. `python tools/build_analysis_report.py --analysis analysis`
6. 归档 `analysis/`（json + md + 图 + docx），报告版本号随协议版本递增。

## 6. 尚未关闭的事项

- site_3b 残基集 provisional，待 6K2O / P[8]-Le b ≤4 Å 接触指纹重算后冻结（P05）。
- 跨糖型（A/B/H/LeY）结合能比较仅 P[9] 试点数据，五实例尚未系统化（P06）。
- 5CB7 / 4DS0 的几何不达标机制（刚性受体 vs 打分模型）需柔性采样或换引擎复算（P08）。
