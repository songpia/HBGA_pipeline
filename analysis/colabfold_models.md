# ColabFold 模型置信度汇总

- 工具: ColabFold 1.5.5 / alphafold2_ptm（GitHub Actions ubuntu runner, CPU）
- 编号口径: 截短序列 1..N（起点 LDGPYQP），**不是 VP4 编号**，P14 关闭前为 provisional
- pLDDT 取自 PDB 的 CA 原子 B-factor 列

| 株号 | 残基数 | 平均 pLDDT | 中位 | 最低 | <70 | <50 | 置信等级 |
|---|---|---|---|---|---|---|---|
| 23511021_VP8star_P_9__trimmed_from_conserved_motif | 180 | 37.21 | 38.5 | 20.81 | 180 | 164 | very_low |

**23511021_VP8star_P_9__trimmed_from_conserved_motif 最低置信窗口（10 残基滑窗，截短编号）**：
- 171–180，平均 pLDDT 23.67
- 170–179，平均 pLDDT 23.93
- 169–178，平均 pLDDT 24.71

