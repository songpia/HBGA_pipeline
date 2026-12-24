# config/ref/ref_pdb —— 参考晶体结构（用于结构相似度 delta_score / 参考叠加）

本目录用于放置参考晶体结构 PDB，供管线计算「样本结构 vs 参考结构」的
TM-score（记为 delta_score，见 summary.csv）。**留空不影响主流程**：无参考结构时
delta_score 为空，仅提示可补充。

## 接口（如何提供参考结构）
- 从 RCSB (https://www.rcsb.org) 下载参考结构 PDB，放入本目录。
- 文件名含蛋白类型关键字即可自动识别：
  - 轮状病毒 VP8*：文件名含 `VP8`（如 `VP8_ref.pdb`）
  - 诺如病毒 VP1 P 结构域：文件名含 `VP1`（如 `VP1_ref.pdb`）

## 常用参考晶体 PDB ID（可直接去 RCSB 下载）
| 蛋白 | PDB ID | 说明 |
|------|--------|------|
| 轮状病毒 VP8* | 1KQR | RRV (P[3]) VP8* + 唾液酸（首例 VP8* 结构） |
| 轮状病毒 VP8* | 2AEN | 人 DS-1 (P[4]) VP8* core |
| 轮状病毒 VP8* | 6K2O | Rotateq P[8] VP8* + LNFP1（H type 1；已下载，用于糖接触残基校准） |
| 诺如病毒 GII.4 P 结构域 | 2OBR | VA387 GII.4 P 结构域（apo 无配体；已下载，作 delta_score 参考） |
| 诺如病毒 GII.4 P 结构域 | 2OBS | VA387 GII.4 P 结构域 + A 三糖（HBGA；用于 VP1 核心残基校准） |
| 诺如病毒 GII.4 P 结构域 | 4OPO | Saga4 GII.4 P 结构域 + LeB 四糖 |

> 注：轮状病毒人 Wa 株 (G1P[8]) VP8* 的 HBGA 复合物结构见 Harrison 实验室
> 系列（可检索 "P[8] VP8* histo-blood group antigen"），下载后按上述命名放入即可。
