# ColabFold 建模：零账号 GitHub Actions 路径

仓库里的 `.github/workflows/colabfold-fold.yml` 把 VP8\* 的从头建模放在 GitHub 托管 runner 上跑，
本机不需要 GPU、不需要 PyTorch、不需要 WSL，也不消耗本地磁盘。

## 为什么不用 AF3 Server / 本机

| 路径 | 结论 |
|---|---|
| AlphaFold Server | 需 Google 登录，非商业条款，结果约 30 天删除 |
| 本机 ColabFold | 无 NVIDIA GPU、无 torch、无 WSL 发行版，跑不动 |
| ESMFold 官方 API | 从本地出口返回 HTTP 451（区域不可用） |
| **GitHub Actions + ColabFold** | 零账号、可重复、进版本库；CPU 上慢但够用 |

## 用法

```powershell
# 先单株验证管线是否通（约 20-40 分钟）
powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_colabfold_ci.ps1 -Action all -Strain 23511021

# 三株一起（matrix 并行，各占一个 job）
powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_colabfold_ci.ps1 -Action all

# 只查状态 / 只下产物
powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_colabfold_ci.ps1 -Action status
powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_colabfold_ci.ps1 -Action download
```

输入 fasta 来自 `config/modeling/colabfold/<株号>.fasta`（180 aa，起点是保守基序 LDGPYQP），
由 `tools/make_fold_inputs.py` 生成。输出落在 `output/colabfold/<株号>/`，
artifact 名 `colabfold-<株号>`。

`-Action all` 最后一步会调用 `tools/ingest_colabfold.py`：
从 `*rank_001*.pdb` 的 CA 原子 B-factor 列读 pLDDT，给出均值/最低/低置信窗口，
并把最佳模型复制到 `output/<株号>/02_model/colabfold_model.pdb`（不覆盖 `modeller_model.pdb`）。

## 参数与默认取舍

| 参数 | 默认 | 说明 |
|---|---|---|
| `msa_mode` | `single_sequence` | 不依赖公共 MMseqs2 服务器，结果可复现；代价是 pLDDT 略低 |
| `model_type` | `alphafold2_ptm` | 单体默认；有 pTM 头，便于判断域间置信 |
| `num_recycle` | `2` | CPU 上 1-2 可压住时长 |
| `num_models` | `1` | 单模型即可；要模型间一致性再调大 |
| 权重缓存 | `~/.cache/colabfold`（actions/cache） | 约 1-2 GB，只缓存在 runner，命中后省 5-10 分钟 |

若某株 pLDDT 均值 < 70，再单独用 `-MsaMode mmseqs2_uniref_env` 补跑一次作对照。

## 已知限制

- 单 job 上限 6 小时；本 workflow 设 300 分钟超时，超时判失败而不是占着 runner。
- 公开仓库 Actions 基本不计费；private 仓库每月 2000 分钟免费额度，三株一轮约 60-90 分钟。
- ColabFold 输出按截短序列 1..N 编号，**不是 VP4 编号**；P14 关闭前一律标 provisional。
- 不做 `--use-gpu-relax`（CPU runner 上会超时），也不加糖配体（第一轮只做 apo）。

## 排错

| 现象 | 原因 | 处理 |
|---|---|---|
| `colabfold_batch: command not found` | pip 安装失败 | 看 Install ColabFold 步骤日志，`pip install "colabfold[alphafold]==1.5.5"` 是否超时 |
| 作业在 Run ColabFold 步骤超时 | CPU 太慢 | 把 `num_recycle` 降到 1，或 `strains` 分开跑 |
| `Could not find MSA` / 连不上服务器 | 用了 MSA 模式 | 改回 `single_sequence` |
| artifact 里没有 pdb | 运行中途失败 | 看 List produced files 步骤的 `ls -R` 输出 |
| ingest 报找不到 rank_001 | artifact 未解包完整 | 重跑 `-Action download`，确认 `.ci_artifacts\colabfold-<id>\work\` 下有子目录 |
