# Vina-Carb 重对接 GitHub Actions 部署说明

本方案把 Vina-Carb 重对接放到 Ubuntu CI 中，4 个靶标按矩阵并行运行，再汇总结果并检查：

1. 每个靶标是否完成重对接，或记录明确的超时/运行错误；
2. 合并后的 `output/redock_validation.json` 中 RMSD、接触回收率和“至少 3 个靶标通过”的硬闸门（默认先仅报告）；
3. 每个靶标是否生成 `vina_carb.log`，日志是否包含 `Vina-Carb 1.0` 和 `chi energy` 结果表；
4. `ligand.pdbqt` 是否保留 `C1/O5/O1/C2/N2` 等标准糖原子名；
5. 可选检查是否存在非零 CHI 能量。

建议首次只跑 `6K2N` 冒烟，确认 CHI 证据和单靶标耗时后，再跑全量矩阵。

## 新增/修改文件

- `vina-carb-redock.yml`：GitHub Actions 工作流源文件。
- `install_ci.ps1`：Windows 一键复制到 `.github/workflows/`。
- `tools/check_redock_gate.py`：结果、CHI 日志和糖原子名检查器。
- `tools/merge_redock_results.py`：合并矩阵中各靶标的 `result.json`。
- `requirements-ci.txt`：CI 的 Python 依赖清单。
- `tools/redock_validation.py`：新增 `--only`、`--exhaustiveness`、`--n-poses`、`--seed`、`--timeout`，并为每个靶标写 `result.json`。
- `tools/setup_vina_carb.sh`：将 `python` 改为可配置的 `PYTHON_BIN`，默认 `python3`，并开启无缓冲输出。
- `.gitignore`：忽略 `output/`、解压源码、编译产物和缓存，但保留 `tools/vina_carb_src/vina-carb_1.0.tgz`。
- `.gitattributes`：强制 shell/Python/YAML/JSON 使用 LF。

## 一次性安装

在项目根目录打开 PowerShell：

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
.\install_ci.ps1
```

如果尚未初始化 Git：

```powershell
git init
git add .
git commit -m "Add Vina-Carb redock CI"
git branch -M main
git remote add origin <你的仓库地址>
git push -u origin main
```

如果已经是 Git 仓库，只需：

```powershell
git add .
git commit -m "Add Vina-Carb redock CI"
git push
```

工作流也支持在 GitHub Actions 页面手动运行 `Vina-Carb redock validation`。

首次冒烟可在 `workflow_dispatch` 中填写：

```text
only_pdb=6K2N
```

确认 `6K2N` 的日志、糖原子名和耗时正常后，再留空 `only_pdb` 跑全量 4 个靶标。

## 运行环境

CI 使用 `ubuntu-latest`，安装：

- `openbabel`：提供 `obabel`；
- `numpy`、`scipy`、`mdanalysis`；
- `meeko`、`pdbfixer`：提供 `mk_prepare_receptor` / `mk_prepare_ligand`；
- Python 3.11。

Vina-Carb 不通过 apt 安装，而是使用仓库内的：

```text
tools/vina_carb_src/vina-carb_1.0.tgz
```

`setup_vina_carb.sh` 会解压、设置 `VINA_CARB` 和 `VINA_CARB_BIN`，并执行 `--version` 自检。

## 闸门策略

首次运行建议保持默认：

- `REQUIRE_CHI_EVIDENCE=true`：要求日志存在、版本标识和 `chi energy` 表头存在，且糖原子名保留；
- `REQUIRE_GATE=false`：RMSD/接触回收未达标只报告，不让工作流失败；
- `REQUIRE_NONZERO_CHI=false`：不强制要求非零 CHI 能量。

首次 CI 绿灯并确认结果合理后，在 GitHub 仓库：

```text
Settings -> Secrets and variables -> Actions -> Variables
```

新增：

```text
ENFORCE_REDOCK_GATE=true
REQUIRE_NONZERO_CHI=true
```

此后 RMSD/接触回收或非零 CHI 证据不满足时，CI 会失败。也可以在 `workflow_dispatch` 中临时勾选 `enforce_gate` 或 `require_nonzero_chi`。

## 产物

每个矩阵任务上传对应靶标的 `redock-<PDB>` artifact；汇总任务上传 `redock-merged-<run_id>`，其中包括：

- 合并后的 `redock_validation.json`；
- `redock_gate_summary.md` / `.json`；
- `redock_validation/<PDB>/result.json`；
- `redock_validation/<PDB>/vina_carb.log`；
- `ligand.pdbqt`、`receptor.pdbqt`、`poses.pdbqt`、`vina_carb.conf` 等。

## 判定 CHI 是否真正生效

不能只看“程序跑完”。检查器会核对：

- 日志包含 `Vina-Carb 1.0`；
- 结果表包含 `chi energy` 列；
- `ligand.pdbqt` 中存在标准糖原子名；
- 可选地，CHI 能量列或 `BEFORE corresponding chi_energy:` 输出中存在非零值。

如果日志有 `chi energy` 表头但所有 CHI 值均为 0，应优先排查：

1. `VINA_CARB` 是否指向包含 `src/lib/canonicals.txt` 的 `VC_1_0`；
2. `ligand.pdbqt` 是否由 `obabel` 直接生成，而不是被 meeko 改写为元素符号；
3. PDBQT 的 `ROOT/BRANCH` 树是否保留糖苷键扭转；
4. 糖环是否被 `canonicals.txt` 识别。

## 本地模拟

Windows 上若已安装 WSL，可直接运行：

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
.\run_vina_carb_wsl.ps1
```

也可以在 WSL 中手动执行：

```bash
cd /mnt/c/Users/ljs/Documents/Trae-CN/default/HBGA_pipeline
export REQUIRE_CHI_EVIDENCE=true
bash tools/setup_vina_carb.sh --run
python3 tools/check_redock_gate.py
```

当前豆包会话没有可用的本地 Shell 执行通道，因此未代跑；首次云端或 WSL 运行结果以实际日志为准。
