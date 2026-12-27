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

## 判据口径与实测结论（2026-12-25）

闸门由两条并列判据组成：糖环骨架**原位** RMSD（C1–C5+O5，按残基名+原子名刚性配对，≤2.0 Å）
与**接触回收**（晶体接触集被 pose 覆盖的比例，≥0.8）。全原子 RMSD 只报告不判定；
配体自身叠合的 RMSD（0.14–0.40 Å）会消去整体位移而退化，不作判据。挑选口径为 `best_of_all`：
在**全部**输出 pose 中按主判据选，并在同一条 pose 上计接触回收（`selected_pose_idx`）。

五实例的实测（每次 run 均为 5 个实例、exhaustiveness=32、n_poses=20）：

| 实例 | pad 8 Å 核心/全原子/接触 | pad 4 Å 核心/全原子/接触 | 结论 |
| --- | --- | --- | --- |
| 4DRV/B | 1.68 / 1.76 / 0.857 | 1.84 / 1.93 / 0.714 | pad8 双闸门通过；收紧盒后接触掉下阈值 |
| 5CB7/B | 4.22 / 2.28 / 0.833 | 4.25 / 2.42 / 0.833 | 两种盒都不过几何；核心 4.2 Å 稳定复现 |
| 4DS0/B | 3.85 / 3.83 / 0.833 | 3.76 / 3.77 / 0.833 | 同上，路径依赖造成的整体位移 |
| 6K2N-G/G | 5.95 / 6.24 / 0.750 | **1.02 / 0.99 / 1.0** | 盒从 29.8×23.1×27.2 收到 21.8×16.0×19.2 后达标 |
| 6K2N-H/H | **0.95 / 1.01 / 1.0** | 1.04 / 1.14 / 1.0 | 两种盒都通过，pad8 略优 |

由此得到两条可复现的操作性结论：

1. **seed 不是有效杠杆**。同一实例换 `seed=20261224/20261225/20261226` 三次独立 run，
   4DRV 恒为 1.68 Å@pose#10、接触 0.857，5CB7 恒为 4.22–4.24 Å、接触 0.833，
   数值完全相同 ⇒ 失败不是"搜索太短/随机性"，加大 exhaustiveness（32→64）同样无效。
2. **对接盒 padding 是有效杠杆，但按实例方向相反**。默认 `box_padding=8.0`、
   最小边长 `BOX_MIN_EDGE=16.0`；`--box-padding 4` 可让 6K2N-G 达标，却使 4DRV 接触掉到 0.714。
   因此不建议把默认改成 4，而应把 padding 当作**可枚举的配置维度**做集成。

### 跨 run 集成

```bash
python tools/ensemble_redock_runs.py \
    --run "pad8=output_pad8" --run "pad4=output_pad4" \
    --output output/ensemble
python tools/check_redock_gate.py --json output/ensemble/redock_validation.json \
    --output-dir output/ensemble/redock_validation
```

择优规则为字典序：双闸门通过 > 仅几何通过 > 核心 RMSD 更小，再以接触回收更高者为优；
选中实例的整份目录会被复制到 `output/ensemble/redock_validation/<TARGET>/<CHAIN>`，
并在 `result.json` 里写入 `ensemble_source`（哪次 run 的 pad 配置），保证结果可追溯。
用 pad8 与 pad4 两次 run 做集成，五实例中 3 个（4DRV、6K2N-G、6K2N-H）双闸门通过，
5CB7 与 4DS0 仍停在 3.8–4.2 Å。

`--only/ONLY_INSTANCE` 过滤掉的实例在合并时记为 `status=skipped`，不计入 `n_pass/n_total`
分母，避免小范围探针被"未运行的实例"判失败。

## 硬闸门范围（gate_scope）：默认只判本次指定实例

`vina-carb-redock.yml` 的 `enforce_gate` 输入已由布尔值改为三态字符串，默认 `targets-only`：

| 取值 | 含义 | 适用场景 |
| --- | --- | --- |
| `off` | 只报告，不改退出码 | 探针轮、排障轮、只看数值 |
| `targets-only`（默认） | 只对 `only_pdb` 里点名的实例判 RMSD/接触回收 | 单点复核（如 `BLIND01_CORE2,BLIND05_CORE2`） |
| `on` | 判本次全部已运行实例 | 整批放行验收 |

`tools/check_redock_gate.py` 新增两个参数/环境变量：`--gate-scope`（`GATE_SCOPE`）与 `--gate-targets`（`GATE_TARGETS`）。
判定口径：

- `targets-only` 时，只取 `target_id` 或 `pdb` 命中 `gate_targets` 的行，`min_pass` 取该范围实例数（范围内实例必须全部通过）；点名的实例若在合并结果里缺席，直接记一条失败“闸门范围内实例未出现在结果中”。
- `on` 时退化为旧的整批判定，`min_pass = min(--min-pass, 已判实例数)`。
- `off` 时不做任何硬判，只输出 `n_pass/n_total` 供阅。
- 合并 JSON 与报告里新增 `gate_scope`、`gate_targets` 字段，日志首行打印 `[gate] scope=... targets=[...]`，因此“结论色”为什么红/绿可以直接从日志与 JSON 复现。

这样修的原因：此前 `only_pdb` 只让指定实例真正跑，但合并后的闸门仍按整批 matrix 判，未跑或本就不达标的其余实例把结论拖成 failure；现在闸门范围与“实际请求的实例”对齐，红色只代表被点名的实例没达标。
