# config/glycan_lib —— HBGA 糖配体 PDB（A / B / H / LeY）

本目录存放 4 个 HBGA 糖决定簇的配体 PDB，供对接与相互作用解析使用。
**程序不实时生成糖结构**，直接从本目录读取；文件缺失或 md5 不匹配时，
该糖型的任务会被安全跳过（写入 warn.log）而非崩溃。

## 文件约定
| 文件 | 糖型 | 单糖组成（决定簇） |
|------|------|-------------------|
| H-HBGA.pdb   | H    | Fucα1-2Gal |
| A-HBGA.pdb   | A    | GalNAcα1-3(Fucα1-2)Gal |
| B-HBGA.pdb   | B    | Galα1-3(Fucα1-2)Gal |
| LeY-HBGA.pdb | LeY  | Fucα1-2Galβ1-4(Fucα1-3)GlcNAc |
| manifest.json | —    | 各文件 md5（启动时校验） |

## 接口（如何替换为精确 GLYCAM06j 结构）
当前内置文件为 **OpenBabel 理想化占位结构**（元素组成/残基命名正确，几何为
理想化近似），用于流程贯通。正式分析建议替换为 GLYCAM-Web 导出的精确结构：

1. 用 GLYCAM-Web (https://glycam.org) 按上述单糖组成导出 A/B/H/LeY 的
   GLYCAM06j 糖结构，保存为 `*.pdb`。
2. 重命名为上表对应文件名（`H-HBGA.pdb` 等）覆盖到本目录。
3. 重新生成 md5（任选其一）：
   - 重跑 `python tools/gen_glycan_pdb.py`（若用 OpenBabel 再生成），或
   - 直接运行 `python -c "import hashlib,json,os; d='config/glycan_lib'; json.dump({f:{'md5':hashlib.md5(open(os.path.join(d,f),'rb').read()).hexdigest()} for f in os.listdir(d) if f.endswith('.pdb')}, open(os.path.join(d,'manifest.json'),'w'), indent=2)"`
4. 残基命名建议保留 GLYCAM 风格（FUC/GAL/NAG/NGN/…），保证岩藻糖接触校验
   （resname FUC）与可视化正常。

## GLYCAM06j condensed 序列库（新增）
- `glycam_sequences.json`：H/A/B/LeY 的 Type2 糖决定簇 GLYCAM condensed notation，
  每种含 `-OH`（游离糖）与 `-OME`（甲基糖苷）两套还原端；`pipeline_key` 对应
  config.yaml 中 `glycan_list` 的短名（H/A/B/LeY）。
- `glycam06j_hbga_list.csv`：一键 URL 清单，由 `python tools/gen_glycam_urls.py`
  生成（重跑即刷新）。URL 编码后可直接 GET `https://glycam.org/url?ff=GLYCAM06j&seq=…`
  下载精确 GLYCAM06j 结构（.pdb / .pdbqt / prmtop / inpcrd / ensemble）。
- 力场固定 GLYCAM06j（不使用 06h：岩藻糖二面角参数缺陷）。
- 批量下载自动化（方案 B，需 playwright/selenium）尚未接入，当前为人工/脚本下载接口。

## 已下载的 GLYCAM06j 结构（`GLYCAM06j/` 子目录）
- 通过 GLYCAM-Web 官方 JSON API（`python tools/glycam06j_download.py`）批量构建并下载，
  8 个文件 = 4 糖（H/A/B/LeY type2）× 2 还原端（OH/OME），含 `manifest.json`（seq/md5/pUUID）。
- **残基命名**：GLYCAM PDB 输出使用其内部残基码（岩藻糖 `0fA`、半乳糖 `4YB` 等），
  非标准 `FUC/GAL/NAG`；接入管线岩藻糖接触校验（`fucose_contact_check` 按 `resname FUC` 选择）
  前需做 `0fA→FUC` 等残基名映射。
- 力场：JSON API 使用 GLYCAM-Web 当前默认力场（GLYCAM06j）。
