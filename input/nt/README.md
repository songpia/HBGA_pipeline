# input/nt —— P14 用的核苷酸层输入

这个目录是 **VP8\* 回核苷酸层重抽**（P14 收口）的唯一入口。脚本是
`tools/reextract_vp8_frame.py`，它需要每株的 **VP4 编码区核苷酸序列**，
不是蛋白序列。

> **数据不进版本库**：仓库 `songpia/HBGA_pipeline` 已是 public，场毒未发表序列
> 一律放在仓库外的本地目录（例如 `..\..\nt_input\`），用 `--nt-dir` 指过去。
> `.gitignore` 已挡 `input/nt/*.fasta`、`nt_input/`、`analysis_nt/`。
> 本目录只保留这份说明。

## 放什么

每株一个 FASTA，文件名就是株号；表头第一个字段也必须是株号：

```
>23511021|VP4|nt
ATGGCTTCGCTTATTTACGTCAGCTTCTTACCAACTCATACTCTGTGGACCTGCATGATGAAATTGAG...
```

- 株号必须与 `output/hbga_vp8.fasta` 里的株号一致，脚本才能把"旧蛋白提取"与
  "新重抽"对上，算出 N 端多余片段与编号偏移。
- 只放 `A/C/G/T/N`；简并码按 `N` 处理，`N` 三联体译成 `X`。
- 长度：整条 VP4 CDS 约 2300–2400 nt 最理想；**Sanger 单读段（600–670 nt）也能用**，
  只要它盖住基序 `GPYQP` 前约 30 aa 到域 C 端；盖不全时脚本记
  `vp4_covered.partial=true` 与 `c_terminal_missing`，不静默通过。
- 方向：**正反两条链都会试**（`strand` 字段报选中的那条）。Sanger 的 VP4R 读段是反补链，
  以前会被直接拒掉，现在会自动翻转。

## 怎么跑

```powershell
python tools\reextract_vp8_frame.py --nt-dir <仓库外的nt目录> `
  --protein output\hbga_vp8.fasta `
  --ref-pdb config\ref\ref_pdb\VP8_ref_5CB7.pdb --ref-chain A --ref-start 65 --ref-end 224 `
  --ref-fasta-dir config\ref\ref_fasta `
  --out <输出目录>\vp8_reframe.json --md <输出目录>\vp8_reframe.md `
  --fasta-out <输出目录>\reframe
```

加 `--no-auto-ref` 可关掉自动选模板，强制用 `--ref-pdb` 指定的那一个参考。

## 判定链（2026-12-26 起的版本）

1. **读框**：三个读框各翻译一遍，找保守基序 `GPYQP`；
2. **域边界锚定**：不再用带 gap 的全局比对定界（会被上游杂序列拉偏，实测同源率掉到 0.27），
   而是以基序锚定 —— 域起点 = 场毒基序位点 −（参考域基序位点 − 1）；
3. **模板自动选择**：先抽一遍域，再与 `config/ref/ref_fasta/VP8_ref_*.fasta`
   各型别参考域做带 gap 比对，取同源率最高的那一个做模板，用该模板重锚定与重编号；
   `ref_selection` 字段留下全部候选的同源率；
4. **编号**：`LDGPYQP` 的 L 记作 **VP4 65**（由标准 VP4 N 端逐位核定，与 5CB7 chain A 65 一致）；
   参考 fasta 头里的 `offset=` 字段**不参与编号**（该字段在 6K2O 上是 63，按它编号会多算 38 位）；
5. **切 nt 自洽**：切出的 nt 再翻译必须等于切出的蛋白。

## 闸门（任一不满足即该株 FAIL，进程退出码 1）

| 闸门 | 阈值 | 含义 |
|---|---|---|
| `identity_ge_min` | ≥ 0.85 | 重抽域与**选中模板**的同源率（同型才可能过；异型借模板必然过不了，这是有意的） |
| `no_internal_stop` | = 0 | 域内不得有终止密码子，否则读框错 |
| `domain_len_in_range` | 140–180 aa | 域长合理（140 的下限是给 Sanger 短读段的 C 端截断留的） |
| `motif_position_ok` | ≤ 2 | 基序相对参考的位置漂移 |
| `nt_slice_selfconsistent` | 必须真 | 切出的 nt 再翻译必须等于切出的蛋白 |

## 没有数据也能验证

```powershell
python tools\reextract_vp8_frame.py --selftest
```

内置自检把 5CB7 参考域反向翻译成核苷酸，再人为插入 0/1/2 nt 帧移，
要求三种情况都找回同一读框与同一段域（identity 必须 1.0）。
2026-12-26 实测三种帧移全部 PASS。

## 2026-12-26 实跑结论（三株场毒，Sanger 短读）

| 株号 | 读框/链 | nt | 抽出的域 | 选中模板（同型） | 同源率 | 错配数 | 旧提取 N 端多余 | 结果 |
|---|---|---|---|---|---|---|---|---|
| 208162 | f0 / + | 640 | VP4 65–224 | 6K2O（P[8]） | 0.950 | 8 | 10 aa | PASS |
| 23511021 | f1 / + | 658 | VP4 65–224 | 5VX9（P[6]） | 0.906 | 15 | 22 aa | PASS |
| 32325041800134 | f0 / − | 639 | VP4 65–224 | 6K2O（P[8]） | 0.950 | 8 | — | PASS |

三株的域起点都落在 `LDGPYQ` 的 L，说明旧提取里 `EVLIHHSG`／`FFFPPPPVDHG`／`WLIHHSG`
这些 N 端前缀是**上游序列被误并进域**，不是真插入 —— 这正是编号偏移 10/22 位的来源。

**型别自洽性**：三株各自与自己基因型的模板比对同源率都在 0.90–0.95，跨型则只有 0.41–0.45
（对 P[9] 5CB7、P[14] 4DRV）。而 `基因型汇总.xlsx/逐条明细` 对同一批读段的判读是
P[8]（0.977）／P[6]（0.897，标"存疑"）／P[8]（0.977）—— 序列层与基因型判读一致，
与旧分析里"P[9]／P[14]"的标注**不一致**，需按此修正。

**基序说明**：脚本用保守核心 `GPYQ`（P[8]/P[9]/P[14]/P[7] 为 `GPYQP`，P[6]/P[4] 为 `GPYQS`，
第 5 位不保守）。只用 `GPYQP` 会把 P[6] 的 5VX9 参考整条漏掉。

