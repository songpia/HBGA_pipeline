# input/nt —— P14 用的核苷酸层输入

这个目录是 **VP8\* 回核苷酸层重抽**（P14 收口）的唯一入口。脚本是
`tools/reextract_vp8_frame.py`，它需要每株的 **VP4 编码区核苷酸序列**，
不是蛋白序列。

## 放什么

每株一个 FASTA，文件名就是株号：

```
input/nt/208162.fasta
input/nt/23511021.fasta
input/nt/32325041800134P249VP4F.fasta
```

## 格式要求

```
>23511021|VP4|nt
ATGGCTTCGCTTATTTACGTCAGCTTCTTACCAACTCATACTCTGTGGACCTGCATGATGAAATTGAG...
```

- **表头第一个字段必须是株号**，且与 `output/hbga_vp8.fasta` 里的株号一致，
  这样脚本才能自动把"旧蛋白提取"和"新重抽"对上，算出 N 端多余片段与编号偏移。
- 序列只放 `A/C/G/T/N`。**不要**带比对用的 `-`、`N` 以外的简并码、空格、行号。
  带简并码时会按 `N` 处理，`N` 三联体翻译成 `X`。
- 长度：整条 VP4 CDS 约 2300–2400 nt 最理想；最低要求是**覆盖 VP8\* 域前后各 50 aa**
  （约 450 nt 以上），否则定界会不稳，脚本会以"域长不在 150–180"判失败。
- 方向：必须是**正链**。反链（反向互补）会被拒绝，报错原因是"三个读框都找不到保守基序 GPYQP"。

## 从哪里拿

- GenBank 记录：在 `CDS` 特征里取 `/translation` 对应的 `/gene="VP4"` 区段核苷酸，
  不要取整条基因组。
- 本地 NGS：组装后的 contig/consensus 序列，先确认读框方向。
- 只有 `.gb/.gbk` 文件时，先用 BioPython 抽 CDS 再存成上面的 FASTA；或直接用
  `--nt-fasta` 指向抽好的文件。

## 怎么跑

```powershell
python tools\reextract_vp8_frame.py --nt-dir input\nt `
  --protein output\hbga_vp8.fasta `
  --ref-pdb config\ref\ref_pdb\VP8_ref_5CB7.pdb --ref-chain A --ref-start 65 --ref-end 224 `
  --out analysis\vp8_reframe.json --md analysis\vp8_reframe.md `
  --fasta-out output\reframe
```

产物：

| 文件 | 内容 |
|---|---|
| `analysis/vp8_reframe.json` | 每株的读框、域 nt 起止、同源率、基序位移、旧提取 N 端多余长度、逐残基 field→VP4 编号对照 |
| `analysis/vp8_reframe.md` | 汇总表 + 失败原因 |
| `output/reframe/<株>.vp8star.fasta` | 重抽后的 VP8\* 蛋白（VP4 等价编号 65–224） |
| `output/reframe/<株>.vp8star.nt.fasta` | 对应的域核苷酸 |

## 闸门（任一不满足即该株 FAIL，进程退出码 1）

| 闸门 | 阈值 | 含义 |
|---|---|---|
| `identity_ge_min` | ≥ 0.85 | 重抽域与 5CB7 晶体域的同源率 |
| `no_internal_stop` | = 0 | 域内不得有终止密码子，否则读框错 |
| `domain_len_in_range` | 150–180 aa | 域长合理 |
| `motif_position_ok` | ≤ 2 | 基序 GPYQP 相对参考的位置漂移 |
| `nt_slice_selfconsistent` | 必须真 | 切出的 nt 再翻译必须等于切出的蛋白 |

## 没有数据也能验证

```powershell
python tools\reextract_vp8_frame.py --selftest
```

内置自检会把 5CB7 参考域反向翻译成核苷酸，再人为插入 0/1/2 nt 的帧移，
要求三种情况都能找回同一读框与同一段域（identity 必须 1.0）。
2026-12-26 实测三种帧移全部 PASS。
