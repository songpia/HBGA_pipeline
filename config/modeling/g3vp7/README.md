# G3P[8] VP7 折叠输入（CI 用）

本目录给 `.github/workflows/g3-vp7-fold.yml` 提供输入，不含任何结论。

- `{L1621,GD16-300ds,SC29-187re}.faa`：三株 VP7 全长 CDS 翻译（326/327 aa，2013 锚株 + 2025 株各取一）。
- `msa/{strain}.a3m`：自建 MSA（UniProt VP7 同源，479 行），供单体折叠。
- `msa/{strain}_cldn3.a3m`：VP7 N 端域 aa51–130 + CLDN3 EC1 aa32–87 的配对 a3m，供复合物预测；
  首行 `#80,56\t1,1`，行内两链拼接、另加两条单链行以满足 ColabFold 的 unpaired MSA 要求。
- `closed_baseline.json`：闭态（4V7Q / 8BP8 TLP 三聚体）逐位 SASA 基线，来自实验坐标，供
  `tools/g3_stage2_from_fold.py` 与折叠态逐株对照。

注意：GitHub 托管 runner 无 GPU。真要 GPU 需自建 runner（`runs_on_json=["self-hosted","gpu"]`）
或付费 GPU 机型；CPU runner 上请把 `num_recycle`/`num_models` 压到 3 以内。
