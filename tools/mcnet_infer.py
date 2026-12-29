# -*- coding: utf-8 -*-
"""
mcnet_infer.py — 用 MCNet 官方预训练模型（derdalab/MCNet）对给定糖 SMILES 做推理。

复刻官方 Models/with-concentration-run-trained-model.py 的指纹与网络结构：
  * Morgan 指纹：GetMorganFingerprint(radius=3, useChirality=True).GetNonzeroElements()
  * 输入 = [Concentration] + 3930 维指纹
  * 网络 = 2 隐层（每层 100）+ 输出层，激活 leaky_relu

用法（GitHub Actions Linux runner）：
  python mcnet_infer.py --model-dir _mcnet/Models/MC-Net-1 \
      --smiles tools/mcnet/hbga_smiles.tsv \
      --lectin-order _mcnet/Data/f_values-4concentrations.txt.gz \
      --out out --concentrations 0.1,1,10
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys

import pandas as pd
import torch
import rdkit.Chem as Chem
from rdkit.Chem import rdMolDescriptors


class NeuralNet(torch.nn.Module):
    def __init__(self, in_dim, out_dim, n_hidden_layers=1, n_hidden_layer_neurons=100):
        super().__init__()
        self.layers = torch.nn.ModuleList()
        cur = in_dim
        for _ in range(n_hidden_layers):
            self.layers.append(torch.nn.Linear(cur, n_hidden_layer_neurons))
            cur = n_hidden_layer_neurons
        self.layers.append(torch.nn.Linear(cur, out_dim))

    def forward(self, x):
        for layer in self.layers:
            x = torch.nn.functional.leaky_relu(layer(x))
        return x


def load_columns(model_dir: str) -> pd.DataFrame:
    path = os.path.join(model_dir, "Morgan_fingerprint_columns.txt.gz")
    if not os.path.exists(path):
        cands = [p for p in os.listdir(model_dir) if p.startswith("Morgan_fingerprint_columns")]
        if not cands:
            sys.exit(f"模型目录缺少 Morgan_fingerprint_columns 文件: {model_dir}")
        path = os.path.join(model_dir, cands[0])
    return pd.read_csv(path, sep="\t")


def build_features(smiles: list, columns: pd.DataFrame, radius: int = 3) -> pd.DataFrame:
    idx = columns["Index"].tolist()
    pos = {int(v): i for i, v in enumerate(idx)}
    rows = []
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            raise ValueError(f"RDKit 无法解析 SMILES: {smi[:60]}")
        fp = rdMolDescriptors.GetMorganFingerprint(mol, radius, useChirality=True).GetNonzeroElements()
        vec = [0] * len(idx)
        hit = 0
        for k, cnt in fp.items():
            p = pos.get(int(k))
            if p is not None:
                vec[p] = cnt
                hit += 1
        print(f"[fp] {smi[:40]}... atoms={mol.GetNumAtoms()} 命中特征={hit}/{len(fp)}", flush=True)
        rows.append(vec)
    return pd.DataFrame(rows)


def load_lectin_names(path: str, out_dim: int) -> list:
    names = None
    if path and os.path.exists(path):
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt", encoding="utf-8", errors="replace") as fh:
            header = fh.readline().rstrip("\n").split("\t")
        print(f"[lectin] 表头列数={len(header)} 前10项={header[:10]}", flush=True)
        # 首列通常是糖名/序号，其余为 lectin
        cand = [h for h in header if h not in ("", "Name", "Glycan", "Glycan_Name", "Index")]
        names = cand
    if names is None or len(names) < out_dim:
        print(f"[warn] lectin 名表不可用或列数({0 if names is None else len(names)})<输出维度({out_dim})，"
              "改用 lectin_000 编号", flush=True)
        names = [f"lectin_{i:03d}" for i in range(out_dim)]
    return names[:out_dim]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir", required=True)
    ap.add_argument("--smiles", required=True, help="tsv：glycan_tag/name/smiles")
    ap.add_argument("--lectin-order", default="")
    ap.add_argument("--out", default="out")
    ap.add_argument("--concentrations", default="0.1,1,10")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    smiles_df = pd.read_csv(args.smiles, sep="\t")
    if "smiles" not in smiles_df.columns:
        sys.exit("smiles 表缺少 smiles 列")

    cols = load_columns(args.model_dir)
    feats = build_features(smiles_df["smiles"].tolist(), cols)
    print(f"[fp] 特征矩阵 {feats.shape}", flush=True)

    weights = sorted([p for p in os.listdir(args.model_dir) if p.endswith(".pt")])
    if not weights:
        sys.exit("模型目录没有 .pt 权重")
    print(f"[model] 权重文件 {len(weights)} 个: {weights}", flush=True)

    concs = [float(x) for x in args.concentrations.split(",")]
    preds = []
    names_cache = {}
    for wname in weights:
        wpath = os.path.join(args.model_dir, wname)
        sd = torch.load(wpath, map_location="cpu")
        n_hidden = (len(sd) - 2) // 2
        in_dim = sd["layers.0.weight"].shape[1]
        hidden = sd["layers.0.weight"].shape[0]
        out_dim = sd[f"layers.{n_hidden}.bias"].shape[0]
        print(f"[model] {wname}: in={in_dim} hidden={hidden} layers={n_hidden} out={out_dim}", flush=True)
        net = NeuralNet(in_dim, out_dim, n_hidden_layers=n_hidden, n_hidden_layer_neurons=hidden)
        net.load_state_dict(sd)
        net.eval()
        for conc in concs:
            x = torch.tensor(feats.values, dtype=torch.float32)
            x = torch.cat([torch.full((x.shape[0], 1), conc), x], dim=1)
            if x.shape[1] != in_dim:
                sys.exit(f"输入维度不符：指纹+浓度={x.shape[1]}，模型期望={in_dim}")
            with torch.no_grad():
                y = net(x).numpy()
            if out_dim not in names_cache:
                names_cache[out_dim] = load_lectin_names(args.lectin_order, out_dim)
            names = names_cache[out_dim]
            for i, tag in enumerate(smiles_df["glycan_tag"] if "glycan_tag" in smiles_df else smiles_df.iloc[:, 0]):
                for j in range(out_dim):
                    preds.append({"glycan_tag": tag, "model": wname, "concentration_ug_ml": conc,
                                  "lectin": names[j], "fraction_bound": float(y[i, j])})
    pred = pd.DataFrame(preds)
    pred.to_csv(os.path.join(args.out, "mcnet_predictions.csv"), index=False)

    # 汇总：每个糖型在 10 µg/ml 的 lectin 谱统计 + 岩藻糖结合凝集素子集
    fuc_kw = ("UEA", "AAL", "ECA", "SBA", "RCA", "LTL", "LTA", "Ulex", "Aleuria", "Fuc")
    at10 = pred[pred["concentration_ug_ml"] == concs[-1]]
    summ = []
    for tag, g in at10.groupby("glycan_tag"):
        fuc = g[g["lectin"].str.upper().str.contains("|".join(fuc_kw), na=False)]
        summ.append({
            "glycan_tag": tag,
            "mean_fraction_bound_all_lectins": round(float(g["fraction_bound"].mean()), 4),
            "max_fraction_bound": round(float(g["fraction_bound"].max()), 4),
            "argmax_lectin": g.loc[g["fraction_bound"].idxmax(), "lectin"],
            "n_fucose_lectins_matched": int(len(fuc)),
            "mean_fucose_lectin_f": round(float(fuc["fraction_bound"].mean()), 4) if len(fuc) else None,
        })
    pd.DataFrame(summ).to_csv(os.path.join(args.out, "mcnet_glycan_summary.csv"), index=False)
    json.dump({"n_glycans": len(smiles_df), "n_models": len(weights), "out_dim": out_dim,
               "concentrations": concs, "lectin_sample": load_lectin_names(args.lectin_order, out_dim)[:10]},
              open(os.path.join(args.out, "mcnet_meta.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("完成 ->", args.out, flush=True)


if __name__ == "__main__":
    main()
