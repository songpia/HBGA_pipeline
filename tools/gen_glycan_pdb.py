# -*- coding: utf-8 -*-
"""gen_glycan_pdb.py —— 生成 config/glycan_lib/ 下的 HBGA 糖 PDB 占位文件。

用 OpenBabel 生成各单糖的理想化 3D 坐标，再按糖型组装为多残基 HETATM PDB
（残基命名 GLYCAM 风格：FUC/GAL/NAG/NGN），并写 manifest.json（md5）。

说明：这是「预生成糖文件」占位方案（几何理想化，非 GLYCAM-Web 精确 GLYCAM06j）。
     正式使用建议用 GLYCAM-Web 导出 A/B/H/LeY 的 GLYCAM06j 结构替换，
     替换后重跑本脚本更新 manifest.json 的 md5 即可（接口不变）。
"""
import os, json, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "config", "glycan_lib")
OUT = os.path.abspath(OUT)

# 单糖 SMILES（连接性优先，理想化 3D；元素组成正确）
MONO = {
    "FUC": "CC1OC(O)C(O)C(O)C1O",                    # 岩藻糖 6-脱氧半乳糖 (C6O5)
    "GAL": "OCC1OC(O)C(O)C(O)C1O",                  # 半乳糖 (C6O6)
    "NAG": "OCC1OC(O)C(NC(C)=O)C(O)C1O",            # N-乙酰半乳糖胺 (C8NO6)
    "NGN": "OCC1OC(O)C(NC(C)=O)C(O)C1O",            # N-乙酰葡糖胺 (C8NO6)
}

ELE = {6: "C", 7: "N", 8: "O"}

# 各糖型 = 单糖序列（按 HBGA 决定簇组成；线性排布，间距 ~4.5 Å）
GLYCANS = {
    "H":   ["FUC", "GAL"],                          # Fucα1-2Gal
    "A":   ["NAG", "FUC", "GAL"],                   # GalNAcα1-3(Fucα1-2)Gal
    "B":   ["GAL", "FUC", "GAL"],                   # Galα1-3(Fucα1-2)Gal
    "LeY": ["FUC", "GAL", "FUC", "NGN"],            # Fucα1-2Galβ1-4(Fucα1-3)GlcNAc
}


def mono_heavy(smiles):
    from openbabel import openbabel as ob
    obc = ob.OBConversion()
    obc.SetInFormat("smi")
    mol = ob.OBMol()
    obc.ReadString(mol, smiles)
    mol.AddHydrogens()
    builder = ob.OBBuilder()
    builder.Build(mol)
    ff = ob.OBForceField.FindForceField("MMFF94")
    if ff is not None:
        ff.Setup(mol)
        ff.SteepestDescent(300)
        ff.ConjugateGradients(300)
        ff.GetCoordinates(mol)
    atoms = []
    for a in ob.OBMolAtomIter(mol):
        if a.GetAtomicNum() == 1:
            continue
        atoms.append((a.GetAtomicNum(), a.GetX(), a.GetY(), a.GetZ()))
    return atoms


def write_glycan(name, seq, spacing=4.5):
    lines = []
    n_atom = 0
    for ri, mono in enumerate(seq):
        atoms = mono_heavy(MONO[mono])
        dx = ri * spacing
        for ai, (z, x, y, zz) in enumerate(atoms, start=1):
            n_atom += 1
            elem = ELE[z]
            lines.append(
                "HETATM%5d %-4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s"
                % (n_atom, elem + str(ai), mono, " ", ri + 1,
                   x + dx, y, zz, 1.0, 0.0, elem))
    lines.append("END")
    path = os.path.join(OUT, f"{name}-HBGA.pdb")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    return path


def main():
    os.makedirs(OUT, exist_ok=True)
    manifest = {}
    for name, seq in GLYCANS.items():
        p = write_glycan(name, seq)
        md5 = hashlib.md5(open(p, "rb").read()).hexdigest()
        manifest[f"{name}-HBGA.pdb"] = {"md5": md5, "monosaccharides": seq}
    with open(os.path.join(OUT, "manifest.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, ensure_ascii=False, indent=2)
    print("生成完成:", OUT)
    for k, v in manifest.items():
        print(" ", k, v["md5"], v["monosaccharides"])


if __name__ == "__main__":
    main()
