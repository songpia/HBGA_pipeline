from pathlib import Path
import sys
from collections import Counter

try:
    import MDAnalysis as mda
except ImportError:
    raise SystemExit("请先安装 MDAnalysis：python -m pip install MDAnalysis")

pdb_path = Path(sys.argv[1])
u = mda.Universe(str(pdb_path))

print(f"PDB: {pdb_path}")
print("chain\tresname\tresseq\tatom_count")

water_and_ions = {
    "HOH", "WAT", "TIP", "TIP3", "NA", "CL", "K", "MG", "CA", "ZN"
}

counts = Counter()
meta = {}

for atom in u.atoms:
    chain = atom.segid
    resname = atom.resname.strip()
    resseq = atom.resnum
    altloc = getattr(atom, "altLoc", "")

    if resname in water_and_ions:
        continue

    key = (chain, resname, resseq, altloc)
    counts[key] += 1
    meta[key] = (chain, resname, resseq)

for key in sorted(counts):
    chain, resname, resseq = meta[key]
    print(f"{chain}\t{resname}\t{resseq}\t{counts[key]}")
