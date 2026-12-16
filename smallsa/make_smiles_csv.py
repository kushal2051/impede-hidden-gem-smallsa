"""Build top_ligands_smiles.csv (id,smiles) in rank order for a docking-result folder.
Usage: python3 make_smiles_csv.py [result_dir]      (default: constrainted-5pct-denovo-result)
Reads <dir>/top_ligands.csv (rank,title,...) and <dir>/denovo_top200.csv (title,SMILES,...).
"""
import csv, os, sys

d = sys.argv[1] if len(sys.argv) > 1 else "constrainted-5pct-denovo-result"
ids = [r["title"] for r in csv.DictReader(open(os.path.join(d, "top_ligands.csv")))]
smi = {r["title"]: r["SMILES"] for r in csv.DictReader(open(os.path.join(d, "denovo_top200.csv")))}
missing = [i for i in ids if i not in smi]
if missing:
    sys.exit(f"missing SMILES for {len(missing)} ligands, e.g. {missing[:3]}")
with open(os.path.join(d, "top_ligands_smiles.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["id", "smiles"])
    w.writerows((i, smi[i]) for i in ids)
print(len(ids), "ligands ->", os.path.join(d, "top_ligands_smiles.csv"))
